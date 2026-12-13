#!/usr/bin/env python3
"""Run SKiM-GPT's A-B-C chain evaluation locally, with Claude as the evaluator.

Why this exists
---------------
skim.morgridge.org returns the SKiM co-occurrence statistics quickly but its
LLM stage is slow. The cause is structural, not the vendor: in skimgpt
`relevance_helper.py:455` the scoring loop is

    for index, row in out_df.iterrows():
        result_dict = process_single_row(row, config)

i.e. strictly serial, with blocking LLM calls per row. Swapping the model into
that loop would not fix it. This script runs the same evaluation with a thread
pool over rows, which is where the speedup actually comes from.

What is kept identical to SKiM-GPT
----------------------------------
The prompts, the system instructions, the scoring guidelines and the A-B-C JSON
schema are imported verbatim from a pinned, vendored copy of skimgpt
(`scripts/vendor/skimgpt_4140f5e/`, commit 4140f5e, SHA-256s in its
PROVENANCE.md). The abstract container format -- "PMID: / Title: / Abstract:"
entries separated by `===END OF ABSTRACT===`, with the two pools tagged by
`######## POOL: AB ########` / `######## POOL: BC ########` headers -- is
reproduced from `skimgpt/classifier.py:223-230` and
`skimgpt/pubmed_fetcher.py:151`. Every quantity is taken from skimgpt's
`config_template.json`, not chosen here: TOP_N_ARTICLES_MOST_CITED=50 and
TOP_N_ARTICLES_MOST_RECENT=50 (fetch caps, and the 1.0 interleave ratio),
MIN_WORD_COUNT=98, iterations=3, and POST_N=5 -- the cap on how many abstracts
per pool actually reach the model, applied at `relevance_helper.py:201-203`.

What differs -- disclose both in Methods
----------------------------------------
1. EVALUATOR. Claude, not OpenAI. Results are "SKiM-GPT's published prompts,
   Claude as the evaluator", not Morgridge's output. Do not pool the two.
2. NO RELEVANCE PRE-FILTER. This is the deviation that matters most, and it
   is NOT a difference in pool size. Morgridge runs a Mistral-7B classifier
   (`lexu14/porpoise1`) on a Triton server to mark abstracts relevant, and the
   POST_N=5 interleave then picks from what survives. We have no Triton host,
   so our 5 are picked from the unfiltered candidates. Same count, different
   members -- and with only 5 slots per leg, each irrelevant abstract costs
   20% of the evidence for that leg. Expect this to bias scores toward
   `insufficient_evidence` relative to theirs, not toward false positives.
3. POOLS REBUILT FROM EUROPE PMC. SKiM's own PMIDs are not in its export.
   Validated 2026-12-07 across all five subtype exports: Europe PMC
   `(ABSTRACT:"B" AND ABSTRACT:"C") AND SRC:MED` reproduced `B_C_counts`
   exactly for 143 of 155 rows at p<=0.05; 12 were low by 1-2 and none were
   high. Four row-instances (TRILACICLIB x TTK, MIDOSTAURIN x AURKB, each in
   net2 and net3) return zero hits and are recorded `no_abstracts`.

Term roles for this study: A = disease, B = gene (the mediator), C = drug.

Usage
-----
    python3 skim_claude_score.py RESULTS.tsv \
        --a-term "hepatocellular carcinoma" \
        -o net1_scores.jsonl [--p-max 0.05] [--model claude-opus-5-5]

Re-running with the same -o resumes: only rows recorded `scored` or
`no_abstracts` are skipped, so a transient failure is retried rather than baked
in. A retried key appends a second record -- readers must take the LAST record
per key. `--dry-run` builds the pools and prints sizes and a cost estimate
without making a single Claude call.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import random
import re
import sys
import threading
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

# --- vendored skimgpt prompts (pinned commit; see vendor/.../PROVENANCE.md) ---
VENDOR = Path(__file__).resolve().parent / "vendor" / "skimgpt_4140f5e"
SKIMGPT_COMMIT = "4140f5e02d2506aa476d2dd97713959b94d0af75"
sys.path.insert(0, str(VENDOR))
from skimgpt import prompt_library as pl  # noqa: E402

# --- settings copied from skimgpt config_template.json GLOBAL_SETTINGS -------
TOP_N_ARTICLES_MOST_CITED = 50   # fetch cap, and the cited half of the interleave ratio
TOP_N_ARTICLES_MOST_RECENT = 50  # fetch cap, and the recent half of the interleave ratio
MIN_WORD_COUNT = 98
ITERATIONS = 3
# POST_N is the number of abstracts that actually reach the model, PER POOL.
# skimgpt/relevance_helper.py:201-203 applies
#   interleave_abstracts(pool, post_n, top_n_most_cited, top_n_most_recent)
# to each of ab_abstracts / bc_abstracts. The 50/50 values above are the fetch
# caps and the interleave RATIO (50/50 = 1.0 -> strict alternation); POST_N is
# the cap. Sending the full ~100-abstract candidate pool would show the model
# 20x more text than SKiM-GPT does.
POST_N = 5

ABSTRACT_DELIMITER = "===END OF ABSTRACT==="
USER_AGENT = "polyphar (+https://github.com/costbio/bioinf_polyphar_workflow)"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

ATTEMPTS = 6

# Europe PMC throttles `resultType=core` requests: the 2026-12-07 net1 dry run
# took 503s at 6 workers, and again at 3, while an earlier 155-row sweep using
# `resultType=idlist` (tiny responses) never failed. These are full records, so
# the limit is bandwidth-shaped, not request-rate-shaped. Retrying harder makes
# it worse, so serialise every call behind a minimum interval.
MIN_REQUEST_INTERVAL = 0.7  # seconds between Europe PMC calls, process-wide

_print_lock = threading.Lock()
_throttle_lock = threading.Lock()
_last_request = [0.0]


def _throttle() -> None:
    """Block until MIN_REQUEST_INTERVAL has passed since the last call."""
    with _throttle_lock:
        wait = MIN_REQUEST_INTERVAL - (time.monotonic() - _last_request[0])
        if wait > 0:
            time.sleep(wait)
        _last_request[0] = time.monotonic()


class FatalAPIError(RuntimeError):
    """A request error no retry can fix (bad key, bad request, no credit).

    Raised so the run aborts instead of quietly marking every row as failed
    after burning three iterations each on the same 401.
    """


class PoolFetchError(RuntimeError):
    """An abstract pool could not be fetched completely.

    Raised rather than degrading silently: a partially fetched pool changes
    what the model sees, so the row must be retried, not scored.
    """


def log(msg: str) -> None:
    with _print_lock:
        print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


# ---------------------------------------------------------------- Europe PMC

def _epmc(query: str, *, sort: str | None, page_size: int) -> list[dict]:
    """One Europe PMC search page. Returns result dicts (may be empty)."""
    params = {
        "query": query,
        "format": "json",
        "pageSize": str(page_size),
        "resultType": "core",
    }
    if sort:
        params["sort"] = sort
    url = EPMC + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    last = None
    for attempt in range(ATTEMPTS):
        _throttle()
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r).get("resultList", {}).get("result", [])
        except Exception as exc:  # noqa: BLE001 - retry any transport failure
            last = exc
            delay = 2**attempt + random.uniform(0, 1)  # jitter: threads back off together otherwise
            retry_after = getattr(exc, "headers", None)
            if retry_after is not None:
                try:
                    delay = max(delay, float(retry_after.get("Retry-After", 0)))
                except (TypeError, ValueError):
                    pass
            time.sleep(delay)
    # Never return [] here. A 503 that silently yields an empty page would
    # halve an evidence pool without the record showing it -- observed in the
    # 2026-12-07 net1 dry run, where CABOZANTINIB x CDK1 came back with AB=49
    # against AB=99 for every other CDK1 row.
    raise PoolFetchError(f"Europe PMC failed after {ATTEMPTS} tries: {type(last).__name__}: {last}")


def _cooccurrence_query(*terms: str) -> str:
    return "(" + " AND ".join(f'ABSTRACT:"{t}"' for t in terms) + ") AND SRC:MED"


def _word_count(text: str) -> int:
    return len(text.split())


def _format_entry(rec: dict) -> str | None:
    """Render one Europe PMC record in skimgpt's abstract container format.

    Mirrors skimgpt/pubmed_fetcher.py:151 exactly, including the trailing
    delimiter. Returns None if the record has no PMID or fails MIN_WORD_COUNT.
    """
    pmid = rec.get("pmid")
    abstract = (rec.get("abstractText") or "").strip()
    if not pmid or not abstract:
        return None
    # Europe PMC returns some abstracts with embedded HTML/JATS markup.
    abstract = re.sub(r"<[^>]+>", "", abstract).strip()
    if _word_count(abstract) < MIN_WORD_COUNT:
        return None
    title = (rec.get("title") or "").strip()
    delimiter = f"\n\n{ABSTRACT_DELIMITER}\n\n"
    return f"PMID: {pmid}\nTitle: {title}\nAbstract: {abstract}{delimiter}"


def _pub_year(rec: dict) -> int:
    for key in ("pubYear", "firstPublicationDate"):
        v = rec.get(key)
        if v:
            try:
                return int(str(v)[:4])
            except ValueError:
                pass
    return 0


def _interleave_ratio_one(cited: list, recent: list, n: int) -> list:
    """Port of skimgpt `_execute_interleave`'s ``ratio == 1`` branch.

    `TOP_N_ARTICLES_MOST_CITED / TOP_N_ARTICLES_MOST_RECENT` is 50/50 = 1.0, so
    that is the branch SKiM-GPT takes: step through both orderings in lockstep,
    skipping PMIDs already taken, until `n` entries are collected.

    The early `break` when neither list contributes on a pass is NOT a bug here
    -- skimgpt breaks on `made_progress == False` too, which can return fewer
    than `n`. Reproduced deliberately so pool contents match.
    """
    result: list = []
    seen: set[str] = set()
    ci = ri = 0

    def add(rec) -> bool:
        if len(result) >= n:
            return False
        pmid = rec.get("pmid")
        if pmid and pmid not in seen:
            seen.add(pmid)
            result.append(rec)
            return True
        return False

    while (ci < len(cited) or ri < len(recent)) and len(result) < n:
        progress = False
        if ci < len(cited):
            progress |= add(cited[ci])
            ci += 1
        if ri < len(recent):
            progress |= add(recent[ri])
            ri += 1
        if not progress:
            break
        if ci >= len(cited) and ri >= len(recent):
            break
    return result


ENV_FILE = Path.home() / ".polyphar" / "anthropic.env"


def _load_env_file() -> None:
    """Read KEY=value lines from ENV_FILE into the environment.

    Same convention as ~/.polyphar/pushover.env. Values already set in the
    environment win, so an explicit export still overrides the file. Warns if
    the file is group- or world-readable: it holds a live API key.
    """
    if not ENV_FILE.exists():
        return
    mode = ENV_FILE.stat().st_mode & 0o077
    if mode:
        log(f"WARNING: {ENV_FILE} is readable by others (mode {oct(ENV_FILE.stat().st_mode & 0o777)}). "
            f"Run: chmod 600 {ENV_FILE}")
    for line in ENV_FILE.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, value = line.partition("=")
        key, value = key.strip(), value.strip().strip('"').strip("'")
        if key and key not in os.environ:
            os.environ[key] = value


_pool_cache: dict[tuple[str, str], tuple[str, list[str], int]] = {}
_pool_cache_lock = threading.Lock()


def build_pool_cached(term_a: str, term_b: str) -> tuple[str, list[str], int]:
    """build_pool memoised on (term_a, term_b).

    The AB pool depends only on the disease and the gene, so every drug on a
    given gene shares it -- net1 has 45 rows over 15 genes. Europe PMC is the
    wall-clock bottleneck now that each call is throttled to 0.7s, so this is
    the main speedup; it also guarantees that drugs on one gene are judged
    against byte-identical AB evidence.
    """
    key = (term_a, term_b)
    with _pool_cache_lock:
        hit = _pool_cache.get(key)
    if hit is not None:
        return hit
    result = build_pool(term_a, term_b)
    with _pool_cache_lock:
        _pool_cache[key] = result
    return result


def build_pool(term_a: str, term_b: str) -> tuple[str, list[str], int]:
    """Fetch a co-occurrence pool and reduce it the way SKiM-GPT does.

    Fetches the TOP_N_ARTICLES_MOST_CITED most-cited and the
    TOP_N_ARTICLES_MOST_RECENT most-recent records as the candidate set, drops
    anything under MIN_WORD_COUNT, derives both orderings over that same set,
    then interleaves at ratio 1.0 and caps at POST_N.

    Returns (rendered pool text, PMIDs used, candidate count before POST_N).
    """
    query = _cooccurrence_query(term_a, term_b)
    cited_page = _epmc(query, sort="CITED desc", page_size=TOP_N_ARTICLES_MOST_CITED)
    recent_page = _epmc(query, sort="P_PDATE_D desc", page_size=TOP_N_ARTICLES_MOST_RECENT)

    # Candidate set = union of the two pages, keeping only renderable records.
    seen: set[str] = set()
    candidates: list[dict] = []
    for rec in [*cited_page, *recent_page]:
        pmid = rec.get("pmid")
        if not pmid or pmid in seen or _format_entry(rec) is None:
            continue
        seen.add(pmid)
        candidates.append(rec)

    # Both orderings are over the SAME candidate set, as in skimgpt: its input
    # string is in most-cited order and it re-sorts that string by year.
    # sorted() is stable, so ties keep most-cited order in both.
    cited_order = sorted(candidates, key=lambda r: int(r.get("citedByCount") or 0), reverse=True)
    recent_order = sorted(cited_order, key=_pub_year, reverse=True)

    picked = _interleave_ratio_one(cited_order, recent_order, POST_N)
    entries = [_format_entry(r) for r in picked]
    pmids = [r["pmid"] for r in picked]
    return "".join(e for e in entries if e), pmids, len(candidates)


# -------------------------------------------------------------------- Claude

# Structured outputs reject numeric and string constraints. skimgpt's schema
# uses minimum/maximum on `score` and maxLength/minItems/maxItems on
# `score_rationale`. Strip them for the request and check them ourselves, so
# the constraint is still enforced and the behaviour is explicit rather than
# relying on the SDK stripping them silently.
_UNSUPPORTED = ("minimum", "maximum", "multipleOf", "minLength", "maxLength",
                "minItems", "maxItems")


def _api_schema(schema: dict) -> dict:
    """Deep copy of `schema` with API-unsupported constraint keywords removed."""
    if isinstance(schema, dict):
        return {k: _api_schema(v) for k, v in schema.items() if k not in _UNSUPPORTED}
    if isinstance(schema, list):
        return [_api_schema(v) for v in schema]
    return schema


# --------------------------------------------------- mechanism extension
#
# NOT part of skimgpt. skimgpt's `decision` is {supports, refutes,
# insufficient_evidence}, which conflates two different ways for a chain to
# fail: the drug does nothing useful through this gene, and the drug's action on
# this gene would make the disease worse. For a repurposing screen those are
# opposite findings, and neither the enum nor the -2..+2 score separates them --
# a confident "this would harm" and a confident "no effect" both land on
# `refutes` with a negative score.
#
# So this adds a SECOND, ORTHOGONAL field rather than widening `decision`.
# `score`, `score_rationale` and `decision` keep the vendored definitions
# byte-for-byte, so every verdict stays directly comparable to SKiM-GPT's own
# output and to rows already scored before this extension existed; crossing the
# two fields recovers supported-target / supported-anti-target /
# supported-toxicity / neutral / refuted without breaking that comparability.
#
# Disclose in Methods beside the two deviations already listed (Claude as
# evaluator, no Mistral relevance pre-filter): "the A-B-C schema was extended
# with one additional enumerated field, `mechanism`, and its rationale; the
# three fields SKiM-GPT scores on are unchanged."
MECHANISM_PROPERTIES = {
    "mechanism": {
        "type": "string",
        "enum": ["target", "anti_target", "toxicity", "unclear"],
        "description": (
            "Which way the chain runs, independently of how strong the evidence is. "
            "'target': the drug's action on the gene moves the disease in the TREATING "
            "direction (e.g. the drug inhibits B, and less B means less disease). "
            "'anti_target': the drug's action on the gene would WORSEN the disease "
            "(e.g. the drug inhibits B, but B is protective, or the drug raises a gene "
            "that drives the disease). 'toxicity': the composed chain runs through a "
            "harm signal rather than a disease-modifying one -- organ toxicity, "
            "hepatotoxicity above all for a liver disease, or a contraindication. "
            "'unclear': the direction of the drug's effect on the gene, or of the "
            "gene's effect on the disease, is not stated in the abstracts. Choose on "
            "DIRECTION only -- a well-evidenced anti-target is 'anti_target', and so "
            "is a weakly-evidenced one; strength belongs in `score` and `decision`."
        ),
    },
    "mechanism_rationale": {
        "type": "string",
        "maxLength": 600,
        "description": (
            "One or two sentences naming the sign of each leg and citing the PMIDs "
            "they come from, e.g. 'BC: drug inhibits B (PMID X); AB: B is protective "
            "in A (PMID Y); so inhibiting B should worsen A -> anti_target.' If "
            "'unclear', say which leg's sign is missing."
        ),
    },
}

MECHANISM_INSTRUCTIONS = """

######## ADDITIONAL FIELD: mechanism ########

Beyond the three fields above, also return `mechanism` and
`mechanism_rationale`.

`decision` and `score` say how STRONG the evidence for the therapeutic chain is.
`mechanism` says which DIRECTION the chain runs, and the two are independent:
answer it even when `decision` is `refutes` or `insufficient_evidence`, because
a chain that fails because the drug would worsen the disease is a different
finding from one that fails because nothing connects.

  target       the drug's action on the gene moves the disease in the treating
               direction
  anti_target  the drug's action on the gene would worsen the disease
  toxicity     the chain runs through a harm signal -- organ toxicity (for a
               liver disease, hepatotoxicity above all) or a contraindication --
               rather than through disease modification
  unclear      the sign of at least one leg is not stated in the abstracts

Walk the two signs explicitly in `mechanism_rationale` and cite the PMIDs. If
the sign of either leg is absent from the abstracts, answer `unclear` rather
than inferring it from background knowledge."""


def _extend_schema(schema: dict) -> dict:
    """skimgpt's schema plus the two mechanism fields. Originals untouched."""
    out = {**schema}
    out["properties"] = {**schema["properties"], **MECHANISM_PROPERTIES}
    out["required"] = list(schema["required"]) + ["mechanism", "mechanism_rationale"]
    return out


MECHANISMS = tuple(MECHANISM_PROPERTIES["mechanism"]["enum"])


def _check_verdict(v: dict, mechanism: bool = False) -> None:
    """Enforce the constraints stripped from the schema. Raises ValueError."""
    if not -2 <= v["score"] <= 2:
        raise ValueError(f"score {v['score']} outside [-2, 2]")
    rationale = v["score_rationale"]
    if not 1 <= len(rationale) <= 6:
        raise ValueError(f"score_rationale has {len(rationale)} items, want 1-6")
    if mechanism:
        if v.get("mechanism") not in MECHANISMS:
            raise ValueError(f"mechanism {v.get('mechanism')!r} not in {MECHANISMS}")
        if not v.get("mechanism_rationale", "").strip():
            raise ValueError("mechanism_rationale is empty")


# Opus 5.5 runs safety classifiers that target research biology; benign
# oncology-pharmacology abstracts trip them. Measured on net1, 2026-12-07:
# 52 of 135 calls (39%) returned stop_reason="refusal", category="bio", and the
# same row refused 0/3 one time and 2/3 another -- i.e. a probabilistic false
# positive, not a content problem. `fallbacks: "default"` re-runs a declined
# request server-side on Anthropic's recommended substitute, routed by refusal
# category, in the same round trip. Without it the request simply stops.
FALLBACK_BETA = "server-side-fallback-2026-07-01"


def _create(client, **kw):
    """messages.create with server-side refusal fallbacks enabled.

    Falls back to a plain call if this SDK or model rejects the beta, so the
    script still runs where fallbacks are unavailable (Bedrock/Vertex/Foundry).
    """
    try:
        return client.beta.messages.create(
            betas=[FALLBACK_BETA], fallbacks="default", **kw
        )
    except TypeError:
        # SDK too old to type `fallbacks`; pass it through the raw body.
        try:
            return client.beta.messages.create(
                betas=[FALLBACK_BETA], extra_body={"fallbacks": "default"}, **kw
            )
        except Exception:
            return client.messages.create(**kw)


def score_once(client, model: str, effort: str, system: str, prompt: str, schema: dict,
               mechanism: bool = False) -> dict:
    """One Claude evaluation. Returns the parsed verdict plus call metadata.

    The prompt is byte-identical across a row's ITERATIONS, and the abstract
    pools dominate it, so a cache breakpoint at the end of the user content
    makes every iteration after the first a cache read. This is why the
    iterations of one row run in sequence while rows run in parallel -- firing
    them concurrently would make all three miss the cache.
    """
    try:
        resp = _create(client, model=model,
        max_tokens=16000,
        system=system,
        messages=[{
            "role": "user",
            "content": [{
                "type": "text",
                "text": prompt,
                "cache_control": {"type": "ephemeral"},
            }],
        }],
        output_config={
            "effort": effort,
            "format": {"type": "json_schema", "schema": schema},
        },
        )
    except Exception as exc:  # noqa: BLE001
        status = getattr(exc, "status_code", None)
        if status in (400, 401, 403, 404) or type(exc).__name__ in (
                "AuthenticationError", "PermissionDeniedError", "BadRequestError", "NotFoundError"):
            hint = ""
            if "anthropic-workspace-id" in str(exc):
                hint = ("\n  This key is org-level, not workspace-scoped. Either add"
                        "\n    ANTHROPIC_WORKSPACE_ID=wrkspc_..."
                        f"\n  to {ENV_FILE} (the id is not a secret; find it in the Console URL"
                        "\n  at platform.claude.com/settings/workspaces), or create a"
                        "\n  workspace-scoped key at platform.claude.com/settings/keys.")
            raise FatalAPIError(f"{type(exc).__name__} ({status}): {exc}{hint}") from exc
        raise
    if resp.stop_reason == "refusal":
        # Branch on stop_reason, never stop_details: it can be null on a refusal.
        cat = getattr(getattr(resp, "stop_details", None), "category", None)
        raise RuntimeError(f"whole fallback chain refused (category={cat})")
    text = next(b.text for b in resp.content if b.type == "text")
    verdict = json.loads(text)
    _check_verdict(verdict, mechanism=mechanism)
    iterations = getattr(resp.usage, "iterations", None) or []
    fallback_ran = any(getattr(e, "type", None) == "fallback_message" for e in iterations)
    verdict["_meta"] = {
        "model": resp.model,
        "fallback_ran": fallback_ran,
        "stop_reason": resp.stop_reason,
        "input_tokens": resp.usage.input_tokens,
        "output_tokens": resp.usage.output_tokens,
        "cache_creation_input_tokens": getattr(resp.usage, "cache_creation_input_tokens", None),
        "cache_read_input_tokens": getattr(resp.usage, "cache_read_input_tokens", None),
    }
    return verdict


def evaluate_row(client, row: dict, args) -> dict:
    """Build both pools for one drug-gene row and score it ITERATIONS times."""
    a_term, b_term, c_term = args.a_term, row["B_term"], row["C_term"]
    key = f"{c_term}||{b_term}"

    try:
        ab_text, ab_pmids, ab_hits = build_pool_cached(a_term, b_term)
        bc_text, bc_pmids, bc_hits = build_pool_cached(b_term, c_term)
    except PoolFetchError as exc:
        log(f"  {key}: POOL FETCH FAILED - {exc}")
        return {"key": key, "a_term": a_term, "b_term": b_term, "c_term": c_term,
                "status": "pool_fetch_failed", "error": str(exc)}

    record = {
        "key": key,
        "a_term": a_term,
        "b_term": b_term,
        "c_term": c_term,
        "skim": {
            "prediction_score": float(row["Prediction Score"]),
            "p_value": float(row["p value"]),
            "bc_counts": int(row["B_C_counts"]),
        },
        "pools": {
            "ab_pmids": ab_pmids,
            "bc_pmids": bc_pmids,
            "ab_candidates_before_post_n": ab_hits,
            "bc_candidates_before_post_n": bc_hits,
        },
    }

    if not ab_text or not bc_text:
        # skimgpt's own early-exit condition (classifier.py:206).
        record["status"] = "no_abstracts"
        record["missing"] = [p for p, t in (("AB", ab_text), ("BC", bc_text)) if not t]
        log(f"  {key}: SKIP - empty {record['missing']} pool")
        return record

    hypothesis = args.hypothesis.format(a_term=a_term, b_term=b_term, c_term=c_term)
    ab_header = (
        f"\n######## POOL: AB — each abstract relates {a_term} and {b_term} "
        f"(does NOT contain {c_term}; that's expected) ########\n\n"
    )
    bc_header = (
        f"\n######## POOL: BC — each abstract relates {b_term} and {c_term} "
        f"(does NOT contain {a_term}; that's expected) ########\n\n"
    )
    consolidated = ab_header + ab_text + bc_header + bc_text

    prompt = pl.skim_with_gpt(b_term, a_term, hypothesis, consolidated, c_term)
    system = pl.skim_with_gpt_abc_system_instructions()
    schema = pl.skim_with_gpt_abc_json_schema()
    if args.mechanism:
        # Appended, so the vendored prompt stays the byte-identical prefix.
        prompt = prompt + MECHANISM_INSTRUCTIONS
        schema = _extend_schema(schema)
    schema = _api_schema(schema)

    record["hypothesis"] = hypothesis
    record["iterations"] = []
    for i in range(ITERATIONS):
        try:
            record["iterations"].append(score_once(client, args.model, args.effort, system,
                                                   prompt, schema, mechanism=args.mechanism))
        except FatalAPIError:
            raise
        except Exception as exc:  # noqa: BLE001 - one bad iteration must not kill the row
            log(f"  {key}: iteration {i + 1} failed: {type(exc).__name__}: {exc}")
            record["iterations"].append({"error": f"{type(exc).__name__}: {exc}"})

    scores = [it["score"] for it in record["iterations"] if "score" in it]
    # "scored" is terminal and never retried, so demand all ITERATIONS. A row
    # with 1 of 3 would otherwise be frozen with a one-sample mean.
    if len(scores) == ITERATIONS:
        record["status"] = "scored"
        record["mean_score"] = sum(scores) / len(scores)
        decisions = [it["decision"] for it in record["iterations"] if "decision" in it]
        record["decisions"] = decisions
        record["consensus_decision"] = max(set(decisions), key=decisions.count)
        extra = ""
        if args.mechanism:
            mechs = [it["mechanism"] for it in record["iterations"] if "mechanism" in it]
            record["mechanisms"] = mechs
            record["consensus_mechanism"] = max(set(mechs), key=mechs.count) if mechs else None
            extra = f"/{record['consensus_mechanism']}"
        log(f"  {key}: scores={scores} -> {record['mean_score']:+.2f} "
            f"({record['consensus_decision']}{extra}) | AB={len(ab_pmids)} BC={len(bc_pmids)}")
    else:
        record["status"] = "incomplete_iterations"
        record["n_succeeded"] = len(scores)
        log(f"  {key}: INCOMPLETE - {len(scores)}/{ITERATIONS} iterations succeeded, will retry")
    return record


# ---------------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", help="SerialKinderMiner export TSV from skim.morgridge.org")
    ap.add_argument("--a-term", required=True, help='e.g. "hepatocellular carcinoma"')
    ap.add_argument("-o", "--output", required=True, help="output JSONL (resumable)")
    ap.add_argument("--p-max", type=float, default=0.05, help="keep rows with p value <= this (default 0.05)")
    ap.add_argument("--model", default="claude-opus-5-5")
    ap.add_argument("--effort", default="high", choices=["low", "medium", "high", "xhigh", "max"])
    ap.add_argument("--mechanism", action=argparse.BooleanOptionalAction, default=True,
                    help="also ask for the `mechanism` field -- target / anti_target / "
                         "toxicity / unclear, orthogonal to `decision` (default on; "
                         "--no-mechanism for the unextended skimgpt schema)")
    ap.add_argument("--workers", type=int, default=2,
                    help="rows evaluated concurrently (default 2; raise once rate limits are known)")
    ap.add_argument(
        "--hypothesis",
        default="The drug {c_term} is a candidate treatment for {a_term} "
                "through its action on the gene {b_term}.",
        help="f-string template over a_term/b_term/c_term",
    )
    ap.add_argument("--dry-run", action="store_true", help="build pools and print sizes; make no Claude calls")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.results), delimiter="\t"))
    kept = [r for r in rows if float(r["p value"]) <= args.p_max]
    log(f"{args.results}: {len(rows)} rows, {len(kept)} with p <= {args.p_max}")

    out_path = Path(args.output)
    # Only these statuses are final. Anything else (a Europe PMC outage, every
    # iteration erroring) is retried on the next run, so a transient failure is
    # never baked into the output.
    TERMINAL = {"scored", "no_abstracts"}
    done: set[str] = set()
    retryable = 0
    if out_path.exists():
        with out_path.open() as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                rec = json.loads(line)
                if rec.get("status") in TERMINAL:
                    done.add(rec["key"])
                else:
                    retryable += 1
        log(f"resuming: {len(done)} rows finished"
            + (f", {retryable} earlier failures will be retried" if retryable else ""))
    todo = [r for r in kept if f"{r['C_term']}||{r['B_term']}" not in done]
    if not todo:
        log("nothing to do")
        return 0
    log(f"{len(todo)} rows to evaluate, {args.workers} at a time, {ITERATIONS} iterations each")

    if args.dry_run:
        # Build pools concurrently and report sizes, so the cost of the real
        # run can be estimated before spending anything. ~4 chars/token.
        def sizes(r):
            try:
                ab_text, ab, _ = build_pool_cached(args.a_term, r["B_term"])
                bc_text, bc, _ = build_pool_cached(r["B_term"], r["C_term"])
            except PoolFetchError as exc:
                log(f"  {r['C_term']} x {r['B_term']}: {exc}")
                return r, None, None, 0
            return r, ab, bc, (len(ab_text) + len(bc_text)) // 4

        total_tok = 0
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            for r, ab, bc, tok in ex.map(sizes, todo):
                if ab is None:
                    print(f"{r['C_term']:16s} {r['B_term']:10s} FETCH FAILED")
                    continue
                total_tok += tok
                flag = "  <-- EMPTY POOL, unscorable" if not ab or not bc else ""
                print(f"{r['C_term']:16s} {r['B_term']:10s} AB={len(ab):3d} BC={len(bc):3d} ~{tok:6d} tok{flag}")
        # Iteration 1 writes the cache (1.25x base); iterations 2..N read it.
        # Output dominates: a measured call returns ~1000 tokens (reasoning is
        # billed as output at `effort=high`), so ignoring it understates the
        # total several-fold. 1000 tok/call measured 2026-12-07 on net1.
        n_rows = len([1 for _ in todo])
        out_per_call = 1000
        written = total_tok
        read = total_tok * (ITERATIONS - 1)
        out_tok = n_rows * ITERATIONS * out_per_call
        print(f"\n{n_rows} rows, {ITERATIONS} iterations each")
        print(f"  cache-write input: ~{written:,} tok")
        print(f"  cache-read input : ~{read:,} tok")
        print(f"  output (est.)    : ~{out_tok:,} tok  (~{out_per_call}/call, incl. reasoning)")
        for name, c_in, c_out in (("claude-opus-5-5", 4.0, 20.0),
                                  ("claude-sonnet-5-5", 2.0, 10.0)):
            cost = (written / 1e6 * c_in * 1.25        # cache write
                    + read / 1e6 * c_in * 0.05         # cache read
                    + out_tok / 1e6 * c_out)           # output
            print(f"  {name:17s}: ~${cost:.2f} total")
        return 0

    try:
        import anthropic
    except ImportError:
        log("ERROR: pip install anthropic")
        return 1
    _load_env_file()
    if not (os.getenv("ANTHROPIC_API_KEY") or os.getenv("ANTHROPIC_AUTH_TOKEN")
            or Path.home().joinpath(".config/anthropic/credentials").exists()):
        log(f"ERROR: no Anthropic credentials. Either:")
        log(f"  - put ANTHROPIC_API_KEY=sk-ant-... in {ENV_FILE} (chmod 600), or")
        log(f"  - run `ant auth login`, or")
        log(f"  - export ANTHROPIC_API_KEY in this shell")
        return 1
    # An org-level API key (one not scoped to a workspace) is rejected with a
    # 400 unless the request carries anthropic-workspace-id. A workspace id is
    # an identifier, not a secret, so it can live in the env file beside the key
    # or be exported. A workspace-scoped key needs neither.
    workspace = os.getenv("ANTHROPIC_WORKSPACE_ID")
    client = anthropic.Anthropic(
        default_headers={"anthropic-workspace-id": workspace} if workspace else None
    )
    if workspace:
        log(f"using workspace {workspace}")

    started = time.time()
    write_lock = threading.Lock()
    with out_path.open("a") as fh, ThreadPoolExecutor(max_workers=args.workers) as ex:
        futures = {ex.submit(evaluate_row, client, r, args): r for r in todo}
        for n, fut in enumerate(as_completed(futures), 1):
            r = futures[fut]
            try:
                rec = fut.result()
            except FatalAPIError as exc:
                log(f"FATAL: {exc}")
                log("aborting; nothing further will be sent. Fix credentials/request and re-run "
                    "-- finished rows are already written and will be skipped.")
                ex.shutdown(wait=False, cancel_futures=True)
                return 1
            except Exception as exc:  # noqa: BLE001
                rec = {"key": f"{r['C_term']}||{r['B_term']}", "status": "row_failed",
                       "error": f"{type(exc).__name__}: {exc}"}
                log(f"  {rec['key']}: ROW FAILED: {rec['error']}")
            with write_lock:
                fh.write(json.dumps(rec) + "\n")
                fh.flush()
            if n % 10 == 0 or n == len(todo):
                log(f"progress {n}/{len(todo)}  ({time.time() - started:.0f}s)")

    sidecar = out_path.with_suffix(out_path.suffix + ".provenance.json")
    sidecar.write_text(json.dumps({
        "generated": datetime.now(timezone.utc).isoformat(),
        "source_export": str(Path(args.results).resolve()),
        "a_term": args.a_term,
        "hypothesis_template": args.hypothesis,
        "p_max": args.p_max,
        "evaluator_model": args.model,
        "server_side_fallbacks": "default",
        "workspace_id": os.getenv("ANTHROPIC_WORKSPACE_ID"),
        "effort": args.effort,
        "iterations": ITERATIONS,
        "skimgpt_commit": SKIMGPT_COMMIT,
        "prompts": "skim_with_gpt / skim_with_gpt_abc_system_instructions / "
                   "skim_with_gpt_abc_json_schema, vendored verbatim"
                   + (" PLUS the appended `mechanism` field (see MECHANISM_INSTRUCTIONS); "
                      "score, score_rationale and decision are unchanged"
                      if args.mechanism else ""),
        "schema_extension": {
            "mechanism": list(MECHANISMS),
            "note": "Not part of skimgpt. Orthogonal to `decision`: direction of the "
                    "chain, not strength of evidence. The three vendored fields keep "
                    "their definitions byte-for-byte, so verdicts stay comparable to "
                    "SKiM-GPT's own and to rows scored before the extension.",
        } if args.mechanism else None,
        "pool_source": "Europe PMC REST, ABSTRACT field, SRC:MED",
        "pool_caps": {"most_cited_fetched": TOP_N_ARTICLES_MOST_CITED,
                      "most_recent_fetched": TOP_N_ARTICLES_MOST_RECENT,
                      "min_word_count": MIN_WORD_COUNT,
                      "post_n_abstracts_per_pool_sent_to_model": POST_N,
                      "interleave_ratio": TOP_N_ARTICLES_MOST_CITED / TOP_N_ARTICLES_MOST_RECENT},
        "note_on_resume": "A retried key appends a second record; readers must "
                          "take the LAST record per key.",
        "deviations_from_morgridge": [
            "Evaluator is Claude, not an OpenAI model. Do not pool these scores "
            "with scores returned by skim.morgridge.org.",
            "The porpoise1 (Mistral-7B) relevance pre-filter was NOT applied: no "
            "Triton host. Every abstract in the capped pool was scored.",
            "PMID pools were rebuilt from a live Europe PMC index, not from the "
            "index SKiM itself queried.",
        ],
    }, indent=2) + "\n")
    log(f"done in {time.time() - started:.0f}s -> {out_path}")
    log(f"provenance -> {sidecar}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
