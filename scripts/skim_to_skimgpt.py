#!/usr/bin/env python3
"""Turn a skim.morgridge.org SerialKinderMiner export into a skimgpt input TSV.

Why this exists
---------------
The public SKiM service returns co-occurrence STATISTICS but no article IDs:

    C_term  B_term  Prediction Score  p value  ratio  B_term count  C_term count  B_C_counts  db total

skimgpt's LLM stage cannot run on that. `Config._validate_data_columns` requires
`a_term`, `b_term`, `c_term`, `ab_pmid_intersection` and `bc_pmid_intersection`,
because the relevance filter fetches those abstracts and feeds them to the model.

So we rebuild the PMID intersections from Europe PMC. Verified 2026-12-07:
`(ABSTRACT:"CDK1" AND ABSTRACT:"olaparib") AND SRC:MED` returns hitCount=20,
matching that row's B_C_counts=20 exactly.

This lets the LLM evaluation run locally instead of queueing behind their
service. The PMIDs come from a live index, so they are NOT identical to what the
SKiM server would have used -- see "Provenance" at the bottom of the output.

Usage
-----
    python3 skim_to_skimgpt.py results.tsv --a-term "hepatocellular carcinoma" \
        -o skimgpt_input.tsv [--p-max 0.05] [--workers 6]

Then point skimgpt at it:

    from skimgpt.utils import Config
    from skimgpt.relevance_triton import run_relevance_analysis
    from skimgpt.eval_JSON_results import extract_and_write_scores
    cfg = Config("config.json")
    run_relevance_analysis(cfg, "skimgpt_input.tsv")
    extract_and_write_scores(cfg.km_output_dir)
"""
from __future__ import annotations
import argparse, csv, json, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import requests

UA = "polyphar (+https://github.com/costbio/bioinf_polyphar_workflow)"
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
MAX_IDS = 1000          # Europe PMC page cap; skimgpt only keeps TOP_N anyway
_local = threading.local()


def _session() -> requests.Session:
    if not hasattr(_local, "s"):
        s = requests.Session()
        s.headers["User-Agent"] = UA
        s.mount("https://", requests.adapters.HTTPAdapter(
            pool_connections=16, pool_maxsize=16, max_retries=3))
        _local.s = s
    return _local.s


def pmids(term_a: str, term_b: str, retries: int = 3) -> tuple[int, list[str]]:
    """PMIDs of abstracts mentioning both terms, restricted to MEDLINE."""
    q = f'(ABSTRACT:"{term_a}" AND ABSTRACT:"{term_b}") AND SRC:MED'
    for attempt in range(retries):
        try:
            r = _session().get(URL, params={
                "query": q, "format": "json", "pageSize": MAX_IDS,
                "resultType": "idlist", "synonym": "FALSE"}, timeout=60)
            r.raise_for_status()
            d = r.json()
            ids = [x["pmid"] for x in d["resultList"]["result"] if x.get("pmid")]
            return d["hitCount"], ids
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)
    return 0, []


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("infile", help="SKiM export (.tsv) from skim.morgridge.org")
    ap.add_argument("--a-term", required=True,
                    help='Disease term, e.g. "hepatocellular carcinoma"')
    ap.add_argument("-o", "--out", required=True, help="skimgpt input TSV to write")
    ap.add_argument("--p-max", type=float, default=0.05,
                    help="drop rows with p value above this (default 0.05)")
    ap.add_argument("--min-targets", type=int, default=3,
                    help="drop drugs associated with fewer than N genes (default 3)")
    ap.add_argument("--workers", type=int, default=6,
                    help="Europe PMC concurrency; keep modest, it is a free service")
    args = ap.parse_args()

    with open(args.infile, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    print(f"read {len(rows)} rows from {args.infile}", file=sys.stderr)

    def pval(r):
        try:
            return float(r.get("p value", "1"))
        except ValueError:
            return 1.0

    kept = [r for r in rows if pval(r) <= args.p_max]
    print(f"  {len(kept)} rows with p <= {args.p_max}", file=sys.stderr)

    # the manuscript's three-target rule: a drug must hit >= N genes
    per_drug: dict[str, int] = {}
    for r in kept:
        per_drug[r["C_term"]] = per_drug.get(r["C_term"], 0) + 1
    kept = [r for r in kept if per_drug[r["C_term"]] >= args.min_targets]
    drugs = sorted({r["C_term"] for r in kept})
    genes = sorted({r["B_term"] for r in kept})
    print(f"  {len(kept)} rows after the >= {args.min_targets}-target rule "
          f"({len(drugs)} drugs x {len(genes)} genes)", file=sys.stderr)
    if not kept:
        sys.exit("nothing survived the filters; loosen --p-max or --min-targets")

    # A-B is per gene and A-C is per drug, so cache them instead of refetching
    print(f"fetching PMID intersections ({len(genes)} A-B + {len(drugs)} A-C "
          f"+ {len(kept)} B-C queries)...", file=sys.stderr)
    with ThreadPoolExecutor(args.workers) as ex:
        ab = dict(zip(genes, ex.map(lambda g: pmids(args.a_term, g), genes)))
        ac = dict(zip(drugs, ex.map(lambda d: pmids(args.a_term, d), drugs)))
        bc = list(ex.map(lambda r: pmids(r["B_term"], r["C_term"]), kept))

    cols = ["a_term", "b_term", "c_term",
            "ab_pmid_intersection", "bc_pmid_intersection", "ac_pmid_intersection",
            "ab_count", "bc_count", "ac_count",
            "skim_p_value", "skim_prediction_score", "skim_bc_counts"]
    n_empty = 0
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r, (bc_n, bc_ids) in zip(kept, bc):
            ab_n, ab_ids = ab[r["B_term"]]
            ac_n, ac_ids = ac[r["C_term"]]
            if not bc_ids or not ab_ids:
                n_empty += 1
                continue
            w.writerow({
                "a_term": args.a_term, "b_term": r["B_term"], "c_term": r["C_term"],
                "ab_pmid_intersection": str(ab_ids),
                "bc_pmid_intersection": str(bc_ids),
                "ac_pmid_intersection": str(ac_ids),
                "ab_count": ab_n, "bc_count": bc_n, "ac_count": ac_n,
                "skim_p_value": r.get("p value", ""),
                "skim_prediction_score": r.get("Prediction Score", ""),
                "skim_bc_counts": r.get("B_C_counts", ""),
            })
    if n_empty:
        print(f"  dropped {n_empty} rows with an empty A-B or B-C intersection",
              file=sys.stderr)

    prov = {
        "generated": datetime.now(timezone.utc).isoformat(),
        "source_file": args.infile,
        "a_term": args.a_term,
        "pmid_source": "Europe PMC REST, ABSTRACT field, SRC:MED, synonym=FALSE",
        "filters": {"p_max": args.p_max, "min_targets": args.min_targets},
        "rows_in": len(rows), "rows_out": len(kept) - n_empty,
        "WARNING": ("PMIDs come from Europe PMC's LIVE index, not the SKiM "
                    "server's corpus snapshot, so counts may differ from the "
                    "source file. Record this file alongside any results."),
    }
    with open(args.out + ".provenance.json", "w") as fh:
        json.dump(prov, fh, indent=2)
    print(f"wrote {args.out} ({len(kept)-n_empty} rows) "
          f"and {args.out}.provenance.json", file=sys.stderr)


if __name__ == "__main__":
    main()
