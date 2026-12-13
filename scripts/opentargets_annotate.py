#!/usr/bin/env python3
"""Annotate the docked drug-target matrix with Open Targets, for repositioning triage.

    python3 -I scripts/opentargets_annotate.py OUTDIR PANEL_DIR [PANEL_DIR ...]

WHAT THIS IS FOR
----------------
The size-fair ranking in scripts/polypharm_rank.py does not identify polypharmacology
drugs -- the library has no good ligand set for that. What it identifies is PLAUSIBLE
ACTIONS ON UNINTENDED TARGETS, which is a drug-repositioning hypothesis generator. A pair
is interesting when all three hold:

  1. the drug is NOT already annotated as acting on that target (so it is unintended),
  2. the target IS associated with the panel's disease (so the action could matter),
  3. the literature barely mentions the pair (so it is not already known).

(1) and (2) come from Open Targets; (3) comes from KinderMiner against the local fast_km
index, and from Open Targets' own `literature` datatype score, which is Europe PMC
derived. Nothing here needs an LLM, so it costs nothing and can run before the index is
built.

OUTPUTS
-------
targets.tsv   one row per panel protein: gene, Ensembl id, and the association score with
              each disease, split into the overall score and the `literature`,
              `genetic_association` and `clinical` datatype subscores.
drugs.tsv     one row per library drug: ChEMBL id and its annotated mechanism targets.
unresolved.tsv every gene symbol or drug name Open Targets could not resolve, so nothing
              disappears silently.

Open Targets is public data and the queries carry only gene symbols and drug names.
Requests are serialised behind a minimum interval, for the same reason
scripts/skim_claude_score.py throttles Europe PMC: hammering a public API is both rude
and counterproductive.
"""
import argparse, csv, json, os, sys, time, urllib.error, urllib.request

API = "https://api.platform.opentargets.org/api/v4/graphql"
USER_AGENT = "polyphar (+https://github.com/costbio/bioinf_polyphar_workflow)"
MIN_INTERVAL = 0.25
ATTEMPTS = 5

DISEASES = {           # verified against Open Targets search, 2026-12-07
    "hepatocellular_carcinoma": "MONDO_0007256",
    "alzheimer_disease": "MONDO_0004975",
}
DATATYPES = ("literature", "genetic_association", "genetic_literature", "clinical",
             "known_drug", "somatic_mutation", "affected_pathway", "animal_model",
             "rna_expression")

_last = [0.0]


def gql(query):
    """One GraphQL POST, serialised and retried with backoff."""
    wait = MIN_INTERVAL - (time.monotonic() - _last[0])
    if wait > 0:
        time.sleep(wait)
    body = json.dumps({"query": query}).encode()
    for attempt in range(ATTEMPTS):
        req = urllib.request.Request(
            API, data=body,
            headers={"Content-Type": "application/json", "User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                _last[0] = time.monotonic()
                return json.loads(fh.read().decode())
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as exc:
            _last[0] = time.monotonic()
            if attempt == ATTEMPTS - 1:
                raise
            time.sleep(2 ** attempt)
    return None


def q(s):
    """Escape a value for inlining into a GraphQL string literal."""
    return s.replace("\\", "\\\\").replace('"', '\\"')


ap = argparse.ArgumentParser()
ap.add_argument("outdir")
ap.add_argument("panels", nargs="+")
ap.add_argument("--limit-targets", type=int, default=None)
ap.add_argument("--limit-drugs", type=int, default=None)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)

# ---- collect the distinct entities across panels -------------------------------
genes, drugs = {}, set()
for d in a.panels:
    mn = [r["UniProt_ID"]
          for r in csv.DictReader(open(f"{d}/06_targets/final_targets.csv"))
          if r.get("UniProt_ID")]
    sym = {}
    up = f"{d}/01_uniprot/uniprot.csv"
    if os.path.isfile(up):
        for r in csv.DictReader(open(up)):
            s = (r.get("Gene Names (primary)") or "").split(";")[0].strip()
            if r.get("Entry") and s:
                sym[r["Entry"]] = s
    for acc in mn:
        if acc in sym:
            genes[sym[acc]] = acc
        _work = f"{d}/08_stats/m_statistic_work.csv"
    if not os.path.isfile(_work):
        raise SystemExit(
            f"{_work} is not present: the statistics stage that wrote it was removed "
            f"from this pipeline, so a fresh run does not produce it.")
    for r in csv.DictReader(open(_work)):
        drugs.add(r["name"].strip().upper())

gene_list = sorted(genes)[:a.limit_targets] if a.limit_targets else sorted(genes)
drug_list = sorted(drugs)[:a.limit_drugs] if a.limit_drugs else sorted(drugs)
print(f"{len(gene_list)} distinct gene symbols, {len(drug_list)} distinct drug names, "
      f"{len(gene_list)*len(drug_list):,} nominal pairs", flush=True)

unresolved = []

# ---- targets: resolve symbol -> Ensembl, then score against each disease -------
# The disease filter argument on Target.associatedDiseases is `Bs`, not `efoIds`
# (schema introspection 2026-12-08: efoIds gives HTTP 400). `B` is Open Targets' name for
# the other side of the association.
#
# enableIndirect MUST be false for this use. With indirect evidence a target inherits
# everything attached to ancestor terms, so on hepatocellular carcinoma every gene tested
# scored 0.83-0.93 overall and >=0.999 on literature -- AIRE 0.884, ACTN2 0.889,
# MYH13 0.834, none of which has anything to do with liver cancer. Direct evidence
# separates them properly: CTNNB1 0.780, TP53 0.797, against AIRE 0.006, ACTN2 0.012,
# MYH13 0.001, FOLR1 0.103. Both are recorded because the contrast is the evidence for
# that choice, but the `direct` columns are the ones to filter on.
assoc_q = """{ target(ensemblId: "%s") { approvedSymbol
  associatedDiseases(Bs: [%s], enableIndirect: %s, page:{index:0,size:%d}) { rows {
    disease { id } score novelty datatypeScores { id score } } } } }"""
efo_literal = ", ".join(f'"{v}"' for v in DISEASES.values())

with open(f"{a.outdir}/targets.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    cols = ["gene", "uniprot", "ensembl_id"]
    for dname in DISEASES:
        cols += [f"{dname}__direct_overall", f"{dname}__direct_novelty"]
        cols += [f"{dname}__direct_{dt}" for dt in DATATYPES]
        cols += [f"{dname}__indirect_overall", f"{dname}__indirect_literature"]
    w.writerow(cols)
    for n, g in enumerate(gene_list, 1):
        hits = gql('{ search(queryString: "%s", entityNames: ["target"]) '
                   '{ hits { id name } } }' % q(g))
        rows = (((hits or {}).get("data") or {}).get("search") or {}).get("hits") or []
        exact = [h for h in rows if (h.get("name") or "").upper() == g.upper()]
        pick = (exact or rows)
        if not pick:
            unresolved.append(("target", g, "no search hit"))
            continue
        ens = pick[0]["id"]
        both = {}
        for flag in ("false", "true"):
            res = gql(assoc_q % (ens, efo_literal, flag, len(DISEASES) * 4))
            arows = ((((res or {}).get("data") or {}).get("target") or {})
                     .get("associatedDiseases") or {}).get("rows") or []
            both[flag] = {r["disease"]["id"]: r for r in arows}
        out = [g, genes[g], ens]
        for dname, efo in DISEASES.items():
            d = both["false"].get(efo)
            if not d:
                out += [""] * (2 + len(DATATYPES))
            else:
                dts = {x["id"]: x["score"] for x in (d.get("datatypeScores") or [])}
                nov = d.get("novelty")
                out += [f"{d['score']:.4f}",
                        f"{nov:.4f}" if isinstance(nov, (int, float)) else ""]
                out += [f"{dts[dt]:.4f}" if dt in dts else "" for dt in DATATYPES]
            i = both["true"].get(efo)
            if not i:
                out += ["", ""]
            else:
                idts = {x["id"]: x["score"] for x in (i.get("datatypeScores") or [])}
                out += [f"{i['score']:.4f}",
                        f"{idts['literature']:.4f}" if "literature" in idts else ""]
        w.writerow(out)
        if n % 25 == 0:
            print(f"  targets {n}/{len(gene_list)}", flush=True)

# ---- drugs: resolve name -> ChEMBL, then its annotated mechanism targets -------
mech_q = """{ drug(chemblId: "%s") { name drugType
  mechanismsOfAction { rows { mechanismOfAction actionType
    targets { approvedSymbol } } } } }"""

with open(f"{a.outdir}/drugs.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["drug", "chembl_id", "resolved_via", "drug_type",
                "n_mechanism_targets", "mechanism_targets", "mechanisms"])
    for n, d in enumerate(drug_list, 1):
        # The library prefixes metabolite entries with "M " (M ENTRECTINIB, M ASPIRIN),
        # which Open Targets does not carry under that name: 102 of the first run's 110
        # failures were these, two of them in net1's top 50. Fall back to the parent
        # compound and record that the mechanism came from the parent, not the metabolite.
        cands = [(d, "exact")]
        if d.startswith("M ") and len(d) > 2:
            cands.append((d[2:].strip(), "parent_of_metabolite"))
        cid = via = None
        for cand, how in cands:
            hits = gql('{ search(queryString: "%s", entityNames: ["drug"]) '
                       '{ hits { id name } } }' % q(cand))
            rows = (((hits or {}).get("data") or {}).get("search")
                    or {}).get("hits") or []
            exact = [h for h in rows if (h.get("name") or "").upper() == cand.upper()]
            pick = (exact or rows)
            if pick:
                cid, via = pick[0]["id"], how
                break
        if not cid:
            unresolved.append(("drug", d, "no search hit"))
            continue
        res = gql(mech_q % cid)
        drow = (((res or {}).get("data") or {}).get("drug") or {})
        mrows = (drow.get("mechanismsOfAction") or {}).get("rows") or []
        tgts, mechs = set(), []
        for r in mrows:
            for t in (r.get("targets") or []):
                if t.get("approvedSymbol"):
                    tgts.add(t["approvedSymbol"])
            if r.get("mechanismOfAction"):
                mechs.append(r["mechanismOfAction"])
        w.writerow([d, cid, via, drow.get("drugType") or "", len(tgts),
                    "; ".join(sorted(tgts)), " | ".join(sorted(set(mechs)))])
        if n % 50 == 0:
            print(f"  drugs {n}/{len(drug_list)}", flush=True)

with open(f"{a.outdir}/unresolved.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["kind", "query", "reason"])
    w.writerows(unresolved)

print(f"\nwrote {a.outdir}/targets.tsv, drugs.tsv, unresolved.tsv "
      f"({len(unresolved)} unresolved)")
