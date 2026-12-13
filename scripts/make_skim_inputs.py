#!/usr/bin/env python3
"""Build SKiM / SKiM-GPT A-B-C term lists from a polyphar v2 run folder.

The C terms are the drugs that passed the filter combinations whose Fisher's exact test
was significant, the B terms are the gene symbols of the subtype-specific targets those
drugs hit, and A is the disease.

    python3 make_skim_inputs.py <run_dir> <disease term> <drug_set> [scale] [outdir]

e.g. python3 make_skim_inputs.py .../net1 "hepatocellular carcinoma" km_hcc score

THE HANDOFF IS A RANKING OVER THE SIGNIFICANT SUB-MATRIX. There is no operating point.

Each (molecule, target) pair is scored by `n_cells`: how many BH-significant cells of the
grid it passes. Because the significant cells span both axes -- cutoffs from -11 to -7 and
target counts from 1 to 50 -- a pair can only clear many of them by being good on BOTH:
tight docking scores AND breadth across proteins. So the polypharmacology criterion is
DERIVED from the matrix rather than imposed on it by choosing a cutoff and a target count.

A flat union of the significant cells would not work: the loosest significant cell (e.g.
-8 kcal/mol at >= 50 targets, q=0.018 on net2) admits nearly the whole library, so set
membership alone yields ~1600 molecules. Weighting by cell count is what makes the whole
matrix usable.

Output is ordered by n_cells, so there is nothing to threshold. Mine as far down the
ranking as the literature budget allows and disclose where you stopped; --top-n writes a
truncated list for convenience but the full ranking is always in provenance.tsv.

Two stacked defects produced the superseded 2026-12-04 lists, and both are fixed:

  1. `polyphar stats` wrote only the SELECTED cell's pairs into tier_pairs.csv, and
     `select_cell` ranks cells by (cutoff, -min_targets) -- cutoff first, target count
     a mere tiebreaker. Power dies fastest along the target axis, so it walked into the
     stringent-cutoff / low-target corner and chose min_targets=1 on net2, net3 and
     Cluster3: "binds ONE target below the cutoff", not a polypharmacology criterion.
  2. This script then collapsed again, to the single lowest-q cell available.

The tier matrix is the analysis; this is its union. A molecule-target pair is carried
forward if it falls in ANY BH-significant cell, and each pair records the cells that
admitted it. No cutoff or target count is chosen after seeing the results, so nothing
needs defending beyond "BH-significant tier".

If NO cell is significant the script exits without writing. That is deliberate: the
Alzheimer panels are q=1.0 at every cutoff and target count, and an empty handoff states
there is nothing enriched to carry forward. Pass --exploratory-cell CUTOFF:MIN_TARGETS
to force a named cell anyway; the output is then labelled exploratory on every file.
"""
import argparse, csv, sys
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("run"); ap.add_argument("disease"); ap.add_argument("drug_set")
ap.add_argument("scale", nargs="?", default="score")
ap.add_argument("outdir", nargs="?", default=None)
ap.add_argument("--alpha", type=float, default=0.05)
ap.add_argument("--counted-by", default="protein", choices=("protein", "target"))
ap.add_argument("--exploratory-cell", default=None,
                help="CUTOFF:MIN_TARGETS to use when no cell is significant")
ap.add_argument("--top-n", type=int, default=None,
                help="write only the top N molecules by robustness rank into skim_c.txt "
                     "(provenance.tsv always carries the full ranking)")
a = ap.parse_args()

run = Path(a.run)
outdir = Path(a.outdir) if a.outdir else run / "09_skim" / a.drug_set
outdir.mkdir(parents=True, exist_ok=True)

# NOTE: final_targets.csv's `Gene_Name` is the UniProt ENTRY-NAME MNEMONIC parsed out of
# the node string (PMYT1 for PKMYT1, TOPK for PBK, NGAL for LCN2, CAF1B for CHAF1B), not
# an HGNC symbol. Literature mining on a mnemonic finds almost nothing, so B terms come
# from 01_uniprot/uniprot.csv's `Gene Names (primary)`, mnemonic only as fallback.
gene, mnemonic = {}, {}
for r in csv.DictReader(open(run / "06_targets" / "final_targets.csv")):
    if r["UniProt_ID"] and r["Gene_Name"]:
        mnemonic[r["UniProt_ID"]] = r["Gene_Name"]
up = run / "01_uniprot" / "uniprot.csv"
if up.is_file():
    for r in csv.DictReader(open(up)):
        sym = (r.get("Gene Names (primary)") or "").split(";")[0].strip()
        if r.get("Entry") and sym:
            gene[r["Entry"]] = sym
missing = sorted(set(mnemonic) - set(gene))
for acc in missing:
    gene[acc] = mnemonic[acc]
if missing:
    print(f"  warning: {len(missing)} accession(s) had no primary gene symbol; fell back "
          f"to the mnemonic: {', '.join(missing[:5])}", file=sys.stderr)


def q(r):
    try:
        return float(r["fisher_q_bh"])
    except (ValueError, KeyError, TypeError):
        return float("nan")


def _stats_table(path):
    """Open an 08_stats/ table, or say plainly why it is not there."""
    if not path.is_file():
        raise SystemExit(
            f"{path} is not present: the statistics stage that wrote it was removed "
            f"from this pipeline, so a fresh run does not produce it.")
    return open(path)


tiers = [r for r in csv.DictReader(_stats_table(run / "08_stats" / "tiers.csv"))
         if r["drug_set"] == a.drug_set and r["scale"] == a.scale
         and r["counted_by"] == a.counted_by]
if not tiers:
    sys.exit(f"no tiers rows for drug_set={a.drug_set} scale={a.scale}")

sig = [r for r in tiers if q(r) < a.alpha and int(r["n_set_passing"]) > 0]
exploratory = False
if not sig:
    if not a.exploratory_cell:
        sys.exit(
            f"NOTHING ENRICHED: 0 of {len(tiers)} cells are BH-significant at "
            f"alpha={a.alpha} for {a.drug_set}/{a.scale} on {run.name}. Writing no "
            f"term lists. This is the correct result for a panel with no signal -- "
            f"re-run with --exploratory-cell CUTOFF:MIN_TARGETS only if you intend to "
            f"mine an explicitly exploratory shortlist.")
    cut, mt = a.exploratory_cell.split(":")
    sig = [r for r in tiers if r["cutoff"] == cut and r["min_targets"] == mt]
    if not sig:
        sys.exit(f"--exploratory-cell {a.exploratory_cell} is not a cell in the grid")
    exploratory = True

cells = {(r["cutoff"], r["min_targets"]) for r in sig}
pairs = [r for r in csv.DictReader(_stats_table(run / "08_stats" / "tier_pairs.csv"))
         if r["drug_set"] == a.drug_set and r["scale"] == a.scale
         and r["counted_by"] == a.counted_by
         and (r["cutoff"], r["min_targets"]) in cells]
if not pairs:
    sys.exit(f"tier_pairs.csv has no rows for those {len(cells)} cell(s). If stats ran "
             f"before the significant-cells fix, re-run the stats stage.")

# One row per (drug, gene, uniprot, target); a pair admitted by several cells is kept
# once, recording how many cells admitted it and the most stringent target count.
#
# n_cells counts DISTINCT cells, which is why the admitting cells are accumulated in a
# set rather than counted row by row. The library holds the same drug NAME under several
# IDs (stereoisomers and salts: 8 for CYCLOTHIAZIDE, 4 for TRAMADOL), and the key is the
# name because the C terms are names for literature mining. Incrementing per row
# therefore counted one cell once per duplicate ID and inflated n_cells up to 8x --
# net1's top molecule reported 103 of 26 cells.
drugs, genes, best = {}, set(), {}
for r in pairs:
    nm = r["name"].strip()
    g = gene.get(r["protein"])
    if not nm or not g:
        continue
    drugs.setdefault(nm.upper(), nm)
    genes.add(g)
    key = (nm, g, r["protein"], r["target"])
    prev = best.get(key)
    mt = int(r["min_targets"])
    cell = (r["cutoff"], r["min_targets"])
    if prev is None:
        best[key] = {"score": r["score"], "percentile": r["percentile"],
                     "percentile_sized": r["percentile_sized"],
                     "in_set": r["in_set"], "cells": {cell}, "max_min_targets": mt}
    else:
        prev["cells"].add(cell)
        prev["max_min_targets"] = max(prev["max_min_targets"], mt)
for v in best.values():
    v["n_cells"] = len(v["cells"])

# Robustness rank: a molecule's score is the best (highest) n_cells among its pairs,
# tie-broken by how many proteins it reaches and then by its best docking score. This is
# a prioritisation ordering, not a test -- the test is the matrix in tiers.csv.
mol = {}
for (nm, g, acc, tgt), v in best.items():
    m = mol.setdefault(nm, {"n_cells": 0, "proteins": set(), "best": 0.0,
                            "in_set": v["in_set"], "max_min_targets": 0})
    m["n_cells"] = max(m["n_cells"], v["n_cells"])
    m["max_min_targets"] = max(m["max_min_targets"], v["max_min_targets"])
    m["proteins"].add(acc)
    try:
        m["best"] = min(m["best"], float(v["score"]))
    except (TypeError, ValueError):
        pass
order = sorted(mol, key=lambda nm: (-mol[nm]["n_cells"], -len(mol[nm]["proteins"]),
                                    mol[nm]["best"], nm))
rank = {nm: i + 1 for i, nm in enumerate(order)}

best_cell = min(sig, key=lambda r: q(r) if q(r) == q(r) else 2.0)
mts = sorted({int(c[1]) for c in cells})
basis = (f"ROBUSTNESS RANK over {len(cells)} BH-significant cell(s) of {len(tiers)}, "
         f"alpha={a.alpha}; cells span min_targets {mts[0]}..{mts[-1]} and cutoffs "
         f"{min(float(c[0]) for c in cells)}..{max(float(c[0]) for c in cells)}. "
         f"No operating point: molecules are ordered by how many significant cells they "
         f"pass. Strongest single cell (reference only) cutoff={best_cell['cutoff']} "
         f"min_targets={best_cell['min_targets']} q={best_cell['fisher_q_bh']} "
         f"({best_cell['n_set_passing']}/{best_cell['n_set']} set members)")
if exploratory:
    basis = (f"EXPLORATORY -- no cell is BH-significant; forced cell "
             f"{a.exploratory_cell}. Do not report as an enrichment result.")

(outdir / "skim_a.txt").write_text(a.disease + "\n", encoding="utf-8")
sent = order[:a.top_n] if a.top_n else order
(outdir / "skim_c.txt").write_text("\n".join(sent) + "\n", encoding="utf-8")
# B terms restricted to the genes the sent molecules actually hit.
sent_set = set(sent)
genes = {g for (nm, g, _acc, _t) in best if nm in sent_set}
(outdir / "skim_b.txt").write_text("\n".join(sorted(genes)) + "\n", encoding="utf-8")
with open(outdir / "provenance.tsv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["rank", "drug", "gene", "uniprot", "target", "score", "percentile",
                "percentile_sized", "in_positive_set", "n_cells", "max_min_targets",
                "mol_n_cells", "mol_n_proteins", "sent"])
    for (nm, g, acc, tgt), v in sorted(
            best.items(), key=lambda kv: (rank[kv[0][0]], kv[0][1], kv[0][3])):
        m = mol[nm]
        w.writerow([rank[nm], nm, g, acc, tgt, v["score"], v["percentile"],
                    v["percentile_sized"], v["in_set"], v["n_cells"],
                    v["max_min_targets"], m["n_cells"], len(m["proteins"]),
                    nm in sent_set])
(outdir / "README.txt").write_text(
    f"run       {run}\nA term    {a.disease}\ndrug_set  {a.drug_set}\n"
    f"scale     {a.scale}\ncounted   {a.counted_by}\nbasis     {basis}\n"
    f"cells     {sorted(cells)}\nB terms   {len(genes)} genes\n"
    f"C terms   {len(sent)} drugs sent of {len(order)} ranked"
    + (f" (--top-n {a.top_n})" if a.top_n else " (full ranking)") + "\n"
    f"pairs     {len(best)}\n"
    f"n_cells   top molecule passes {mol[order[0]]['n_cells']} of {len(cells)} "
    f"significant cells; median {sorted(mol[m]['n_cells'] for m in order)[len(order)//2]}\n"
    + ("EXPLORATORY: no BH-significant cell on this panel/set/scale.\n"
       if exploratory else ""), encoding="utf-8")
print(f"{run.name:10} {a.drug_set:7} {a.scale:16} B={len(genes):3} "
      f"C={len(sent):4}/{len(order):<4} pairs={len(best):5} cells={len(cells):3}"
      + ("  [EXPLORATORY]" if exploratory else ""))
