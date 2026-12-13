#!/usr/bin/env python3
"""Size-fair polypharmacology ranking, with a promiscuity control and a cross-panel
specificity term.

    python3 -I scripts/polypharm_rank.py OUTDIR PANEL_DIR [PANEL_DIR ...]

e.g. python3 -I scripts/polypharm_rank.py /tmp/poly \\
         $D/Liver_cancer/net1 $D/Liver_cancer/net2 $D/Liver_cancer/net3 \\
         $D/Alzhemier/Cluster1 $D/Alzhemier/Cluster3

WHY THIS EXISTS, AND WHY IT IS NOT A TIER SCALE
-----------------------------------------------
`polyphar stats` asks "are the drugs that treat this disease enriched among the drugs
that dock well and broadly?". Measured on all five v2 panels, that question is answered
entirely by molecular size:

  * Docking score improves with heavy-atom count: Spearman(M, heavy atoms) = +0.54 to
    +0.70 per panel. stats.py's own header already records this.
  * The HCC positive sets are larger than the library (median 30 heavy atoms vs 24), the
    AD sets are not (21.5-23).
  * So the HCC sets are "enriched" on the absolute scale on EVERY panel, including the
    two Alzheimer's panels (hcc reaches 40/126 significant cells on Cluster1, q=0.0054),
    while the AD sets reach 0/126 everywhere including their own disease. Significance
    tracks which drug set is tested, not which panel.
  * Asking the identical breadth question size-fairly drops the HCC advantage to
    AUC 0.500, 0.502, 0.504, 0.515, 0.493 on the five panels (p 0.76-0.996). Not
    attenuated: gone.

The conclusion is NOT that the docking is uninformative. It is that "treats this disease"
was the wrong validation target, because the guideline drugs were not selected for
polypharmacology. Asked whether the panels find MULTI-TARGET drugs, regardless of
indication, the same data answers yes and keeps answering yes after size is removed:
the promiscuity control below reaches AUC 0.73-0.76 (p <= 4e-5) on all five panels.

This is a RANKING with a validation control, not a Fisher grid over cutoffs, and it needs
TWO thresholds at once (a size-fair quality bar AND an absolute affinity floor). A
`TIER_SCALES` entry carries a single cutoff per cell, so this does not fit the grid shape
and deliberately lives outside it. See docs/METHODS.md, "Size-fair polypharmacology".

THE METRIC
----------
For each (molecule, pocket) pair:

    LE      = |score| / heavy_atoms
    le_max  = 95th percentile of LE within the molecule's heavy-atom bin, over all pairs
              on the panel (an empirical Reynolds-style ceiling)
    fq      = LE / le_max                      -- 1.0 means "as good as its size allows"

A pocket counts as HIT when BOTH hold:

    fq    >= FQ_PCT-th percentile of all fq on the panel   (size-fair quality)
    score <= FLOOR kcal/mol                                (real affinity)

Breadth is the number of distinct UniProt accessions hit, not pockets, so a protein with
several pockets counts once.

The floor is not optional. Fit quality alone promotes 5-heavy-atom fragments, because
|score|/atoms flatters anything tiny: on net1, size-fair breadth alone ranks HYDROXYUREA
and ACETOHYDROXAMIC ACID (5 heavy atoms) first and second with 237 and 220 proteins, and
neither clears -9 kcal/mol against a single one. With the floor the top-100's median size
is 25 heavy atoms against a library median of 24 -- size-neutral -- and the control AUC
is 0.757 rather than 0.699.

SPECIFICITY
-----------
Panels differ enormously in size (267 proteins on net1, 57 on Cluster1), so breadth is
also reported as a FRACTION of the panel's proteins, and

    spec = frac(this panel) - mean(frac(other panels))

A molecule that binds broadly everywhere scores ~0; one that is relatively broader on
this panel scores positive. This is a descriptive contrast, not a test. It matters
because the raw ranking is substantially shared across unrelated diseases: FLORTAUCIPIR
ranks first on both net1 and Cluster1, and the steroids cluster at the top of both.

THE CONTROL IS HAND-CURATED AND THAT IS A LIMITATION
----------------------------------------------------
PROMISCUOUS below is a list written for this analysis: approved drugs whose multi-target
action is their established pharmacology. It is not from the manuscript and it is not a
standard benchmark. Every AUC reported here is only as good as that list, and it should
be replaced by an external target count (DrugBank or ChEMBL targets per drug) before the
number is used in writing. Stated plainly so nobody mistakes it for a validated set.
"""
import argparse, csv, glob, math, os, sys
from collections import defaultdict

FQ_PCT = 0.90
FLOOR = -7.0

# Indication-agnostic promiscuity control. Kinase inhibitors with broad published
# selectivity profiles, plus multi-receptor CNS agents. See the caveat above.
PROMISCUOUS = {
    "SORAFENIB", "SUNITINIB", "REGORAFENIB", "LENVATINIB", "PONATINIB", "DASATINIB",
    "NILOTINIB", "IMATINIB", "PAZOPANIB", "AXITINIB", "CABOZANTINIB", "VANDETANIB",
    "MIDOSTAURIN", "CRIZOTINIB", "BOSUTINIB", "LAPATINIB", "NINTEDANIB", "STAUROSPORINE",
    "CLOZAPINE", "OLANZAPINE", "QUETIAPINE", "ARIPIPRAZOLE", "AMITRIPTYLINE",
    "CHLORPROMAZINE", "RISPERIDONE", "ZIPRASIDONE", "ASENAPINE", "LOXAPINE",
}

ap = argparse.ArgumentParser()
ap.add_argument("outdir")
ap.add_argument("panels", nargs="+")
ap.add_argument("--top-n", type=int, default=50)
ap.add_argument("--fq-pct", type=float, default=FQ_PCT)
ap.add_argument("--floor", type=float, default=FLOOR)
a = ap.parse_args()


def ranks(vals):
    order = sorted(range(len(vals)), key=lambda k: vals[k])
    rk = [0.0] * len(vals)
    k = 0
    while k < len(order):
        j = k
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[k]]:
            j += 1
        for t in range(k, j + 1):
            rk[order[t]] = (k + j) / 2.0 + 1.0
        k = j + 1
    return rk


def auc_p(pos, neg):
    """AUC that a positive has a HIGHER value than a negative, with a tie-corrected
    normal approximation for the two-sided p."""
    allv = list(pos) + list(neg)
    n1, n2 = len(pos), len(neg)
    if not n1 or not n2:
        return float("nan"), float("nan")
    rk = ranks(allv)
    u = sum(rk[:n1]) - n1 * (n1 + 1) / 2.0
    auc = u / (n1 * n2)
    cnt = defaultdict(int)
    for v in allv:
        cnt[v] += 1
    n = n1 + n2
    tie = sum(c ** 3 - c for c in cnt.values())
    var = n1 * n2 / 12.0 * ((n + 1) - tie / float(n * (n - 1)))
    if var <= 0:
        return auc, float("nan")
    z = (u - n1 * n2 / 2.0) / math.sqrt(var)
    return auc, math.erfc(abs(z) / math.sqrt(2))


def load(panel_dir):
    """One panel -> per-molecule hits, sizes, names, and the panel's protein count."""
    ha, name_of = {}, {}
    _work = f"{panel_dir}/08_stats/m_statistic_work.csv"
    if not os.path.isfile(_work):
        raise SystemExit(
            f"{_work} is not present: the statistics stage that wrote it was removed "
            f"from this pipeline, so a fresh run does not produce it.")
    for r in csv.DictReader(open(_work)):
        try:
            ha[r["ID"]] = int(r["heavy_atoms"])
        except (ValueError, KeyError):
            continue
        name_of[r["ID"]] = r["name"].strip().upper()

    # df_results' Pocket column is e.g. 1F3H_A_P_1; final_targets.csv splits it across
    # Protein (1F3H_A) and Pocket (P_1).
    protein_of, acc_of_pocket = {}, {}
    for r in csv.DictReader(open(f"{panel_dir}/06_targets/final_targets.csv")):
        if r.get("Protein") and r.get("Pocket") and r.get("UniProt_ID"):
            protein_of[f"{r['Protein']}_{r['Pocket']}"] = r["UniProt_ID"]
    # Gene symbols: final_targets.csv's Gene_Name is the UniProt entry-name MNEMONIC
    # (PMYT1 for PKMYT1, NGAL for LCN2), so the primary symbol comes from uniprot.csv.
    gene = {}
    up = f"{panel_dir}/01_uniprot/uniprot.csv"
    if os.path.isfile(up):
        for r in csv.DictReader(open(up)):
            sym = (r.get("Gene Names (primary)") or "").split(";")[0].strip()
            if r.get("Entry") and sym:
                gene[r["Entry"]] = sym

    pairs = defaultdict(list)
    for f in glob.glob(f"{panel_dir}/07_docking/df_results_*.csv"):
        for r in csv.DictReader(open(f)):
            try:
                s = float(r["score_mean"])
            except (ValueError, KeyError, TypeError):
                continue
            if r["ID"] in ha:
                pairs[r["ID"]].append((s, r["Pocket"]))

    by_bin = defaultdict(list)
    for i, vs in pairs.items():
        for s, _ in vs:
            by_bin[ha[i] // 5].append(abs(s) / ha[i])
    le_max = {}
    for b, v in by_bin.items():
        v.sort()
        le_max[b] = v[int(0.95 * (len(v) - 1))]

    allfq, fq_of = [], {}
    for i, vs in pairs.items():
        lm = le_max.get(ha[i] // 5)
        f = [(((abs(s) / ha[i]) / lm) if lm else 0.0, s, t) for s, t in vs]
        fq_of[i] = f
        allfq.extend(x[0] for x in f)
    allfq.sort()
    fq_cut = allfq[int(a.fq_pct * (len(allfq) - 1))] if allfq else 0.0

    # hits[i] -> {accession: best score among that protein's qualifying pockets}
    hits = {}
    for i in pairs:
        best = {}
        for q, s, t in fq_of[i]:
            if q >= fq_cut and s <= a.floor:
                acc = protein_of.get(t, t)
                if acc not in best or s < best[acc]:
                    best[acc] = s
        hits[i] = best
    n_panel_proteins = len(set(protein_of.values())) or 1

    # Pocket stickiness is wildly uneven, so a raw count of proteins hit partly measures
    # how many easy pockets the panel contains. On net1 (267 proteins, 1954 molecules)
    # 21 proteins are hit by over half the library under this hit rule -- FOLR1 by 78.2%,
    # B4GALNT1 74.1%, PKMYT1 69.2% -- and 50 of 267 at the bare -7 floor. Weighting each
    # protein by inverse hit frequency, as in IDF term weighting, makes a rare protein
    # worth more than a sticky one.
    n_mol = len(pairs) or 1
    nhit = defaultdict(int)
    for i in pairs:
        for acc in hits[i]:
            nhit[acc] += 1
    idf = {acc: math.log(n_mol / k) for acc, k in nhit.items() if k}
    idf_breadth = {i: sum(idf.get(acc, 0.0) for acc in hits[i]) for i in pairs}

    return dict(ha=ha, name_of=name_of, hits=hits, gene=gene, pairs=pairs,
                n_proteins=n_panel_proteins, fq_cut=fq_cut, idf=idf,
                idf_breadth=idf_breadth, nhit=nhit,
                best_score={i: min((s for s, _ in vs), default=float("nan"))
                            for i, vs in pairs.items()})


panels = {}
for d in a.panels:
    panels[os.path.basename(d.rstrip("/"))] = load(d)
    p = panels[os.path.basename(d.rstrip("/"))]
    print(f"{os.path.basename(d.rstrip('/')):10} {len(p['pairs']):5} molecules "
          f"{sum(len(v) for v in p['pairs'].values()):8} pairs "
          f"{p['n_proteins']:4} proteins  fq_cut={p['fq_cut']:.3f}")

# Name-level fraction per panel, so specificity compares like with like. Duplicate
# library IDs sharing a name (8 for CYCLOTHIAZIDE, 4 for TRAMADOL: stereoisomers and
# salts) are collapsed by taking the best-performing entry, the same defect that
# inflated n_cells in make_skim_inputs.py.
frac = defaultdict(dict)
for pname, P in panels.items():
    per_name = defaultdict(int)
    for i, h in P["hits"].items():
        nm = P["name_of"][i]
        per_name[nm] = max(per_name[nm], len(h))
    for nm, k in per_name.items():
        frac[nm][pname] = k / P["n_proteins"]

os.makedirs(a.outdir, exist_ok=True)
summary = []
for pname, P in panels.items():
    ids, names = P["hits"], P["name_of"]
    # control AUC on this panel, at molecule level, on both breadth definitions
    IB = P["idf_breadth"]
    auc, pv = auc_p([len(ids[i]) for i in ids if names[i] in PROMISCUOUS],
                    [len(ids[i]) for i in ids if names[i] not in PROMISCUOUS])
    auc_i, pv_i = auc_p([IB[i] for i in ids if names[i] in PROMISCUOUS],
                        [IB[i] for i in ids if names[i] not in PROMISCUOUS])

    # collapse duplicate IDs by name, keeping the entry with the most proteins hit
    bestid = {}
    for i in ids:
        nm = names[i]
        if nm not in bestid or len(ids[i]) > len(ids[bestid[nm]]):
            bestid[nm] = i
    order = sorted(bestid, key=lambda nm: (-IB[bestid[nm]], P["ha"][bestid[nm]], nm))

    others = [q for q in panels if q != pname]
    out = f"{a.outdir}/{pname}_polypharm.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["rank", "drug", "library_ids_sharing_name", "heavy_atoms",
                    "idf_breadth", "n_proteins_hit", "panel_proteins", "frac_panel",
                    "best_score", "median_hit_score", "spec_vs_other_panels",
                    "promiscuity_control", "rarest_hits_gene:score:pct_library",
                    "top_hits_gene:score"])
        for rank, nm in enumerate(order, 1):
            i = bestid[nm]
            h = ids[i]
            scores = sorted(h.values())
            med = scores[len(scores) // 2] if scores else float("nan")
            fo = [frac[nm].get(q, 0.0) for q in others]
            spec = frac[nm].get(pname, 0.0) - (sum(fo) / len(fo) if fo else 0.0)
            top = sorted(h.items(), key=lambda kv: kv[1])[:12]
            # the rarest proteins this molecule reaches: what the IDF weighting rewards
            nm_tot = len(P["pairs"]) or 1
            rare = sorted(h.items(), key=lambda kv: P["nhit"].get(kv[0], 0))[:10]
            w.writerow([rank, nm, sum(1 for j in ids if names[j] == nm), P["ha"][i],
                        f"{IB[i]:.1f}", len(h), P["n_proteins"],
                        f"{len(h)/P['n_proteins']:.3f}",
                        f"{P['best_score'][i]:.2f}",
                        f"{med:.2f}" if scores else "",
                        f"{spec:+.3f}", "yes" if nm in PROMISCUOUS else "",
                        "; ".join(f"{P['gene'].get(acc, acc)}:{sc:.2f}:"
                                  f"{100.0*P['nhit'].get(acc,0)/nm_tot:.1f}%"
                                  for acc, sc in rare),
                        "; ".join(f"{P['gene'].get(acc, acc)}:{sc:.2f}" for acc, sc in top)])
    summary.append((pname, auc, pv, len(order), out))
    print(f"  {pname:10} control AUC: count={auc:.3f} (p={pv:.1e})  "
          f"idf={auc_i:.3f} (p={pv_i:.1e})  {len(order)} names")

print("\nwrote:")
for pname, auc, pv, n, out in summary:
    print(f"  {out}")
