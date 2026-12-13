# Methods

For the manuscript's Methods section: the parameters, definitions and rules that decide a
reported number. `README.md` is how to run it; `docs/RUNBOOK.md` is the order to run it in.

## Input proteins

- **Reviewed human entries only** (`Reviewed == reviewed`, organism 9606). Secondary
  accessions are renamed to their primary (`renamed.tsv`); excluded entries are listed in
  `excluded.tsv`.
- **One protein per workbook row.** A cell holding several accessions is resolved to the
  single reviewed human accession whose primary gene name equals the row's gene column
  (`--gene-column`); the others go to `excluded.tsv` as `same workbook row as ...`. A row
  that resolves to none or several stops the stage with the candidates listed.
- **Database versions are recorded in every manifest**: UniProt release, SIFTS
  Last-Modified, and the AlphaFold model version, located through the AlphaFold DB API
  rather than a hardcoded URL.

## Structures and chains

- **Chain selection by SIFTS.** For each (accession, PDB entry) the chain is the one SIFTS
  maps to that accession (`SP_PRIMARY == accession`, strict, no ortholog fallback). Among
  matching chains the largest UniProt coverage wins, ties to the smallest chain ID. Entries
  with no such chain are listed in `unmapped.tsv` and skipped.
- Chain IDs are author IDs (`auth_asym_id`). ProDy matches `chain=` against
  `label_asym_id`, so extraction selects by segment, where ProDy stores the author ID.
- **cif annotation cross-check.** Each extracted chain's depositor annotation
  (`_struct_ref` UNP) is compared with SIFTS; a mismatch is a warning listed in
  `annotation_mismatch.tsv`.
- **Fusion / chimeric chains** — a chain SIFTS maps to several accessions, e.g. a target
  fused to MBP or T4 lysozyme — are kept whole for pdbfixer and pocket detection.
  `Protein_info.csv` records the accession's SIFTS segments on that chain (`PDB_BEG:PDB_END`
  in author numbering) and the partners. **A pocket with more than 50 % of its residues
  outside those segments is dropped** before `DrugScore.csv` (`failed.tsv`: `pocket outside
  target segment`; `counts.outside_segment`). Pocket residues are mapped back to author
  numbering through their heavy-atom coordinates in the extracted chain, since pdbfixer
  renumbers residues but keeps coordinates. Where SIFTS leaves a bound empty (an unobserved
  end) the segment's SEQRES range is mapped through the cif's `_pdbx_poly_seq_scheme` to the
  first and last observed author residue (`SIFTS segments source` = `seqres`, else `pdb`).
  Only when that also fails are the chain's pockets kept and counted as
  `segment_unverified`.
- **pdbfixer is seeded** (Reference platform), so its output is byte-reproducible, and runs
  at pH 7.0.

## Pocket detection

DoGSiteScorer 2.0.0, flags `-s -i -y -d -w 4`, keeping **pockets and subpockets with
drugScore >= 0.5**. DoGSite3 with a calibrated volume cutoff is the sensitivity analysis
(`--pocket-tool dogsite3`), in its own run folder.

Suggested Methods text:

> Binding pockets and subpockets were detected with DoGSiteScorer (version 2.0.0)
> [citation] on each pdbfixer-repaired PDB chain and each AlphaFold model, with subpocket
> detection enabled. Pockets (and subpockets) with a drug score of at least 0.5 were
> retained for pocket similarity.

## Target selection

The panel is defined by **explicit pocket filters** — DoGSiteScorer's `drugScore`, volume
300–1500 Å³, a subpocket-parent rule, an AlphaFold pocket-pLDDT floor and a transmembrane
policy — with **up to 2 pockets per protein**, because picking one was measured to be the
known ligand site only 59 % of the time.

`similarity` runs **after** `select`, on the panel's eligible pockets, and its output is
descriptive: pocket similarity is applied post hoc to docking results, it does not choose
targets. Design: `docs/superpowers/specs/2026-11-03-panel-selection-redesign-design.md`.

**Pocket-pair filtering.** Pairs sharing an accession, and pairs sharing a **chain stem**,
are dropped: a chimeric chain that SIFTS maps to two accessions is extracted into both
accession folders and would otherwise self-compare at `Pmin == Pmax == 1`. Containment
pairs are kept — PocketMatch normalises Pmin by the smaller pocket and Pmax by the larger,
so `Pmin >= Pmax` always, and `Pmin == 1` alone means containment, not identity. Discarding
them would lose real hits above the `Pmax >= 0.7` threshold (CDC25C sits inside PLK1, 210
of 276 elements, Pmax 0.76). **Judge pairs on Pmax.**

## Ligand preparation (`polyphar ligands`)

The library is filtered and minimised once, before docking. `dock` fingerprints the
prepared library and records `library_prepared` in its manifest, so re-preparing re-docks.

- **Dockability filter: `rotatable bonds > 15` OR `MW > 900` are excluded** — 123 of
  e-Drug3D's 2,083 records (5.9 %), keeping 1,960. The library's own limit is MW <= 2000,
  so it holds peptides outside Vina's domain (bacitracin, 1,421 Da, 35 rotatable bonds).
- **The rotatable-bond definition is non-standard and must be reported as such:** single,
  non-ring (bridge-detected), non-terminal heavy-atom bonds, **amide C–N bonds included**,
  with MW a plain element-mass sum over the molfile. RDKit's and Open Babel's conventional
  (Lipinski) definitions exclude amides and would select a different library.
- **Conformers are minimised in place with MMFF94**, keeping the deposited geometry and
  stereochemistry, because Vina-family docking samples torsions but not ring pucker or
  stereo centres. "In place" means the same molecule from the same starting point, not a
  small movement: the largest per-atom displacement has median 1.61 Å and maximum 12.63 Å.
- 23 records (metronidazole, nifedipine, chloramphenicol, …) carry a nitro group whose
  nitrogen is left neutral in the molfile; the valence model is repaired (`[N+](=O)[O-]`)
  without moving an atom.
- 6 boron-containing drugs (bortezomib, tavaborole, ixazomib, ixazomib citrate,
  crisaborole, vaborbactam) have no MMFF94 parameters and keep their input geometry.
- MMFF94 has no chirality restraint, so every tetrahedral stereocentre's signed chirality
  volume is compared before and after minimisation and the conformer is discarded if any
  flips — 1 record does (trabectedin, ID 1808).
- A C/N/O atom with |formal charge| > 2 is a malformed `M  CHG` line rather than chemistry
  (isosorbide dinitrate, ID 271, reads as a carbon at +15). Such records pass through
  flagged and counted, never silently.
- Records carrying an element the scoring function cannot type are excluded, rather than
  left to be silently given no poses.
- **Ligands keep their deposited protonation** — 430 of the 1,960 prepared records carry a
  non-zero net formal charge — while receptors are protonated at pH 7.0. This asymmetry is
  deliberate and has to be stated.

## Docking

- **Receptors are protonated once, by pdbfixer at pH 7.0.** A PDB receptor is the `fix`
  output; an AlphaFold model gets hydrogens only (`addMissingHydrogens(7.0)`, seeded). The
  PDBQT (Open Babel, Gasteiger, rigid) keeps those hydrogens — no second pH correction,
  which would re-place hydrogens at random on every conversion. Receptor PDBQT sha256
  values are recorded in the dock manifest.
- **Before any docking, a box the receptor does not occupy is refused**, for both `select`
  and `dock`: it means the pocket and the receptor are different structures and every
  ligand would be scored in vacuum.
- Parameters: **seed 42**, exhaustiveness 12, num_modes 12, an unpadded box over the pocket
  atoms. smina additionally pins `--addH 1` (its default, stated explicitly).
- **Uni-Dock on a GPU is the production engine**; `--engine smina` is the CPU route. The two
  score scales differ (Uni-Dock reads +0.326 kcal/mol less negative, n=580, ρ=0.951), so a
  run must not mix them — `control` inherits `dock`'s engine for that reason.
- **Each ligand's score at a target is the best of three independent draws** (seeds 42-44)
  under Uni-Dock's `balance` preset (exhaustiveness 384, max_step 40). Measured on
  2026-11-06 over 10,483 (target, ligand) pairs: best-of-k had **not** fully converged at
  k=5, and the residual is larger for flexible ligands (3→5 gain 0.067 kcal/mol at >=8
  rotatable bonds against 0.018 at <=3; 0.065 for >=27 heavy atoms against 0.020 for <=17),
  while box volume is not a driver. The size-matched comparison controls that dependence by
  construction. Going to 5 draws would buy 0.044 kcal/mol — under 2 % of the scoring
  function's own error against experimental affinity — for 67 % more compute, and was not
  bought. `detail` (exhaustiveness 512) over `balance` buys 0.008 kcal/mol and was not
  taken either.

- **A drug the engine could not score at a target is excluded there, and said so.**
  Uni-Dock 1.2.0 returns a non-physical score for a ligand now and then (|score| > 100
  kcal/mol, upstream issue #205; a Vina-family score for a drug-like ligand in a real
  pocket lies between about -15 and +10, and the engine reports minimised poses). Such a
  ligand is dropped from that draw rather than recorded as a score, and is then left out
  of that target's summary in EVERY replicate: averaged over the draws that kept it, it
  would be a different estimator reported in the same column as its neighbours. Each
  exclusion is listed with its reason in `07_docking/<label>/excluded_ligands.tsv` and
  counted in the stage manifest, so an excluded drug stays distinguishable from one that
  scored badly. Observed in the v2 screen (2026-11-22): one or two ligands of 1,954 in an
  affected draw. A draw that loses more than 1 % of the library is treated as a broken
  record instead, and its target stays incomplete.

- **The best draw, not their mean.**
  Vina-family docking is a stochastic search over a *deterministic* scoring function: given
  a pose the score is fixed, and what varies between replicates is whether the search found
  the good pose. Every draw is an upper bound on the global minimum in that box, so the
  mean is biased by the expected failure of the search — and biased *unevenly*, since a
  flexible ligand's search is harder and its draws sit further above the true minimum.
  Three independent draws (seeds 42–44); the spread (`score_sd`, `score_se`) is reported as
  a **sampling-adequacy diagnostic, never as an error bar on affinity** and never ranked
  on. A ligand with fewer draws than its target's best-attested count is dropped, since
  min-of-k improves with k.

## Analysis and inference (no `stats` stage)

**`polyphar` ends at `control`. There is no statistics stage and no pre-registration.**
`polyphar/stages/stats.py`, `polyphar/data/preregistration.md` and its amendment were
removed from the tree. Nothing in this pipeline computes a p-value, applies a multiple-
comparison correction, or writes a verdict, and no stage gates on a control. Every readout
below is produced in the analysis repo (`Gene_Disease_Association`), which reads a finished
run folder as an input.

Three things follow, and all three belong in the manuscript's Methods:

- **No significance test is reported for the docking.** Scores rank candidates. The claim
  the deleted stage used to test — *approved disease drugs bind more of the disease panel
  than size-matched comparable molecules do* — is **not made anywhere in this work**. There
  is no permutation test, no size-matched control set, no within-stratum design.
- **No pose-accuracy result is reported.** Nothing computes an RMSD. See
  *The positive control* below: the stage docks, and stops before judging.
- **The structural layer is a ranking device, not an affinity estimate.** The receptors are
  largely AlphaFold models and the engine carries an uncharacterised scale offset against
  smina (+0.326 kcal/mol, n=580, ρ=0.951), so an absolute score has no anchor.

### How a score is read

- **Within-target percentile.** Every target's ligands are ranked by `score_min` (mid-ranks;
  more negative = better = percentile near 1), so every target's percentiles have mean 0.5.
  Pocket generosity is *removed* by construction, not adjusted for. This is the scale on
  which candidates are compared across targets.
- **FQ (fit quality)** is `score_min` divided by a heavy-atom-bin size term. It is a
  rescaling of the same quantity, not an independent measurement, and the two therefore
  tell nearly the same story; where they differ it is the size normalisation doing the work.
  Both are reported.
- **Replicate spread** (`score_sd`, `score_se`) is a sampling-adequacy diagnostic, never an
  error bar on affinity, and is never ranked on.

### The anchor: drugs against their own annotated targets (`analysis/primary_targets.py`)

This replaces the deleted gate, and it is the only calibration the work claims.

The question it settles, before either analysis arm can be read: the approved disease drugs
have annotated mechanism targets (Open Targets). **Are those targets in the subtype panels
at all, and where they are, does the docking put the drug near the top of the library
against its own target?** The distinction is load-bearing, because "we did not recover
sorafenib's targets" has two incompatible meanings:

- **the target was never docked** — the panels are built from subtype-differential disease
  modules, not from the druggable proteome, so a receptor tyrosine kinase can be absent from
  every panel. Nothing was missed; there was nothing to miss.
- **the target was docked and the drug did not stand out** — a real miss, and evidence
  about the docking.

Only the second is a limitation of the method, and the two are not separable without this
table. Every row carries a `verdict` naming which case it is.

- **The readout is a rank, not a cut.** `self_rank_percentile` is the fraction of the
  library scoring at least as well as this drug against this protein: 0.01 means the drug is
  in the best 1 % of the library on its own annotated target, 0.5 means it is
  indistinguishable from a random molecule. A rank is used rather than the FQ hit rule
  because that rule is tuned for nomination across a whole panel, while the question here is
  the narrower one of whether the drug beats the library on one known protein. `engaged`
  reports the no-floor FQ rule beside it so the two can be compared.
- **Mechanism caveats are declared and filter nothing.** Some annotated mechanisms are not a
  small molecule binding an apo protein at all — a topoisomerase poison binds the
  enzyme–DNA cleavage complex, a nucleoside prodrug acts as its phosphorylated metabolite.
  Docking the parent molecule into the apo structure cannot reproduce those, and invoking
  that *after* seeing a poor rank would be special pleading. The caveat list is therefore
  written in advance and attached as a column, excluding no row; a reader can recompute the
  summary with and without them.
- **This anchor is invariant to the engine offset.** A self-rank is unchanged by any
  monotone transform applied uniformly across targets, the +0.326 kcal/mol offset included,
  so it cannot detect that defect — it answers whether the ranking recovers known biology,
  not whether the scale is calibrated.

### The positive control (`polyphar control`)

The stage **labels** each panel target that is an experimental chain by the drug-like
ligand sitting in its pocket, and **docks** those ligands against the whole panel into
`08_control/docking/`, leaving `07_docking` untouched. It then stops.

**It computes no readout and no verdict.** It does not write `positive_control.json`,
`summary.md`, `self_rank.csv`, `pose_in_pocket.csv` or `library_percentile.csv`; judging
those draws is analysis. It does not delete such files either: on a finished older run they
are the only copy of readouts computed from draws that cost GPU-days.

**No redocking RMSD exists.** The geometric readout moved out of the stage with the others
and was never taken up in the analysis repo. **Do not report a pose-recovery, RMSD or
redocking-success figure: none is computed.** What survives of this control is the docked
draws themselves and `labels.csv`.

The labelling criterion, for the record: a HETATM residue of 12–60 heavy atoms, not
solvent / ion / buffer / glycan / lipid, with at least 70 % of its heavy atoms within 4.5 Å
of the pocket lining, one row per *physical* ligand (a ligand filling a pocket and its
nested subpocket is counted once). Ligands are extracted from the deposited coordinates and
Open Babel perceives the bonds, so bond order and protonation may differ from the
depositor's chemistry. `labels.csv` also lists every unlabelled target with its reason,
which is the useful half: **"no co-crystal ligand" is not "not druggable"** — most such
structures were solved apo, and the label is biased toward large pockets and well-studied
proteins. "Drug-like" overstates it: across 1,142 net2 chains the commonest labelled codes
include PSU 49 (pseudouridine), 7PE 22 (a PEG oligomer), NAP 20, FAD 18, ATP 12.

The control draws one replicate per target (`control.DEFAULT_REPLICATES = 1`) and keeps
replicate 0's poses.

### What the labelling actually yielded (run of 2026-12-03)

The label rate came in at roughly **half** the 13.5 % expected from panel-style pockets, and
it is not uniform across the two diseases:

| subtype | panel targets | labelled ligands | rate | control docked |
|---|---|---|---|---|
| net1 (HCC) | 475 | 33 (26 usable, below) | 6.9% | yes |
| net3 (HCC) | 210 | 20 | 9.5% | yes |
| net2 (HCC) | 181 | 14 | 7.7% | yes |
| Cluster1 (AD) | 103 | 6 | 5.8% | **no** |
| Cluster3 (AD) | 132 | 6 | 4.5% | **no** |
| Cluster4 (AD) | 20 | 3 | 15.0% | **no** |
| Cluster2 (AD) | 102 | 2 | 2.0% | **no** |

**The Alzheimer panels label 2–6 ligands each**, too few to support any aggregate readout,
so the control docking was not run for Cluster1–4 (decided 2026-12-03). The cause is the
AlphaFold fraction, concentrated: a predicted model has no co-crystal ligand to find, and
the AD panels carry proportionally more predicted models than the liver panels. This is a
property of what has been solved experimentally for these proteins, not of the method, and
it is not evidence that the AD targets are less druggable.

**Seven of net1's 33 ligands were excluded by a defect in our own SDF writer.**
`write_control_library` emits a quaternary nitrogen without its formal charge, which is
legal as `N+` and illegal as neutral N, so RDKit refuses to sanitise the record and Uni-Dock
skips it on every target:

    [WARNING] ligand .../Q9Y5W5_2YGN_A_P_1_PCF_A1179.sdf idx 0 is invalid mol
    [ERROR]   Could not sanitize molecule ending on line 104
    [ERROR]   Explicit valence for atom # 0 N, 4, is greater than permitted

The affected records are `Q9Y5W5_2YGN_A_P_1_PCF_A1179`, `Q9Y5W5_2YGQ_A_P_1_PCF_A1275`,
`Q96GD4_4AF3_A_P_1_1_VX6_A500`, `Q14680_5TX3_A_P_2_7MY_A1000`, `P53350_4J53_A_P_1_1J4_A403`,
`P51955_5M53_A_P_1_7GJ_A301` and `P06493_6GU3_A_P_1_1_FB8_A301`. They fail on all targets,
not sporadically, and size is not the cause — the two 50-heavy-atom PCF records fail while
48- and 44-atom records dock normally. The same writer tags records as 2D while emitting
non-zero Z coordinates, which RDKit reports and then corrects. net1's control draws
therefore cover **26 ligands**, not 33, and two of the excluded records are the only two
pockets of Q9Y5W5. The defect was found after the control docking had begun; because
`control.fingerprint()` hashes the library file and the docking unit keys embed
`library_sha256`, correcting the writer would have invalidated every unit already drawn, so
the run was completed on the reduced set by decision rather than by oversight. Any future
run should fix the writer first.

**Device assignment was not uniform.** Colab's L4 pool was unavailable for part of the run,
so net1's control was drawn 130 units on an NVIDIA L4 and 345 on a Tesla T4. Independently,
the production docking has 11 targets whose three replicates span two GPU models (6 in net1,
5 in Cluster2), which `dock-merge` records in `targets_spanning_gpu_models` and reports as a
warning. The raw per-replicate scores are kept in every case, so the size of any device
effect can be checked directly rather than assumed.

### The disease drug sets are an input, not code

Building them is clinical-guideline reading (EASL / NCCN / ESMO). With `stats` gone, no
pipeline stage requires them: `polyphar run` stops at **`dock`** by default
(`DEFAULT_TO_STAGE = "dock"`; `--to control` adds the control, which needs an engine host of
its own), and nothing in `polyphar/` reads `positive_sets.csv` any more. The drug sets are
consumed by the analysis repo, which groups results by `drug_set` (`hcc`, `ad`).

The format, unchanged:

    set,ID,name,subgroup,source
    hcc,1234,SORAFENIB,targeted,NCCN 2026 / EASL 2025
    hcc,,LENVATINIB,targeted,NCCN 2026
    ad,2001,DONEPEZIL,,guideline AD therapy

`set` is `hcc` or `ad`; `ID` is the e-Drug3D library ID, or leave it empty and the `name` is
matched case-insensitively against the library; `subgroup` is `targeted` or `cytotoxic`;
`source` is free text. A guideline drug that does not resolve to a **dockable** library
record must be named in the Methods rather than dropped silently.
`tests/fixtures/positive_sets.csv` is a worked example.

## Size-fair polypharmacology (`scripts/polypharm_rank.py`)

Run of 2026-12-07, all five v2 panels. This section records a negative result about the
tier grid and the positive result that replaced it. Both are reproducible with
`scripts/polypharm_rank.py`; nothing here needs a re-dock.

### The tier-grid enrichment is molecular size

The grid asks whether the drugs that *treat* the disease are enriched among drugs that
dock well and broadly. On these panels that question is answered by size alone.

* Docking score improves with heavy-atom count: Spearman(M, heavy atoms) = +0.54 to
  +0.70 across the five panels, as the `Statistics` section above already notes.
* The HCC positive sets are larger than the library (median 30 heavy atoms vs 24); the
  AD sets are not (21.5 for `ad`, 23 for `km_ad`).
* Consequently `hcc` is significant on **every** panel, the two Alzheimer's panels
  included: 40 of 126 score cells on Cluster1 (min q = 0.0054) and 39 on Cluster3.
  `ad` and `km_ad` reach 0 of 126 everywhere, including on their own disease. What the
  test responds to is which drug set is tested, not which panel it is tested against.
* Breadth at an absolute cutoff reproduces the grid's signal at molecule level
  (`hcc`, AUC 0.614 / 0.649 / 0.622 / 0.627 / 0.626, every p <= 0.022). Asking the
  *same breadth question* size-fairly gives AUC 0.500 / 0.502 / 0.504 / 0.515 / 0.493
  (p 0.76 to 0.996). The effect is not attenuated by size correction, it is removed.
* `percentile_sized` independently finds 0 of 35 significant cells on all five panels
  (min q 0.42 to 0.84), so the grid's own size-matched scale agrees.

Classic ligand efficiency is **not** a usable correction here. score/heavy_atoms
correlates with size at rho = +0.91 to +0.94, i.e. it replaces a large-molecule bias
with a stronger small-molecule one, and it then reports the HCC sets as significantly
*worse* than the library (AUC 0.376 to 0.394, p down to 8.7e-5). Use SILE
(score/HA^0.3, rho -0.16 to +0.14) or fit quality (rho -0.09 to +0.15) instead.

### What survives: multi-target drugs, not disease drugs

"Treats this disease" and "hits many targets" are different questions, and the guideline
drugs were not selected for polypharmacology. Validated instead against drugs whose
multi-target action is their established pharmacology, the same data gives a real signal
that survives size correction, on all five panels:

| panel | raw-cutoff breadth | size-fair + floor | IDF-weighted | top-100 median HA |
|---|---|---|---|---|
| net1 | 0.796 | 0.757 (p=4.2e-6) | 0.750 | 25 |
| net2 | 0.804 | 0.755 (p=4.9e-6) | 0.746 | 25 |
| net3 | 0.795 | 0.762 (p=2.5e-6) | 0.752 | 26 |
| Cluster1 | 0.787 | 0.728 (p=4.0e-5) | 0.726 | 26 |
| Cluster3 | 0.750 | 0.746 (p=9.4e-6) | 0.738 | 27 |

Library median is 24 heavy atoms, so the size advantage is gone while the signal holds
at AUC 0.73 to 0.76. This also reframes the Alzheimer's null: those panels are null for
*approved AD drugs*, not for polypharmacology, which they show as strongly as the liver
panels. The null is therefore not evidence of a weak panel and not a power problem
(`km_ad` has 97 drugs, 3x the HCC set, and still reaches 0 of 126).

**The promiscuity control is hand-curated for this analysis** (28 names, in the script).
It is not from the manuscript and not a standard benchmark, so every AUC above is only
as good as that list. Replace it with an external target count (DrugBank or ChEMBL
targets per drug) before quoting the number in writing.

### Known weaknesses of the ranking

* **The affinity floor is load-bearing.** Fit quality alone promotes 5-heavy-atom
  fragments, because |score|/atoms flatters anything tiny: HYDROXYUREA and
  ACETOHYDROXAMIC ACID rank first and second on net1 with 237 and 220 proteins, neither
  clearing -9 kcal/mol anywhere. The floor (-7 kcal/mol) is what makes the ranking
  drug-like, and the control AUC rises from 0.699 to 0.757 when it is applied.
* **A few pockets are very sticky.** On net1, 11 of 223 proteins are hit by more than
  half the library (FOLR1 by 73.5%, B4GALNT1 by 67.2%) while 143 are hit by under 10%
  and the median protein by 3.8%. Raw breadth therefore partly counts easy pockets.
  IDF weighting (each protein weighted log(N/n_hit)) is reported alongside and barely
  changes the control AUC, which is evidence the signal is not a sticky-pocket artifact.
* **IDF rewards marginal hits.** The rare proteins a molecule reaches are reached at
  -7.0 to -8.5 kcal/mol, just past the floor, because a protein is rare precisely when
  few molecules clear it. High IDF breadth can mean "scrapes past the floor on many hard
  targets".
* **Nothing is panel-specific.** `spec_vs_other_panels` (a molecule's hit fraction on
  this panel minus its mean fraction on the others) spans about -0.05 to +0.02 for the
  whole top 50. FLORTAUCIPIR ranks first on both net1 and Cluster1 and the steroids
  cluster at the top of both. The ranking measures general promiscuity; it does not
  support a subtype-specific claim without a further specificity term.
* **Top hits include non-therapeutics.** FLORTAUCIPIR (rank 1 on net1) is Tauvid, a
  diagnostic tau PET tracer approved in 2020, not a repurposing candidate. That it tops
  the list is a caution about what the metric rewards.
