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

## Statistics (`polyphar stats`)

The last stage tests the study's claim — *approved HCC drugs bind more of the HCC panel, at
a useful level, than comparable molecules do* — in a comparison where **ligand size and
pocket generosity cannot produce the result**. Pre-registered in
`polyphar/data/preregistration.md`, designed in
`docs/superpowers/specs/2026-11-03-statistics-design.md`. Read the pre-registration before
changing a parameter.

- **Within-target percentile.** Every target's ligands are ranked by `score_min`
  (mid-ranks; more negative = better = percentile near 1), so every target's percentiles
  have mean 0.5. Pocket generosity is *removed*, not adjusted for.
- **The statistic** is `M = mean over PROTEINS of (max over that protein's targets of the
  percentile)` -- per protein, best pocket, so a protein contributing two pockets does not
  count twice.
- **Size matching** is quintile bins of heavy-atom count x tertile bins of rotatable-bond
  count, with the rotatable-bond count taken from `ligands.csv` (the pinned non-standard
  definition, amides included -- never RDKit's). The edges are computed from the library
  and written to `08_stats/strata.json` **before any docking score is read**, and compared
  against the pre-registered ones.
- **The test** is a one-sided within-stratum label permutation (10,000 draws, seeded):
  mean `M` over the positive set minus mean `M` over the matched controls.
- **The pre-registered prediction -- HCC-on-HCC > HCC-on-AD -- is tested, not inferred.**
  The two primary arms are each tested against *their own* controls, so reading the
  prediction off "one is significant and the other is not" is the difference-of-significance
  error. The `contrast` arm is a **paired within-stratum permutation on
  `M_primary - M_control`** over the ligands carrying an `M` on both panels. It carries no
  Holm correction. Note also that Holm makes the negative control *harder* to reject, which
  is backwards for an arm one wants to fail: both its raw and adjusted p are reported and
  the raw one is named as the honest figure.
- **Coverage.** A ligand needs `--min-coverage` (0.98) of the panel's proteins **and** of
  its targets. Both halves matter: at 0.90 an informatively-missing ligand's `M` is biased
  by up to +0.051, and `E[max of k uniforms] = k/(k+1)` means losing one pocket of a
  two-pocket protein moves `M` while protein coverage stays 1.000. Positives dropped for
  coverage are named in `failed.tsv` and `summary.md`.
- **Stratification removes the BETWEEN-stratum size confound, not the within-stratum one.**
  A within-stratum heavy-atom imbalance of ~0.6 sd can produce p < 0.05 from size alone.
  The test is not changed for that; `balance.csv` reports the positives' size against their
  controls' per stratum, the arm rows carry `balance_sd` / `balance_flag`, and a
  pre-registered `sensitivity` arm repeats the primary test on heavy-atom **deciles**.
- **The controls are already other approved drugs of the same size**: e-Drug3D is a
  library of approved and withdrawn drugs, not a generic screening set. That sentence is
  written into `results.csv`, `surface.md` and `summary.md` because it is load-bearing.
- **Replicate spread**: `M` is recomputed from each replicate's raw poses and reported per
  replicate (`stat_r0..2`). No analytic SE is derived for `M`, and `mean |delta|/sqrt(N)`
  is not one (`E|X-Y| = 1.128 sigma`).
- **Arms**: HCC drugs on this panel and HCC drugs on `--control-panel` are the two
  **primary** tests and are Holm-corrected; `contrast` is the prediction's own test;
  the targeted / cytotoxic split is a pre-planned subgroup, Holm within its own family;
  `sensitivity` is the deciles rerun; AD-drug arms are exploratory with `n` on the row.
  Per-drug elevation (`per_drug.csv`) is exploratory with Benjamini-Hochberg FDR over the
  resolvable subset.
- **`surface.csv` / `surface.md`** are the `score_threshold x min_targets` grid,
  descriptively, with **no p-values**. This is an **allowlist**, not a denylist: only the
  fields of `stats.SURFACE_COLUMNS` may be written, in the column list or smuggled through
  a row dict, and any other name is refused whether or not it looks like a p-value (a
  denylist let `p-value`, `adj.P.Val`, `Pr(>|t|)`, `pFDR` and a Cyrillic `\u0440_value`
  through). `surface.md` is guarded by the same check.
- **The positive-control gate.** `inputs/positive_control.json`
  (`median_self_rank_percentile`, `redock_rmsd_success_fraction`,
  `library_top_decile_fraction`, all fractions in `[0, 1]`, each with its own `n` and with
  `panel_targets_scored` / `panel_targets_total`) must show a median self-rank in the top
  5%, >= 50% of self pairs redocked within 2.0 A, >= 50% of co-crystal ligands in the top
  decile of the production library at their own target, and >= 98% of the panel scored --
  each over at least 10 observations, below which the verdict is `unknown` rather than
  `yes` or `no`. Failing or absent,
  every primary, subgroup and contrast row is marked uninterpretable -- the pre-registered
  consequence, enforced in code -- and `summary.md`'s arms table prints `(UNINTERPRETABLE)`
  beside each p. An out-of-range or non-numeric value is `unknown`, never `yes`.
- **The pre-registration is pinned by sha256** (`stats.PREREGISTRATION_SHA256`, recorded in
  every manifest): editing the document fails the test suite until the constant and an
  `## Amendments` entry are updated together.

### The positive control (`polyphar control`)

`stats` enforces a pre-registered gate: a FAILED positive control makes the primary result
UNINTERPRETABLE rather than reinterpreted, and an ABSENT one is not a pass. `polyphar
control` is what produces it. The receptors are ~63% AlphaFold models and the engine carries
an uncharacterised +0.33 kcal/mol offset from smina, so without this nothing anchors a score
to real binding; the usual anchor (the approved HCC drugs' own targets) is unavailable
because the subtype gene lists do not contain them.

It labels every panel target that is an experimental chain by the drug-like ligand sitting
in its pocket -- a HETATM residue of 12-60 heavy atoms, not solvent/ion/buffer/glycan/lipid,
with at least 70% of its heavy atoms within 4.5 A of the pocket lining; the criterion of
`docs/superpowers/specs/2026-11-03-panel-selection-spikes/rg_calibrate.py` (whose own 687
is a lower bound -- it derives the chain file by splitting the pocket name on `_res_P`,
which misses chimeric chains and every DoGSite3 pocket; `control` uses `Receptor_Path`
instead). One row per PHYSICAL ligand: a ligand filling a pocket and its nested subpocket
is counted once. Those ligands are extracted from the deposited
coordinates (Open Babel perceives the bonds; bond order and protonation may differ from the
depositor's chemistry) and redocked against the WHOLE panel through the same `dock`
machinery, writing to `08_control/docking/` so `07_docking` is untouched.

Three gated readouts, all in `08_control/positive_control.json` and installed at
`inputs/positive_control.json`, which is where `stats` reads them:

| readout | what it says | pass | min n |
|---|---|---|---|
| `median_self_rank_percentile` | where a ligand's own pocket ranks among the whole panel (chance 0.5) | <= 0.05 | 10 |
| `redock_rmsd_success_fraction` | share of self pairs whose best replicate-0 pose is within 2.0 A of the deposited coordinates (symmetry-insensitive, in place) | >= 0.50 | 10 |
| `library_top_decile_fraction` | share of co-crystal ligands in the top decile of the PRODUCTION library at their own target -- the axis `M` is built on | >= 0.50 | 10 |
| `panel_targets_scored / panel_targets_total` | how much of the panel carried a score at all | >= 0.98 | - |

`pose_in_pocket_fraction` is still reported, **descriptively, and gates nothing**: the
docking box is the pocket's own unpadded lining bounding box and the engine keeps the
ligand inside it, so random non-clashing centroids in that box pass ~79% against ~85% for
true deposited poses -- the old `>= 0.70` gate sat below its own null. RMSD <= 2 A has a
null of 0.0% on the same random placements.

Expect about **24** labelled ligands on a 482-target panel, not 687: only panel pockets can
have a self-rank, and the measured label rate on panel-style pockets is 13.5%.

The JSON also carries `source`, each readout's `n` and the caveat, because the numbers get
quoted by people who did not read the code:

> **Sanity check, not an optimisation target.** The home pocket is the **holo** conformation,
> induced-fit around this very ligand (DoGSiteScorer runs on the pdbfixer structure, i.e. the
> holo backbone with heterogens stripped), so this is the easiest benchmark in the field and
> says nothing about cross-docking or about the ~63% of the panel that is AlphaFold. Absence
> of a co-crystal ligand does NOT mean a pocket is undruggable -- most such structures were
> solved apo. The label is biased toward LARGE pockets and toward WELL-STUDIED proteins, and
> "drug-like" overstates it: across 1,142 net2 chains the commonest labelled codes include
> PSU 49 (pseudouridine), 7PE 22 (a PEG oligomer), NAP 20, FAD 18, ATP 12. And the self-rank
> is invariant to any monotone transform applied uniformly across targets, **including the
> +0.33 kcal/mol smina offset, which cancels exactly** -- so it cannot detect the defect its
> own rationale names.

A panel with no labelled pocket writes no JSON at all, and a rerun that can no longer produce
one deletes the stale file: `stats` must say "unknown: not run" rather than read a pass that
is no longer true.

### What the control actually yielded (run of 2026-12-03)

The label rate came in at roughly **half** the 13.5% the section above predicts, and it is
not uniform across the two diseases. Labelling every panel with the criterion above gives:

| subtype | panel targets | labelled ligands | rate | control |
|---|---|---|---|---|
| net1 (HCC) | 475 | 33 (26 usable, below) | 6.9% | run |
| net3 (HCC) | 210 | 20 | 9.5% | run |
| net2 (HCC) | 181 | 14 | 7.7% | run |
| Cluster1 (AD) | 103 | 6 | 5.8% | **not run** |
| Cluster3 (AD) | 132 | 6 | 4.5% | **not run** |
| Cluster4 (AD) | 20 | 3 | 15.0% | **not run** |
| Cluster2 (AD) | 102 | 2 | 2.0% | **not run** |

**The Alzheimer arm has no positive control, and cannot have one from this panel.** All
three readouts require n >= 10 (`MIN_SELF_RANK_N`, `MIN_REDOCK_N`, `MIN_LIBRARY_N`), and
every AD subtype labels 2-6. No amount of docking changes that: the floor is checked on the
count of labelled ligands, not on the scores, so the verdict would be `unknown` before a
single score was computed. The control docking was therefore not run for Cluster1-4
(decided 2026-12-03), and every AD result is reported `unknown: ... UNINTERPRETABLE`, which
is the pre-registered behaviour for an absent control rather than a failure of the gate.

The cause is the same AlphaFold fraction the caveat above names, concentrated: a predicted
model has no co-crystal ligand to find, and the AD panels carry proportionally more of them
than the liver panels. This is a property of what has been solved experimentally for these
proteins, not of the method, and it should not be read as the AD targets being less
druggable -- most such structures were solved apo.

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
not sporadically, and size is not the cause -- the two 50-heavy-atom PCF records fail while
48- and 44-atom records dock normally. The same writer tags records as 2D while emitting
non-zero Z coordinates, which RDKit reports and then corrects.

net1's control therefore rests on **26 ligands**, not 33. That still clears n >= 10 on all
three readouts, so the control remains interpretable, but the self-rank and redocking
statistics lose 21% of their sample and two of the excluded records are the only two pockets
of Q9Y5W5. The defect was found after the control docking had begun; because
`control.fingerprint()` hashes the library file and the docking unit keys embed
`library_sha256`, correcting the writer would have invalidated every unit already drawn, so
the run was completed on the reduced set by decision rather than by oversight. Any future
run should fix the writer first and will then have the full set.

**The AD panels still serve as the negative control.** `stats --control-panel` reads only
the other panel's DOCKING results (`panel_jobs` -> `df_results` and finished replicate
SDFs); it never reads that panel's `positive_control.json`, which is consulted for the
primary panel alone. An AD panel is therefore a valid pre-registered negative control for a
liver subtype even though its own positive control is uninterpretable: its docking is
complete and passed every check (`incomplete_targets = 0` on all four), and the contrast
arm asks only whether the same drug sets score differently on a different disease's panel.
Without it the second primary test is not run and the contrast arm is not produced, so this
matters (decided 2026-12-03).

**Replicates and devices.** The control draws one replicate per target
(`control.DEFAULT_REPLICATES = 1`) and reads replicate 0's poses: it asks whether a score
means anything, not how much it jitters, so it does not need the production run's jitter
budget. Device assignment was not uniform. Colab's L4 pool was unavailable for part of the
run, so net1's control was drawn 130 units on an NVIDIA L4 and 345 on a Tesla T4.
Independently, the production docking has 11 targets whose three replicates span two GPU
models (6 in net1, 5 in Cluster2), which `dock-merge` records in
`targets_spanning_gpu_models` and reports as a warning. The raw per-replicate scores are
kept in every case, so the size of any device effect can be checked directly rather than
assumed; the self-rank readout is in any case invariant to any monotone transform applied
uniformly across targets.

### The positive set is an input, not code

Building it is clinical-guideline reading (EASL / NCCN / ESMO), so the stage requires
`inputs/positive_sets.csv` and fails with instructions when it is absent (`polyphar run`
stops in the preflight, before anything starts):

    set,ID,name,subgroup,source
    hcc,1234,SORAFENIB,targeted,NCCN 2026 / EASL 2025
    hcc,,LENVATINIB,targeted,NCCN 2026
    ad,2001,DONEPEZIL,,guideline AD therapy

`set` is `hcc` or `ad`; `ID` is the e-Drug3D library ID, or leave it empty and the `name`
is matched case-insensitively against the library; `subgroup` is `targeted` or `cytotoxic`;
`source` is free text. A row that does not resolve to a **dockable** library record is
never dropped silently: it is named in `failed.tsv` and in `summary.md`, because the
Methods must say which guideline drug was lost to undockability. The same is true of a
drug that resolves but does not clear the coverage rule.

`polyphar run` stops at **`dock`** by default for the same reason: the positive set will be
absent for most of the project's life, and the everyday command must not refuse the nine
stages it can do. `--to stats` includes the analysis, `--from stats` runs it afterwards,
and a run that ends at `dock` without a positive set prints and notifies one line saying
so.
`tests/fixtures/positive_sets.csv` is a worked example.

