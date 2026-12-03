# Settings-and-defaults audit

**Status:** proposed, 2026-12-03. Nothing here is started.

## Why

Three defects found this week share one shape: **a value decided in one place and
assumed in another.** In each case the wrong value produced output indistinguishable
from the right value.

| Defect | Decided | Assumed | How it showed |
|---|---|---|---|
| `num_modes` dropped on the worker hop | `--num-modes 20` on the CLI, written into `run_key.json` | `verify_run_key` did not list the field, so the GPU host drew every unit at the engine default 3 | one log line: `num_modes engine default`. `dock-merge` accepted the bundle because the key is read, never recomputed. ~20 min of GPU wasted |
| `num_modes` ignored on the read-back hop | the draw was made with 20 poses | `parse_poses` capped at the module constant `NUM_MODES` (12, smina's) | all 33 units of a finished GPU run reported `unusable result: ... has more than 12 poses`, with the poses intact on disk. `merged=33, complete=0` |
| `unidock_tools` version | the pipeline runs under `/content/ud/.../python3.14`, dist `0.0.1` | `tools_version()` calls `importlib.metadata.version` in *polyphar's* interpreter, which sees the pip-installed `1.1.2` | **every production provenance record on disk names a package that was never imported.** Not yet fixed |

A fourth, adjacent one: adding `box_padding` to `_options` silently re-keyed every
recorded draw in every run folder, and the option was missing from the wrapper's
`dock_opts` so it never reached the GPU host. Both were caught by tests written at the
same time, which is the point of this plan.

**What actually caught these:** not code reading — the control stage, a known-answer
experiment, run end to end. That ordering should drive the work below: a known-answer
check beats an inspection pass.

## Phase 0 — what is and is not at risk right now

No GPU. Establish the blast radius before deciding on any rerun.

Production `07_docking` provenance (verified 2026-12-03, all 7 v2 subtypes):
`settings = {search_mode: "balance", batch_size: 1200}` — no `num_modes`, no
`box_padding`.

- **`num_modes` does not invalidate any production score.** It is output, not search:
  `--num_modes` reaches the engine's argv only when set, and the rank-1 score is the
  best the search found regardless of how many modes are written. The screen's primary
  readout is unaffected. What is lost is only *diagnostic depth* — with 3 poses on disk
  you cannot tell "never found" from "found and ranked 4th" after the fact, which is
  exactly the distinction the net1 diagnostic had to spend a GPU run to recover.
- **`box_padding` can invalidate scores.** The box is the search space. In the net1
  control panel, **10 of 33** deposited ligands have atoms outside their own target's
  box. If that rate holds across production receptors, ~30 % of targets were screened
  against a truncated site. Padding is part of the unit key, so changing it supersedes
  those draws.
- **Rank-1 scoring noise does not invalidate scores, but it bounds what the poses can
  claim.** In the diagnostic, 10 self pairs had the crystal pose in the funnel but not
  at rank 1, with gaps of 0.03–0.81 kcal/mol — inside the scoring function's own error.
  Rescoring is the remedy, and rescoring needs a deeper funnel on disk than 3 poses.

**So the two things that could force a rerun are (a) a padding change and (b) wanting a
funnel deep enough to rescore — not `num_modes` by itself.** Both decisions wait on
Phase 2's measurements.

### Phase 0 findings — done 2026-12-03

Read from every stage `manifest.json`, `failed.tsv` and unit `r0.prov.json` under
`disease_subtypes_v2/`. Scripts in this session's scratchpad (`phase0_census.py`,
`phase0_table.py`, `phase0_af2.py`).

**The docking itself is clean and internally consistent.** All seven production screens:
`Uni-Dock v1.2.0`, `search_mode balance`, `batch_size 1200`, no `num_modes`, no
`box_padding`, `complete == targets`, `incomplete_targets = 0`, `failed = 0`, library
1954 ligands, 3 replicates. Scores are comparable across subtypes.

| subtype | targets | units | docked | control |
|---|---|---|---|---|
| net1 | 475 | 1425 | ok | 26 self pairs |
| net2 | 181 | 543 | ok | **never docked** |
| net3 | 210 | 630 | ok | 13 self pairs |
| Cluster1 | 103 | 309 | ok | **never docked** |
| Cluster2 | 102 | 306 | ok | **never docked** |
| Cluster3 | 132 | 396 | ok | **never docked** |
| Cluster4 | 20 | 60 | ok | **never docked** |

**F1. Five of seven subtypes have no control validation at all.** Their `08_control`
built the co-crystal ligand library (6, 2, 6, 3 and 14 ligands) and stopped before the
engine — `08_control/docking/` is empty. Only net1 and net3 have readouts. We therefore
have no evidence that docking works for net2 or any AD cluster. Cluster2's panel yields
only 2 control ligands and Cluster4's only 3, so those two may not be gateable at all.

**F2. 42 proteins silently lost their AlphaFold model** to a transient
`RetryError: HTTPSConnectionPool(host='alphafold.ebi.ac.uk')` in Nov 2026, never
retried. Confirmed absent from disk today.

| subtype | lost AF model | **dropped out entirely** (no PDB chain either) | left with 1–2 chains |
|---|---|---|---|
| net1 | 32 | **13** | 8 |
| net2 | 8 | **1** | 2 |
| net3 | 2 | 0 | 1 |
| Cluster1–4 | 0 | 0 | 0 |

net1's 13: O95158, P01037, P17677, Q06432, Q6X4U4, Q8NCB2, Q8TC27, Q8WWB3, Q99750,
Q9UBC5, Q9UBN1, Q9Y619, Q9Y623. net2's: Q7Z2Z1. These proteins contributed nothing to
pocket similarity, target selection or docking. **This is the cheapest real repair
available — the accessions are known and re-fetching needs no GPU.** It does, however,
invalidate the similarity network and target selection downstream of it.

**F3. The box-size ceiling is already binding, so padding is not free.** `06_targets`
rejected pockets for `docking box too large to dock (over the workable grid ceiling)`:
net1 239, net3 140, net2 111, Cluster1 89, Cluster3 75, Cluster4 2. Any padding increase
pushes more pockets over that ceiling and *removes* targets. Phase 2's census must report
the trade curve (clipping relieved vs targets lost), not just the clipping rate.

**F4. Both existing controls fail their gates**, but not identically: net1 median
self-rank 0.029 (**passes** ≤0.05), redock 0.308, top-decile 0.385; net3 0.107 (fails),
0.308, 0.462. Threshold is 0.50 for the latter two.

**F5. Every unit's provenance misreports the engine stack** (`unidock_tools 1.1.2`;
`0.0.1` ran). All seven subtypes.

**F6. Two PocketMatch C-level crashes in net1 `05_similarity`** (`SIGABRT`,
`malloc(): corrupted`) on `*_A_res_P_*.pdb`. Two pockets, silently absent from the
network. Not a policy exclusion.

**Not damage.** The bulk of `failed.tsv` volume is the pipeline working as designed and
should not be read as breakage: `pocket volume outside the allowed range` (6924 in net1),
`subpocket of a parent above the volume ceiling`, `rejected by the transmembrane policy`,
`AlphaFold pocket pLDDT below the floor`, `pocket outside target segment`, and
`no SIFTS chain for accession` (1–5 per subtype). Note these files are append-only, so
row counts span resumes and are not a current failure count.

**Verdict per subtype**

| subtype | docking scores | pocket/target set | control evidence |
|---|---|---|---|
| net1 | usable | **compromised** — 13 proteins absent (F2), 2 pockets lost (F6) | partial, 1 of 3 gates passes |
| net2 | usable | **compromised** — 1 protein absent | **none** |
| net3 | usable | minor — 1 protein thin | partial, 0 of 3 gates pass |
| Cluster1–4 | usable | clean | **none** |

**F2 repaired, 2026-12-03.** All 42 models re-fetched by re-running `polyphar
structures` with the stage manifest moved aside (preserved as
`manifest.json.pre-af-repair-20261203` in each run folder). The resume logic planned
exactly the missing units and nothing else — net3 2, net2 8, net1 32 — and the cached
SIFTS release was reused, so chain selection is unchanged. Verified: 32/32, 8/8, 2/2
present on disk; `af_found` 416→448 (net1), 143→151 (net2), 191→193 (net3); `failed`
→ 0 everywhere; `sifts_last_modified` identical; no other manifest count moved. AFDB is
still at version 6, the same version the sibling models carry, so there is no version
skew. Note the stage truncates `failed.tsv` on each run, so the original error rows now
survive only in the preserved manifests and in this document.

**This repair cannot propagate past `03_pdbfixer` right now.** `04_pockets` needs
DoGSiteScorer 2, whose licence has expired; it is not installed on POSEIDON (only the
`dogsitescorer-2.0.0-Linux-x64.tar.gz` tarball and a stale `DoGSiteScorer.conf` key).
DoGSite3 1.3.0 at `/opt/ZBH/dogsite3/dogsite3` *is* licensed and working — verified it
produces `out_desc.txt` and `out_P_*_res.pdb` — but it is the sensitivity-analysis tool,
not the primary one the v2 pockets were built with. So the 42 models sit fixed in
`02_structures` and the rest of the chain waits on re-licensing.

Ranked by cost-to-fix: F2 (**done**; still forces re-running similarity → selection →
docking for net1/net2), F1 (GPU, but small — the control panel is tens of targets),
F5 (code only), F6 (two pockets).

## Phase 1 — close the class (code and tests; no reruns)

**A1. One settings-travel table, enforced by property tests.**
Today each engine setting is handled by hand at every hop, and `num_modes` was missed
at two of them. Make the set of engine settings declarative and assert that every
member survives every hop:

CLI flag → `args` → `engine_settings()` → unit key → `run_key.json` →
`bin/polyphar-docker` `dock_opts` → worker argv → engine → **output reader** → merge →
provenance.

Three of these hops already have a test (`test_every_dock_option_reaches_the_gpu_host`,
`test_every_engine_setting_in_a_bundle_is_carried_onto_the_worker`,
`test_a_draw_is_read_back_with_the_pose_cap_it_was_made_with`). Drive all three from
the same table so a new setting cannot be added without covering every hop.

**A1b. `--control-panel` never reaches the container.** Found 2026-12-03 while running
net1 stats. `polyphar stats --control-panel RUNDIR` takes a *second* run folder, but
`bin/polyphar-docker` mounts only the current one at `/work`, so any host path passed
there is absent inside the container. Worked around with `POLYPHAR_DOCKER_OPTS -v
<cluster1>:/control:ro`. This is the same hop that `--box-padding` fell through
(`dock_opts`), reached by a different route: an option whose VALUE IS A PATH needs a
mount, not just forwarding. The settings-travel table must cover path-valued options as
their own case.

**A2. No bare module default where a recorded value exists.**
Audit every module-level constant (`NUM_MODES`, `EXHAUSTIVENESS`, `DEFAULT_BOX_PADDING`,
`DEFAULT_SEARCH_MODE`, `DEFAULT_BATCH_SIZE`, `MAX_EXCLUDED_FRACTION`, …) at each use
site and classify it: *planning* a draw (correct) vs *reading* one back (wrong — must
come from provenance, as `score_field` and now the pose cap do).

**A3. The banner prints the argv, not the intent.**
`--- polyphar: ... num_modes 20 ...` is what we *meant*. The engine's own namespace
prints `exhaustiveness: 128, max_step: 20`, both dead when `--search_mode` is given.
Print the resolved argv the engine was actually invoked with.

**A4. Versions must come from the process that ran.**
`tools_version()` interrogates the wrong interpreter. Capture it from the pipeline's
own interpreter, and record the existing production values as known-wrong in the
Methods rather than silently correcting them.

**A5. Pin the engine stack.**
`bin/colab/setup.py`'s `pip install -q unidock-tools` targets an interpreter that never
imports it, and neither that install nor the conda `unidock` is pinned. A Colab image
change can move the engine under us with no manifest change.

**A6. Build every image with `POLYPHAR_GIT_COMMIT`.**
The production images did record it. The ad-hoc `2.6` image did not, and the run warned
`code version unknown: ... manifests will not say which code produced them`. Make the
build refuse rather than warn.

## Phase 2 — measure the geometry (cheap, no GPU)

**B1. Box census.** For every v2 receptor: box volume, edge lengths, and the fraction of
the pocket's own lining residues (and, where a co-crystal ligand exists, its atoms)
falling outside. Report the distribution per subtype. This is pure geometry — no
docking — and it turns the padding question from a judgement call into a measurement.
Prior work: 3 Å clears all 39 clipped control pairs at median 25,532 Å³, against
K-Dense's 4 Å → 31,112 Å³ and 5 Å → 37,449 Å³, most of which exceed their own
27,000 Å³ large-volume warning. Our boxes start from lining residues, which are already
larger than the cavity, so K-Dense's padding is not transferable.

**B2. `atEdge` as an output column.** Flag any pose within 1 Å of a box wall. Applies to
the existing production screen and costs no recompute — it reads the poses already on
disk.

**B3. A `NON_LIGANDS` skip list.** PEG/7PE is currently labelled a control ligand and
counted as a redocking failure. It is a crystallisation additive.

## Phase 3 — decide the reruns from the measurements

Only after B1. If the census says clipping is rare, pad nothing and record the exception
list. If it is common, pad, and get the rerun cost from `polyphar estimate` rather than
an estimate in prose. A rerun triggered for padding should also write a deeper funnel
(`--num-modes`) in the same pass, since the marginal cost is zero and it is what makes
rescoring and the control's pose readouts possible.

## Phase 4 — container and worker audit

Read `Dockerfile`, `bin/polyphar-docker`, `bin/polyphar-colab`, `bin/colab/setup.py` for
the same class: a value set in one layer and assumed in another, anything unpinned,
anything whose failure is silent. Known entries: A5, A6, and the worker's job-queue
handoff for DoGSiteScorer.

## Out of scope

DoGSiteScorer licensing. Target selection. Anything in `disease_subtypes/` (2023).
