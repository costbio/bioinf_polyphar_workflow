# polyphar

Docks a drug library into every druggable pocket of a disease-subtype protein panel, to
generate polypharmacology hypotheses for drug repurposing.

    ids → uniprot → structures → fix → pockets → annotate → select → ligands → dock

One run folder per subtype. Every stage resumes, prints its work units and an ETA before
starting, and writes a `manifest.json` when it finishes.

This repository **generates**; it computes no statistics. Ranking, literature triage,
figures and every reported number come from
[`bioinf_polyphar_analysis`](https://github.com/costbio/bioinf_polyphar_analysis), which
reads a finished run folder as its input.

- [docs/METHODS.md](docs/METHODS.md) — the parameters and rules behind a reported number.

## Requirements

`docker` (user in the `docker` group), `conda`/`mamba`, host `python3` ≥ 3.8, and a
licensed **DoGSiteScorer 2** binary on the host — pocket detection runs outside the
container because the licence is tied to the host user. A CUDA GPU for Uni-Dock;
`--engine smina` runs on CPU instead.

## Install

    git clone https://github.com/costbio/bioinf_polyphar_workflow.git
    cd bioinf_polyphar_workflow
    conda env create -f environment.yml && conda activate polyphar && pip install -e .
    docker build --build-arg POLYPHAR_GIT_COMMIT=$(git rev-parse HEAD) \
        -f docker/Dockerfile -t polyphar:dev .

    export DOGSITE_BIN=/path/to/dogsitescorer-2.0.0/dogsite
    python3 bin/polyphar-dogsite-worker --benchmark    # checks the licence, calibrates

Exit 3 from that last command is a licence or installation problem; the binary's own error
is printed.

## Inputs

Neither input ships here.

**1. Ligand library** — [e-Drug3D](https://chemoinfo.ipmc.cnrs.fr/edrug3d.html), 3D
structures of small-molecule drugs in the US pharmacopeia. Releases are named by record
count, so the filename pins the version: this study docked `e-Drug3D_2083.sdf`
([2024 release archive](https://zenodo.org/records/12706005)). Cite
[doi:10.1093/bioinformatics/bts186](https://doi.org/10.1093/bioinformatics/bts186).

**2. A disease-subtype panel** — one sheet per subtype, one protein per row. Stage `ids`
needs only a column of UniProt accessions (`--id-column`); optionally a reviewed column
(`--reviewed-column`, keeping rows equal to `reviewed`) and a gene-symbol column
(`--gene-column`, to resolve a cell listing several accessions). Any workbook of that
shape runs; other columns are ignored.

The study's own panels are products of an upstream subtype analysis and cannot be
regenerated from public data — request them from the authors, or substitute your own.

| workbook | disease | sheets | options |
|---|---|---|---|
| `clusters_features_ppi.xlsx` | hepatocellular carcinoma | `net1`, `net2`, `net3` | `--id-column "uniprot Entry" --reviewed-column "Reviewed/unreviewed"` |
| `PPIN_ROSMAP_clusterFeatures_v7.xlsx` | Alzheimer's disease | `Cluster1`, `Cluster3` | `--id-column UNIPROTID --gene-column GeneID` |

## Run

    REPO=$PWD                                        # the clone
    mkdir -p ~/runs/net1/inputs
    cp clusters_features_ppi.xlsx e-Drug3D_2083.sdf ~/runs/net1/inputs/
    cd ~/runs/net1
    export POLYPHAR_VERSION=dev DOGSITE_BIN=/path/to/dogsite NPROCS=32

    "$REPO"/bin/polyphar-docker run --dry-run         # ETA table, does nothing
    "$REPO"/bin/polyphar-docker run --xlsx inputs/clusters_features_ppi.xlsx --sheet net1 \
        --id-column "uniprot Entry" --reviewed-column "Reviewed/unreviewed"

The wrapper takes the run folder from the current directory, mounts it at `/work` and runs
as your user. Once `00_ids/ids.txt` exists, `run` needs no input options.

Runs take hours to days: keep the wrapper in the **foreground** under `tmux` — it
supervises the host pocket worker and stops it when the container exits. Never
`docker run -d`; to stop a run, stop the wrapper.

    tmux new -s net1 "POLYPHAR_VERSION=dev DOGSITE_BIN=/path/to/dogsite NPROCS=32 \
        $REPO/bin/polyphar-docker run"

`run --from STAGE --to STAGE` runs a contiguous range and accepts any stage's options.
Exit codes: `1` a stage failed, `2` usage error, `3` finished with failed units or
incomplete targets, `4` stopped cleanly with work left (`--engine unidock`, no GPU).

## Stages

Each takes `--run-dir`, `--nprocs`, `--dry-run` and `--no-notify`. Results do not depend
on `--nprocs`.

| stage | what it does |
|---|---|
| `ids` | panel workbook (or `--txt`) → accession list |
| `uniprot` | reviewed human UniProt records |
| `structures` | SIFTS-mapped PDB chains + AlphaFold models |
| `fix` | pdbfixer repair, `--ph 7.0` |
| `pockets` | DoGSiteScorer 2 on the host, `--drugscore-cutoff 0.5` |
| `annotate` | per-pocket geometry |
| `select` | targets by pocket filters (`--volume-min/max`, `--plddt-min`, `--per-protein`) |
| `ligands` | library filter + MMFF94 conformers |
| `dock` | Uni-Dock on a GPU, or `--engine smina` on CPU |

`bin/polyphar-docker` runs any of these through the image; `polyphar` itself is on `PATH`
after `pip install -e .`. `polyphar estimate` prints the ETA table and `polyphar benchmark`
calibrates this machine.
When the engine and the run folder sit on different machines, `dock-export` /
`dock-worker` / `dock-merge` split `dock` around a bundle directory. Pushover
notifications are optional — credentials in `~/.polyphar/pushover.env`, mode 600.

## Run folder

    <run>/inputs/                       panel workbook, ligand library
    <run>/00_ids/ids.txt
    <run>/01_uniprot/uniprot.csv
    <run>/02_structures/<UniProt>/...   Protein_info.csv
    <run>/03_pdbfixer/<UniProt>/...
    <run>/04_pockets/<UniProt>/...      DrugScore.csv
    <run>/06_targets/final_targets.csv
    <run>/07_docking/<label>/replicates/r<i>.sdf   poses.sdf
    <run>/07_docking/df_results_<label>.csv
    <run>/logs/

Inputs are never modified. Every stage directory gets a `manifest.json` (written last; its
presence marks the stage finished) and a `failed.tsv` of `item, stage, reason`. Paths
inside CSVs are relative to the run folder.

`df_results_<label>.csv` is one row per ligand — `score_mean/sd/se/min/max` over the `n`
replicates, each replicate contributing that ligand's best pose. **Key ligands on `ID`,
not `Ligand`**: 35 e-Drug3D drugs share the title `Molecule-1`. Treat
`incomplete_targets > 0` in the manifest as a failure.

**Resume skips, it never redoes.** A stage whose units are all recorded, and whose inputs
still hash the same, is skipped. Outputs written by older code still count as done, so use
a fresh run folder after upgrading.

## Tests

    pytest -W error                 # unit tests; network tests run by default
    pytest tests/test_docker.py     # needs the polyphar:dev image
    DOGSITE_BIN=$PWD/tests/fixtures/fake_dogsite2 pytest tests/test_run_e2e.py  # ~3 min

Markers `dogsite`, `docking`, `docker`, `regression` and `pushover` skip unless their tool
or environment is available.
