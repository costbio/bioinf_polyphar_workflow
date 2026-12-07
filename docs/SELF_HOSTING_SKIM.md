# Running KinderMiner / SKiM / SKiM-GPT on our own hardware

Assessed 2026-12-05 against the current code, not the papers. Short answer: **KM and SKiM
run entirely on our own machine with no external service at all.** SKiM-GPT runs on our
machine too, except for one step — the relevance filter — which needs a GPU serving a
specific model, and for the LLM scoring call, which is a paid API by design.

## The three repositories and what each actually is

| Repo | What it is | Verified |
|---|---|---|
| `stewart-lab/fast_km` | the whole server: FastAPI + Redis + SQLite + workers + Streamlit dashboard. Serves KM, SKiM **and** hypothesis evaluation (= SKiM-GPT). Pre-built image `rmillikin/fast-km:latest` on Docker Hub. | README + `app.py` |
| `stewart-lab/skimgpt` | the SKiM-GPT client package. Its README reads as CHTC-only ("Must be on Mir-81", CHTC token, Rstewart2 access), but the code imports `skim_and_km_api` **as `fastkm`** and posts to `http://localhost:5099/skim/api/jobs`. It is written to talk to a local fast_km. | `skimgpt/main.py:14`, `skim_and_km_api.py:92` |
| `stewart-lab/SKiM` | the 2020 original. Superseded; ignore. | — |

`fast_km`'s `app.py` serves `/skim/api/jobs` as a deprecated alias of `/api/kinderminer`,
which is exactly the endpoint `skimgpt` posts to. The two halves fit together without
modification.

## What is genuinely self-hostable

**KM and SKiM: everything.** No GPU, no API key, no external call once the corpus is
loaded. This is the part the manuscript's Table 3 needs.

**SKiM-GPT: all but one step.** `src/jobs/hypothesis_eval/job.py` pulls
`stewartlab/skimgpt` with **apptainer** into `_data/images/` and runs it as a child
container on our own machine (`job.py:225-310`) — the README's claim that an HTCondor
cluster is required is out of date. HTCondor is now only the *fallback* when Triton is
unreachable ("Triton-first, CHTC fallback", `job.py:105-111`).

The two things that remain external:

1. **The relevance filter.** A vLLM-backed Triton server, default
   `https://xdddev.chtc.io/triton`, model `porpoise`. Checked 2026-12-05: the endpoint is
   **up and answers unauthenticated** (`/v2/health/ready` → 200; the model config reports
   `"backend":"vllm"`). The model behind it is `lexu14/porpoise1`, a **public** Mistral
   fine-tune on HuggingFace, so we can serve it ourselves with vLLM and point `SERVER_URL`
   at our own host. That needs a GPU.
2. **The scoring LLM.** `MODEL: o3` / `o3-mini` through `OPENAI_API_KEY`. Paid, by design,
   and ours to supply. `skimgpt/cost_estimator.py` prices a run before it starts.

A gate to know about: `job.py:175-180` requires `PUBMED_API_KEY`, `OPENAI_API_KEY`,
`HTCONDOR_TOKEN` **and** `DEEPSEEK_API_KEY` to be non-empty, even on the Triton path. It
only checks for emptiness, so a placeholder satisfies the two we do not have.

## What it costs us

- **PubMed corpus**: the 2026 baseline is 1,334 files, **51.8 GB compressed** (plus 422
  daily update files), fetched from `ftp.ncbi.nlm.nih.gov` by `src/populate_db.py`.
  It parses PMID, publication year, title and abstract text.
- **Index build**: "many hours", per the README. One-off, then incremental via the `CRON`
  setting.
- **Citation counts** (optional, enables the most-cited article ordering SKiM-GPT uses):
  an iCite snapshot from NIH figshare, extracted into `_data/_icite`.

## POSEIDON: fit, and two blockers

Checked 2026-12-05 over ssh.

| | |
|---|---|
| CPU / RAM | 64 cores, 125 GB — ample for KM/SKiM |
| `/media/ilayda/Elements` | 7.3 TB, **5.0 TB free** — ample |
| Docker | 27.5.0, present |
| **`/` (root)** | 439 GB, **7.6 GB free (99 % full)** |
| **GPU** | none (`nvidia-smi` not found) |

1. **Docker's root dir is `/var/lib/docker`, on the full partition.** The images alone will
   not fit. Move the data-root to the Elements disk (`/etc/docker/daemon.json`,
   `{"data-root": "/media/ilayda/Elements/docker"}`, then restart dockerd) before anything
   else, and bind `_data` to the Elements disk too — the apptainer sandbox image is
   written there and uses roughly double a `.sif`.
2. **No GPU**, so the relevance filter cannot be served locally on POSEIDON. Either use
   CHTC's public Triton endpoint, or serve `lexu14/porpoise1` with vLLM wherever we have a
   GPU (the same Colab L4/T4 arrangement the docking used) and point `SERVER_URL` there.

## Recipe

```bash
# on POSEIDON, once
sudo tee /etc/docker/daemon.json <<'EOF'
{"data-root": "/media/ilayda/Elements/docker"}
EOF
sudo systemctl restart docker

mkdir -p /media/ilayda/Elements/fast_km/_data && cd /media/ilayda/Elements/fast_km
# docker-compose.yml: image rmillikin/fast-km:latest + redis, per the fast_km README,
# with ./_data mounted and API_PORT=5099
```

`.env`:

```
API_PORT=5099            # NOT 8000 — skimgpt hardcodes localhost:5099 (skim_and_km_api.py:92)
HIGH=4
MEDIUM=4
LOW=4
PUBMED_API_KEY=<ours>
OPENAI_API_KEY=<ours>    # only needed for SKiM-GPT
HTCONDOR_TOKEN=unused    # non-empty placeholder; the check is emptiness only
DEEPSEEK_API_KEY=unused  # same
SKIMGPT_IMAGE="2.0.7"    # pin a version, never "latest"
CRON="0 0 * * SAT"
```

Then `docker compose up -d`, `python3 src/populate_db.py` (hours), and submit our existing
`skim_a.txt` / `skim_b.txt` / `skim_c.txt` term lists — `skimgpt`'s own config calls them
by exactly those names, so `skim_inputs_v2/` drops straight in.

## Why this is worth doing beyond reliability

The public server gives no corpus version. Self-hosting lets the Methods state the exact
PubMed baseline (`pubmed26n0001`–`n1334`, dated 2026-01-29) and the update files applied,
which makes the SKM step reproducible in a way the web service cannot be. If we go this
way, the KinderMiner positive sets (`km_hcc`, `km_ad`) should be regenerated on the same
corpus so every literature number in the paper comes from one snapshot.

## Measured on POSEIDON, 2026-12-05/06

fast_km is installed and verified at `/home/ilayda/fast_km` (containers `fastkm-server`,
`fastkm-redis`, API on **5099**, dashboard on 8501, both `restart: unless-stopped`). The
smoke test passed end to end: add document -> index -> KinderMiner query -> expected hit.
grinn was never touched; dockerd was never restarted.

**The data-root was NOT moved, and does not need to be.** Two reasons:
`/media/ilayda/Elements` is **NTFS** (`fuseblk`, `/dev/sdd1`), which overlay2 cannot use;
and pruning 92 GB of Docker build cache took `/` from 99 % to 77 % full, which is more
space than the ~2 GB of images fast_km needs. `docker builder prune -af` removed no image,
container or volume, and needed no sudo (membership of the `docker` group is enough).

**`populate_db.py` deletes each `.xml.gz` immediately after ingesting it**, so the 52 GB of
PubMed XML never accumulates -- one ~40 MB file at a time. Only `_corpus.db` and
`_index.db` grow.

### Size, measured in three pilots

| pilot | files | docs | result |
|---|---|---|---|
| 1 | baseline n0001-n0025 (oldest) | 750,000 | corpus 0.467 GB, index 1.479 GB; ingest 7.4 min, index 9.7 min |
| 2 | the 10 newest update files | 189,651 | corpus +0.348 GB = **1,833 B/doc**, 2.9x the old records |
| 3 | n0200/0400/0600/0800/1000/1200/1330 | 210,000 | 187 / 1,520 / 1,530 / 1,679 / 1,924 / 1,999 / 2,023 B/doc |

The per-document cost roughly triples from the oldest files to the modern ones, as
abstracts appear and lengthen. The n0200 outlier is SQLite reusing free pages left by the
preceding index rebuild, not a real dip.

**Index/corpus ratio is stable at 3.17-3.20**, so it extrapolates cleanly.

**Full PubMed (~40M records): ~59 GB corpus + ~190 GB index = ~250 GB.** Load time about
20 hours -- roughly 11 h ingest at ~30 s/file, plus 8-12 h indexing.

### Where it can live

| target | verdict |
|---|---|
| `/` (ext4, 95 GB free) | **too small.** Even deleting all 81 GB of unused images reaches only ~176 GB, and costs the polyphar provenance tags. |
| `/media/ilayda/Elements` (NTFS, 5 TB) | holds the bytes, but it is ntfs-3g over FUSE and this is a 250 GB write-heavy SQLite workload. POSIX advisory locking over FUSE is the known weak point. Not recommended for the databases; fine for staging. |
| `/dev/sde1` -> `/home/frust_data` (ext4, 1.7 TB free) | the only comfortable fit, **but it is another project's disk** (`root:bioinfo`, setgid, mounted 2026-12-01, populated by user `nihan`). Needs that group's agreement. `onur` is already in `bioinfo`; `ilayda` is not. |

### Before the production load

Wipe `_data` and start from empty. The pilots left a deliberately odd corpus -- baseline
files 1-25, seven scattered samples, and the ten newest updates -- and the index is stale
relative to it. A clean load gives a documented snapshot we can cite in Methods.

### Operational notes

- `API_PORT=5099`, not 8000: `skimgpt/skim_and_km_api.py:92` hardcodes `localhost:5099`.
- Our Redis is deliberately unpublished; grinn already owns host 6379.
- Launch long jobs with `nohup setsid ... < /dev/null &`. A plain backgrounded `docker exec`
  dies with the ssh session; `setsid` survived a full network outage mid-pilot.
- POSEIDON reaches the world through a headscale mesh relay (142.93.128.72). When that
  tunnel drops, port 50002 first accepts TCP with no banner, then refuses outright, while
  the relay keeps serving HTTP. The host itself stays up -- uptime was 549 days across the
  2026-12-05 outage.

