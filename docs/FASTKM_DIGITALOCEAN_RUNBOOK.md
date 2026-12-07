# Standing up fast_km on a DigitalOcean droplet + volume

Written 2026-12-06. The setup is already proven on POSEIDON (`docs/SELF_HOSTING_SKIM.md`);
this retargets it to a rented droplet so the literature-mining half of the pipeline stops
depending on POSEIDON, its tunnel, or skim.morgridge.org.

Everything below is copy-paste once the droplet exists. Read **Security** before exposing
anything.

**Shortcut: `deploy/fastkm-droplet-init.sh` does sections 2-8 automatically.** Edit the two
variables at its top, paste it into DigitalOcean's *User data* box at droplet creation, and
it mounts the volume, installs Docker, brings fast_km up, installs skimgpt, and leaves the
corpus load staged behind a single `fastkm-load` command. It deliberately holds **no API
key** -- DigitalOcean user-data is readable without credentials from
`169.254.169.254/metadata/v1/user-data` by any process on the droplet, so a key pasted
there is a leaked key. Read the sections below anyway: they explain *why* each step is
shaped the way it is, which the script only summarises in comments.

---

## 1. What to create in the DigitalOcean panel

- **Droplet**: Ubuntu 24.04 LTS, Basic, **16 GB RAM**. Do not go lower.

  **Measured 2026-12-06, correcting an earlier claim in this file that the loader is
  RAM-frugal and has "no OOM cliff". It is not, and it does.** `populate_db` holds roughly
  three copies of each file's 30,000 documents at once -- the parsed objects, the
  `to_dict()` list, and the JSON request body -- plus growing `pmid_to_year` /
  `pmid_to_citation_count` numpy arrays. Observed resident set: **4.0 GB at file ~900,
  5.0 GB at file ~1000**, and still climbing, because later baseline files are ~48 MB
  compressed against ~20 MB for the early ones.

  On a 4 GB droplet this does not merely run slowly. Ingest decayed from 207 to 28 files/h
  as the box went to swap (680 GB swapped out cumulatively, 37% IO stall), and at file 900
  the kernel OOM-killed the loader outright. Resizing to 16 GB restored full throughput
  (~4,100 MB/h, identical to the opening rate) with swap untouched at zero.

  Roughly $96/month, but see **Teardown** -- the droplet is only rented for the build.
- **Volume**: **500 GiB**, same region as the droplet, $0.10/GiB/month = **$50/month**.
  250 GB is the measured load today; the rest is headroom for weekly updates (~+13 GB/yr)
  and the optional iCite citation data.
- **NOT the relay droplet.** The box at 142.93.128.72 carries the reverse tunnel to
  POSEIDON. A 30-50 hour CPU-and-IO-heavy build on it risks reproducing the 2026-12-05
  outage, and if the tunnel drops mid-build you lose sight of the build.

Total ≈ **$74-98/month**, for the two or three months of the revision.

## 2. Format and mount the volume

DigitalOcean shows the exact device path on the volume's page. It is always of the form
`/dev/disk/by-id/scsi-0DO_Volume_<volume-name>`.

```bash
VOL=/dev/disk/by-id/scsi-0DO_Volume_pubmed      # substitute your volume name
mkfs.ext4 -F "$VOL"
mkdir -p /mnt/pubmed
mount -o discard,defaults "$VOL" /mnt/pubmed
echo "$VOL /mnt/pubmed ext4 defaults,nofail,discard 0 0" >> /etc/fstab
df -h /mnt/pubmed          # expect ~492G available
```

`nofail` keeps the droplet bootable if the volume ever detaches; `discard` enables TRIM.

**Put the whole project on the volume.** If the volume is not mounted, the project
directory simply is not there and compose fails loudly -- rather than silently filling the
droplet's small root disk.

## 3. Docker

```bash
curl -fsSL https://get.docker.com | sh
systemctl enable --now docker
```

## 4. The fast_km project

```bash
mkdir -p /mnt/pubmed/fastkm/_data
cd /mnt/pubmed/fastkm
```

`docker-compose.yml`:

```yaml
services:
  server:
    image: rmillikin/fast_km:latest
    container_name: fastkm-server
    restart: unless-stopped
    ports:
      - "127.0.0.1:5099:5099"   # loopback ONLY - see Security
      - "127.0.0.1:8501:8501"
    volumes:
      - ./_data:/app/_data
    env_file:
      - .env
    environment:
      - REDIS=fastkm-redis:6379
    depends_on:
      - redis
    networks:
      - fastkm-network

  redis:
    image: redis:7-alpine
    container_name: fastkm-redis
    restart: unless-stopped
    networks:
      - fastkm-network

networks:
  fastkm-network:
```

`.env` (`chmod 600`):

```
# ---------------------------------------------------------------------------
# Fill the two keys in over ssh. Do NOT put them in cloud-init user-data.
# After editing:  cd /mnt/pubmed/fastkm && docker compose up -d
#
# Every comment here is on its own line, deliberately. Compose's env_file
# parser does not reliably strip a trailing "# ..." from a value, so an inline
# comment can end up *inside* the variable - which would turn a blank CRON into
# a garbage cron expression and a blank key into a non-empty one.
# ---------------------------------------------------------------------------

# NOT 8000: skimgpt/skim_and_km_api.py:92 hardcodes localhost:5099
API_PORT=5099
HIGH=4
MEDIUM=4
LOW=4
TIMEZONE="Europe/Istanbul"

# NCBI E-utilities; raises the rate limit, free from an NCBI account
PUBMED_API_KEY=
# SKiM-GPT scoring only
OPENAI_API_KEY=

# Non-empty placeholders; hypothesis_eval checks emptiness only
HTCONDOR_TOKEN=unused
DEEPSEEK_API_KEY=unused

# Deliberately blank. src/auth/functions.py compares only the password, and
# skimgpt's APIClient hardcodes ("username", "password") with no way to
# override it - so a real value here breaks SKiM-GPT and buys nothing that the
# loopback binding has not already bought. Secure this at the network layer.
PASSWORD=

SKIMGPT_IMAGE="2.0.7"

# Blank until the first load finishes, then "0 0 * * SAT"
CRON=
```

Start and verify:

```bash
docker compose up -d
curl -s localhost:5099/health          # {"status":"healthy"}
```

## 5. Load the corpus

`populate_db.py` cannot simply be executed as a standalone process: it does
`from src.global_vars import data_dir, fastapi_port` **at import time**, and in a fresh
process `fastapi_port` is still `0`, so every URL it builds points at `localhost:0`. In
the server's own process `app.py` has already set it. Patch it before the import:

```bash
cat > /mnt/pubmed/fastkm/_data/load_corpus.py <<'PY'
import sys
sys.path.insert(0, '/app')
import src.global_vars as gvars
gvars.fastapi_port = 5099        # populate_db binds this AT IMPORT TIME
from src.populate_db import populate_db
populate_db()
PY

cd /mnt/pubmed/fastkm
nohup setsid docker exec -w /app fastkm-server \
    python3 /app/_data/load_corpus.py > load.log 2>&1 < /dev/null &
```

`nohup setsid ... < /dev/null &` matters. A plain backgrounded `docker exec` dies with the
ssh session; `setsid` survived a complete network outage mid-pilot on POSEIDON.

**Expect 30-50 hours.** Measured on POSEIDON (64 cores, local SSD) the full load projects
to ~20 h; a DigitalOcean volume is network-attached SSD and fast_km runs
`PRAGMA synchronous=FULL`, so every commit waits on an fsync across the network. It is
unattended either way.

Watch it:

```bash
tail -f load.log
df -h /mnt/pubmed
ls -la /mnt/pubmed/fastkm/_data/*.db
```

Expected end state: `_corpus.db` ≈ 59 GB, `_index.db` ≈ 190 GB.

## 6. After the load

```bash
# weekly update, keeps the corpus current
sed -i 's|^CRON=.*|CRON="0 0 * * SAT"|' .env
docker compose up -d
```

**Record the snapshot for Methods.** This is the reproducibility advantage the public
server cannot give us: note the baseline range (`pubmed26n0001`-`n1334`, dated 2026-01-29)
and the highest update file applied. Then regenerate the `km_hcc` / `km_ad` positive sets
on this corpus, so every literature number in the manuscript comes from one snapshot.

## 7. Using it

The ports are bound to loopback, so reach them through an ssh tunnel from wherever you are
running the analysis:

```bash
ssh -N -L 5099:localhost:5099 -L 8501:localhost:8501 root@<droplet-ip>
```

Then `http://localhost:5099` and the dashboard at `http://localhost:8501` behave exactly as
they would locally, and our `skim_a/b/c.txt` lists in `skim_inputs_v2/` drop straight into
skimgpt's config -- it calls them by exactly those names.

## 8. SKiM-GPT on the same droplet

SKiM-GPT is a **second install**, not something fast_km hands you once a key is present.
Verified against `stewart-lab/skimgpt` @ `main`, 2026-12-06.

**Two routes; take the simple one.** fast_km has a `hypothesis_eval` job type that
launches skimgpt as an *apptainer* sibling container (`src/jobs/hypothesis_eval/job.py`),
which means apptainer on the host and a privileged container. Skip it. Install skimgpt
directly on the droplet instead: `skimgpt/skim_and_km_api.py:92` hardcodes

```python
api_url = "http://localhost:5099/skim/api/jobs"
```

which is exactly where our fast_km listens, so it finds the local server with no edit and
no network exposure.

### Install

```bash
sudo apt-get install -y python3-venv git
git clone https://github.com/stewart-lab/skimgpt.git /mnt/pubmed/skimgpt
cd /mnt/pubmed/skimgpt
python3 -m venv .venv && . .venv/bin/activate

# torch is imported ONLY by relevance_chtc.py, which runs inside CHTC's GPU
# container and never on this box. Dropping it saves ~2.5 GB, far more if pip
# resolves the CUDA wheels.
grep -v '^torch' requirements.txt > requirements.nogpu.txt
pip install -r requirements.nogpu.txt
pip install --no-build-isolation -e .

cp config_template.json config.json
```

### Keys -- two, not one

```bash
export OPENAI_API_KEY=...      # the scoring model
export PUBMED_API_KEY=...      # NCBI E-utilities; free from an NCBI account
```

Keep both in a mode-600 env file, not in shell history. The README also lists a "CHTC auth
token" and "Rstewart2 access"; those belong to the HTCondor fallback below, not the normal
path, and the "Must be on Mir-81" note at the top of the README is their lab's own
assumption, not a dependency.

### config.json changes we need

`config_template.json` ships:

| key | default | ours |
|---|---|---|
| `JOB_TYPE` | `""` | `skim_with_gpt` |
| `JOB_SPECIFIC_SETTINGS.skim_with_gpt.{A,B,C}_TERMS_FILE` | `../input_lists/exercise3/…` | our `09_skim/<drug_set>/skim_{a,b,c}.txt` |
| `GLOBAL_SETTINGS.MODEL` | `o3` | consider `o3-mini` -- see below |
| `GLOBAL_SETTINGS.iterations` | `3` | three independent scoring passes per triplet |
| `censor_year_upper` | **2024** | **raise it** -- the default silently censors the last two years of literature |
| `ab_fet_threshold` / `bc_fet_threshold` | `0.1` / `0.5` | these, not p<0.05, are what actually gate what reaches the LLM |

### The GPU question, concretely

`main.py:233 run_relevance_filtering` calls `relevance_triton.run_relevance_analysis`,
which hits `relevance_filter.SERVER_URL` (`https://xdddev.chtc.io/triton`, model
`porpoise` = `lexu14/porpoise1`). Only when *every* streaming request fails does it raise
`TritonBatchFailureError` and fall back to `_run_chtc_fallback`, which submits an HTCondor
GPU job at `cm.chtc.wisc.edu` and needs `HTCONDOR_TOKEN`. We have no such token, and
without one it raises a clear error instead of hanging.

So: **no GPU at all while the public Triton endpoint is up** (checked 2026-12-05: 200 at
`/v2/health/ready`, unauthenticated, backend vLLM). If it goes down, the fix is not CHTC --
it is to serve `lexu14/porpoise1` ourselves (Mistral-7B fine-tune, 7.6 GB of safetensors in
2 shards, fits one 24 GB L4/A10 under vLLM at `max_model_len=4000`) and repoint
`SERVER_URL`. Rent that by the hour only for the run: our shortlists collapse to tens-to-
low-hundreds of triplets once SKM's thresholds and the three-target rule apply, so it is
1-3 GPU-hours, not a standing cost.

Note also that the relevance filter is the *last* step. The SerialKinderMiner rerun that
Table 3 depends on finishes before any of this and needs neither a GPU nor an OpenAI key.

### Watch the OpenAI bill, not the GPU

`MODEL: o3` x `iterations: 3` x (`TOP_N_ARTICLES_MOST_CITED: 50` + `TOP_N_ARTICLES_MOST_RECENT: 50`
narrowed to `POST_N: 5` after relevance filtering) is where the money goes. `main.py` runs
`KMCostEstimator`/`SkimCostEstimator` before the job starts -- read that number before
committing. `o3-mini` (fast_km's own default for `hypothesis_eval`) or fewer iterations are
the two levers.

## Security

- **Docker bypasses ufw.** Publishing `-p 5099:5099` on a public droplet opens it to the
  internet *regardless* of any ufw rule, because Docker writes its own iptables entries
  ahead of ufw's chain. The compose above binds to `127.0.0.1` instead, which closes that
  hole at the source. Add a DigitalOcean cloud firewall allowing only port 22 as a second
  layer.
- **`PASSWORD` is deliberately blank, and that is not an oversight.** fast_km's routes sit
  behind HTTP Basic, but `src/auth/functions.py` compares only the password, and
  `skimgpt`'s `APIClient.__init__` hardcodes `username="username", password="password"`.
  `hypothesis_eval` spawns skimgpt as a child container that calls back into the API, and
  passes it no credentials -- so setting a real `PASSWORD` breaks SKiM-GPT while adding
  nothing that the loopback binding does not already give. Secure it at the network layer,
  not with this knob. If the server ever needs to be genuinely public, patch skimgpt's
  APIClient to read the password from the environment and set `PASSWORD` then.
- Keep `.env` at mode 600; it will hold the OpenAI key.

## Teardown

Snapshot the volume ($0.06/GiB/month) if the corpus should outlive the droplet, then
destroy the droplet. **Volumes bill while detached**, so delete the volume too once the
snapshot exists or the work is finished.

## Still external, after all this

- **KM and SKiM: nothing.** Fully self-contained once the corpus is loaded.
- **SKiM-GPT**: an OpenAI key *and* an NCBI PubMed key for the scoring step, plus a Triton
  endpoint serving `lexu14/porpoise1` for the relevance filter -- CHTC's public one
  (checked 2026-12-05: up and unauthenticated) or our own hourly vLLM instance. No GPU is
  needed on this droplet in either case. See section 8.
