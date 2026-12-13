# Self-hosting KinderMiner / SKiM / SKiM-GPT

Assessed 2026-12-05 against the code, not the papers.

**KinderMiner and SKiM run entirely on your own machine** once the corpus is loaded — no
GPU, no API key, no external call. SKiM-GPT runs locally too, except for two steps: the
relevance filter (a vLLM-served model, needs a GPU) and the scoring LLM (a paid API, by
design).

[`stewart-lab/fast_km`](https://github.com/stewart-lab/fast_km) is the whole server
(FastAPI + Redis + SQLite + workers), image `rmillikin/fast-km:latest`.
[`stewart-lab/skimgpt`](https://github.com/stewart-lab/skimgpt) is the client; its README
reads as cluster-only, but the code posts to `http://localhost:5099/skim/api/jobs` and is
written to talk to a local fast_km. HTCondor is only the fallback when the relevance
server is unreachable.

## Setup

    mkdir -p /srv/fast_km/_data && cd /srv/fast_km
    # docker-compose.yml: rmillikin/fast-km:latest + redis, per the fast_km README,
    # with ./_data mounted and API_PORT=5099

`.env`:

    API_PORT=5099            # NOT 8000 — skimgpt hardcodes localhost:5099
    HIGH=4
    MEDIUM=4
    LOW=4
    PUBMED_API_KEY=<yours>
    OPENAI_API_KEY=<yours>   # only for SKiM-GPT
    HTCONDOR_TOKEN=unused    # non-empty placeholder; the gate checks emptiness only
    DEEPSEEK_API_KEY=unused  # same
    SKIMGPT_IMAGE="2.0.7"    # pin a version, never "latest"
    CRON="0 0 * * SAT"

Then `docker compose up -d` and `python3 src/populate_db.py`, which takes hours. Submit the
`skim_a.txt` / `skim_b.txt` / `skim_c.txt` term lists — skimgpt's config expects exactly
those names, so `skim_inputs_v2/` drops straight in.

For the relevance filter, serve `lexu14/porpoise1` (a public Mistral fine-tune) with vLLM
on a GPU host and point `SERVER_URL` at it, or use CHTC's public Triton endpoint.

## Sizing

`populate_db.py` deletes each `.xml.gz` right after ingesting it, so the 52 GB of PubMed
XML never accumulates — one ~40 MB file at a time. Only `_corpus.db` and `_index.db` grow,
at a stable index/corpus ratio of 3.17–3.20.

**Full PubMed (~40M records): ~59 GB corpus + ~190 GB index ≈ 250 GB**, about 20 hours to
load (~11 h ingest, 8–12 h indexing). Per-document cost roughly triples from the oldest
baseline files to modern ones as abstracts appear and lengthen.

Put the databases on a **large ext4 volume**. An NTFS/FUSE mount holds the bytes but this
is a write-heavy SQLite workload and POSIX advisory locking over FUSE is its known weak
point — fine for staging, not for the databases. Note that overlay2 cannot use NTFS at
all, so Docker's data-root cannot go there either; pruning build cache
(`docker builder prune -af`, no sudo needed) usually frees more than the ~2 GB of images
fast_km needs.

## Operational notes

- Leave Redis unpublished if another service already owns host port 6379.
- Launch long jobs with `nohup setsid ... < /dev/null &`. A plain backgrounded
  `docker exec` dies with the ssh session.
- Reached through a mesh-VPN relay, a dropped tunnel looks like a dead service: the
  forwarded port first accepts TCP with no banner, then refuses outright, while the relay
  keeps serving HTTP. Check the tunnel before the container.
- Wipe `_data` before a production load, so the corpus is a documented snapshot you can
  cite. Self-hosting is what lets Methods state the exact PubMed baseline and update files
  — the public server reports no corpus version.
