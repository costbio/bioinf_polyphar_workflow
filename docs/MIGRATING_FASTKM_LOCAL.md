# Moving the fast_km corpus off DigitalOcean onto local hardware

Written 2026-12-06. Companion to `FASTKM_DIGITALOCEAN_RUNBOOK.md`. The droplet is rented
only to *build* the corpus; serving it costs nothing once the data is on a machine you
already own. After this migration the DO spend stops entirely.

---

## 0. Prerequisites, as a hard gate

Check all four on the **target** machine before starting. A failure on any one of them
wastes a multi-hour transfer.

| requirement | why | check |
|---|---|---|
| **≥ 300 GB genuinely free** | ~50 GB corpus + ~190 GB index, plus slack for updates | see the trap below |
| **A Linux filesystem (ext4/xfs/btrfs)** | SQLite needs real POSIX locking | `df -hT <path>` |
| **≥ 8 GB RAM, 16 GB better** | serving needs less than loading, but page cache is what makes queries fast | `free -g` |
| **Docker + compose plugin** | the whole stack is one compose file | `docker compose version` |

### The two filesystem traps

**NTFS / exFAT / 9p will not work.** That rules out Windows drives mounted in WSL
(`/mnt/c`, `/mnt/d`), external USB drives left as NTFS, and network shares. SQLite's
locking is unreliable on all of them and throughput is terrible. Reformat an external
drive as ext4 if that is the only big disk available.

**WSL reports fictitious free space.** `df` inside WSL shows the *virtual* size of the
ext4 VHDX, not what is really available:

```
/dev/sdd   ext4  1007G  141G  816G  15% /        <- says 816 G free
C:\        9p     932G  875G   58G  94% /mnt/c   <- the REAL ceiling is 58 G
```

The VHDX can only grow into the Windows volume that backs it. **On WSL, the true figure is
whatever `/mnt/c` reports as available**, minus whatever Windows itself needs. Check that
number, not the one on `/`.

## 1. On the droplet: stop cleanly

Never copy SQLite files out from under a running writer.

```bash
systemctl stop fastkm-load.service fastkm-sample.timer
docker exec fastkm-server pkill -f '[l]oad_corpus.py' || true
cd /mnt/pubmed/fastkm && docker compose down -t 60
ls -la _data/ | grep -E 'wal|shm'      # must print NOTHING
sync
```

A leftover `-wal` or `-shm` file means SQLite did not check-point. Bring the stack back up,
let it settle, and stop it again rather than copying a half-written database.

Record the snapshot for Methods while you are here:

```bash
curl -s localhost:5099/api/documents/origins | grep -o 'pubmed[0-9n]*\.xml\.gz' | wc -l
```

## 2. Pull the data down

Run this **from the target machine**, so a dropped connection is resumable from your end.

```bash
mkdir -p /opt/fastkm/_data        # on the ext4 filesystem, NOT /mnt/c
rsync -av --partial --progress --compress-level=3 \
      root@<droplet-ip>:/mnt/pubmed/fastkm/_data/ /opt/fastkm/_data/
rsync -av root@<droplet-ip>:/mnt/pubmed/fastkm/{docker-compose.yml,.env} /opt/fastkm/
```

- `-z/--compress-level=3` matters: SQLite text compresses roughly 3x, so ~240 GB on disk
  moves as ~80 GB on the wire. Level 3 keeps the CPU off the critical path.
- `--partial` resumes a broken transfer instead of restarting the file.
- Expect hours. At 100 Mbit/s, 80 GB is about 2 h; at 20 Mbit/s it is most of a day.
  Run it in `tmux` on the target.

DigitalOcean's included outbound transfer covers this (droplet plans include 1 TB+);
overage, if any, is $0.01/GB, so worst case a couple of dollars.

## 3. Verify before you destroy anything

```bash
cd /opt/fastkm
du -sh _data                       # compare against the droplet
sqlite3 _data/_corpus.db 'PRAGMA quick_check;'   # expect: ok
sqlite3 _data/_index.db  'PRAGMA quick_check;'   # expect: ok
```

`quick_check` on a 190 GB index is slow but it is the only thing standing between you and
a silently truncated copy. Let it finish.

## 4. Start it locally

`docker-compose.yml` needs only its bind mount repointed; everything else carries over.

```yaml
    volumes:
      - /opt/fastkm/_data:/app/_data
```

Then:

```bash
cd /opt/fastkm
sed -i 's|^CRON=.*|CRON=|' .env     # see "weekly updates" below
docker compose up -d
curl -s localhost:5099/health       # {"status":"healthy"}
curl -s localhost:5099/api/documents/origins | grep -o 'pubmed[0-9n]*\.xml\.gz' | wc -l
```

That last count must match what you recorded in step 1.

Ports stay bound to `127.0.0.1` in the compose file. On a machine you sit at, that is
exactly right -- reach the dashboard at `http://localhost:8501` directly.

## 5. Only now: tear down the cloud side

```
DigitalOcean panel -> Droplet -> Destroy
                   -> Volumes  -> Destroy       <-- DO NOT SKIP
```

**Volumes bill while detached.** Destroying the droplet alone leaves the 500 GiB volume
charging $50/month forever. If you want a fallback, take a volume snapshot first
(~$0.06/GiB/month, about $15/month for 250 GB) -- but a verified local copy plus the
ability to rebuild usually makes that unnecessary.

## Weekly updates

`CRON` drives incremental corpus updates. On a workstation that is not always on, a cron
schedule will mostly miss its window. Two sane options:

- **Leave `CRON` blank** and run an update by hand when you need current literature. This
  is also the better choice scientifically: a frozen corpus is what makes the Methods
  snapshot citable, and an unannounced update silently changes your p-values.
- Set it only if the machine genuinely runs 24/7.

Either way, record the baseline range and the highest update file applied
(2026 baseline: `pubmed26n0001`-`n1334`, updates begin at `n1335`).

## What stays external

Nothing, for KM and SKiM. SKiM-GPT still needs an OpenAI key, an NCBI PubMed key, and a
Triton endpoint for the relevance filter -- see section 8 of the DigitalOcean runbook.
