#!/bin/bash
#
# fast_km + SKiM-GPT droplet provisioning
# Paste into the DigitalOcean "User data" box when creating the droplet,
# or run it by hand on a fresh Ubuntu 24.04 droplet as root.
#
# Companion to docs/FASTKM_DIGITALOCEAN_RUNBOOK.md. Written 2026-12-06.
#
# WHAT IT DOES          mounts the volume, installs Docker, brings fast_km up,
#                       installs skimgpt, and stages the corpus load as a
#                       systemd unit that you start with one command.
# WHAT IT DOES NOT DO   it does not start the 30-50 hour corpus load, and it
#                       does not contain any API key. Both are deliberate.
#
# ---------------------------------------------------------------------------
# NEVER PUT A SECRET IN THIS FILE.
# DigitalOcean user-data is readable by *any* process on the droplet at
# http://169.254.169.254/metadata/v1/user-data, with no credential, and it is
# also visible in the control panel and the API. A key pasted here is a leaked
# key. The script writes an empty, mode-600 .env for you to fill in over ssh.
# ---------------------------------------------------------------------------

set -euo pipefail

###############################################################################
# EDIT THESE TWO LINES BEFORE PASTING
VOLUME_NAME="volume-ams3-1796510589243"              # exactly as named in the DigitalOcean panel
TZ_NAME="Europe/Istanbul"
###############################################################################

MOUNT="/mnt/pubmed"
PROJECT="$MOUNT/fastkm"
SKIMGPT="$MOUNT/skimgpt"
VOL="/dev/disk/by-id/scsi-0DO_Volume_${VOLUME_NAME}"
MARKER="$PROJECT/.provisioned"
LOG="/var/log/fastkm-provision.log"

STATE="/var/lib/fastkm-provision.state"

exec > >(tee -a "$LOG") 2>&1
echo "================================================================"
echo "fast_km provisioning started $(date -Is)"
echo "volume=$VOL  mount=$MOUNT"
echo "================================================================"

step() { echo; echo "---- $* ----"; CURRENT_STEP="$*"; \
         echo "RUNNING  (${CURRENT_STEP})  since $(date -Is)" > "$STATE"; }

# Set the state file and the login banner up front, so they exist even if the
# script dies on its first apt call. This is the only signal you get that
# provisioning is still going: you can ssh in long before it finishes.
CURRENT_STEP="starting"
echo "RUNNING  (starting)  since $(date -Is)" > "$STATE"

cat > /etc/update-motd.d/99-fastkm <<'MOTD'
#!/bin/sh
echo
echo "  fast_km provisioning: $(cat /var/lib/fastkm-provision.state 2>/dev/null || echo unknown)"
echo "  log: /var/log/fastkm-provision.log"
echo
MOTD
chmod +x /etc/update-motd.d/99-fastkm

# EXIT, not ERR: an explicit `exit 1` (the volume-not-found path below, which is
# the likeliest real failure) does NOT fire an ERR trap, and would otherwise
# leave the login banner claiming the run is still going.
on_fail() {
    local rc=$?
    [ "$rc" -eq 0 ] && return 0
    echo "FAILED  (${CURRENT_STEP})  rc=$rc  at $(date -Is)" > "$STATE"
    echo
    echo "!!! provisioning FAILED during: ${CURRENT_STEP} (rc=$rc)"
    echo "!!! full log: $LOG"
    echo "!!! fix and re-run:  bash /var/lib/cloud/instance/user-data.txt"
}
trap on_fail EXIT

# --------------------------------------------------------------------------
step "1. Base system"
# --------------------------------------------------------------------------
timedatectl set-timezone "$TZ_NAME" || true
export DEBIAN_FRONTEND=noninteractive
apt-get update -y
apt-get install -y --no-install-recommends \
    ca-certificates curl git jq python3-venv python3-pip sqlite3 tmux ufw

# A 40-hour corpus load must not be interrupted by an automatic reboot.
cat > /etc/apt/apt.conf.d/99-fastkm-no-reboot <<'EOF'
Unattended-Upgrade::Automatic-Reboot "false";
EOF
echo "automatic reboots disabled for the duration of the load"

# Cheap insurance. The indexer is RAM-frugal by design (one file at a time,
# 30k-doc batches), but an OOM kill 20 hours into a load costs far more than
# 4 GB of root disk.
if [ ! -f /swapfile ]; then
    fallocate -l 4G /swapfile
    chmod 600 /swapfile
    mkswap /swapfile
    swapon /swapfile
    grep -q '^/swapfile' /etc/fstab || echo '/swapfile none swap sw 0 0' >> /etc/fstab
    echo "4G swapfile created"
fi

# --------------------------------------------------------------------------
step "2. Block volume"
# --------------------------------------------------------------------------
echo "waiting for $VOL ..."
for _ in $(seq 1 60); do
    [ -b "$VOL" ] && break
    sleep 5
done

if [ ! -b "$VOL" ]; then
    echo "FATAL: $VOL never appeared after 5 minutes."
    echo "Volumes DigitalOcean actually attached to this droplet:"
    ls -la /dev/disk/by-id/ | grep -i DO_Volume || echo "  (none)"
    echo "Fix VOLUME_NAME at the top of this script and re-run it:"
    echo "  bash /var/lib/cloud/instance/user-data.txt"
    exit 1
fi

# Guard the mkfs. Without this check, re-running the script on a droplet that
# already holds a loaded corpus would silently destroy ~250 GB and 40 hours.
if blkid "$VOL" >/dev/null 2>&1; then
    echo "filesystem already present on $VOL - NOT formatting"
    blkid "$VOL"
else
    echo "no filesystem found - creating ext4"
    mkfs.ext4 -F -L pubmed "$VOL"
fi

mkdir -p "$MOUNT"
mountpoint -q "$MOUNT" || mount -o discard,defaults "$VOL" "$MOUNT"
grep -q "$MOUNT" /etc/fstab || \
    echo "$VOL $MOUNT ext4 defaults,nofail,discard 0 0" >> /etc/fstab
df -h "$MOUNT"

# --------------------------------------------------------------------------
step "3. Docker"
# --------------------------------------------------------------------------
if ! command -v docker >/dev/null 2>&1; then
    curl -fsSL https://get.docker.com | sh
fi
systemctl enable --now docker
docker --version
docker compose version

# --------------------------------------------------------------------------
step "4. fast_km project"
# --------------------------------------------------------------------------
mkdir -p "$PROJECT/_data"
cd "$PROJECT"

cat > docker-compose.yml <<'EOF'
services:
  server:
    image: rmillikin/fast_km:latest
    container_name: fastkm-server
    restart: unless-stopped
    ports:
      # Loopback ONLY. Docker writes its own iptables rules ahead of ufw's
      # chain, so "0.0.0.0:5099" would be open to the internet no matter what
      # ufw says. Reach these through an ssh tunnel instead.
      - "127.0.0.1:5099:5099"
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
EOF

# Never clobber an existing .env - it holds the keys you typed in by hand.
if [ ! -f .env ]; then
cat > .env <<'EOF'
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
EOF
    echo ".env created (blank keys)"
else
    echo ".env already exists - left untouched"
fi
chmod 600 .env

docker compose pull
docker compose up -d

echo "waiting for the API to answer ..."
for _ in $(seq 1 60); do
    if curl -fsS --max-time 3 localhost:5099/health 2>/dev/null | grep -q healthy; then
        echo "fast_km is healthy"
        break
    fi
    sleep 5
done
curl -fsS --max-time 5 localhost:5099/health || echo "WARNING: /health did not answer - check 'docker compose logs'"

# --------------------------------------------------------------------------
step "5. Corpus loader (staged, NOT started)"
# --------------------------------------------------------------------------
# populate_db.py cannot be run as a standalone process: it does
# `from src.global_vars import data_dir, fastapi_port` at IMPORT time, and in a
# fresh process fastapi_port is still 0, so every URL it builds points at
# localhost:0. In the server's own process app.py has already set it. Patch
# the module before importing populate_db.
cat > "$PROJECT/_data/load_corpus.py" <<'EOF'
import sys
sys.path.insert(0, '/app')
import src.global_vars as gvars
gvars.fastapi_port = 5099        # populate_db binds this AT IMPORT TIME
from src.populate_db import populate_db
populate_db()
EOF

# systemd rather than `nohup setsid`: it survives ssh loss and reboots alike,
# and `systemctl status` beats guessing from a stray pid.
cat > /etc/systemd/system/fastkm-load.service <<'EOF'
[Unit]
Description=fast_km PubMed corpus load (one-shot, expect 30-50 h)
Requires=docker.service
After=docker.service network-online.target

[Service]
Type=oneshot
RemainAfterExit=yes
TimeoutStartSec=infinity
WorkingDirectory=/mnt/pubmed/fastkm
ExecStart=/usr/bin/docker exec -w /app fastkm-server python3 -u /app/_data/load_corpus.py
StandardOutput=append:/mnt/pubmed/fastkm/load.log
StandardError=append:/mnt/pubmed/fastkm/load.log

[Install]
WantedBy=multi-user.target
EOF
systemctl daemon-reload
echo "fastkm-load.service installed but NOT started"

cat > /usr/local/bin/fastkm-load <<'EOF'
#!/bin/bash
# Start the corpus load. Returns immediately; the load runs under systemd,
# owned by PID 1 - no tmux, no nohup needed.
set -e
SUB=$(systemctl show -p SubState --value fastkm-load.service 2>/dev/null)
case "$SUB" in
    running|start|start-pre)
        echo "already running. watch it with: fastkm-status"
        exit 0 ;;
    exited)
        # RemainAfterExit=yes keeps a FINISHED load in 'active (exited)'.
        # Re-running is safe and resumes: populate_db asks the local API which
        # origins are already ingested and subtracts them from the list.
        echo "a previous load finished. Re-running resumes from where it stopped."
        systemctl reset-failed fastkm-load.service 2>/dev/null || true
        systemctl stop fastkm-load.service 2>/dev/null || true ;;
esac
systemctl start --no-block fastkm-load.service
echo "corpus load started. Expect 30-50 hours."
echo "  fastkm-status            progress"
echo "  tail -f /mnt/pubmed/fastkm/load.log"
EOF
chmod +x /usr/local/bin/fastkm-load

cat > /usr/local/bin/fastkm-status <<'EOF'
#!/bin/bash
# Progress comes from the API's origins list, not the log: load_corpus.py's
# stdout is block-buffered into load.log, so the log lags badly. The origins
# endpoint is the authoritative count of FULLY ingested files.
# The rate is measured over a TRAILING window from progress.tsv (fed by
# fastkm-sample.timer every 5 min). A since-start average badly overstates it:
# ingest starts near 215 files/h and decays as the corpus db grows.
# populate_db loads the 1334 baseline files AND every daily update file
# (n1335 onward), so the real denominator is baseline + updates. Checked
# 2026-12-06: 1334 baseline + 424 updates (n1335..n1758) = 1758. The update
# count grows by roughly one file per day, so re-check it rather than trusting
# this constant after a long gap:
#   python3 -c "from ftplib import FTP; f=FTP('ftp.ncbi.nlm.nih.gov'); f.login(); f.cwd('pubmed/updatefiles'); print(len([n for n in f.nlst() if n.endswith('.xml.gz')]))"
BASELINE_TOTAL=1758
PROG=/mnt/pubmed/fastkm/progress.tsv

echo "=== provisioning ==="
cat /var/lib/fastkm-provision.state 2>/dev/null || echo "unknown"
echo
echo "=== load service ==="
printf 'state: %s / %s\n' \
    "$(systemctl show -p ActiveState --value fastkm-load.service)" \
    "$(systemctl show -p SubState --value fastkm-load.service)"
echo "started: $(systemctl show -p ExecMainStartTimestamp --value fastkm-load.service)"
echo "sampler: $(systemctl is-active fastkm-sample.timer)"
echo
echo "=== api ==="
curl -fsS --max-time 5 localhost:5099/health 2>/dev/null || echo "not answering"
echo
echo "=== progress ==="
DONE=$(curl -fsS --max-time 20 localhost:5099/api/documents/origins 2>/dev/null \
       | grep -o 'pubmed[0-9n]*\.xml\.gz' | wc -l)
DONE=${DONE:-0}
awk -v d="$DONE" -v t="$BASELINE_TOTAL" 'BEGIN{printf "files ingested: %d / %d  (%.1f%%)\n", d, t, 100*d/t}'
if [ -s "$PROG" ]; then
    awk -v TOTAL="$BASELINE_TOTAL" -f /usr/local/share/fastkm-rate.awk "$PROG"
else
    echo "  (no samples yet)"
fi
# populate_db.py is two phases: the download/ingest loop over 1334 baseline
# files, and THEN a single POST to /api/index that builds _index.db (polled
# every 60 s). The origins count tracks phase 1 only - phase 2 shows up as
# _index.db growing, and it is the larger artifact (190 G vs ~50 G).
if [ "$DONE" -ge "$BASELINE_TOTAL" ]; then
    echo "phase: 2/2  building index (all files ingested; watch _index.db grow)"
else
    if [ "$DONE" -gt 1334 ]; then
        echo "phase: 1/2  ingesting UPDATE files ($((DONE-1334)) of 424; baseline done)"
    else
        echo "phase: 1/2  ingesting BASELINE files ($DONE of 1334)"
    fi
fi
echo
echo "=== disk ==="
df -h /mnt/pubmed | tail -1
echo
echo "=== databases (projected: _corpus.db ~50G, _index.db ~190G) ==="
ls -lh /mnt/pubmed/fastkm/_data/*.db 2>/dev/null || echo "none yet"
echo
echo "=== last 10 log lines (block-buffered; lags) ==="
tail -10 /mnt/pubmed/fastkm/load.log 2>/dev/null || echo "no log yet"
EOF
chmod +x /usr/local/bin/fastkm-status

# A since-start average badly overstates the ingest rate (it starts near
# 215 files/h and decays as the corpus db grows), so sample every 5 min and
# report a trailing window instead.
cat > /usr/local/bin/fastkm-sample <<'EOF'
#!/bin/bash
# Append one progress sample. Driven by fastkm-sample.timer every 5 min.
P=/mnt/pubmed/fastkm/progress.tsv
[ -f "$P" ] || printf 'epoch\tfiles\tcorpus_mb\tindex_mb\n' > "$P"
f=$(curl -fsS --max-time 30 localhost:5099/api/documents/origins 2>/dev/null | grep -o 'pubmed[0-9n]*\.xml\.gz' | wc -l)
c=$(stat -c %s /mnt/pubmed/fastkm/_data/_corpus.db 2>/dev/null || echo 0)
x=$(stat -c %s /mnt/pubmed/fastkm/_data/_index.db 2>/dev/null || echo 0)
printf '%s\t%s\t%s\t%s\n' "$(date +%s)" "${f:-0}" "$((c/1048576))" "$((x/1048576))" >> "$P"
EOF
chmod +x /usr/local/bin/fastkm-sample

mkdir -p /usr/local/share
cat > /usr/local/share/fastkm-rate.awk <<'EOF'
# trailing-rate block for fastkm-status
BEGIN{FS="\t"}
NR>1 && $1+0>0 {t[n]=$1+0; f[n]=$2+0; x[n]=$4+0; n++}
END{
  if(n<2){print "  (not enough samples yet)"; exit}
  last=n-1; i=last; while(i>0 && t[last]-t[i] < 3600) i--;
  dt=(t[last]-t[i])/3600.0; df=f[last]-f[i]; dx=x[last]-x[i];
  if(dt<=0){print "  (window too short)"; exit}
  r=df/dt;
  printf "  trailing %.1f h: %.1f files/h", dt, r;
  if(dx>0) printf ", index +%.0f MB/h", dx/dt;
  printf "\n";
  rem=TOTAL-f[last];
  if(rem>0 && r>0.5) printf "  at that rate: %.1f h left for phase 1 (rate is still DECAYING - treat as a floor)\n", rem/r;
}
EOF

cat > /etc/systemd/system/fastkm-sample.service <<'EOF'
[Unit]
Description=Sample fast_km load progress
[Service]
Type=oneshot
ExecStart=/usr/local/bin/fastkm-sample
EOF

cat > /etc/systemd/system/fastkm-sample.timer <<'EOF'
[Unit]
Description=Sample fast_km load progress every 5 min
[Timer]
OnBootSec=1min
OnUnitActiveSec=5min
AccuracySec=30s
[Install]
WantedBy=timers.target
EOF
systemctl daemon-reload
systemctl enable --now fastkm-sample.timer

# --------------------------------------------------------------------------
step "6. skimgpt"
# --------------------------------------------------------------------------
# Non-fatal: fast_km is the critical half, and KM/SKiM need none of this.
(
    set -e
    if [ ! -d "$SKIMGPT/.git" ]; then
        git clone --depth 1 https://github.com/stewart-lab/skimgpt.git "$SKIMGPT"
    fi
    cd "$SKIMGPT"
    [ -d .venv ] || python3 -m venv .venv
    . .venv/bin/activate
    pip install -q -U pip setuptools wheel
    # torch is imported ONLY by relevance_chtc.py, which runs inside CHTC's GPU
    # container and never on this box. Dropping it saves ~2.5 GB, far more if
    # pip resolves the CUDA wheels.
    grep -v '^torch' requirements.txt > requirements.nogpu.txt
    pip install -q -r requirements.nogpu.txt
    pip install -q --no-build-isolation -e .
    [ -f config.json ] || cp config_template.json config.json
    echo "skimgpt installed at $SKIMGPT (venv: $SKIMGPT/.venv)"
) || echo "WARNING: skimgpt install failed - fast_km is unaffected, retry by hand"

# --------------------------------------------------------------------------
step "7. Firewall"
# --------------------------------------------------------------------------
# Second layer only. The real protection is the 127.0.0.1 binding above,
# because Docker's iptables rules sit ahead of ufw's chain.
ufw --force reset >/dev/null
ufw default deny incoming
ufw default allow outgoing
ufw allow 22/tcp
ufw --force enable
ufw status verbose

# --------------------------------------------------------------------------
trap - EXIT
echo "COMPLETE  $(date -Is)" > "$STATE"
date -Is > "$MARKER"
cat <<EOF

================================================================
PROVISIONING COMPLETE  $(date -Is)
================================================================

Nothing is loaded yet. Three things left, in order:

  1. Put the keys in            nano $PROJECT/.env
                                cd $PROJECT && docker compose up -d

  2. Start the corpus load      fastkm-load
     (30-50 h, unattended)      fastkm-status

  3. When it finishes           sed -i 's|^CRON=.*|CRON="0 0 * * SAT"|' $PROJECT/.env
     turn on weekly updates     cd $PROJECT && docker compose up -d

Reach the API and dashboard from your laptop:
  ssh -N -L 5099:localhost:5099 -L 8501:localhost:8501 root@<droplet-ip>

Full provisioning log: $LOG
================================================================
EOF
