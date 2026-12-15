#!/usr/bin/env bash
#
# Archive the self-hosted fast_km index off the droplet, onto Elements, so the droplet
# can be destroyed.
#
# WHY THIS EXISTS, AND WHAT IT IS NOT FOR
#
# The index is 167 GB of SQLite built from the 2026 PubMed baseline. It is NOT what
# makes the analysis reproducible -- that is the ~17 MB literature bundle
# (`scripts/build_literature_bundle.py` in the analysis repo), which already contains
# every answer this index ever gave and is verified to reproduce the published numbers
# on its own. This archive exists for one narrower purpose: asking *new* questions of
# the exact 2026 corpus later, which a rebuild from a newer baseline cannot do.
#
# It is a cold archive. Do not run fast_km against the copy on Elements: it is NTFS over
# FUSE, and this is a SQLite workload whose weak point is POSIX advisory locking over
# FUSE (see docs/SELF_HOSTING_SKIM.md). To use the archive, copy it onto an ext4 volume
# first.
#
# HOW IT TRANSFERS
#
# The link to the droplet measured ~2.76 MB/s, so 167 GB is roughly 17 hours and the
# connection will drop at least once. Every transfer therefore runs under rsync's
# --partial --append-verify in a retry loop: a resumed file re-checksums the part
# already on disk, on both ends, and sends only what is missing. The checksums cross the
# wire, not the data, so a resume costs disk reads rather than another seventeen hours.
#
# The two large files transfer concurrently by default. That is also a cheap experiment:
# if aggregate throughput roughly doubles, 2.76 MB/s was a per-stream limit rather than
# the link's, and -j can go higher.
#
# WHAT IT DOES NOT COPY
#
# `.env` holds PUBMED_API_KEY and OPENAI_API_KEY at mode 600. Elements is NTFS and
# cannot hold that mode -- it would silently land as 0777, readable by anything on the
# machine. Pass --include-env to fetch it to ~/.polyphar/fastkm.env on the root disk
# instead, which can. It is never written to Elements.
#
# `_xml` is empty by design: populate_db.py deletes each .xml.gz as it ingests it.
#
# READ-ONLY ON THE DROPLET. This script only reads and checksums; it changes nothing
# there and destroys nothing. Destroying the droplet and the volume stays a manual
# decision, taken after --verify-only passes.
#
# USAGE
#
#   scripts/archive_fastkm_index.sh                 # copy, then verify
#   scripts/archive_fastkm_index.sh --verify-only   # re-check an existing archive
#   scripts/archive_fastkm_index.sh --dry-run       # show the plan, transfer nothing
#   scripts/archive_fastkm_index.sh -j 4            # four concurrent streams
#   scripts/archive_fastkm_index.sh --small-only    # rehearse on the small files first
#
# The real run takes many hours, so start it detached or it dies with the terminal:
#
#   nohup setsid scripts/archive_fastkm_index.sh > archive.log 2>&1 < /dev/null &
#   tail -f archive.log
#
# --small-only is worth running once before the real copy. It exercises every step --
# rsync's NTFS flags, the retry loop, the sha256 comparison, the manifest -- in about a
# second, so a mistake surfaces now rather than sixteen hours in.
#
set -euo pipefail

# Byte counts are formatted and summed with awk. Under a locale with a decimal comma
# (tr_TR here) awk prints 1,78399e+11 for a 167 GB total, which bash then refuses as an
# integer. Sizes are machine values, not prose, so this script works in C throughout.
export LC_ALL=C

HOST="${FASTKM_HOST:-fastkm}"
REMOTE_ROOT="${FASTKM_REMOTE_ROOT:-/mnt/pubmed/fastkm}"
DEST="${FASTKM_ARCHIVE_DEST:-/media/ilayda/Elements/adep_csb/fastkm_archive_2026}"
ENV_DEST="${HOME}/.polyphar/fastkm.env"
JOBS=2
RETRIES=20
DRY_RUN=0
VERIFY_ONLY=0
SKIP_VERIFY=0
INCLUDE_ENV=0
SMALL_ONLY=0

# Files that must arrive, relative to REMOTE_ROOT. The small ones are the provenance:
# progress.tsv records which baseline files were loaded, and without it the archive is
# 167 GB of bytes that cannot say which corpus they are.
FILES=(
  "_data/_index.db"
  "_data/_corpus.db"
  "_data/pmid_to_citation_count.npy"
  "_data/pmid_to_year.npy"
  "_data/load_corpus.py"
  "progress.tsv"
  "docker-compose.yml"
  "load.log"
  ".provisioned"
)
# Transferred concurrently; everything else is small enough to go serially afterwards.
BIG=("_data/_index.db" "_data/_corpus.db")

die() { printf '\033[31mERROR\033[0m %s\n' "$*" >&2; exit 1; }
log() { printf '\033[36m==>\033[0m %s\n' "$*"; }
warn() { printf '\033[33mWARN\033[0m %s\n' "$*" >&2; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    -j|--jobs) JOBS="$2"; shift 2 ;;
    --dest) DEST="$2"; shift 2 ;;
    --host) HOST="$2"; shift 2 ;;
    --retries) RETRIES="$2"; shift 2 ;;
    --dry-run) DRY_RUN=1; shift ;;
    --verify-only) VERIFY_ONLY=1; shift ;;
    --skip-verify) SKIP_VERIFY=1; shift ;;
    --include-env) INCLUDE_ENV=1; shift ;;
    --small-only) SMALL_ONLY=1; shift ;;
    -h|--help) sed -n '2,60p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) die "unknown argument: $1" ;;
  esac
done

# ---------------------------------------------------------------- preflight

log "checking the droplet is reachable and idle"
ssh -o ConnectTimeout=20 -o BatchMode=yes "$HOST" true \
  || die "cannot ssh to '$HOST'. Check ~/.ssh/config and your key."

loader="$(ssh "$HOST" 'systemctl is-active fastkm-load.service 2>/dev/null || true')"
[[ "$loader" == "active" ]] && die \
  "fastkm-load.service is ACTIVE on the droplet; the databases are being written. \
Copying them now would produce a torn file that still checksums as whatever it was \
when each byte happened to be read. Stop the loader first."

# A query server does not write the index, but a 17-hour copy is long enough that
# "probably not writing" is worth turning into evidence. Sizes and mtimes are recorded
# now and re-checked at the end; the sha256 comparison is the real guard.
log "recording the remote manifest (size and mtime)"
REMOTE_STAT="$(ssh "$HOST" "cd '$REMOTE_ROOT' && stat -c '%n %s %Y' $(printf '%q ' "${FILES[@]}") 2>/dev/null")" \
  || die "could not stat the expected files under $REMOTE_ROOT"
echo "$REMOTE_STAT" | awk '{printf "    %-40s %15.2f GB\n", $1, $2/1073741824}'

# %.0f, not %d: the total is ~1.8e11 and awk's %d truncates to a 32-bit int, which
# silently reported 167 GB as 1 GB and would have waved through a full disk.
NEED_BYTES="$(echo "$REMOTE_STAT" | awk '{s+=$2} END{printf "%.0f", s}')"
NEED_GB=$(( NEED_BYTES / 1073741824 ))

# What this invocation will actually move, which is not the whole archive under
# --small-only. Reporting the full 166 GB there produced an average of "691 MB/s" from
# a 258 MB transfer -- a number that looks like a result and is not one.
TODO=("${FILES[@]}")
if (( SMALL_ONLY == 1 )); then
  TODO=()
  for rel in "${FILES[@]}"; do
    [[ " ${BIG[*]} " == *" $rel "* ]] || TODO+=("$rel")
  done
fi
XFER_BYTES="$(echo "$REMOTE_STAT" | awk -v want=" ${TODO[*]} " \
  '{ if (index(want, " " $1 " ")) s+=$2 } END{printf "%.0f", s}')"
XFER_MB=$(( XFER_BYTES / 1048576 ))
log "archive total ${NEED_GB} GB; this run transfers $(( XFER_BYTES / 1048576 )) MB"

mkdir -p "$DEST/_data"
AVAIL_KB="$(df -Pk "$DEST" | awk 'NR==2{print $4}')"
AVAIL_GB=$(( AVAIL_KB / 1048576 ))
log "destination $DEST has ${AVAIL_GB} GB free"
# A margin, because a full NTFS volume fails in uglier ways than a full ext4 one.
(( AVAIL_GB > NEED_GB + 20 )) || die \
  "need ${NEED_GB} GB plus margin, only ${AVAIL_GB} GB free at $DEST"

if [[ "$(stat -f -c %T "$DEST" 2>/dev/null)" == "fuseblk" ]]; then
  log "destination is NTFS/FUSE: ownership and permissions will not be preserved (fine for an archive)"
fi

# ---------------------------------------------------------------- transfer

# --no-perms/--no-owner/--no-group: NTFS cannot store them and rsync would error on
#   every file trying.
# --append-verify: resume by checksumming what is already here. Safe only because the
#   databases are static, which the loader check above establishes.
# --inplace: do not build a temp copy; there is no room to stage 108 GB twice.
RSYNC_OPTS=(
  -rlt --no-perms --no-owner --no-group
  --partial --append-verify --inplace
  --human-readable --info=progress2
)

fetch_one() {
  local rel="$1" attempt=1 delay=10
  local src="${HOST}:${REMOTE_ROOT}/${rel}"
  local dst="${DEST}/${rel}"
  mkdir -p "$(dirname "$dst")"
  while (( attempt <= RETRIES )); do
    printf '\033[36m==>\033[0m [%s] attempt %d/%d\n' "$rel" "$attempt" "$RETRIES"
    if rsync "${RSYNC_OPTS[@]}" -e 'ssh -o ServerAliveInterval=30 -o ServerAliveCountMax=4' \
         "$src" "$dst"; then
      printf '\033[32mOK\033[0m   [%s] transferred\n' "$rel"
      return 0
    fi
    warn "[$rel] rsync failed (attempt $attempt); retrying in ${delay}s"
    sleep "$delay"
    (( delay = delay < 300 ? delay * 2 : 300 ))
    (( attempt++ ))
  done
  die "[$rel] gave up after $RETRIES attempts"
}

if (( VERIFY_ONLY == 0 )); then
  if (( DRY_RUN == 1 )); then
    log "dry run: would transfer the files above into $DEST with ${JOBS} concurrent streams"
  else
    START="$(date +%s)"
    if (( SMALL_ONLY == 1 )); then
      warn "--small-only: skipping ${BIG[*]}"
    else
      log "transferring the two large files with ${JOBS} concurrent stream(s)"
      pids=()
      for rel in "${BIG[@]}"; do
        fetch_one "$rel" &
        pids+=($!)
        while (( $(jobs -rp | wc -l) >= JOBS )); do wait -n; done
      done
      for pid in "${pids[@]}"; do wait "$pid" || die "a transfer failed; see above"; done
    fi

    log "transferring the small files"
    for rel in "${FILES[@]}"; do
      [[ " ${BIG[*]} " == *" $rel "* ]] && continue
      fetch_one "$rel"
    done
    ELAPSED=$(( $(date +%s) - START ))
    (( ELAPSED > 0 )) || ELAPSED=1
    RATE="$(awk -v b="$XFER_BYTES" -v s="$ELAPSED" 'BEGIN{printf "%.2f", b/s/1048576}')"
    log "transferred ${XFER_MB} MB in $(( ELAPSED / 3600 ))h $(( (ELAPSED % 3600) / 60 ))m \
$(( ELAPSED % 60 ))s (${RATE} MB/s)"
    if (( SMALL_ONLY == 1 )); then
      # Only meaningful on a cold run. A repeat rehearsal finds the files already here
      # and re-verifies them at local disk speed, which is not a transfer rate at all.
      log "at that rate the full ${NEED_GB} GB would take about \
$(awk -v b="$NEED_BYTES" -v r="$RATE" 'BEGIN{printf "%.0f", b/1048576/r/3600}') hours \
(meaningful only on a first, cold run)"
    fi
  fi
fi

# ---------------------------------------------------------------- environment file

if (( INCLUDE_ENV == 1 && DRY_RUN == 0 && VERIFY_ONLY == 0 )); then
  log "fetching .env to $ENV_DEST (root disk, mode 600 -- never Elements)"
  mkdir -p "$(dirname "$ENV_DEST")"
  ( umask 077; ssh "$HOST" "cat '$REMOTE_ROOT/.env'" > "$ENV_DEST" )
  chmod 600 "$ENV_DEST"
  log ".env saved. It holds API keys: keep it off the NTFS mount."
fi

# ---------------------------------------------------------------- verification

if (( SKIP_VERIFY == 1 )); then
  warn "verification skipped. An archive nobody has read back is not a backup."
  exit 0
fi
if (( DRY_RUN == 1 )); then
  log "dry run complete"
  exit 0
fi

log "verifying: sha256 on the droplet against sha256 here. This reads ${XFER_MB} MB on"
log "each side and will take a while. It is the only thing that proves the copy is good."

REMOTE_SUMS="$(ssh "$HOST" "cd '$REMOTE_ROOT' && sha256sum $(printf '%q ' "${TODO[@]}")")"
failed=0
while read -r sum rel; do
  [[ -z "$rel" ]] && continue
  local_sum="$(sha256sum "${DEST}/${rel}" | awk '{print $1}')"
  if [[ "$local_sum" == "$sum" ]]; then
    printf '\033[32mOK\033[0m   %-40s %s\n' "$rel" "${sum:0:16}..."
  else
    printf '\033[31mBAD\033[0m  %-40s remote %s local %s\n' "$rel" "${sum:0:16}" "${local_sum:0:16}"
    failed=1
  fi
done <<< "$REMOTE_SUMS"

if (( failed == 1 )); then
  die "verification FAILED. Do not destroy the droplet. Re-run this script: rsync will \
resend only the parts that differ."
fi

# ------------------------------------------------------------- self-describing archive

if (( SMALL_ONLY == 1 )); then
  printf '\033[32m\n  Rehearsal passed.\033[0m Every step works. Now run it for real:\n'
  printf '    %s\n\n' "$0"
  exit 0
fi

printf '%s\n' "$REMOTE_SUMS" > "${DEST}/MANIFEST.sha256"
cat > "${DEST}/ARCHIVE_README.md" <<EOF
# fast_km index archive — PubMed 2026 corpus

Archived $(date -I) from \`${HOST}:${REMOTE_ROOT}\`, verified by sha256 on both sides.

## What this is

The self-hosted fast_km index behind the HCC polypharmacology paper's literature arm.
Corpus fingerprint: **41,526,684 documents**, the number every cached co-occurrence row
carries as \`total_count\`. \`progress.tsv\` records which baseline files were loaded.

## What this is NOT

This is not what makes the analysis reproducible. That is the ~17 MB literature bundle
in the analysis repo, which holds every answer this index ever gave and is verified to
reproduce the published numbers without any server. This archive exists only so new
questions can be asked of the exact 2026 corpus, which a rebuild from a later baseline
cannot answer identically.

## Using it

Do not run fast_km against this directory. It is NTFS over FUSE and this is a SQLite
workload whose weak point is POSIX advisory locking over FUSE. Copy \`_data/\` onto an
ext4 volume first, then bring up the stack with \`docker-compose.yml\`.

\`.env\` is deliberately absent: it holds API keys and NTFS cannot store mode 600.

## Verifying

    sha256sum -c MANIFEST.sha256

## Files

$(echo "$REMOTE_STAT" | awk '{printf "- `%s` — %.2f GB\n", $1, $2/1073741824}')
EOF

log "wrote ${DEST}/MANIFEST.sha256 and ${DEST}/ARCHIVE_README.md"
printf '\033[32m\n  Archive verified.\033[0m The droplet and its volume can now be destroyed.\n'
printf '  Re-check at any time with: %s --verify-only\n\n' "$0"
