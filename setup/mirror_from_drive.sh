#!/usr/bin/env bash
###############################################################################
# mirror_from_drive.sh — mirror the Drive raw-data backup onto this node
# Location: setup/mirror_from_drive.sh
#
# Copies <REMOTE>/<RUN>/ (a read-only rclone remote, drive.readonly scope) to $DEST/<RUN>/, then verifies every
# file listed in the gdrive_backup registry ($REG/<RUN>.md5) with md5sum -c. Two independent checks: rclone
# compares md5 against Drive during the copy (--checksum), md5sum -c compares the local bytes against the registry.
#
# Per run: skip if logs/mirror_complete.tsv exists; skip (never touch) a run dir that came from Globus
# (logs/download_complete.tsv); copy; verify; on failure re-copy once (rclone re-fetches mismatches) and re-verify;
# a run that still fails is recorded FAIL and the loop moves on. Never deletes anything locally or on Drive.
# Stops if free space on the destination disk drops below MIN_FREE_GB.
#
# Usage:  mirror_from_drive.sh [RUN_ID ...]      (no args = every run on Drive, newest first)
# Stamp:  $DEST/<RUN>/logs/mirror_complete.tsv
# Logs:   $LOGD/{summary.log,<RUN>.rclone.log,<RUN>.md5check.log}; LOGD defaults to logs/drive_mirror next to
#         the real (symlink-resolved) raw_seq dir, so a raw_seq on a local disk keeps its logs on that disk.
# Overrides: RCLONE REMOTE DEST REG LOGD TRANSFERS MIN_FREE_GB
###############################################################################
set -uo pipefail
umask 077
RCLONE="${RCLONE:-$HOME/bin/rclone}"
REMOTE="${REMOTE:-gdrive_ro:raw_seq}"
DEST="${DEST:-$HOME/work/raw_seq}"
REG="${REG:-$HOME/work/_gdrive_backup/md5}"
LOGD="${LOGD:-$(dirname "$(readlink -f "$DEST")")/logs/drive_mirror}"
TRANSFERS="${TRANSFERS:-2}"
MIN_FREE_GB="${MIN_FREE_GB:-1000}"
[[ -d "$DEST" ]] || { echo "mirror_from_drive: destination $DEST does not exist (create it, mode 700)" >&2; exit 1; }
command -v "$RCLONE" >/dev/null || { echo "mirror_from_drive: rclone not found at $RCLONE" >&2; exit 1; }
[[ "$REMOTE" == ?*:* ]] && "$RCLONE" listremotes 2>/dev/null | grep -xF "${REMOTE%%:*}:" >/dev/null \
  || { echo "mirror_from_drive: REMOTE=$REMOTE is not a configured rclone remote (want <name>:<path>)" >&2; exit 1; }
mkdir -p "$LOGD"
SUM="$LOGD/summary.log"
say() { echo "$(date -Iseconds) $*" | tee -a "$SUM"; }

if (( $# > 0 )); then
  runs=( "$@" )
else
  # newest first: sort key = the run's YYMMDD (8-digit 20YYMMDD dates trimmed to 6); non-dated folders (vendor orders) first
  mapfile -t runs < <("$RCLONE" lsf --dirs-only "$REMOTE" | sed 's#/$##' |
    awk '{ k=$0; if (match(k,/^20[0-9]{6}_/)) d=substr(k,3,6); else if (match(k,/^[0-9]{6}_/)) d=substr(k,1,6); else d="999999"; print d"\t"k }' |
    sort -t$'\t' -k1,1r | cut -f2)
fi
(( ${#runs[@]} > 0 )) || { say "ERROR no runs listed on $REMOTE (rclone auth lapsed? try: $RCLONE config reconnect ${REMOTE%%:*}:)"; exit 1; }
say "START mirror of ${#runs[@]} runs -> $DEST (transfers=$TRANSFERS)"

verify() {   # verify <run> -> 0 if every registry entry is present locally with a matching md5
  local run="$1" n_ok n_tot
  [[ -s "$REG/$run.md5" ]] || { echo "no registry md5 list for $run" > "$LOGD/$run.md5check.log"; return 2; }
  ( cd "$DEST/$run" && md5sum -c "$REG/$run.md5" ) > "$LOGD/$run.md5check.log" 2>&1
  n_tot=$(grep -c . "$REG/$run.md5"); n_ok=$(grep -c ': OK$' "$LOGD/$run.md5check.log")
  echo "$n_ok/$n_tot" > "$LOGD/$run.md5count"
  [[ "$n_ok" -eq "$n_tot" ]]
}

copy() {     # copy <run>
  "$RCLONE" copy "$REMOTE/$1" "$DEST/$1" --checksum --transfers "$TRANSFERS" --checkers 4 \
    --retries 5 --low-level-retries 20 --stats 10m --stats-one-line --log-level INFO --log-file "$LOGD/$1.rclone.log"
}

n_ok=0; n_fail=0; n_skip=0
for run in "${runs[@]}"; do
  free_gb=$(df -BG --output=avail "$DEST/" | tail -1 | tr -dc '0-9')
  if (( free_gb < MIN_FREE_GB )); then say "STOP local disk free ${free_gb} GB < ${MIN_FREE_GB} GB"; break; fi
  if [[ -s "$DEST/$run/logs/mirror_complete.tsv" ]]; then n_skip=$((n_skip+1)); continue; fi
  if [[ -s "$DEST/$run/logs/download_complete.tsv" ]]; then say "SKIP $run (Globus-downloaded run dir; not overwritten)"; n_skip=$((n_skip+1)); continue; fi
  mkdir -p "$DEST/$run/logs"
  t0=$(date +%s); say "RUN  $run copy"
  copy "$run"; rc=$?
  if (( rc == 0 )) && verify "$run"; then status=OK
  else
    say "WARN $run first pass: rclone rc=$rc, md5 $(cat "$LOGD/$run.md5count" 2>/dev/null || echo '?') — re-copying once"
    copy "$run"; rc=$?
    if (( rc == 0 )) && verify "$run"; then status=OK; else status=FAIL; fi
  fi
  files=$(find "$DEST/$run" -path "$DEST/$run/logs" -prune -o -type f -print | wc -l)
  bytes=$(find "$DEST/$run" -path "$DEST/$run/logs" -prune -o -type f -printf '%s\n' | awk '{s+=$1} END{print s+0}')
  mins=$(( ($(date +%s) - t0) / 60 ))
  if [[ "$status" == OK ]]; then
    printf 'run\tmirrored_at\tsource\tfiles\tbytes\tmd5_vs_registry\trclone\tminutes\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
      "$run" "$(date -Iseconds)" "$REMOTE/$run" "$files" "$bytes" "$(cat "$LOGD/$run.md5count")" \
      "$("$RCLONE" version | head -1 | awk '{print $2}')" "$mins" > "$DEST/$run/logs/mirror_complete.tsv"
    say "OK   $run files=$files bytes=$bytes md5=$(cat "$LOGD/$run.md5count") ${mins} min"; n_ok=$((n_ok+1))
  else
    say "FAIL $run rclone rc=$rc md5=$(cat "$LOGD/$run.md5count" 2>/dev/null || echo '?') (see $LOGD/$run.*.log)"; n_fail=$((n_fail+1))
  fi
done
say "DONE ok=$n_ok fail=$n_fail skipped=$n_skip"
(( n_fail == 0 ))
