#!/usr/bin/env bash
###############################################################################
# push_run_to_drive.sh — off-site copy of one Globus-downloaded run's FASTQs on Drive
# Location: setup/push_run_to_drive.sh
#
# Uploads $RAW/<RUN>/*.fastq.gz to <REMOTE>/<RUN>/ and verifies Drive's own md5 against IGM's md5sum.txt:
# every local FASTQ must be on Drive with IGM's md5, and nothing extra. FASTQs only — the gdrive_backup
# registry steps (manifest, md5 record, README, samples.tsv, md5sum.txt) stay with the node that keeps the
# registry; its upload later finds these files already present (same name + md5) and adds only the
# generated files. Use a remote with the drive.file scope (it sees only files rclone created). rclone copy
# never deletes. Two attempts; the second re-copies anything missing or different. Only FASTQs at the top
# of the run dir are sent and verified (nested ones are neither).
#
# Usage:  push_run_to_drive.sh <RUN_ID>
# Needs:  $RAW/<RUN>/logs/download_complete.tsv (the Globus download was verified) and $RAW/<RUN>/md5sum.txt
# Stamp:  $RAW/<RUN>/logs/drive_upload_complete.tsv
# Logs:   $LOGD/{summary.log,<RUN>.rclone.log,<RUN>.{drive,igm}.md5}; LOGD defaults to logs/drive_upload next to
#         the real (symlink-resolved) raw_seq dir.
# Overrides: RC REMOTE RAW LOGD
###############################################################################
set -uo pipefail
export LC_ALL=C
RUN="${1:?usage: push_run_to_drive.sh <RUN_ID>}"
RC="${RC:-$HOME/bin/rclone}"
REMOTE="${REMOTE:-gdrive_up:raw_seq}"
RAW="${RAW:-$HOME/work/raw_seq}"
SRC="${RAW}/${RUN}"
DST="${REMOTE}/${RUN}"
[[ -d "$SRC" ]] || { echo "push_run_to_drive: no run dir $SRC" >&2; exit 2; }
command -v "$RC" >/dev/null || { echo "push_run_to_drive: rclone not found at $RC" >&2; exit 2; }
[[ "$REMOTE" == ?*:* ]] && "$RC" listremotes 2>/dev/null | grep -xF "${REMOTE%%:*}:" >/dev/null \
  || { echo "push_run_to_drive: REMOTE=$REMOTE is not a configured rclone remote (want <name>:<path>)" >&2; exit 2; }
LOGD="${LOGD:-$(dirname "$(readlink -f "$RAW")")/logs/drive_upload}"
mkdir -p "$LOGD"
SUM="$LOGD/summary.log"
say(){ echo "$(date -Iseconds) $*" | tee -a "$SUM"; }

[[ -s "$SRC/logs/download_complete.tsv" ]] || { say "ABORT $RUN: no download_complete.tsv (download not verified)"; exit 2; }
[[ -s "$SRC/md5sum.txt" ]] || { say "ABORT $RUN: no IGM md5sum.txt"; exit 2; }
n_local=$(find "$SRC" -maxdepth 1 -name '*.fastq.gz' | wc -l)
say "START $RUN: $n_local FASTQs -> $DST"

verify() {
  "$RC" md5sum "$DST" --max-depth 1 --include '*.fastq.gz' 2>>"$LOGD/$RUN.rclone.log" | sort -k2 > "$LOGD/$RUN.drive.md5"
  awk '$2 ~ /\.fastq\.gz$/' "$SRC/md5sum.txt" | sed -E 's#  .*/#  #' | sort -k2 > "$LOGD/$RUN.igm.md5"
  # every local FASTQ must be on Drive with IGM's md5, nothing extra
  ls "$SRC" | grep -E '\.fastq\.gz$' | sort > "$LOGD/$RUN.local.list"
  join -1 2 -2 2 "$LOGD/$RUN.igm.md5" "$LOGD/$RUN.drive.md5" | awk '$2==$3' | cut -d' ' -f1 | sort > "$LOGD/$RUN.ok.list"
  ok=$(comm -12 "$LOGD/$RUN.local.list" "$LOGD/$RUN.ok.list" | wc -l)
  extra=$(cut -d' ' -f3- "$LOGD/$RUN.drive.md5" | sed 's/^ *//' | sort | comm -23 - "$LOGD/$RUN.local.list" | wc -l)
  echo "$ok $extra"
}

for attempt in 1 2; do
  "$RC" copy "$SRC/" "$DST/" --include '/*.fastq.gz' --checksum --transfers 4 --checkers 8 \
     --drive-chunk-size 64M --retries 5 --low-level-retries 20 --stats 10m --stats-one-line \
     --log-level INFO --log-file "$LOGD/$RUN.rclone.log"
  rc=$?
  read -r ok extra < <(verify)
  say "attempt $attempt: rclone exit $rc; Drive md5 == IGM for $ok/$n_local; extra on Drive $extra"
  if [[ "$ok" -eq "$n_local" && "$extra" -eq 0 ]]; then
    printf 'run\tuploaded_at\tn_fastq\tbytes\tmd5_vs_igm\tremote\n%s\t%s\t%s\t%s\tok:%s/%s\t%s\n' \
      "$RUN" "$(date -Iseconds)" "$n_local" "$(du -cb "$SRC"/*.fastq.gz | tail -1 | cut -f1)" "$ok" "$n_local" "$DST" \
      > "$SRC/logs/drive_upload_complete.tsv"
    say "DONE $RUN: $ok/$n_local verified on Drive; stamp $SRC/logs/drive_upload_complete.tsv"
    exit 0
  fi
done
say "FAIL $RUN: Drive md5 == IGM for $ok/$n_local after 2 attempts (see $LOGD/$RUN.*)"
exit 1
