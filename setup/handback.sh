#!/usr/bin/env bash
###############################################################################
# handback.sh — move a project's data between nodes (the only sanctioned way)
# Location: setup/handback.sh
#
# Git carries code, handback.sh carries data, NODE_LEDGER.md records it. A project is active on exactly one
# node, marked by the ABSENCE of a `.mirror` file in its root (a marker: nothing enforces read-only). Runs on
# the sender; the receiver path is the same path relative to $HOME (e.g. ~/work/seq/cnr/<project>).
#
#   handback.sh <project> --to <host>              dry run (default): class summary, receiver state and free
#                                                  space, rsync -n count. Writes nothing (git status runs on a
#                                                  copy of the index).
#   handback.sh <project> --to <host> --execute    HANDBACK.tsv/.md5 with md5 → rsync -a --checksum → md5sum -c
#                                                  on the receiver → sender files unchanged? → sender gets
#                                                  .mirror, receiver's .mirror removed → ledger line
#   handback.sh <project> --manifest-only          write HANDBACK.tsv / .md5 / .files with md5, no network
#   handback.sh --refs --to <host> [--checksum] [SUBPATH ...]
#                                                  report-only diff of $REF_ROOT (or its SUBPATHs) against the
#                                                  receiver's, both directions (rsync -n; --size-only unless
#                                                  --checksum). Copies nothing: references stay box-local.
# Options:  --skip-costly       leave BAMs / bigWigs / matrices / HOMER tags behind (regenerable, slow)
#           --force-receiver    proceed although the receiver's copy exists without `.mirror` (two active copies)
#           <host> = an ssh host (BatchMode), or local:<DIR> to treat DIR as the receiver's $HOME (tests)
#
# Classes in HANDBACK.tsv (path, bytes, md5, class, note), first match wins:
#   excluded  never sent, and left out of the sent manifest (the dry run lists them): .claude/, memory/,
#             work_brain, handoff_plan/, CLAUDE*.md, MEMORY.md, *PLAN* anywhere in the path, "plan" in the
#             name of a text/doc file (.md .txt .doc .docx .pdf .rtf, any case), *handoff* (any case), .env*, .netrc, *.pem, *.key, id_rsa*/id_ed25519*/id_ecdsa*, *credential*,
#             *secret*, *token*.json, rclone.conf, .mirror, HANDBACK.*, .rsync-partial/
#   git       tracked by git: travels by git (push here, fetch there), not by rsync
#   link      symlink: not sent; the receiver re-creates it (e.g. script/link_fastq.sh after raw_seq is there)
#   cheap     trimmed FASTQs, cleandata/, scratch/, tmp/, caches: not sent (regenerable in minutes)
#   costly    BAM/CRAM(+index), bigWig, bedGraph, .npz, .h5/.h5ad/.loom, *.mat.gz, HOMER *.tags.tsv: sent
#   raw       FASTQ files under data/ raw/ rawdata/ oridata/ fastq/: sent
#   result    everything else (tables, peaks, figures not in git, logs): sent
# Refuses when: this copy has `.mirror`; the path is $HOME or one level below it, or holds characters outside
# [A-Za-z0-9._+/-]; a nested git repo or submodule sits inside; tracked files are modified; HEAD is detached;
# the branch is not pushed; an untracked file that would be sent is not gitignored; a file name holds a tab,
# newline or backslash. A repo with no remote travels as HANDBACK.bundle (git bundle --all), md5-checked too.
# Never deletes files: no --delete, so files that exist only on the receiver stay; a file present on both
# sides is replaced by the sender's version. Interrupted transfers keep partial data in .rsync-partial/.
# The receiver's git fetch/checkout is printed, not run.
# Overrides: REF_ROOT LEDGER
###############################################################################
set -uo pipefail
export LC_ALL=C
umask 077

die()  { echo "handback: ERROR: $*" >&2; exit 1; }
say()  { echo "[handback] $*"; }
usage() { sed -n '3,/^####*$/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'; }
SAFE='^[A-Za-z0-9._+/-]+$'

HOST=""; EXECUTE=0; MANIFEST_ONLY=0; SKIP_COSTLY=0; FORCE_RECEIVER=0; REFS=0; CHECKSUM=0; PROJECT=""; SUBS=()
while (( $# )); do
  case "$1" in
    --to) HOST="${2:?--to needs a host}"; shift ;;
    --execute) EXECUTE=1 ;;
    --manifest-only) MANIFEST_ONLY=1 ;;
    --skip-costly) SKIP_COSTLY=1 ;;
    --force-receiver) FORCE_RECEIVER=1 ;;
    --refs) REFS=1 ;;
    --checksum) CHECKSUM=1 ;;
    -h|--help) usage; exit 0 ;;
    -*) die "unknown option $1 (try --help)" ;;
    *) if ((REFS)); then SUBS+=("$1"); elif [[ -z "$PROJECT" ]]; then PROJECT="$1"; else die "one project at a time"; fi ;;
  esac
  shift
done

HOME_REAL="$(readlink -f -- "$HOME")"
LOCAL_HOME=""                                   # set for --to local:<DIR>
if [[ "$HOST" == local:* ]]; then
  LOCAL_HOME="$(readlink -f -- "${HOST#local:}")"; [[ -d "$LOCAL_HOME" ]] || die "no dir ${HOST#local:}"
elif [[ -n "$HOST" && ! "$HOST" =~ ^[A-Za-z0-9._@-]+$ ]]; then die "odd host name: $HOST"; fi
SSH=(ssh -o BatchMode=yes -o ConnectTimeout=20)
rrun() {   # run a shell command in the receiver's home; arguments must be pre-validated against $SAFE
  if [[ -n "$LOCAL_HOME" ]]; then (cd "$LOCAL_HOME" && bash -c "$1"); else "${SSH[@]}" "$HOST" "$1"; fi
}
rpath() {  # rsync address of <rel> on the receiver
  if [[ -n "$LOCAL_HOME" ]]; then printf '%s/%s' "$LOCAL_HOME" "$1"; else printf '%s:%s' "$HOST" "$1"; fi
}
TMP="$(mktemp -d)" || die "mktemp failed"
LOCKF=""
trap 'rm -rf "$TMP"' EXIT          # HANDBACK.lock stays (gitignored): unlinking a held lock opens a race

# ============================== --refs ======================================================================
if ((REFS)); then
  [[ -n "$HOST" ]] || die "--refs needs --to <host>"
  REF_ROOT="$(readlink -f -- "${REF_ROOT:-$HOME/work/ref}")"
  [[ "$REF_ROOT" == "$HOME_REAL/"* ]] || die "REF_ROOT $REF_ROOT is not under \$HOME"
  rref="${REF_ROOT#"$HOME_REAL"/}"; [[ "$rref" =~ $SAFE ]] || die "REF_ROOT path has unsafe characters: $rref"
  (( ${#SUBS[@]} )) || SUBS=(.)
  cmp=(--size-only); ((CHECKSUM)) && cmp=(--checksum)
  say "refs: $REF_ROOT vs $(rpath "$rref") — compare by ${cmp[0]#--} (report only, nothing is copied)"
  rc_all=0
  for sub in "${SUBS[@]}"; do
    sub="${sub%/}"
    [[ "$sub" =~ $SAFE && "$sub" != /* && "/$sub/" != */../* ]] || die "SUBPATH must be relative to REF_ROOT, [A-Za-z0-9._+/-] only: $sub"
    here_has=0; there_has=0
    [[ -e "$REF_ROOT/$sub" ]] && here_has=1
    rrun "test -e $rref/$sub" && there_has=1
    echo "== $sub"
    if (( !here_has && !there_has )); then echo "   absent on both sides"; continue; fi
    if (( here_has && !there_has )); then echo "   only here (receiver lacks it entirely)"; continue; fi
    if (( !here_has && there_has )); then echo "   only on the receiver"; continue; fi
    if [[ -d "$REF_ROOT/$sub" ]]; then
      src_here="$REF_ROOT/$sub/"; src_there="$(rpath "$rref/$sub")/"; dst_there="$(rpath "$rref/$sub")/"; dst_here="$REF_ROOT/$sub/"
    else
      src_here="$REF_ROOT/$sub"; src_there="$(rpath "$rref/$sub")"
      dst_there="$(rpath "$rref/$(dirname "$sub")")/"; dst_here="$(dirname "$REF_ROOT/$sub")/"
    fi
    out1="$(rsync -rlns "${cmp[@]}" --itemize-changes --exclude=.git -e "${SSH[*]}" "$src_here" "$dst_there" 2>&1)" || rc_all=1
    out2="$(rsync -rlns "${cmp[@]}" --itemize-changes --exclude=.git -e "${SSH[*]}" "$src_there" "$dst_here" 2>&1)" || rc_all=1
    a="$(grep -E '^[<>][fL]' <<<"$out1" || true)"; b="$(grep -E '^[<>][fL]' <<<"$out2" || true)"
    new_there="$(grep -E '^[<>][fL]\+' <<<"$a" | sed -E 's/^[^ ]+ //' || true)"
    new_here="$(grep -E '^[<>][fL]\+' <<<"$b" | sed -E 's/^[^ ]+ //' || true)"
    differ="$(grep -Ev '^[<>][fL]\+' <<<"$a" | sed -E 's/^[^ ]+ //' | grep . || true)"
    printf '   only here: %s   only on receiver: %s   differ: %s\n' \
      "$(grep -c . <<<"$new_there")" "$(grep -c . <<<"$new_here")" "$(grep -c . <<<"$differ")"
    [[ -n "$new_there" ]] && sed 's/^/     here only:     /' <<<"$new_there"
    [[ -n "$new_here" ]]  && sed 's/^/     receiver only: /' <<<"$new_here"
    [[ -n "$differ" ]]    && sed 's/^/     differ:        /' <<<"$differ"
    grep -E '^(rsync|ssh):|error' <<<"$out1"$'\n'"$out2" | sed 's/^/   ! /' || true
  done
  exit "$rc_all"
fi

# ============================== project mode ================================================================
[[ -n "$PROJECT" ]] || { usage; exit 2; }
P="$(readlink -f -- "$PROJECT")"; [[ -d "$P" ]] || die "no project dir $PROJECT"
[[ "$P" == "$HOME_REAL/"* ]] || die "$P is not below \$HOME (the receiver path is the same path relative to \$HOME)"
REL="${P#"$HOME_REAL"/}"
[[ "$REL" == */* ]] || die "$REL is too high up: hand back one project, not a top-level tree"
case "$REL/" in work/ref/*|work/raw_seq/*|work/work_brain/*) die "$REL is not a project: refs stay box-local (--refs reports them), raw runs travel as raw_seq/<RUN> (rsync --checksum + md5sum -c), the brain by git" ;; esac
[[ "$REL" =~ $SAFE ]] || die "project path has characters outside [A-Za-z0-9._+/-]: $REL (rename it first)"
(( MANIFEST_ONLY )) || [[ -n "$HOST" ]] || die "--to <host> needed (or --manifest-only)"
(( MANIFEST_ONLY && EXECUTE )) && die "--manifest-only and --execute exclude each other"
[[ -e "$P/.mirror" || -L "$P/.mirror" ]] && die "$REL has .mirror: this copy is a mirror; hand back from the active node ($(head -1 "$P/.mirror" 2>/dev/null))"
cd "$P" || die "cannot cd $P"
WRITE=$(( EXECUTE || MANIFEST_ONLY ))
if (( WRITE )); then
  command -v flock >/dev/null || die "flock not found"
  LOCKF="$P/HANDBACK.lock"; exec 9>"$LOCKF" || die "cannot create $LOCKF"
  flock -n 9 || { LOCKF=""; die "another handback of $REL is running"; }
fi

nested="$(find . \( -name .claude -o -name work_brain \) -prune -o -name .git -prune -printf '%d %P\n' 2>/dev/null \
  | awk '$1 > 1 { sub(/^[0-9]+ /, ""); print }' | head -5)"
[[ -z "$nested" ]] || die "nested git repo(s) or submodule(s) inside — hand them over separately: $(paste -sd';' <<<"$nested")"

# ---- git state ----
GIT=0; BUNDLE=0; SHA="-"; BR="-"; UP=""; declare -A TRACKED=() UNIGNORED=()
if git rev-parse --git-dir >/dev/null 2>&1; then
  GIT=1
  TOP="$(git rev-parse --show-toplevel)"
  SHA="$(git rev-parse -q --verify --short HEAD 2>/dev/null)" || die "repo has no commits yet; commit first"
  BR="$(git rev-parse --abbrev-ref HEAD)"
  [[ "$BR" == HEAD ]] && die "detached HEAD: check out a branch first"
  cp "$(git rev-parse --git-dir)/index" "$TMP/index" 2>/dev/null || die "cannot read the repo's index"
  [[ -z "$(GIT_INDEX_FILE="$TMP/index" git status --porcelain --untracked-files=no -- .)" ]] || die "tracked files modified (git status): commit first"
  while IFS= read -r -d '' f; do TRACKED["$f"]=1; done < <(git ls-files -z -- .)
  while IFS= read -r -d '' f; do UNIGNORED["$f"]=1; done < <(git ls-files -z -o --exclude-standard -- .)
  if [[ -z "$(git remote)" ]]; then
    [[ "$TOP" == "$P" ]] || die "repo at $TOP has no remote and $REL is a subdir of it: hand it over by hand"
    BUNDLE=1
  else
    UP="$(git rev-parse -q --abbrev-ref '@{u}' 2>/dev/null)" || die "branch $BR has no upstream: push it first (git push -u origin $BR)"
    ahead="$(git rev-list --count '@{u}..HEAD')"; (( ahead == 0 )) || die "branch $BR is $ahead commit(s) ahead of $UP: push first"
  fi
fi

# ---- classify (sets CLASS; no subshell per file) ----
classify() {   # $1 = relative path, $2 = type (f|l)
  local p="$1" b="${1##*/}" lp="${1,,}" lb
  lb="${b,,}"
  case "/$p/" in */.claude/*|*/memory/*|*/work_brain/*|*/handoff_plan/*|*/.rsync-partial/*) CLASS=excluded; return ;; esac
  case "$p" in *PLAN*) CLASS=excluded; return ;; esac      # the spec's *PLAN*; over-matches (SPLANCHNIC) are listed
  case "$lp" in *handoff*) CLASS=excluded; return ;; esac
  case "$lb" in claude*.md|memory.md|*plan*.md|*plan*.txt|*plan*.doc|*plan*.docx|*plan*.pdf|*plan*.rtf|.env|.env.*|.netrc|*.pem|*.key|id_rsa*|id_ed25519*|id_ecdsa*|*credential*|*secret*|*token*.json|rclone.conf|.mirror|handback.*)
    CLASS=excluded; return ;; esac
  [[ -n "${TRACKED[$p]:-}" ]] && { CLASS=git; return; }
  [[ "$2" == l ]] && { CLASS=link; return; }
  case "/$p" in */cleandata/*|*/scratch/*|*/tmp/*|*/__pycache__/*|*.pyc) CLASS=cheap; return ;; esac
  case "$b" in *_trimmed.f*q.gz|*_val_[12].f*q.gz|*.tmp) CLASS=cheap; return ;; esac
  case "$b" in *.bam|*.bai|*.cram|*.crai|*.bw|*.bigwig|*.bigWig|*.bedGraph|*.bedgraph|*.bdg|*.npz|*.h5|*.h5ad|*.loom|*.mat.gz|*.tags.tsv)
    CLASS=costly; return ;; esac
  case "$b" in *.fastq.gz|*.fq.gz|*.fastq|*.fq)
    case "/$p" in */data/*|*/raw/*|*/rawdata/*|*/oridata/*|*/fastq/*) CLASS=raw; return ;; esac ;;
  esac
  CLASS=result
}
sends() { case "$1" in raw|result) return 0 ;; costly) (( ! SKIP_COSTLY )) ;; *) return 1 ;; esac; }

# ---- scan ----
declare -A CNT=() BYT=()
: > "$TMP/rows"; : > "$TMP/send0"; : > "$TMP/excluded"; untracked_sent=0; badname=0; n_send=0; b_send=0
while IFS= read -r -d '' typ && IFS= read -r -d '' size && IFS= read -r -d '' path; do
  case "$path" in HANDBACK.*|.mirror) continue ;; esac     # this script's own files
  case "$path" in *$'\t'*|*$'\n'*|*\\*) echo "  bad name: $(printf '%q' "$path")" >&2; badname=1; continue ;; esac
  classify "$path" "$typ"; c="$CLASS"
  note="-"; [[ "$typ" == l ]] && note="-> $(readlink -- "$path")"
  CNT[$c]=$(( ${CNT[$c]:-0} + 1 )); BYT[$c]=$(( ${BYT[$c]:-0} + size ))
  if [[ "$c" == excluded ]]; then printf '%s\n' "$path" >> "$TMP/excluded"; continue; fi
  printf '%s\t%s\t%s\t%s\n' "$path" "$size" "$c" "$note" >> "$TMP/rows"
  if sends "$c"; then
    printf '%s\0' "$path" >> "$TMP/send0"; n_send=$((n_send+1)); b_send=$((b_send+size))
    if [[ -n "${UNIGNORED[$path]:-}" ]]; then
      (( untracked_sent < 5 )) && echo "  untracked, not gitignored: $path" >&2; untracked_sent=$((untracked_sent+1))
    fi
  fi
done < <(find . -name .git -prune -o \( -type f -o -type l \) -printf '%y\0%s\0%P\0')
(( badname )) && die "rename the files above first (tab, newline or backslash in the name)"
(( untracked_sent )) && die "$untracked_sent untracked file(s) that would be sent are not gitignored: commit or ignore them first"

echo "project  $REL  (git: $( ((GIT)) && echo "$BR@$SHA$( ((BUNDLE)) && echo ', no remote -> bundle')" || echo none))"
for c in raw result costly git link cheap excluded; do
  [[ -n "${CNT[$c]:-}" ]] || continue
  printf '  %-9s %6s files %10s   %s\n' "$c" "${CNT[$c]}" "$(numfmt --to=iec "${BYT[$c]}" 2>/dev/null || echo "${BYT[$c]}")" \
    "$(sends "$c" && echo send || echo 'not sent')"
done
if [[ -s "$TMP/excluded" ]]; then   # every path, except .claude/ and work_brain/ trees which are summarised
  echo "  excluded (never sent):"
  grep -Ev '(^|/)(\.claude|work_brain)/' "$TMP/excluded" | sed 's/^/    /'
  grep -Eo '^(.*/)?(\.claude|work_brain)/' "$TMP/excluded" | sort | uniq -c | awk '{printf "    %s (%s files)\n", $2, $1}'
fi
if [[ -n "${CNT[link]:-}" ]]; then
  echo "  links (not sent; re-create on the receiver) by target dir outside the project:"
  awk -F'\t' '$3=="link"{t=$4; sub(/^-> /,"",t); if (t ~ /^\//) { sub(/\/[^\/]*$/,"",t); print t } }' "$TMP/rows" \
    | sort | uniq -c | head -10 | sed 's/^/    /'
fi

# ---- manifest (execute / manifest-only write into the project; the dry run keeps it in $TMP) ----
if (( WRITE )); then MAN=HANDBACK.tsv; MD5=HANDBACK.md5; LIST=HANDBACK.files
  rm -f HANDBACK.tsv HANDBACK.md5 HANDBACK.files HANDBACK.bundle || die "cannot remove old HANDBACK.* files"
else MAN="$TMP/HANDBACK.tsv"; MD5="$TMP/HANDBACK.md5"; LIST="$TMP/HANDBACK.files"; fi

if (( BUNDLE && WRITE )); then
  git bundle create HANDBACK.bundle --all >/dev/null 2>&1 && git bundle verify HANDBACK.bundle >/dev/null 2>&1 \
    || die "git bundle create/verify failed"
  printf '%s\0' HANDBACK.bundle >> "$TMP/send0"; n_send=$((n_send+1)); b_send=$((b_send+$(stat -c %s HANDBACK.bundle)))
fi
echo "  to send: $n_send file(s), $(numfmt --to=iec "$b_send" 2>/dev/null || echo "$b_send B") + manifest"

declare -A SUM=()
if (( WRITE )); then
  xargs -0 -r stat -c '%s|%y|%n' -- < "$TMP/send0" > "$TMP/stat.before" || die "stat failed"
  say "md5 of $n_send file(s) ..."
  xargs -0 -r md5sum -- < "$TMP/send0" > "$TMP/md5" || die "md5sum failed"
  [[ "$(grep -c '' "$TMP/md5")" -eq "$n_send" ]] || die "md5 list has $(grep -c '' "$TMP/md5") lines for $n_send files"
  while IFS= read -r l; do SUM["${l:34}"]="${l:0:32}"; done < "$TMP/md5"
fi
{ printf 'path\tbytes\tmd5\tclass\tnote\n'
  while IFS=$'\t' read -r path size c note; do
    printf '%s\t%s\t%s\t%s\t%s\n' "$path" "$size" "${SUM[$path]:--}" "$c" "$note"
  done < "$TMP/rows"
  if (( BUNDLE && WRITE )); then
    printf '%s\t%s\t%s\t%s\t%s\n' HANDBACK.bundle "$(stat -c %s HANDBACK.bundle)" "${SUM[HANDBACK.bundle]:--}" git "git bundle --all of $BR@$SHA"
  fi
  printf '# excluded (not sent): %s file(s)\n' "${CNT[excluded]:-0}"
} > "$MAN" || die "cannot write $MAN"
if (( WRITE )); then
  { cat "$TMP/md5"; md5sum -- HANDBACK.tsv; } > "$MD5" || die "cannot write $MD5"
  [[ "$(grep -c '' "$MD5")" -eq $((n_send + 1)) ]] || die "$MD5 has the wrong number of lines"
fi
{ tr '\0' '\n' < "$TMP/send0"; if (( WRITE )); then printf 'HANDBACK.tsv\nHANDBACK.md5\n'; fi; } | sed 's#^#./#' > "$LIST" \
  || die "cannot write $LIST"
(( MANIFEST_ONLY )) && { say "manifest written: $P/{HANDBACK.tsv,HANDBACK.md5,HANDBACK.files}"; exit 0; }

# ---- receiver state ----
rstate="$(rrun "if [ -d $REL ]; then if [ -e $REL/.mirror ]; then m=mirror; else m=active; fi; else m=absent; fi; echo HB_STATE \$m \$(df -Pk . | awk 'NR==2{print \$4}')" 2>/dev/null)" \
  || die "cannot reach the receiver ($HOST)"
read -r tag rmode rfree_kb < <(grep '^HB_STATE ' <<<"$rstate" | tail -1)
[[ "${tag:-}" == HB_STATE && "${rmode:-}" =~ ^(absent|mirror|active)$ && "${rfree_kb:-}" =~ ^[0-9]+$ ]] \
  || die "unexpected answer from the receiver: $(head -3 <<<"$rstate")"
echo "receiver $(rpath "$REL"): $rmode; $(numfmt --to=iec $((rfree_kb*1024)) 2>/dev/null || echo "${rfree_kb} kB") free in its home"
if [[ "$rmode" == active ]] && (( ! FORCE_RECEIVER )); then
  die "the receiver's copy has no .mirror, so it is also active: reconcile by hand, or --force-receiver"
fi
(( rfree_kb * 1024 > b_send + b_send / 20 )) || die "receiver free space too small for $b_send bytes (+5%)"

RS=(rsync -a -s --partial-dir=.rsync-partial -e "${SSH[*]}" --files-from="$LIST")
if (( ! EXECUTE )); then
  if [[ "$rmode" == absent ]]; then
    echo "dry run: the receiver has no copy yet; all $n_send file(s) + manifest would be sent"
  else
    out="$("${RS[@]}" -n --itemize-changes ./ "$(rpath "$REL")/" 2>&1)"
    echo "dry run: rsync would send $(grep -cE '^[<>]f' <<<"$out") file(s) (quick check; the transfer itself compares checksums)"
    grep -E '^(rsync|ssh)' <<<"$out" | sed 's/^/  ! /'
  fi
  say "nothing written. Re-run with --execute to transfer, verify, flip .mirror and write the ledger."
  exit 0
fi

# ---- transfer + verify ----
if [[ "$rmode" == absent ]]; then   # placeholder .mirror: a failed first attempt can simply be re-run
  rrun "umask 077; mkdir -p $REL && { [ -e $REL/.mirror ] || echo 'handback in progress from $(hostname)' > $REL/.mirror; }" \
    || die "mkdir on the receiver failed"
fi
say "transfer -> $(rpath "$REL")/"
"${RS[@]}" --checksum ./ "$(rpath "$REL")/" || die "rsync failed; re-run the same command (partial data is kept in .rsync-partial/)"
say "verify on the receiver: md5sum -c HANDBACK.md5"
mine="$(md5sum < "$MD5" | cut -c1-32)"
theirs="$(rrun "cd $REL && md5sum -c --quiet HANDBACK.md5 >&2 && md5sum < HANDBACK.md5 | cut -c1-32")" \
  || die "md5 verification FAILED on the receiver: nothing flipped"
[[ "$(tail -1 <<<"$theirs")" == "$mine" ]] || die "the receiver's HANDBACK.md5 differs from the sender's: nothing flipped"
nver="$(grep -c '' "$MD5")"
say "verified $nver/$nver file(s) on the receiver (incl. the manifest)"
xargs -0 -r stat -c '%s|%y|%n' -- < "$TMP/send0" > "$TMP/stat.after" || die "stat failed"
if ! cmp -s "$TMP/stat.before" "$TMP/stat.after"; then
  diff "$TMP/stat.before" "$TMP/stat.after" | grep '^>' | head -5 | sed 's/^> /  changed: /' >&2
  die "files changed on the sender during the handback: nothing flipped; re-run when the project is quiet"
fi

# ---- flip the editor (sender first) + ledger ----
printf 'mirror since %s; active copy: %s:%s (handback.sh, %s@%s)\n' "$(date -Iseconds)" "${HOST}" "$REL" "$BR" "$SHA" > .mirror \
  && [[ -f .mirror && ! -L .mirror ]] || die "could not write .mirror here: nothing flipped (the receiver still has its .mirror)"
if ! rrun "rm -f $REL/.mirror && [ ! -e $REL/.mirror ]"; then
  echo "handback: ERROR: could not confirm that the receiver's .mirror is gone. If ~/$REL/.mirror is still there on $HOST," >&2
  echo "  both copies are mirrors (safe): remove it by hand. Data were verified; ledger line to add by hand:" >&2
  echo "| $(date '+%F %T') | $REL | $BR@$SHA | $b_send | $(grep -c '' "$MD5") | y | $(hostname) → ${HOST} |"
  exit 1
fi
say "flipped: $(hostname) copy now has .mirror; the receiver's copy is the active one"
LEDGER="${LEDGER:-$HOME/work/work_brain/plan/NODE_LEDGER.md}"
row="| $(date '+%F %T') | $REL | $BR@$SHA | $b_send | $nver | y | $(hostname) → ${HOST} |"
if [[ -d "$(dirname "$LEDGER")" ]] && {
     [[ -e "$LEDGER" ]] || printf '# Node ledger — project handbacks\n\n| when | project | git | bytes | files | verified | direction |\n|---|---|---|---|---|---|---|\n' > "$LEDGER"
   } && echo "$row" >> "$LEDGER"; then
  say "ledger: $LEDGER"
else
  echo "handback: could not write the ledger $LEDGER; add this line by hand:" >&2; echo "$row"; LEDGER_FAILED=1
fi
echo
echo "On the receiver, bring the code over (not run here):"
if (( BUNDLE )); then
  echo "  cd ~/$REL && git init -q && git fetch HANDBACK.bundle '+refs/heads/*:refs/remotes/handback/*' && git checkout -B $BR handback/$BR"
elif (( GIT )); then
  url="$(git config --get "remote.${UP%%/*}.url" | sed -E 's#(://)[^/@]*@#\1#' || true)"
  echo "  repo already there:  cd ~/$REL && git fetch ${UP%%/*} && { git checkout $BR 2>/dev/null || git checkout -b $BR $UP; } && git merge --ff-only $UP"
  if [[ "$TOP" == "$P" ]]; then
    echo "  no repo there yet:   cd ~/$REL && git init -q && git remote add ${UP%%/*} $url && git fetch ${UP%%/*} && git checkout -b $BR $UP"
  elif [[ "$TOP" == "$HOME_REAL/"* ]]; then
    echo "  no repo there yet (run at the repo top, not in the project dir):"
    echo "                       cd ~/${TOP#"$HOME_REAL"/} && git init -q && git remote add ${UP%%/*} $url && git fetch ${UP%%/*} && git checkout -b $BR $UP"
  fi
fi
[[ -n "${CNT[link]:-}" ]] && echo "  then re-create the links (e.g. script/link_fastq.sh) once the raw runs are in ~/work/raw_seq there"
exit "${LEDGER_FAILED:-0}"
