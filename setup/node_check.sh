#!/usr/bin/env bash
###############################################################################
# node_check.sh — read-only health check of an analysis node
# Location: setup/node_check.sh
#
# One line per check: OK / WARN / FAIL / SKIP / INFO, then a summary. Exit status: 1 on any FAIL, 3 when the
# worst is a WARN (a gap that is not urgent: uncommitted work, unregistered run, idle endpoint), 0 when all
# OK; 2 on a usage error. SKIP and INFO do not count. Changes nothing: no git fetch, no chmod, no writes outside a temp dir
# (git status runs on a copy of each repo's index, so no index.lock is taken). Every fix is printed.
#
#   envs      REQUIRED_ENVS built under $CONDA_ROOT/envs (FAIL if not); other env/*.yml listed as on demand;
#             check_env_drift.sh --quiet shown as INFO (advisory: its mtime heuristic also fires on a node
#             that built its envs from the yml after the yml was written)
#   refs      per GENOMES: genome FASTA + .fai, bowtie2 index (bowtie2-inspect -s answers)
#   gh        gh auth status
#   rclone    each RCLONE_REMOTES entry lists (FAIL = token lapsed, remote or rclone missing)
#   globus    Globus Connect Personal stopped, or running with a transfer (WARN if running idle or if an
#             active crontab line starts it at boot — download_igm_fastq_globus.sh starts it when needed)
#   spine     each SPINE repo: dirty / unpushed (WARN), behind origin's default branch (WARN; ls-remote,
#             no fetch)
#   space     free space on the filesystems of $WORK and $RAW
#   raw_seq   every run in the gdrive_backup registry ($REG/<RUN>.md5) present in $RAW with every listed
#             file; a local run missing from the registry must carry logs/drive_upload_complete.tsv; with
#             the Drive remote reachable, every run folder on $MIRROR_REMOTE present locally
#   groupw    no group-writable files (any group) under GW_DIRS (conda keeps package modes and ignores umask, so every
#             env install/update can re-add them; fix: chmod -R g-w <dir>)
#   disks     PERC controller error counters per drive (needs passwordless sudo; else SKIP with the command):
#             FAIL on media errors / predictive failures, WARN when a drive's other-error count exceeds its
#             baseline: SSD_OTHER_ERR_BASELINE="/c0/e32/s0=6 /c0/e32/s1=0" (per drive) or "6" (every drive)
#
# Usage:  node_check.sh [--quick]      --quick skips network calls and the slow file scans
# An empty list override disables its check, e.g. RCLONE_REMOTES= node_check.sh
# Overrides: WORK CONDA_ROOT ENV_DIR REQUIRED_ENVS REF_ROOT GENOMES RAW REG RCLONE RCLONE_REMOTES MIRROR_REMOTE
#            GCP_HOME SPINE MIN_WORK_FREE_GB MIN_RAW_FREE_GB GW_DIRS PERCCLI SSD_OTHER_ERR_BASELINE
###############################################################################
set -uo pipefail
export LC_ALL=C

WORK="${WORK:-$HOME/work}"
CONDA_ROOT="${CONDA_ROOT:-$HOME/miniforge3}"
ENV_DIR="${ENV_DIR:-$WORK/scripts/env}"
REQUIRED_ENVS="${REQUIRED_ENVS-bio rna sc globus contam}"
REF_ROOT="${REF_ROOT:-$WORK/ref}"
GENOMES="${GENOMES-hg38}"
RAW="${RAW:-$WORK/raw_seq}"
REG="${REG:-$WORK/_gdrive_backup/md5}"
RCLONE="${RCLONE:-$HOME/bin/rclone}"
RCLONE_REMOTES="${RCLONE_REMOTES-gdrive_ro:raw_seq gdrive_up:raw_seq}"
MIRROR_REMOTE="${MIRROR_REMOTE-gdrive_ro:raw_seq}"
GCP_HOME="${GCP_HOME:-$HOME/globusconnectpersonal}"
SPINE="${SPINE-$WORK/scripts $WORK/work_brain $WORK/_gdrive_backup}"
MIN_WORK_FREE_GB="${MIN_WORK_FREE_GB:-500}"
MIN_RAW_FREE_GB="${MIN_RAW_FREE_GB:-1000}"
GW_DIRS="${GW_DIRS-$CONDA_ROOT $REF_ROOT $HOME/.vscode-server $HOME/.mamba}"
PERCCLI="${PERCCLI:-/opt/MegaRAID/perccli/perccli64}"
SSD_OTHER_ERR_BASELINE="${SSD_OTHER_ERR_BASELINE:-}"   # "<drive>=<n> ..." or "<n>": WARN when a drive's Other Error Count exceeds it
SETUP_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"

QUICK=0
for a in "$@"; do
  case "$a" in
    --quick)  QUICK=1 ;;
    -h|--help) sed -n '3,/^####*$/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "node_check: unknown option $a (try --help)" >&2; exit 2 ;;
  esac
done

n_ok=0; n_warn=0; n_fail=0; n_skip=0
line() { printf '%-5s %-8s %s\n' "$1" "$2" "$3"; }
ok()   { line OK   "$1" "$2"; n_ok=$((n_ok+1)); }
warn() { line WARN "$1" "$2"; n_warn=$((n_warn+1)); }
fail() { line FAIL "$1" "$2"; n_fail=$((n_fail+1)); }
skip() { line SKIP "$1" "$2"; n_skip=$((n_skip+1)); }
info() { line INFO "$1" "$2"; }
free_gb() { df -BG --output=avail "$1/" 2>/dev/null | tail -1 | tr -dc '0-9'; }
used_pct() { df --output=pcent "$1/" 2>/dev/null | tail -1 | tr -dc '0-9'; }
TMPD="$(mktemp -d)" || { echo "node_check: mktemp failed" >&2; exit 2; }
trap 'rm -rf "$TMPD"' EXIT

echo "node_check $(hostname) $(date '+%F %T')$( ((QUICK)) && echo ' (--quick)')"

# ---- envs ---------------------------------------------------------------------
for env in $REQUIRED_ENVS; do
  if [[ -d "$CONDA_ROOT/envs/$env/conda-meta" ]]; then
    [[ -f "$ENV_DIR/$env.yml" ]] && ok envs "$env built" || warn envs "$env built but has no tracked spec $ENV_DIR/$env.yml"
  else
    fail envs "$env not built: mamba env create -f $ENV_DIR/$env.yml"
  fi
done
ondemand=""
for yml in "$ENV_DIR"/*.yml; do
  [[ -e "$yml" ]] || continue
  env="$(basename "$yml" .yml)"
  [[ " $REQUIRED_ENVS " == *" $env "* || -d "$CONDA_ROOT/envs/$env/conda-meta" ]] || ondemand+=" $env"
done
[[ -n "$ondemand" ]] && info envs "not built (on demand):$ondemand"
if [[ -x "$SETUP_DIR/check_env_drift.sh" ]]; then
  drift="$(ENV_DIR="$ENV_DIR" CONDA_ENVS="$CONDA_ROOT/envs" "$SETUP_DIR/check_env_drift.sh" --quiet 2>&1)"
  if [[ -n "$drift" ]]; then
    info envs "check_env_drift.sh: $(grep -c '' <<<"$drift") note(s) (advisory):"
    sed 's/^/                 /' <<<"$drift"
  else
    info envs "check_env_drift.sh: no drift"
  fi
fi

# ---- refs ---------------------------------------------------------------------
inspect="$CONDA_ROOT/envs/bio/bin/bowtie2-inspect"
for g in $GENOMES; do
  fa="$REF_ROOT/genome/$g/$g.fa"
  if [[ -s "$fa" && -s "$fa.fai" ]]; then ok refs "$g FASTA + .fai ($(grep -c '' "$fa.fai") sequences)"
  elif [[ -s "$fa" ]]; then warn refs "$g FASTA without .fai: samtools faidx $fa"
  else fail refs "$g FASTA missing: $fa"; fi
  idx=""
  for p in "$REF_ROOT/align/bowtie2/${g}_noalt/$g" "$REF_ROOT/align/bowtie2/$g/$g"; do
    [[ -s "$p.1.bt2" || -s "$p.1.bt2l" ]] && { idx="$p"; break; }
  done
  if [[ -z "$idx" ]]; then fail refs "$g bowtie2 index missing under $REF_ROOT/align/bowtie2/{${g}_noalt,$g}/"
  elif [[ ! -x "$inspect" ]]; then skip refs "$g bowtie2 index ${idx#"$REF_ROOT"/} present; bowtie2-inspect not in bio"
  else
    ns=$(timeout 300 "$inspect" -s "$idx" 2>/dev/null | grep -c '^Sequence-')
    (( ns > 0 )) && ok refs "$g bowtie2 index ${idx#"$REF_ROOT"/} ($ns sequences)" \
                 || fail refs "$g bowtie2 index ${idx#"$REF_ROOT"/} unreadable (bowtie2-inspect -s gave no sequences)"
  fi
done

# ---- gh -----------------------------------------------------------------------
GH="$(command -v gh || true)"; [[ -z "$GH" && -x "$CONDA_ROOT/bin/gh" ]] && GH="$CONDA_ROOT/bin/gh"
if [[ -z "$GH" ]]; then fail gh "gh not found (PATH or $CONDA_ROOT/bin)"
elif ((QUICK)); then skip gh "auth status (network; --quick)"
elif timeout 60 "$GH" auth status >/dev/null 2>&1; then ok gh "logged in"
else fail gh "not logged in or unreachable: gh auth login --hostname github.com --git-protocol https"; fi

# ---- rclone -------------------------------------------------------------------
drive_runs=""
if [[ -z "$RCLONE_REMOTES" ]]; then skip rclone "no remotes to check (RCLONE_REMOTES empty)"
elif [[ ! -x "$RCLONE" ]]; then fail rclone "no rclone at $RCLONE (remotes expected: $RCLONE_REMOTES)"
elif ((QUICK)); then skip rclone "remote listing (network; --quick)"
else
  for r in $RCLONE_REMOTES; do
    if out="$(timeout 120 "$RCLONE" lsf --dirs-only --max-depth 1 "$r" 2>/dev/null)"; then
      ok rclone "$r reachable ($(grep -c . <<<"$out") folders)"
      [[ "$r" == "$MIRROR_REMOTE" ]] && drive_runs="$(sed 's#/$##' <<<"$out")"
    else
      fail rclone "$r unreachable (token lapsed? $RCLONE config reconnect ${r%%:*}:)"
    fi
  done
fi

# ---- globus -------------------------------------------------------------------
gcp="$GCP_HOME/globusconnectpersonal"
if [[ ! -x "$gcp" ]]; then skip globus "Globus Connect Personal not installed at $GCP_HOME"
else
  if st="$(timeout 20 "$gcp" -status 2>/dev/null)"; then
    if grep -Eq '^Transfer Status:[[:space:]]+active' <<<"$st"; then ok globus "running, transfer active"
    else warn globus "running with no transfer: $gcp -stop (download_igm_fastq_globus.sh starts it when needed)"; fi
  else
    ok globus "stopped (download_igm_fastq_globus.sh starts it when needed)"
  fi
  if crontab -l 2>/dev/null | grep -v '^[[:space:]]*#' | grep -q 'start_gcp'; then
    warn globus "an active crontab line starts the endpoint at boot (crontab -l | grep start_gcp)"
  fi
fi

# ---- spine --------------------------------------------------------------------
[[ -n "$SPINE" ]] && ! command -v git >/dev/null && { fail spine "git not found"; SPINE=""; }
for repo in $SPINE; do
  name="${repo#"$WORK"/}"
  if ! gd="$(git -C "$repo" rev-parse --git-dir 2>/dev/null)"; then warn spine "$name: not a git repo here"; continue; fi
  if ! git -C "$repo" rev-parse -q --verify HEAD >/dev/null 2>&1; then warn spine "$name: no commits yet"; continue; fi
  br="$(git -C "$repo" rev-parse --abbrev-ref HEAD)"
  [[ "$gd" == /* ]] || gd="$repo/$gd"
  idx="$TMPD/index.$RANDOM"   # git status refreshes this copy, not the repo's own index (no index.lock there)
  if ! cp "$gd/index" "$idx" 2>/dev/null; then warn spine "$name [$br]: no readable .git/index, state unknown"; continue; fi
  dirty="$(GIT_INDEX_FILE="$idx" git -C "$repo" status --porcelain 2>/dev/null | grep -c '')"
  ahead=""
  if git -C "$repo" rev-parse --abbrev-ref '@{u}' >/dev/null 2>&1; then
    ahead="$(git -C "$repo" rev-list --count '@{u}..HEAD')"
  fi
  defref="$(git -C "$repo" symbolic-ref -q --short refs/remotes/origin/HEAD || echo origin/master)"
  def="${defref#origin/}"
  if ((QUICK)); then rsha="$(git -C "$repo" rev-parse -q --verify "$defref^{commit}" || true)"
  else rsha="$(timeout 60 git -C "$repo" ls-remote origin "refs/heads/$def" 2>/dev/null | cut -f1)"; fi
  if [[ -z "$rsha" ]]; then behind="origin/$def unknown"
  elif ! git -C "$repo" cat-file -e "$rsha^{commit}" 2>/dev/null; then behind="origin/$def has commits not fetched yet"
  else
    nb="$(git -C "$repo" rev-list --count "HEAD..$rsha")"
    (( nb == 0 )) && behind="" || behind="behind origin/$def by $nb"
  fi
  msg="$name [$br]"
  notes=""
  (( dirty > 0 )) && notes+=" $dirty uncommitted;"
  [[ -n "$ahead" && "$ahead" != 0 ]] && notes+=" $ahead unpushed;"
  [[ -z "$ahead" ]] && notes+=" no upstream;"
  [[ -n "$behind" ]] && notes+=" $behind;"
  [[ -n "$notes" ]] && warn spine "$msg${notes%;}" || ok spine "$msg clean, pushed, up to date with origin/$def"
done

# ---- space --------------------------------------------------------------------
fw="$(free_gb "$WORK")"
if [[ -z "$fw" ]]; then fail space "cannot read free space of $WORK"
elif (( fw < MIN_WORK_FREE_GB )); then fail space "$WORK: ${fw} GB free < ${MIN_WORK_FREE_GB} GB ($(used_pct "$WORK")% used)"
else ok space "$WORK: ${fw} GB free ($(used_pct "$WORK")% used)"; fi
if [[ -d "$RAW" ]]; then
  fr="$(free_gb "$RAW")"
  if [[ -z "$fr" ]]; then fail space "cannot read free space of $RAW"
  elif (( fr < MIN_RAW_FREE_GB )); then fail space "$RAW: ${fr} GB free < ${MIN_RAW_FREE_GB} GB ($(used_pct "$RAW")% used)"
  else ok space "$RAW -> $(readlink -f "$RAW"): ${fr} GB free ($(used_pct "$RAW")% used)"; fi
fi

# ---- raw_seq ------------------------------------------------------------------
if [[ ! -d "$RAW" ]]; then skip raw_seq "no $RAW"
elif [[ ! -d "$REG" ]]; then skip raw_seq "no registry at $REG"
else
  n_reg=0; n_full=0; n_mirror=0; n_globus=0; gaps=()
  for m in "$REG"/*.md5; do
    [[ -e "$m" ]] || continue
    run="$(basename "$m" .md5)"; n_reg=$((n_reg+1))
    if [[ ! -d "$RAW/$run" ]]; then gaps+=("$run: missing"); continue; fi
    miss=0; tot=0
    while read -r _ p; do
      [[ -n "$p" ]] || continue
      tot=$((tot+1)); [[ -e "$RAW/$run/${p#\*}" ]] || miss=$((miss+1))
    done < "$m"
    if (( miss > 0 )); then gaps+=("$run: $miss/$tot registry files absent"); else n_full=$((n_full+1)); fi
    [[ -s "$RAW/$run/logs/mirror_complete.tsv" ]] && n_mirror=$((n_mirror+1))
    [[ -s "$RAW/$run/logs/download_complete.tsv" ]] && n_globus=$((n_globus+1))
  done
  if (( ${#gaps[@]} > 0 )); then
    fail raw_seq "$n_full/$n_reg registry runs complete in $RAW; gaps:"
    printf '                 %s\n' "${gaps[@]:0:10}"; (( ${#gaps[@]} > 10 )) && echo "                 ... $(( ${#gaps[@]} - 10 )) more"
  else
    ok raw_seq "$n_full/$n_reg registry runs complete in $RAW (stamps: $n_mirror mirror_complete, $n_globus download_complete)"
  fi
  for d in "$RAW"/*/; do
    [[ -d "$d" ]] || continue
    run="$(basename "$d")"
    [[ -e "$REG/$run.md5" ]] && continue
    if [[ -s "$d/logs/drive_upload_complete.tsv" ]]; then
      warn raw_seq "$run: FASTQs on Drive (drive_upload_complete.tsv) but no registry entry yet (registry steps pending)"
    else
      fail raw_seq "$run: not in the registry and no drive_upload_complete.tsv — no verified off-site copy"
    fi
  done
  if [[ -n "$MIRROR_REMOTE" && " $RCLONE_REMOTES " != *" $MIRROR_REMOTE "* ]] && (( ! QUICK )); then
    skip raw_seq "Drive coverage not checked: MIRROR_REMOTE $MIRROR_REMOTE is not in RCLONE_REMOTES"
  fi
  if [[ -n "$drive_runs" ]]; then
    notlocal="$(while read -r r; do [[ -n "$r" && ! -d "$RAW/$r" ]] && echo "$r"; done <<<"$drive_runs")"
    if [[ -n "$notlocal" ]]; then
      fail raw_seq "$(grep -c '' <<<"$notlocal") run folder(s) on $MIRROR_REMOTE not in $RAW: $(head -5 <<<"$notlocal" | tr '\n' ' ')(mirror_from_drive.sh)"
    else
      ok raw_seq "every run folder on $MIRROR_REMOTE ($(grep -c . <<<"$drive_runs")) is present in $RAW"
    fi
  fi
fi

# ---- groupw -------------------------------------------------------------------
if ((QUICK)); then skip groupw "group-writable scan (slow on NFS; --quick)"
else
  for d in $GW_DIRS; do
    [[ -d "$d" ]] || continue
    t0=$SECONDS
    n=$(find "$d" -xdev ! -type l -perm -g=w -print 2>/dev/null | grep -c '')
    if (( n > 0 )); then
      fail groupw "$d: $n group-writable item(s), e.g. $(find "$d" -xdev ! -type l -perm -g=w -print -quit 2>/dev/null) — chmod -R g-w $d"
    else
      ok groupw "$d: none group-writable ($((SECONDS-t0)) s)"
    fi
  done
fi

# ---- disks -------------------------------------------------------------------
if [[ ! -x "$PERCCLI" ]]; then skip disks "no PERC CLI at $PERCCLI"
elif ! sudo -n true 2>/dev/null; then
  skip disks "needs sudo: sudo $PERCCLI /call/eall/sall show all | grep -E '^Drive /c|Error Count|Predictive Failure'"
else
  # one line per drive: <drive> <media> <other> <predictive>; a drive's section starts at its "Drive /cX/eY/sZ" header
  per="$(sudo -n "$PERCCLI" /call/eall/sall show all 2>/dev/null | awk '
    /^Drive \/c[0-9]+\/e[0-9]+\/s[0-9]+/ { d=$2 }
    /Media Error Count/       { split($0,a,"="); m[d]=a[2]+0; seen[d]=1 }
    /Other Error Count/       { split($0,a,"="); o[d]=a[2]+0; seen[d]=1 }
    /Predictive Failure Count/{ split($0,a,"="); p[d]=a[2]+0; seen[d]=1 }
    END { for (k in seen) print k, m[k]+0, o[k]+0, p[k]+0 }' | sort)"
  read -ra BASES <<<"$SSD_OTHER_ERR_BASELINE"
  bad="$(printf '%s\n' ${BASES[@]+"${BASES[@]}"} | grep -Ev '^(/c[0-9]+/e[0-9]+/s[0-9]+=)?[0-9]+$' | grep . || true)"
  [[ -n "$bad" ]] && warn disks "SSD_OTHER_ERR_BASELINE: ignoring invalid token(s): $(paste -sd' ' <<<"$bad")"
  BASES=( $(printf '%s\n' ${BASES[@]+"${BASES[@]}"} | grep -E '^(/c[0-9]+/e[0-9]+/s[0-9]+=)?[0-9]+$' || true) )
  if [[ -z "$per" ]]; then warn disks "perccli returned no error counters"
  else
    while read -r drv media other pred; do
      msg="$drv: media errors $media, other errors $other, predictive failures $pred"
      base=""; any=""    # a "<drive>=<n>" pair beats a bare "<n>", whatever the order
      for kv in ${BASES[@]+"${BASES[@]}"}; do
        if [[ "$kv" == "$drv="* ]]; then base="${kv#*=}"; elif [[ "$kv" != *=* ]]; then any="$kv"; fi
      done
      [[ -n "$base" ]] || base="$any"
      if (( media > 0 || pred > 0 )); then fail disks "$msg"
      elif [[ -n "$base" ]] && (( other > base )); then
        warn disks "$msg (> baseline $base: check cable/backplane)"
      elif [[ -z "$base" ]] && (( other > 0 )); then ok disks "$msg (non-media; no baseline set for this drive in SSD_OTHER_ERR_BASELINE)"
      else ok disks "$msg"; fi
    done <<<"$per"
  fi
fi

echo "node_check: $n_ok OK, $n_warn WARN, $n_fail FAIL, $n_skip SKIP"
(( n_fail > 0 )) && exit 1
(( n_warn > 0 )) && exit 3
exit 0
