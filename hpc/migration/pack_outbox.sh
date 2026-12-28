#!/usr/bin/env bash
# pack_outbox.sh -- pack a campaign folder into checksummed tars, in batches,
# for a transfer that is carried by hand (download a batch, upload it, free it).
# SPEC Block 35 (decisions D-022, D-067, D-068). Pure bash + GNU tar, find, du,
# sha256sum, gzip, xargs. It never changes or deletes anything in the source.
#
#   bash pack_outbox.sh plan    <campaign_dir> [--batch-gb 40] [--force]
#   bash pack_outbox.sh pack    <campaign_dir> <batch>... | all  [--jobs 4]
#   bash pack_outbox.sh status  <campaign_dir>
#   bash pack_outbox.sh verify  <campaign_dir> <batch>...
#   bash pack_outbox.sh release <campaign_dir> <batch> --yes
#   bash pack_outbox.sh one     <name> [--exclude PATTERN]... <path>...
#   bash pack_outbox.sh logs    <job_name>...
#
# Output goes to $OUTBOX/<campaign name>/ (default OUTBOX=$HOME/ANN/_outbox):
#   PLAN.tsv            batch, unit, bytes, files     (written by plan)
#   batch_NNN/<unit>.tar, SHA256SUMS, BATCH_INFO.txt  (what travels)
#   MANIFEST.tsv        one row per tar: batch, tar, bytes, sha256, entries
#   lists/<unit>.list.gz  the members of each tar (tar -tvf)
# A unit is a folder of the campaign that matches --unit-glob (default
# 'sweep_*_task*'); everything else in the campaign folder goes to _root.tar.
# Folders named _scratch (compiler build folders) are left out.
# Keep this file pure ASCII with LF line endings.
set -euo pipefail
export LC_ALL=C

OUTBOX="${OUTBOX:-$HOME/ANN/_outbox}"
SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"

die() { echo "ERROR: $*" >&2; exit 2; }
utc() { date -u +%Y-%m-%dT%H:%M:%SZ; }
human() { awk -v b="$1" 'BEGIN{ s="B KiB MiB GiB TiB"; n=split(s,u," "); i=1;
          while (b>=1024 && i<n) { b/=1024; i++ } printf (i==1?"%d %s":"%.2f %s"), b, u[i] }'; }

# ---- paths ------------------------------------------------------------------
resolve_src() {            # sets SRC (absolute), NAME, CDIR; refuses nesting
    [ $# -ge 1 ] || die "campaign folder missing"
    [ -d "$1" ] || die "not a folder: $1"
    SRC="$(cd "$1" && pwd -P)"
    NAME="$(basename "$SRC")"
    mkdir -p "$OUTBOX"
    local ob; ob="$(cd "$OUTBOX" && pwd -P)"
    case "$ob/" in "$SRC"/*) die "the outbox ($ob) is inside the campaign folder";; esac
    case "$SRC/" in "$ob"/*) die "the campaign folder is inside the outbox ($ob)";; esac
    CDIR="$ob/$NAME"
}
batch_dir() { printf '%s/batch_%03d' "$CDIR" "$1"; }
load_settings() {
    [ -f "$CDIR/PLAN.tsv" ] && [ -f "$CDIR/PLAN.settings" ] || die "no plan for $NAME: run plan first"
    UNIT_GLOB="$(sed -n 's/^unit_glob=//p' "$CDIR/PLAN.settings")"
    PLAN_SRC="$(sed -n 's/^src=//p' "$CDIR/PLAN.settings")"
    [ "$PLAN_SRC" = "$SRC" ] || die "the plan was made for $PLAN_SRC, not for $SRC"
}
units_of_batch() { awk -F'\t' -v b="$1" 'NR>1 && $1==b {print $2}' "$CDIR/PLAN.tsv"; }
all_batches() { awk -F'\t' 'NR>1 {print $1}' "$CDIR/PLAN.tsv" | sort -n | uniq; }
norm_batch() {             # "08" -> 8; refuses what is not a batch of the plan
    case "$1" in ''|*[!0-9]*) die "not a batch number: $1";; esac
    local n=$((10#$1))
    is_batch "$n" || die "no batch $1 in the plan"
    echo "$n"
}
is_batch() { awk -F'\t' -v b="$1" 'NR>1 && $1==b {f=1} END{exit !f}' "$CDIR/PLAN.tsv"; }

# Entries of the campaign folder that are not units (go to _root.tar), one per line.
root_entries() {
    (cd "$SRC" && find . -mindepth 1 -maxdepth 1 ! \( -type d -name "$UNIT_GLOB" \) ! -name _scratch -print | sed 's#^\./##' | sort)
}
# Every path a unit's tar must hold, one per line (the same walk tar makes).
unit_walk() {
    if [ "$1" = "_root" ]; then
        root_entries | while IFS= read -r e; do (cd "$SRC" && find "$e" -name _scratch -prune -o -print); done
    else
        (cd "$SRC" && find "$1" -name _scratch -prune -o -print)
    fi
}
unit_recent() {            # prints one path changed in the last QUIET_MIN minutes, if any
    if [ "$1" = "_root" ]; then
        root_entries | while IFS= read -r e; do (cd "$SRC" && find "$e" -name _scratch -prune -o -mmin "-$QUIET_MIN" -print -quit); done | awk 'NR==1'
    else
        (cd "$SRC" && find "$1" -name _scratch -prune -o -mmin "-$QUIET_MIN" -print -quit)
    fi
}

# ---- plan -------------------------------------------------------------------
unit_file_sizes() {        # the size in bytes of every regular file of a unit, one per line
    if [ "$1" = "_root" ]; then
        root_entries | while IFS= read -r e; do (cd "$SRC" && find "$e" -name _scratch -prune -o -type f -printf '%s\n'); done
    else
        (cd "$SRC" && find "$1" -name _scratch -prune -o -type f -printf '%s\n')
    fi
}
measure_unit() {           # internal: prints "unit<TAB>bytes<TAB>files"
    unit_file_sizes "$1" | awk -v u="$1" '{s+=$1; n++} END{printf "%s\t%d\t%d\n", u, s+0, n+0}'
}
cmd_plan() {
    resolve_src "$@"; shift
    local batch_gb=40 force=0 jobs=4
    UNIT_GLOB='sweep_*_task*'; QUIET_MIN=30
    while [ $# -gt 0 ]; do case "$1" in
        --batch-gb) batch_gb="$2"; shift 2;;
        --unit-glob) UNIT_GLOB="$2"; shift 2;;
        --quiet-min) QUIET_MIN="$2"; shift 2;;
        --jobs) jobs="$2"; shift 2;;
        --force) force=1; shift;;
        *) die "plan: unknown option $1";; esac; done
    [ -e "$CDIR/PLAN.tsv" ] && [ "$force" = 0 ] && die "a plan exists ($CDIR/PLAN.tsv); --force replaces it only while nothing is packed"
    if [ -d "$CDIR/meta" ] && [ -n "$(ls -A "$CDIR/meta" 2>/dev/null)" ]; then die "tars of $NAME are already packed: the plan cannot be replaced"; fi
    local limit; limit=$(awk -v g="$batch_gb" 'BEGIN{ if (g+0<=0) exit 1; printf "%.0f", g*1024*1024*1024 }') || die "--batch-gb must be a positive number"
    local units; units=$( (cd "$SRC" && find . -mindepth 1 -maxdepth 1 -type d -name "$UNIT_GLOB" -print | sed 's#^\./##' | sort) )
    [ -n "$units" ] || echo "note: no folder matches '$UNIT_GLOB'; everything goes to _root.tar" >&2
    local active=""
    while IFS= read -r u; do [ -n "$u" ] || continue
        [ -n "$(unit_recent "$u")" ] && active="$active $u"
    done <<EOF2
$units
_root
EOF2
    if [ -n "$active" ] && [ "$force" = 0 ]; then
        die "changed in the last $QUIET_MIN min (still being written?):$active -- wait for the jobs to end, or plan with --force"
    fi
    mkdir -p "$CDIR"
    export SRC UNIT_GLOB OUTBOX
    local tmp="$CDIR/.PLAN.sizes.$$"
    { if [ -n "$units" ]; then printf '%s\n' "$units"; fi
      if [ -n "$(root_entries)" ]; then echo _root; fi
    } | xargs -P "$jobs" -I{} bash "$SELF" _measure {} > "$tmp"
    [ -s "$tmp" ] || { rm -f "$tmp"; die "nothing to pack in $SRC"; }
    sort -t "$(printf '\t')" -k1,1 "$tmp" | awk -F'\t' -v lim="$limit" 'BEGIN{OFS="\t"; print "batch","unit","bytes","files"; b=1; acc=0}
        { if (acc>0 && acc+$2>lim) { b++; acc=0 } acc+=$2; print b,$1,$2,$3 }' > "$CDIR/PLAN.tsv"
    rm -f "$tmp"
    { echo "src=$SRC"; echo "unit_glob=$UNIT_GLOB"; echo "batch_gb=$batch_gb"; echo "planned_utc=$(utc)"; } > "$CDIR/PLAN.settings"
    awk -F'\t' 'NR>1 {n[$1]++; s[$1]+=$3; f[$1]+=$4; N++; S+=$3; F+=$4}
        END { for (b=1; b in n; b++) printf "batch %03d : %4d tars  %14d bytes  %9d files\n", b, n[b], s[b], f[b];
              printf "TOTAL     : %4d tars  %14d bytes  %9d files\n", N, S, F }' "$CDIR/PLAN.tsv"
    echo "plan written: $CDIR/PLAN.tsv"
}

# ---- pack -------------------------------------------------------------------
pack_unit() {              # internal: <batch> <unit>; exit 0 packed or already there, 3 skipped, 1 failed
    local b="$1" u="$2" bd tar part sha sha2 entries want bytes
    bd="$(batch_dir "$b")"; tar="$bd/$u.tar"; part="$bd/.$u.tar.part"
    mkdir -p "$bd" "$CDIR/meta" "$CDIR/lists"
    if [ -f "$CDIR/meta/$u.meta" ] && { [ -f "$tar" ] || [ -f "$bd/RELEASED" ]; }; then
        echo "have   $u"; return 0
    fi
    if [ -n "$(unit_recent "$u")" ]; then
        echo "SKIP   $u (changed in the last $QUIET_MIN min: still being written?)"; return 3
    fi
    want=$(unit_walk "$u" | wc -l)
    if [ "$u" = "_root" ]; then
        sha=$(root_entries | tr '\n' '\0' | tar -C "$SRC" --exclude=_scratch --null -T - -cf - | tee "$part" | sha256sum | cut -d' ' -f1)
    else
        sha=$(tar -C "$SRC" --exclude=_scratch -cf - "$u" | tee "$part" | sha256sum | cut -d' ' -f1)
    fi
    tar -tvf "$part" | gzip -c > "$CDIR/lists/$u.list.gz"
    entries=$(gzip -dc "$CDIR/lists/$u.list.gz" | wc -l)
    if [ "$entries" != "$want" ]; then
        echo "FAIL   $u: the tar holds $entries entries, the folder $want"; rm -f "$part"; return 1
    fi
    if [ "$REREAD" = 1 ]; then
        sha2=$(sha256sum < "$part" | cut -d' ' -f1)
        if [ "$sha" != "$sha2" ]; then echo "FAIL   $u: the staged tar does not read back as it was written"; rm -f "$part"; return 1; fi
    fi
    bytes=$(stat -c %s "$part")
    mv "$part" "$tar"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$b" "$u.tar" "$bytes" "$sha" "$entries" "$(utc)" > "$CDIR/meta/$u.meta"
    echo "packed $u  $(human "$bytes")"
}
finish_batch() {           # SHA256SUMS + BATCH_INFO.txt when every unit of the batch has its meta
    local b="$1" bd n have; bd="$(batch_dir "$b")"
    n=$(units_of_batch "$b" | wc -l); have=0
    while IFS= read -r u; do [ -f "$CDIR/meta/$u.meta" ] && have=$((have+1)); done <<EOF2
$(units_of_batch "$b")
EOF2
    [ "$have" = "$n" ] || { echo "batch $(printf %03d "$b"): $have of $n tars packed"; return 1; }
    rm -f "$bd"/.*.tar.part
    units_of_batch "$b" | while IFS= read -r u; do awk -F'\t' '{printf "%s  %s\n", $4, $2}' "$CDIR/meta/$u.meta"; done > "$bd/SHA256SUMS"
    local total; total=$(units_of_batch "$b" | while IFS= read -r u; do cut -f3 "$CDIR/meta/$u.meta"; done | awk '{s+=$1} END{print s+0}')
    {
        echo "campaign : $NAME"
        echo "batch    : $(printf %03d "$b") of $(all_batches | wc -l)"
        echo "tars     : $n"
        echo "bytes    : $total ($(human "$total"))"
        echo "made     : $(utc)"
        echo
        echo "Check on Linux, in this folder:   sha256sum -c SHA256SUMS"
        echo "Check on Windows (PowerShell, in this folder), one line:"
        echo "  Get-Content SHA256SUMS | ForEach-Object { \$h,\$n = \$_ -split '\\s+',2; if (Test-Path \$n) { if ((Get-FileHash \$n -Algorithm SHA256).Hash -eq \$h.ToUpper()) { \"OK    \$n\" } else { \"BAD   \$n\" } } else { \"MISS  \$n\" } }"
        echo "Every line must say OK. After the upload the OneDrive folder must show"
        echo "$((n + 2)) items ($n tars, SHA256SUMS, BATCH_INFO.txt) and about $(human "$total")."
    } > "$bd/BATCH_INFO.txt"
    echo "batch $(printf %03d "$b") complete: $n tars, $(human "$total") in $bd"
}
write_manifest() {
    { printf 'batch\ttar\tbytes\tsha256\tentries\tpacked_utc\n'
      if ls "$CDIR"/meta/*.meta >/dev/null 2>&1; then cat "$CDIR"/meta/*.meta | sort -t "$(printf '\t')" -k1,1n -k2,2; fi
    } > "$CDIR/MANIFEST.tsv"
}
cmd_pack() {
    resolve_src "$@"; shift; load_settings
    local jobs=4 batches=""; REREAD=1; QUIET_MIN=30
    while [ $# -gt 0 ]; do case "$1" in
        --jobs) jobs="$2"; shift 2;;
        --no-reread) REREAD=0; shift;;
        --quiet-min) QUIET_MIN="$2"; shift 2;;
        all) batches="$(all_batches)"; shift;;
        -*) die "pack: unknown option $1";;
        *) batches="$batches $(norm_batch "$1")" || exit 2; shift;; esac; done
    [ -n "${batches// /}" ] || die "pack: name the batches (numbers) or 'all'"
    export SRC UNIT_GLOB OUTBOX REREAD QUIET_MIN
    local rc=0 b
    for b in $batches; do
        [ -f "$(batch_dir "$b")/RELEASED" ] && { echo "batch $(printf %03d "$b") was released: nothing to do"; continue; }
        local need avail; need=$(awk -F'\t' -v b="$b" 'NR>1 && $1==b {s+=$3} END{print s+0}' "$CDIR/PLAN.tsv")
        avail=$(df -Pk "$OUTBOX" | awk 'NR==2 {print $4*1024}')
        awk -v n="$need" -v a="$avail" 'BEGIN{exit !(a<n)}' && echo "warning: batch $b needs $(human "$need"), the file system reports $(human "$avail") free" >&2
        set +e
        units_of_batch "$b" | xargs -P "$jobs" -I{} bash "$SELF" _unit "$b" {}
        local xrc=$?
        set -e
        [ "$xrc" = 0 ] || rc=1
        finish_batch "$b" || rc=1
    done
    write_manifest
    return $rc
}

# ---- status, verify, release ------------------------------------------------
batch_state() {
    local b="$1" bd n have; bd="$(batch_dir "$b")"
    [ -f "$bd/RELEASED" ] && { echo RELEASED; return; }
    n=$(units_of_batch "$b" | wc -l); have=0
    while IFS= read -r u; do [ -f "$CDIR/meta/$u.meta" ] && [ -f "$bd/$u.tar" ] && have=$((have+1)); done <<EOF2
$(units_of_batch "$b")
EOF2
    if [ "$have" = 0 ]; then echo PLANNED; elif [ "$have" = "$n" ] && [ -f "$bd/SHA256SUMS" ]; then echo PACKED; else echo "PARTIAL($have/$n)"; fi
}
cmd_status() {
    resolve_src "$@"; load_settings
    local b
    for b in $(all_batches); do
        printf 'batch %03d  %-14s %s\n' "$b" "$(batch_state "$b")" \
            "$(awk -F'\t' -v b="$b" 'NR>1 && $1==b {n++; s+=$3} END{printf "%d tars %d bytes", n, s}' "$CDIR/PLAN.tsv")"
    done
    local staged; staged=$(find "$CDIR" -name '*.tar' -type f -printf '%s\n' 2>/dev/null | awk '{s+=$1} END{print s+0}')
    echo "staged now: $(human "$staged") in $CDIR"
}
cmd_verify() {
    resolve_src "$@"; shift; load_settings
    [ $# -ge 1 ] || die "verify: name the batches"
    local rc=0 b
    for b in "$@"; do
        b="$(norm_batch "$b")" || exit 2
        [ "$(batch_state "$b")" = PACKED ] || { echo "batch $(printf %03d "$b"): $(batch_state "$b"), not checked"; rc=1; continue; }
        (cd "$(batch_dir "$b")" && sha256sum -c SHA256SUMS) || rc=1
    done
    return $rc
}
cmd_release() {
    resolve_src "$@"; shift; load_settings
    local b="" yes=0
    while [ $# -gt 0 ]; do case "$1" in --yes) yes=1; shift;; *) b="$1"; shift;; esac; done
    [ -n "$b" ] || die "release: name one batch of the plan"
    b="$(norm_batch "$b")" || exit 2
    [ "$(batch_state "$b")" = PACKED ] || die "batch $b is $(batch_state "$b"): only a packed batch is released"
    local bd; bd="$(batch_dir "$b")"
    if [ "$yes" != 1 ]; then
        echo "This deletes the staged tars of batch $(printf %03d "$b") in $bd"
        echo "(the campaign folder is not touched). Run again with --yes once the batch"
        echo "is uploaded and checked."; return 3
    fi
    find "$bd" -maxdepth 1 -type f -name '*.tar' -delete
    utc > "$bd/RELEASED"
    echo "batch $(printf %03d "$b") released: its tars are deleted from the outbox, its checksums are kept"
}

# ---- small things: one folder or the job logs as one compressed tar -----------
cmd_one() {
    [ $# -ge 2 ] || die "one: <name> [--exclude PATTERN]... <path>..."
    local name="$1"; shift
    local ex=() args=() p
    while [ $# -gt 0 ]; do case "$1" in
        --exclude) ex+=("--exclude=$2"); shift 2;;
        *) [ -e "$1" ] || die "not found: $1"; p="$(cd "$(dirname "$1")" && pwd -P)/$(basename "$1")"
           args+=(-C "$(dirname "$p")" "$(basename "$p")"); shift;; esac; done
    [ ${#args[@]} -gt 0 ] || die "one: no path given"
    local dir="$OUTBOX/_extras"; mkdir -p "$dir"
    local out="$dir/$name.tar.gz"
    [ -e "$out" ] && die "$out exists"
    tar ${ex[@]+"${ex[@]}"} -czf "$out.part" "${args[@]}"
    mv "$out.part" "$out"
    (cd "$dir" && sha256sum "$name.tar.gz" >> SHA256SUMS)
    echo "wrote $out  $(human "$(stat -c %s "$out")")  $(tar -tzf "$out" | wc -l) entries"
}
cmd_logs() {
    [ $# -ge 1 ] || die "logs: <job_name>..."
    local dir="$OUTBOX/_extras" j; mkdir -p "$dir"
    for j in "$@"; do
        local out="$dir/logs_$j.tar.gz" n
        [ -e "$out" ] && die "$out exists"
        n=$(find "$HOME" -maxdepth 1 -type f -name "$j.[oe][0-9]*" | wc -l)
        [ "$n" -gt 0 ] || { echo "no log of $j in $HOME"; continue; }
        (cd "$HOME" && find . -maxdepth 1 -type f -name "$j.[oe][0-9]*" -print0 | tar --null -T - -czf "$out.part")
        mv "$out.part" "$out"
        (cd "$dir" && sha256sum "logs_$j.tar.gz" >> SHA256SUMS)
        echo "wrote $out  $(human "$(stat -c %s "$out")")  $n logs"
    done
}

# ---- dispatch ---------------------------------------------------------------
cmd="${1:-}"; [ $# -gt 0 ] && shift
case "$cmd" in
    plan) cmd_plan "$@";;
    pack) cmd_pack "$@";;
    status) cmd_status "$@";;
    verify) cmd_verify "$@";;
    release) cmd_release "$@";;
    one) cmd_one "$@";;
    logs) cmd_logs "$@";;
    _measure) measure_unit "$1";;
    _unit) CDIR="$(cd "$OUTBOX" && pwd -P)/$(basename "$SRC")"; pack_unit "$1" "$2";;
    *) sed -n '2,21p' "$SELF" | sed 's/^# \{0,1\}//'; exit 2;;
esac
