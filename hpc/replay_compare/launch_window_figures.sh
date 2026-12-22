#!/bin/bash
# =============================================================================
# launch_window_figures.sh -- submits the pages of the recorded windows beside
# their simulations (SPEC Block 24, D-023): one job, submit_window_figures.sh.
#
# Run on the login node, from anywhere:
#     DRYRUN=1 bash launch_window_figures.sh
#     bash launch_window_figures.sh
#
# It can be launched while the simulations still run: the job then waits for
# the campaign's last job (wr_post, read from its PROVENANCE file).
#
# Settings (environment = default):
#   CAMPAIGN   ../Phenomenological_finalv1/LindaColloDUP/campaign_replay_dup15div35_hier
#   DATASET    datasets/dup15div35.json
#   RECORDINGS, OUT   <CAMPAIGN>/recorded_windows, <CAMPAIGN>/window_pages
#   ONLY       draw only the pages whose path holds this text (e.g. w01)
#   QUEUE intel, NCPUS 24, MEM 96gb, WALLTIME 01:00:00, CONDA_ENV brian_final
#   AFTER      <job id> to wait for, instead of the PROVENANCE file's
#   DRYRUN=1   print the qsub line, submit nothing
# Exit status: 0 ok; 2 a missing file; 4 nothing to wait for and no
# replay_index.csv, a bad setting, or a failed submission.
# Pure ASCII, LF line endings.
# =============================================================================
set -u
_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CAMPAIGN="${CAMPAIGN:-$(cd "${_HERE}/.." && pwd)/Phenomenological_finalv1/LindaColloDUP/campaign_replay_dup15div35_hier}"
DATASET="${DATASET:-${_HERE}/datasets/dup15div35.json}"
RECORDINGS="${RECORDINGS:-${CAMPAIGN}/recorded_windows}"
OUT="${OUT:-${CAMPAIGN}/window_pages}"
ONLY="${ONLY:-}"
QUEUE="${QUEUE:-intel}"
NCPUS="${NCPUS:-24}"
MEM="${MEM:-96gb}"
WALLTIME="${WALLTIME:-01:00:00}"
CONDA_ENV="${CONDA_ENV:-brian_final}"
AFTER="${AFTER:-}"
DRYRUN="${DRYRUN:-0}"
JOB="${_HERE}/submit_window_figures.sh"

for f in "$JOB" "$DATASET" "${_HERE}/export_region_windows.py" "${_HERE}/make_window_figures.py"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
[ -d "$CAMPAIGN" ] || { echo "ERROR: no campaign folder ${CAMPAIGN}" >&2; exit 2; }
CAMPAIGN="$(cd "$CAMPAIGN" && pwd)"
case "${_HERE}${CAMPAIGN}${DATASET}${RECORDINGS}${OUT}${ONLY}${CONDA_ENV}" in
    *,*|*' '*) echo "ERROR: a path or setting holds ',' or a space (qsub -v)." >&2; exit 4 ;;
esac
if ! [ "$NCPUS" -ge 1 ] 2>/dev/null; then
    echo "ERROR: NCPUS=${NCPUS} is not a positive integer." >&2; exit 4
fi

WHY="given (AFTER)"
if [ -z "$AFTER" ]; then
    PROV="$(ls -t "$CAMPAIGN"/PROVENANCE_*.txt 2>/dev/null | head -1)"
    LAST=""
    [ -n "$PROV" ] && LAST="$(sed -n 's/^jobs  *: .* \([^ ][^ ]*\)$/\1/p' "$PROV" | head -1)"
    if [ -n "$LAST" ] && qstat "$LAST" >/dev/null 2>&1; then
        AFTER="$LAST"
        WHY="the campaign's last job, still queued or running"
    elif [ ! -f "${CAMPAIGN}/replay_index.csv" ]; then
        echo "ERROR: ${CAMPAIGN}/replay_index.csv is missing and the campaign's last job (${LAST:-unknown})" >&2
        echo "       is not in the queue: the runs were not read back. See ~/wr_post.o* ; or AFTER=<job id>." >&2
        exit 4
    fi
fi
VARS="REPO_DIR=${_HERE},CAMPAIGN=${CAMPAIGN},DATASET=${DATASET},RECORDINGS=${RECORDINGS},OUT=${OUT},WORKERS=${NCPUS},CONDA_ENV=${CONDA_ENV}${ONLY:+,ONLY=${ONLY}}"
Q=(-N window_pages -q "$QUEUE" -l "select=1:ncpus=${NCPUS}:mem=${MEM},walltime=${WALLTIME}")
[ -n "$AFTER" ] && Q+=(-W "depend=afterany:${AFTER}")
echo "campaign   : ${CAMPAIGN}"
echo "recordings : ${RECORDINGS}"
echo "pages      : ${OUT}${ONLY:+ (only ${ONLY})}"
echo "waits for  : ${AFTER:-nothing}${AFTER:+ (${WHY})}"
if [ "$DRYRUN" = "1" ]; then
    echo "    [dry run] qsub ${Q[*]} -v \"${VARS}\" ${JOB}"
    echo "[dry run] nothing submitted."
    exit 0
fi
ID=$(qsub "${Q[@]}" -v "$VARS" "$JOB") || ID=""
if [ -z "$ID" ]; then
    echo "ERROR: window_pages was not submitted. By hand:" >&2
    echo "  qsub ${Q[*]} -v \"${VARS}\" ${JOB}" >&2
    exit 4
fi
echo "    window_pages -> ${ID}"
echo "log        : ~/window_pages.o${ID%%.*}   (expect its last line: [pages-job] export exit 0, pages exit 0, pages in ...)"
echo "stop       : qdel ${ID}"
