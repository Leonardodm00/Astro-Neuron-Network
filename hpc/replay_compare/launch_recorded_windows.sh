#!/bin/bash
##########################################################################
# launch_recorded_windows.sh -- SPEC Block 20, amendment 1 (D-013): the real
# windows of the LindDUP wells on many cores. Login node, brian_final active.
#
#   DRYRUN=1 bash launch_recorded_windows.sh     # prints both qsub lines
#   bash launch_recorded_windows.sh              # submits them
#
# (1) an array, one task per well of the replay index (MODE=part: the task
#     exports its well into OUT/w<well>/ and OUT/parts/w<well>.json);
# (2) one job after the whole array (depend=afterany: it also runs if some
#     tasks failed; their wells are named "no part"): MODE=merge builds
#     OUT/recorded_windows_index.csv and export_report.txt, then draws
#     Figures A and B with the recordings.
#
# Settings (environment):
#   CAMPAIGN      default the replay campaign lcdup15_n01_A1sets beside this clone
#   OUT           default <CAMPAIGN>/recorded_windows (must not exist, or be empty)
#   QUEUE         cpu
#   PART_NCPUS 2, PART_MEM 8gb, PART_WALLTIME 00:30:00   (SBI's per-well extraction)
#   MERGE_NCPUS 8, MERGE_MEM 32gb, MERGE_WALLTIME 01:00:00
#   EXPORT_ARGS, FIG_ARGS, CONDA_ENV (brian_final)        passed to the jobs
#   DRYRUN=1
# No comma in any path or setting: qsub -v splits on commas.
# Pure ASCII, LF line endings.
##########################################################################
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CAMPAIGN="${CAMPAIGN:-${HERE}/../Phenomenological_finalv1/LindaColloDUP/campaign_replay_lcdup15_n01_A1sets}"
CAMPAIGN="$(cd "$CAMPAIGN" 2>/dev/null && pwd || echo "$CAMPAIGN")"
OUT="${OUT:-${CAMPAIGN}/recorded_windows}"
QUEUE="${QUEUE:-cpu}"
PART_NCPUS="${PART_NCPUS:-2}"; PART_MEM="${PART_MEM:-8gb}"; PART_WALLTIME="${PART_WALLTIME:-00:30:00}"
MERGE_NCPUS="${MERGE_NCPUS:-8}"; MERGE_MEM="${MERGE_MEM:-32gb}"; MERGE_WALLTIME="${MERGE_WALLTIME:-01:00:00}"
EXPORT_ARGS="${EXPORT_ARGS:-}"; FIG_ARGS="${FIG_ARGS:-}"; CONDA_ENV="${CONDA_ENV:-brian_final}"
DRYRUN="${DRYRUN:-0}"
SUBMIT="${HERE}/submit_recorded_windows.sh"
INDEX="${CAMPAIGN}/replay_index.csv"

for f in "$SUBMIT" "${HERE}/export_recorded_windows.py" "$INDEX"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
[ -d "${CAMPAIGN}/mea" ] || { echo "ERROR: missing ${CAMPAIGN}/mea (run the replay chain first)" >&2; exit 2; }
if [ -d "$OUT" ] && [ -n "$(ls -A "$OUT" 2>/dev/null)" ]; then
    echo "ERROR: ${OUT} is not empty: move it aside, or set OUT to a new folder." >&2
    exit 2
fi
for v in "$CAMPAIGN" "$OUT" "$HERE" "$EXPORT_ARGS" "$FIG_ARGS"; do
    case "$v" in *,*) echo "ERROR: '${v}' contains a comma; qsub -v splits on commas." >&2; exit 2 ;; esac
done
PY="$(command -v python3 || command -v python || true)"
[ -n "$PY" ] || { echo "ERROR: no python on PATH (activate brian_final)." >&2; exit 2; }
N=$("$PY" -c "import csv,sys; print(len({int(r['well']) for r in csv.DictReader(open(sys.argv[1]))}))" "$INDEX") \
    || { echo "ERROR: cannot read the wells of ${INDEX}" >&2; exit 2; }
if ! [ "$N" -ge 2 ] 2>/dev/null; then
    echo "ERROR: ${N} well(s) in ${INDEX}: an array needs 2 or more; run submit_recorded_windows.sh with MODE=all." >&2
    exit 2
fi
V="CAMPAIGN=${CAMPAIGN},REPO_DIR=${HERE},OUT=${OUT},CONDA_ENV=${CONDA_ENV}"
[ -n "$EXPORT_ARGS" ] && V="${V},EXPORT_ARGS=${EXPORT_ARGS}"
[ -n "$FIG_ARGS" ] && V="${V},FIG_ARGS=${FIG_ARGS}"
LAST=$((N - 1))

echo "recorded windows on many cores (SPEC Block 20, D-013)"
echo "campaign   : ${CAMPAIGN}"
echo "out        : ${OUT}"
echo "wells      : ${N} (array 0-${LAST}, one well per task: ${PART_NCPUS} cores, ${PART_MEM}, ${PART_WALLTIME})"
echo "merge+figs : ${MERGE_NCPUS} cores, ${MERGE_MEM}, ${MERGE_WALLTIME}, after the whole array"
if [ "$DRYRUN" = "1" ]; then
    echo "    [dry run] qsub -q ${QUEUE} -N rw_part -J 0-${LAST} -l select=1:ncpus=${PART_NCPUS}:mem=${PART_MEM} -l walltime=${PART_WALLTIME} -v ${V},MODE=part,WORKERS=1 ${SUBMIT}"
    echo "    [dry run] qsub -q ${QUEUE} -N rw_merge -l select=1:ncpus=${MERGE_NCPUS}:mem=${MERGE_MEM} -l walltime=${MERGE_WALLTIME} -W depend=afterany:<array id> -v ${V},MODE=merge ${SUBMIT}"
    echo "[dry run] nothing submitted."
    exit 0
fi
mkdir -p "$OUT"
JA=$(qsub -q "$QUEUE" -N rw_part -J "0-${LAST}" -l "select=1:ncpus=${PART_NCPUS}:mem=${PART_MEM}" \
        -l "walltime=${PART_WALLTIME}" -v "${V},MODE=part,WORKERS=1" "$SUBMIT") || JA=""
if [ -z "$JA" ]; then
    echo "ERROR: the array was not submitted." >&2
    exit 4
fi
echo "    array  -> ${JA}"
JM=$(qsub -q "$QUEUE" -N rw_merge -l "select=1:ncpus=${MERGE_NCPUS}:mem=${MERGE_MEM}" \
        -l "walltime=${MERGE_WALLTIME}" -W "depend=afterany:${JA}" -v "${V},MODE=merge" "$SUBMIT") || JM=""
if [ -z "$JM" ]; then
    echo "ERROR: the merge job was not submitted; the array ${JA} runs. By hand, after it:" >&2
    echo "  qsub -q ${QUEUE} -l select=1:ncpus=${MERGE_NCPUS}:mem=${MERGE_MEM} -l walltime=${MERGE_WALLTIME} -v \"${V},MODE=merge\" ${SUBMIT}" >&2
    exit 4
fi
echo "    merge  -> ${JM}"
echo "logs     : ~/rw_part.o* (one per well), ~/rw_merge.o*"
echo "check    : qstat -t ${JA}"
echo "stop all : qdel ${JA} ${JM}"
