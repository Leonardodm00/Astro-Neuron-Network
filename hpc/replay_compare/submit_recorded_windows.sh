#!/bin/bash
#PBS -S /bin/bash
#PBS -N recorded_windows
#PBS -q cpu
#PBS -l select=1:ncpus=8:mem=32gb
#PBS -l walltime=04:00:00
#PBS -k eo
##########################################################################
# SPEC Block 20 (D-012): the real windows of the LindDUP wells next to the
# replay. (1) export_recorded_windows.py writes every window of the replay's
# wells from the raw rasters, checked against the SBI extraction; (2) when
# at least one window was written, make_replay_figures.py redraws Figures A
# and B with the recordings (the MEA files of the replay are reused).
#
#   qsub -v "CAMPAIGN=<campaign folder>,REPO_DIR=<clone>/hpc/replay_compare" submit_recorded_windows.sh
#
# On many cores (amendment 1, D-013) launch_recorded_windows.sh submits this
# script twice: as an array with MODE=part (task k exports the k-th well,
# k = PBS_ARRAY_INDEX), then with MODE=merge after the whole array
# (depend=afterany): the parts are merged, then the figures are drawn.
#
# Variables (qsub -v, or the environment for bash):
#     CAMPAIGN     the replay campaign folder (replay_index.csv, mea/) (required)
#     REPO_DIR     the clone's hpc/replay_compare folder (required)
#     OUT          default <CAMPAIGN>/recorded_windows (must be new or empty)
#     WORKERS      default the job's cores ($NCPUS), else 8
#     EXPORT_ARGS  more options of export_recorded_windows.py (e.g. --only_source)
#     FIG_ARGS     more options of make_replay_figures.py (e.g. --t_skip 2)
#     CONDA_ENV    default brian_final
#     MODE         all (default: export every well here), part (one well:
#                  WELL_RANK, default PBS_ARRAY_INDEX) or merge
#     DRYRUN=1     print the two commands and exit
#     SKIP_CONDA=1 use python3 from PATH (tests outside davinci)
# Last line: [recorded-job] export exit <a>, figures exit <b>, figures in <folder>
# (MODE=part: [recorded-job] part <k>: export exit <a>)
# Exit: the export's exit (0 all wells, 1 some refused) when the figures
# succeeded; 2 a refused start; 3 the figures failed or no window was written.
# Every value is copied into an RW_* variable before the environment is
# activated, and only RW_* variables are read after it (Block 14).
# Pure ASCII, LF line endings.
##########################################################################
set -u

RW_CAMPAIGN="${CAMPAIGN:-}"
RW_REPO_DIR="${REPO_DIR:-}"
RW_OUT="${OUT:-}"
RW_WORKERS="${WORKERS:-${NCPUS:-8}}"
RW_EXPORT_ARGS="${EXPORT_ARGS:-}"
RW_FIG_ARGS="${FIG_ARGS:-}"
RW_CONDA_ENV="${CONDA_ENV:-brian_final}"
RW_DRYRUN="${DRYRUN:-0}"
RW_SKIP_CONDA="${SKIP_CONDA:-0}"
RW_MODE="${MODE:-all}"
RW_WELL_RANK="${WELL_RANK:-${PBS_ARRAY_INDEX:-}}"

if [ -z "$RW_CAMPAIGN" ] || [ -z "$RW_REPO_DIR" ]; then
    echo "ERROR: CAMPAIGN and REPO_DIR must be set (qsub -v \"CAMPAIGN=...,REPO_DIR=...\")." >&2
    exit 2
fi
[ -n "$RW_OUT" ] || RW_OUT="${RW_CAMPAIGN}/recorded_windows"
case "$RW_MODE" in
    all|merge) RW_MODE_ARGS=() ;;
    part)
        if ! [ "$RW_WELL_RANK" -ge 0 ] 2>/dev/null; then
            echo "ERROR: MODE=part needs WELL_RANK or PBS_ARRAY_INDEX (got '${RW_WELL_RANK}')." >&2
            exit 2
        fi
        RW_MODE_ARGS=(--part --well_rank "$RW_WELL_RANK") ;;
    *) echo "ERROR: MODE=${RW_MODE}: all, part or merge." >&2; exit 2 ;;
esac
[ "$RW_MODE" = "merge" ] && RW_MODE_ARGS=(--merge)
RW_EXPORT="${RW_REPO_DIR}/export_recorded_windows.py"
RW_FIGS="${RW_REPO_DIR}/make_replay_figures.py"
RW_INDEX="${RW_CAMPAIGN}/replay_index.csv"
for f in "$RW_EXPORT" "$RW_FIGS" "$RW_INDEX"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
[ -d "${RW_CAMPAIGN}/mea" ] || { echo "ERROR: missing ${RW_CAMPAIGN}/mea (run the replay chain first)" >&2; exit 2; }
if ! [ "$RW_WORKERS" -ge 1 ] 2>/dev/null; then
    echo "ERROR: WORKERS=${RW_WORKERS} is not a positive integer." >&2
    exit 2
fi
read -r -a RW_EXPORT_ARR <<< "$RW_EXPORT_ARGS"
read -r -a RW_FIG_ARR <<< "$RW_FIG_ARGS"
RW_FIG_OUT="${RW_CAMPAIGN}/replay_figures_$(date -u +%Y%m%dT%H%M%SZ)_rec"

echo "recorded windows job | host $(hostname) | job ${PBS_JOBID:-none}"
echo "campaign   : ${RW_CAMPAIGN}"
echo "mode       : ${RW_MODE}${RW_WELL_RANK:+ (well rank ${RW_WELL_RANK})}"
echo "export to  : ${RW_OUT} (${RW_WORKERS} workers; options: ${RW_EXPORT_ARGS:-<none>})"
echo "figures    : ${RW_FIG_OUT} (options: ${RW_FIG_ARGS:-<none>})"
if [ "$RW_DRYRUN" = "1" ]; then
    echo "[recorded-job] [dry run] python ${RW_EXPORT} --replay_index ${RW_INDEX} --out ${RW_OUT} --workers ${RW_WORKERS} ${RW_MODE_ARGS[*]+${RW_MODE_ARGS[*]}} ${RW_EXPORT_ARGS}"
    [ "$RW_MODE" = "part" ] && exit 0
    echo "[recorded-job] [dry run] python ${RW_FIGS} --campaign ${RW_CAMPAIGN} --mea ${RW_CAMPAIGN}/mea --recordings ${RW_OUT} --out ${RW_FIG_OUT} ${RW_FIG_ARGS}"
    exit 0
fi

# ---- environment: from here on only RW_* variables are read ---------------
if [ "$RW_SKIP_CONDA" = "1" ]; then
    RW_PY="$(command -v python3 || true)"
else
    set +u                               # module/conda hooks may read unset variables
    module load python
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$RW_CONDA_ENV" || { echo "ERROR: conda activate ${RW_CONDA_ENV} failed." >&2; exit 2; }
    set -u
    RW_PY="${CONDA_PREFIX:-}/bin/python"
fi
if [ -z "$RW_PY" ] || [ ! -x "$RW_PY" ]; then
    echo "ERROR: no usable python (${RW_PY:-none})." >&2
    exit 2
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg

"$RW_PY" "$RW_EXPORT" --replay_index "$RW_INDEX" --out "$RW_OUT" --workers "$RW_WORKERS" \
    ${RW_MODE_ARGS[@]+"${RW_MODE_ARGS[@]}"} ${RW_EXPORT_ARR[@]+"${RW_EXPORT_ARR[@]}"}
RW_ERC=$?
if [ "$RW_MODE" = "part" ]; then
    echo "[recorded-job] part ${RW_WELL_RANK}: export exit ${RW_ERC}"
    exit "$RW_ERC"
fi
if [ "$RW_ERC" -ge 2 ]; then
    echo "[recorded-job] export exit ${RW_ERC}, figures exit -, figures in -"
    exit 2
fi
RW_NWIN=0
if [ -f "${RW_OUT}/recorded_windows_index.csv" ]; then
    RW_NWIN=$(( $(wc -l < "${RW_OUT}/recorded_windows_index.csv") - 1 ))
fi
if [ "$RW_NWIN" -lt 1 ]; then
    echo "[recorded-job] export exit ${RW_ERC}, figures exit -, figures in - (no window written)"
    exit 3
fi
"$RW_PY" "$RW_FIGS" --campaign "$RW_CAMPAIGN" --mea "${RW_CAMPAIGN}/mea" --recordings "$RW_OUT" \
    --out "$RW_FIG_OUT" ${RW_FIG_ARR[@]+"${RW_FIG_ARR[@]}"}
RW_FRC=$?
echo "[recorded-job] export exit ${RW_ERC}, figures exit ${RW_FRC}, figures in ${RW_FIG_OUT}"
if [ "$RW_FRC" -ne 0 ]; then
    exit 3
fi
exit "$RW_ERC"
