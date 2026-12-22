#!/bin/bash
#PBS -S /bin/bash
#PBS -N window_pages
#PBS -k eo
##########################################################################
# SPEC Block 24 (D-023): (1) export_region_windows.py writes the recorded
# windows from the raw rasters, checked against SBI's bank (skipped when
# RECORDINGS already holds them); (2) make_window_figures.py draws one page
# per window beside its two simulations. launch_window_figures.sh submits it.
#
# Variables (qsub -v, or the environment for bash):
#     REPO_DIR     the clone's hpc/replay_compare folder (required)
#     CAMPAIGN     the campaign of launch_window_replays.sh (required)
#     DATASET      default <REPO_DIR>/datasets/dup15div35.json
#     RECORDINGS   default <CAMPAIGN>/recorded_windows
#     OUT          default <CAMPAIGN>/window_pages
#     WORKERS      default the job's cores ($NCPUS), else 8
#     ONLY         draw only the pages whose path holds this text
#     CONDA_ENV    default brian_final
#     DRYRUN=1     print the two commands and exit
#     SKIP_CONDA=1 use python3 from PATH (tests outside davinci)
# When RECORDINGS holds the windows already, the wells that export refused are
# listed again and count as this run's (export exit 1). To export again, remove
# the folder.
# Last line: [pages-job] export exit <a>, pages exit <b>, pages in <folder>
# Exit: 0; 1 a refused well or a missing simulation (the other pages are
# drawn); 2 a refused start, an export that another job is making among them;
# 3 no page was drawn.
# Every value is copied into a PG_* variable before the environment is
# activated, and only PG_* variables are read after it (Block 14).
# Pure ASCII, LF line endings.
##########################################################################
set -u

PG_REPO_DIR="${REPO_DIR:-}"
PG_CAMPAIGN="${CAMPAIGN:-}"
PG_DATASET="${DATASET:-${PG_REPO_DIR}/datasets/dup15div35.json}"
PG_REC="${RECORDINGS:-${PG_CAMPAIGN}/recorded_windows}"
PG_OUT="${OUT:-${PG_CAMPAIGN}/window_pages}"
PG_WORKERS="${WORKERS:-${NCPUS:-8}}"
PG_ONLY="${ONLY:-}"
PG_CONDA_ENV="${CONDA_ENV:-brian_final}"
PG_DRYRUN="${DRYRUN:-0}"
PG_SKIP_CONDA="${SKIP_CONDA:-0}"

if [ -z "$PG_REPO_DIR" ] || [ -z "$PG_CAMPAIGN" ]; then
    echo "ERROR: REPO_DIR and CAMPAIGN must be set: submit via launch_window_figures.sh." >&2
    exit 2
fi
PG_EXPORT="${PG_REPO_DIR}/export_region_windows.py"
PG_PAGES="${PG_REPO_DIR}/make_window_figures.py"
for f in "$PG_EXPORT" "$PG_PAGES" "$PG_DATASET" "${PG_CAMPAIGN}/replay_index.csv"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
if ! [ "$PG_WORKERS" -ge 1 ] 2>/dev/null; then
    echo "ERROR: WORKERS=${PG_WORKERS} is not a positive integer." >&2
    exit 2
fi
PG_ONLY_ARR=()
[ -n "$PG_ONLY" ] && PG_ONLY_ARR=(--only "$PG_ONLY")

echo "window pages job | host $(hostname) | job ${PBS_JOBID:-none}"
echo "campaign   : ${PG_CAMPAIGN}"
echo "data set   : ${PG_DATASET}"
echo "recordings : ${PG_REC}"
echo "pages      : ${PG_OUT} (${PG_WORKERS} at once${PG_ONLY:+; only ${PG_ONLY}})"
if [ "$PG_DRYRUN" = "1" ]; then
    echo "[pages-job] [dry run] python ${PG_EXPORT} --dataset ${PG_DATASET} --out ${PG_REC} --workers ${PG_WORKERS}"
    echo "[pages-job] [dry run] python ${PG_PAGES} --campaign ${PG_CAMPAIGN} --recordings ${PG_REC} --dataset ${PG_DATASET} --out ${PG_OUT} --workers ${PG_WORKERS}${PG_ONLY:+ --only ${PG_ONLY}}"
    exit 0
fi

# ---- environment: from here on only PG_* variables are read ---------------
if [ "$PG_SKIP_CONDA" = "1" ]; then
    PG_PY="$(command -v python3 || true)"
else
    set +u                               # module/conda hooks may read unset variables
    module load python
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$PG_CONDA_ENV" || { echo "ERROR: conda activate ${PG_CONDA_ENV} failed." >&2; exit 2; }
    set -u
    PG_PY="${CONDA_PREFIX:-}/bin/python"
fi
if [ -z "$PG_PY" ] || ! "$PG_PY" -c "import numpy, scipy, pandas, matplotlib" 2>/dev/null; then
    echo "ERROR: ${PG_PY:-no python} cannot import numpy, scipy, pandas and matplotlib." >&2
    exit 2
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg

PG_RC1=0
if [ -f "${PG_REC}/recorded_windows_index.csv" ]; then
    echo "[pages-job] ${PG_REC} holds the recorded windows: export skipped"
    if grep -E '^well [0-9]+ .*: REFUSED' "${PG_REC}/export_report.txt" 2>/dev/null; then
        echo "[pages-job] the wells above were refused by that export and have no page; to export again: rm -r ${PG_REC}"
        PG_RC1=1
    fi
else
    "$PG_PY" "$PG_EXPORT" --dataset "$PG_DATASET" --out "$PG_REC" --workers "$PG_WORKERS"
    PG_RC1=$?
fi
PG_RC2=3
if [ "$PG_RC1" -le 1 ]; then
    "$PG_PY" "$PG_PAGES" --campaign "$PG_CAMPAIGN" --recordings "$PG_REC" --dataset "$PG_DATASET" \
        --out "$PG_OUT" --workers "$PG_WORKERS" ${PG_ONLY_ARR[@]+"${PG_ONLY_ARR[@]}"}
    PG_RC2=$?
fi
echo "[pages-job] export exit ${PG_RC1}, pages exit ${PG_RC2}, pages in ${PG_OUT}"
[ "$PG_RC1" -eq 2 ] && exit 2
[ "$PG_RC2" -gt 1 ] && exit 3
[ "$PG_RC1" -ne 0 ] || [ "$PG_RC2" -ne 0 ] && exit 1
exit 0
