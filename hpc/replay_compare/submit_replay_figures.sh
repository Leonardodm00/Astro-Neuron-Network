#!/bin/bash
#PBS -S /bin/bash
#PBS -N replay_figures
#PBS -k eo
#PBS -l select=1:ncpus=4
#PBS -l walltime=02:00:00
##########################################################################
# Figures A and B of the replay comparison (specs/SPEC.md Blocks 16 and 17):
# runs make_replay_figures.py on a replay campaign. Reads the campaign, its
# virtual-MEA output and (when given) the recorded windows; writes only into
# OUT.
#
# Rehearse on the login node (prints the plan, runs nothing), from the
# folder that holds this script (hpc/replay_compare of the clone):
#     DRYRUN=1 CAMPAIGN=<campaign folder> MEA=<mea folder> bash submit_replay_figures.sh
# Submit:
#     qsub -q cpu -v CAMPAIGN=<campaign folder>,MEA=<mea folder>,RECORDINGS=<folder> submit_replay_figures.sh
# Variables (qsub -v, or the environment for bash):
#     CAMPAIGN      replay campaign folder, absolute or relative to this
#                   folder (required; holds replay_index.csv)
#     MEA           virtual-MEA output folder of the campaign (optional)
#     RECORDINGS    recorded-windows folder (optional)
#     OUT           output folder (default <CAMPAIGN>/replay_figures_<UTC>)
#     EXTRA_ARGS    more options for make_replay_figures.py, space-separated
#     CONDA_ENV     default brian_final
#     DRYRUN=1      print the plan and exit
#     SKIP_CONDA=1  use python3 from PATH (tests outside davinci)
#     ROADMAP_DISABLE=1  no roadmap marker
#
# Every value the job needs is copied into an RF_* variable BEFORE the
# environment is activated, and only RF_* variables are read after it:
# conda's activation scripts export variables of their own (SPEC Block 14,
# job 2100916).
##########################################################################
set -u

RF_REPO_DIR="${REPO_DIR:-${PBS_O_WORKDIR:-$PWD}}"
RF_CONDA_ENV="${CONDA_ENV:-brian_final}"
RF_DRYRUN="${DRYRUN:-0}"
RF_SKIP_CONDA="${SKIP_CONDA:-0}"
RF_ROADMAP_OFF="${ROADMAP_DISABLE:-0}"
RF_CAMPAIGN_ARG="${CAMPAIGN:-}"
RF_MEA_ARG="${MEA:-}"
RF_REC_ARG="${RECORDINGS:-}"
RF_OUT_ARG="${OUT:-}"
RF_EXTRA="${EXTRA_ARGS:-}"

if [ ! -f "${RF_REPO_DIR}/make_replay_figures.py" ]; then
    echo "ERROR: ${RF_REPO_DIR} lacks make_replay_figures.py (submit from hpc/replay_compare)." >&2
    exit 2
fi
cd "$RF_REPO_DIR" || exit 2
if [ -z "$RF_CAMPAIGN_ARG" ]; then
    echo "ERROR: set CAMPAIGN, e.g. qsub -v CAMPAIGN=<campaign folder> submit_replay_figures.sh" >&2
    exit 2
fi
if [ ! -d "$RF_CAMPAIGN_ARG" ]; then
    echo "ERROR: campaign folder ${RF_CAMPAIGN_ARG} not found (a relative path starts at ${RF_REPO_DIR})." >&2
    exit 2
fi
RF_CAMPAIGN="$(cd "$RF_CAMPAIGN_ARG" && pwd)"
if [ ! -f "${RF_CAMPAIGN}/replay_index.csv" ]; then
    echo "ERROR: ${RF_CAMPAIGN}/replay_index.csv is missing: run  python replay_sets.py verify --plan ${RF_CAMPAIGN}/replay_plan.json  first." >&2
    exit 2
fi
RF_MEA=""
if [ -n "$RF_MEA_ARG" ]; then
    if [ ! -d "$RF_MEA_ARG" ]; then
        echo "ERROR: MEA folder ${RF_MEA_ARG} not found." >&2
        exit 2
    fi
    RF_MEA="$(cd "$RF_MEA_ARG" && pwd)"
fi
RF_REC=""
if [ -n "$RF_REC_ARG" ]; then
    if [ ! -f "${RF_REC_ARG}/recorded_windows_index.csv" ]; then
        echo "ERROR: ${RF_REC_ARG}/recorded_windows_index.csv not found." >&2
        exit 2
    fi
    RF_REC="$(cd "$RF_REC_ARG" && pwd)"
fi
RF_OUT="${RF_OUT_ARG:-${RF_CAMPAIGN}/replay_figures_$(date -u +%Y%m%dT%H%M%SZ)}"
RF_SCRIPT="${RF_REPO_DIR}/make_replay_figures.py"

RF_ARGS=(--campaign "$RF_CAMPAIGN" --out "$RF_OUT")
[ -n "$RF_MEA" ] && RF_ARGS+=(--mea "$RF_MEA")
[ -n "$RF_REC" ] && RF_ARGS+=(--recordings "$RF_REC")
if [ -n "$RF_EXTRA" ]; then
    # shellcheck disable=SC2206
    RF_EXTRA_ARR=($RF_EXTRA)
    RF_ARGS+=("${RF_EXTRA_ARR[@]}")
fi

echo "replay figures | host $(hostname) | job ${PBS_JOBID:-none}"
echo "campaign   : ${RF_CAMPAIGN}"
echo "mea        : ${RF_MEA:-<none: electrode rows empty>}"
echo "recordings : ${RF_REC:-<none: recording rows empty>}"
echo "output     : ${RF_OUT}"
if [ "$RF_DRYRUN" = "1" ]; then
    echo "[dry run] python ${RF_SCRIPT} ${RF_ARGS[*]}"
    exit 0
fi

# ---- environment: from here on only RF_* variables are read ---------------
if [ "$RF_SKIP_CONDA" = "1" ]; then
    RF_PY="$(command -v python3 || true)"
else
    set +u                               # module/conda hooks may read unset variables
    module load python
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$RF_CONDA_ENV" || { echo "ERROR: conda activate ${RF_CONDA_ENV} failed." >&2; exit 2; }
    set -u
    # The interpreter comes from CONDA_PREFIX, never from a bare python on PATH.
    RF_PY="${CONDA_PREFIX:-}/bin/python"
fi
if [ -z "$RF_PY" ] || [ ! -x "$RF_PY" ]; then
    echo "ERROR: no usable python (${RF_PY:-none})." >&2
    exit 2
fi
"$RF_PY" -c "import sys, numpy, scipy, pandas, matplotlib; print('[env]', sys.executable, '| numpy', numpy.__version__, '| scipy', scipy.__version__, '| pandas', pandas.__version__, '| matplotlib', matplotlib.__version__)" \
    || { echo "ERROR: ${RF_PY} lacks numpy, scipy, pandas or matplotlib." >&2; exit 2; }
export OMP_NUM_THREADS=1
export MPLBACKEND=Agg

# Roadmap marker (specs/roadmap/hpc_status.sh, stage I16 of specs/roadmap/ANN.yaml):
# inside a PBS job only; it never fails the job; ROADMAP_DISABLE=1 turns it off.
ROADMAP_HELPER="${RF_REPO_DIR}/../../specs/roadmap/hpc_status.sh"
if [ -n "${PBS_JOBID:-}" ] && [ "$RF_ROADMAP_OFF" != "1" ] && [ -f "$ROADMAP_HELPER" ]; then
    export ROADMAP_STAGE=I16
    export ROADMAP_N_TASKS="1"
    export ROADMAP_SCRIPT="hpc/replay_compare/submit_replay_figures.sh"
    . "$ROADMAP_HELPER" || true
    roadmap_job_start
    trap 'roadmap_job_end $?' EXIT
fi

mkdir -p "$RF_OUT" || { echo "ERROR: cannot create ${RF_OUT}." >&2; exit 2; }
"$RF_PY" "$RF_SCRIPT" "${RF_ARGS[@]}"
RF_EXIT=$?
if [ "$RF_SKIP_CONDA" != "1" ]; then
    set +u; conda deactivate; set -u
fi
exit $RF_EXIT
