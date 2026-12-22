#!/bin/bash
#PBS -S /bin/bash
#PBS -N astro_inspect
#PBS -k eo
#PBS -l select=1:ncpus=48
#PBS -l walltime=02:00:00
##########################################################################
# The astrocytes' event activity in a Full-mode campaign (specs/SPEC.md
# Block 25, decision D-026): reads the astrocyte events of every finished run
# and writes a one-page report, a per-run table and one figure to
# <campaign>/astro_inspect_<UTC>/. It changes nothing else.
#
# From the folder that holds this script (hpc/Phenomenological_finalv1 of the
# clone), first the plan (runs nothing), then the job:
#     DRYRUN=1 bash submit_astro_inspect.sh
#     qsub -q intel submit_astro_inspect.sh
# The report is printed in ~/astro_inspect.o<job id> too.
#
# Variables (qsub -v, or the environment for bash):
#     CAMPAIGN      campaign folder, absolute or relative to this folder
#                   (default GiuliaGate/campaign_cadex_hhgap_clamp_v1)
#     OUT           output folder (default <CAMPAIGN>/astro_inspect_<UTC>)
#     CONDA_ENV     default brian_final
#     DRYRUN=1      print the plan and exit
#     SKIP_CONDA=1  use python3 from PATH (tests outside davinci)
#     WORKERS       reading processes outside a job (default 4; in the job, its cores)
#
# Every value the job needs is copied into an AI_* variable BEFORE the
# environment is activated, and only AI_* variables are read after it: conda's
# activation scripts export variables of their own (SPEC Block 14, "Job").
##########################################################################
set -u

AI_REPO_DIR="${REPO_DIR:-${PBS_O_WORKDIR:-$PWD}}"
AI_CAMPAIGN_ARG="${CAMPAIGN:-GiuliaGate/campaign_cadex_hhgap_clamp_v1}"
AI_OUT_ARG="${OUT:-}"
AI_CONDA_ENV="${CONDA_ENV:-brian_final}"
AI_DRYRUN="${DRYRUN:-0}"
AI_SKIP_CONDA="${SKIP_CONDA:-0}"
if [ -n "${PBS_JOBID:-}" ]; then          # one reading process per core of the job
    AI_WORKERS="${PBS_NCPUS:-${NCPUS:-48}}"
else
    AI_WORKERS="${WORKERS:-4}"
fi

for f in astro_inspect.py astro_inspect_plots.py campaign_inspect.py ../range_check/range_analysis.py; do
    if [ ! -f "${AI_REPO_DIR}/${f}" ]; then
        echo "ERROR: ${AI_REPO_DIR} lacks ${f} (submit from hpc/Phenomenological_finalv1 of the clone, after git pull)." >&2
        exit 2
    fi
done
cd "$AI_REPO_DIR" || exit 2
if [ ! -d "$AI_CAMPAIGN_ARG" ]; then
    echo "ERROR: campaign folder ${AI_CAMPAIGN_ARG} not found (a relative path starts at ${AI_REPO_DIR})." >&2
    exit 2
fi
AI_CAMPAIGN="$(cd "$AI_CAMPAIGN_ARG" && pwd)"
AI_OUT="${AI_OUT_ARG:-${AI_CAMPAIGN}/astro_inspect_$(date -u +%Y%m%dT%H%M%SZ)}"
AI_SCRIPT="$(pwd)/astro_inspect.py"

echo "astrocyte check | host $(hostname) | job ${PBS_JOBID:-none}"
echo "campaign : ${AI_CAMPAIGN}"
echo "tasks    : $(find "$AI_CAMPAIGN" -mindepth 1 -maxdepth 1 -type d -name 'sweep_*' | wc -l) sweep folders"
echo "output   : ${AI_OUT}"
echo "command  : python ${AI_SCRIPT} ${AI_CAMPAIGN} --workers ${AI_WORKERS} --out ${AI_OUT}"
if [ "$AI_DRYRUN" = "1" ]; then
    echo "[dry run] nothing was run."
    exit 0
fi

# ---- environment: from here on only AI_* variables are read ---------------
if [ "$AI_SKIP_CONDA" = "1" ]; then
    AI_PY="$(command -v python3 || true)"
else
    set +u                               # module/conda hooks may read unset variables
    module load python
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$AI_CONDA_ENV" || { echo "ERROR: conda activate ${AI_CONDA_ENV} failed." >&2; exit 2; }
    set -u
    # The interpreter comes from CONDA_PREFIX, never from a bare python on PATH
    # (a module-loaded system python can win on PATH; Block 14's job does the same).
    AI_PY="${CONDA_PREFIX:-}/bin/python"
fi
if [ -z "$AI_PY" ] || [ ! -x "$AI_PY" ]; then
    echo "ERROR: no usable python (${AI_PY:-none})." >&2
    exit 2
fi
"$AI_PY" -c "import sys, numpy, pandas, scipy, matplotlib; print('[env]', sys.executable, '| numpy', numpy.__version__, '| pandas', pandas.__version__)" \
    || { echo "ERROR: ${AI_PY} lacks numpy, pandas, scipy or matplotlib." >&2; exit 2; }
export OMP_NUM_THREADS=1
export MPLBACKEND=Agg

"$AI_PY" "$AI_SCRIPT" "$AI_CAMPAIGN" --workers "$AI_WORKERS" --out "$AI_OUT"
AI_EXIT=$?
if [ "$AI_SKIP_CONDA" != "1" ]; then
    set +u; conda deactivate; set -u
fi
exit $AI_EXIT
