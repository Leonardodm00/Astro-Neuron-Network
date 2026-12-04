#!/bin/bash
#PBS -S /bin/bash
#PBS -N replay_sets
#PBS -k eo
##########################################################################
# Replay job (SPEC Block 15): runs every vector of a replay plan, then reads
# every run back. DO NOT qsub this by hand: launch_replay.sh writes the plan
# and submits this job with qsub -v.
#
#     replay_sets.py run --plan PLAN --all --jobs JOBS   (a vector already done
#                                                         is skipped)
#     replay_sets.py verify --plan PLAN                  (replay_index.csv,
#                                                         replay_report.txt)
# The job exits with verify's status: 0 only when every planned run is ok.
#
# Variables (qsub -v, or the environment for bash):
#     REPO_DIR      the LindaColloDUP folder (required)
#     PLAN          <campaign>/replay_plan.json (required)
#     JOBS          vectors at once, NCPUS / N_SEEDS (required)
#     CONDA_ENV     default brian_final
#     DRYRUN=1      print the plan and exit
#     SKIP_CONDA=1  use python3 from PATH (tests outside davinci)
#     ROADMAP_DISABLE=1  no roadmap marker
#
# Every value the job needs is copied into an RP_* variable BEFORE the
# environment is activated, and only RP_* variables are read after it:
# conda's activation scripts export variables of their own (its compiler
# packages export BUILD and HOST; Block 14, job 2100916).
# Pure ASCII, LF line endings.
##########################################################################
set -u

RP_REPO_DIR="${REPO_DIR:-}"
RP_PLAN="${PLAN:-}"
RP_JOBS="${JOBS:-}"
RP_CONDA_ENV="${CONDA_ENV:-brian_final}"
RP_DRYRUN="${DRYRUN:-0}"
RP_SKIP_CONDA="${SKIP_CONDA:-0}"
RP_ROADMAP_OFF="${ROADMAP_DISABLE:-0}"
RP_TMPDIR="${TMPDIR:-}"
RP_TAG="${REPLAY_TAG:-replay}"

if [ -z "$RP_REPO_DIR" ] || [ -z "$RP_PLAN" ] || [ -z "$RP_JOBS" ]; then
    echo "ERROR: REPO_DIR, PLAN and JOBS must be set: submit via launch_replay.sh." >&2
    exit 2
fi
RP_DRIVER="${RP_REPO_DIR}/replay_sets.py"
if [ ! -f "$RP_DRIVER" ] || [ ! -f "${RP_REPO_DIR}/HPC_main_sweep.py" ]; then
    echo "ERROR: ${RP_REPO_DIR} lacks replay_sets.py or HPC_main_sweep.py." >&2
    exit 2
fi
if ! grep -q "def _apply_freeze(" "${RP_REPO_DIR}/HPC_main_sweep.py"; then
    echo "ERROR: ${RP_REPO_DIR}/HPC_main_sweep.py lacks the --freeze patch." >&2
    exit 2
fi
if [ ! -f "$RP_PLAN" ]; then
    echo "ERROR: plan ${RP_PLAN} not found." >&2
    exit 2
fi
if ! [ "$RP_JOBS" -ge 1 ] 2>/dev/null; then
    echo "ERROR: JOBS=${RP_JOBS} is not a positive integer." >&2
    exit 2
fi
cd "$RP_REPO_DIR" || exit 2
RP_SCRATCH=""
[ -n "$RP_TMPDIR" ] && RP_SCRATCH="${RP_TMPDIR}/brian2_replay_${RP_TAG}"

echo "replay job | host $(hostname) | job ${PBS_JOBID:-none}"
echo "plan     : ${RP_PLAN}"
echo "jobs     : ${RP_JOBS} vectors at once"
echo "scratch  : ${RP_SCRATCH:-<per sweep folder>}"
if [ "$RP_DRYRUN" = "1" ]; then
    echo "[dry run] python ${RP_DRIVER} run --plan ${RP_PLAN} --all --jobs ${RP_JOBS} --python <env python>${RP_SCRATCH:+ --scratch_root ${RP_SCRATCH}}"
    echo "[dry run] python ${RP_DRIVER} verify --plan ${RP_PLAN}"
    exit 0
fi

# ---- environment: from here on only RP_* variables are read ---------------
if [ "$RP_SKIP_CONDA" = "1" ]; then
    RP_PY="$(command -v python3 || true)"
else
    set +u                               # module/conda hooks may read unset variables
    module load python
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$RP_CONDA_ENV" || { echo "ERROR: conda activate ${RP_CONDA_ENV} failed." >&2; exit 2; }
    set -u
    # The interpreter comes from CONDA_PREFIX, never from a bare python on PATH
    # (a module-loaded system python can win on PATH; Blocks 4, 6 and 14).
    RP_PY="${CONDA_PREFIX:-}/bin/python"
fi
if [ -z "$RP_PY" ] || [ ! -x "$RP_PY" ]; then
    echo "ERROR: no usable python (${RP_PY:-none})." >&2
    exit 2
fi
"$RP_PY" -c "import sys, numpy, pandas; print('[env]', sys.executable, '| numpy', numpy.__version__, '| pandas', pandas.__version__)" \
    || { echo "ERROR: ${RP_PY} lacks numpy or pandas." >&2; exit 2; }
export OMP_NUM_THREADS=1
export MAKEFLAGS="-j1"
export MPLBACKEND=Agg

# Roadmap marker (specs/roadmap/hpc_status.sh, stage I15 of specs/roadmap/ANN.yaml):
# inside a PBS job only, it pushes "running" at the start and "done" or
# "failed" at the end to the hpc-status branch of origin. It never fails the
# job; ROADMAP_DISABLE=1 turns it off; runs outside PBS skip it.
ROADMAP_HELPER="${RP_REPO_DIR}/../../../specs/roadmap/hpc_status.sh"
if [ -n "${PBS_JOBID:-}" ] && [ "$RP_ROADMAP_OFF" != "1" ] && [ -f "$ROADMAP_HELPER" ]; then
    export ROADMAP_STAGE=I15
    export ROADMAP_N_TASKS="1"
    export ROADMAP_SCRIPT="hpc/Phenomenological_finalv1/LindaColloDUP/submit_replay.sh"
    . "$ROADMAP_HELPER" || true
    roadmap_job_start
    trap 'roadmap_job_end $?' EXIT
fi

RP_RUN_ARGS=(run --plan "$RP_PLAN" --all --jobs "$RP_JOBS" --python "$RP_PY")
[ -n "$RP_SCRATCH" ] && RP_RUN_ARGS+=(--scratch_root "$RP_SCRATCH")
"$RP_PY" "$RP_DRIVER" "${RP_RUN_ARGS[@]}"
RP_RUN_RC=$?
echo "[job] run exit ${RP_RUN_RC}; verifying"
"$RP_PY" "$RP_DRIVER" verify --plan "$RP_PLAN"
RP_EXIT=$?
if [ "$RP_SKIP_CONDA" != "1" ]; then
    set +u; conda deactivate; set -u
fi
exit $RP_EXIT
