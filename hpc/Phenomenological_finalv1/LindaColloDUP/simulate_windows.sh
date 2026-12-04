#!/bin/bash
# =============================================================================
# simulate_windows.sh -- the replay chain in one command (SPEC Block 19,
# decision log D-009): the replay job of Block 15 (launch_replay.sh), then ONE
# post-processing job (submit_windows_post.sh) that waits for it and runs
# verify, the virtual MEA on every replayed run and Figures A and B
# (Blocks 16 and 17).
#
# Run on the login node, in the brian_final environment, from anywhere:
#
#     conda activate brian_final
#     REFRACTORY_CLAMP=yes DRYRUN=1 bash simulate_windows.sh   # prints everything, submits nothing
#     REFRACTORY_CLAMP=yes bash simulate_windows.sh            # submits the two jobs
#
# Settings (environment = default).
#   Everything launch_replay.sh reads reaches it unchanged through the
#   environment: REPLAY_TAG, SETS_CSV, QUEUE, NCPUS, WALLTIME, N_SEEDS,
#   CONDA_ENV, LIMIT, SIMTIME, C_MAX, REFRACTORY_CLAMP, PLAN_EXTRA,
#   SEED_SCAN_TREE, SEED_BASE_OVERRIDE, DRYRUN (see launch_replay.sh).
#   Its own:
#   POST_QUEUE      cpu        queue of the post-processing job
#   POST_NCPUS      24         its cores = MEA runs at once
#   POST_WALLTIME   04:00:00
#   RECORDINGS      (optional) the recorded-windows folder (SPEC Block 16;
#                   must hold recorded_windows_index.csv)
#   MEA_ARGS        "--n_side 3 --pitch 60 --edge 25 --fs 10110.09"
#                   options of process_campaign.py, space-separated
#   FIG_ARGS        (optional) options of make_replay_figures.py, e.g. "--t_skip 2"
#   PREPARE         0 | 1: with 1, and only when this folder has no
#                   HPC_main_sweep.py, copy the 7 pipeline files of
#                   APPLY_LCDUP.txt step 0 from the parent folder and run
#                   apply_freeze_patch.py and apply_box_patch.py; an existing
#                   pipeline file is never overwritten
#
# Outputs: <campaign>/windows_post.env (the post-processing job's settings),
# then, written by the jobs: <campaign>/mea/ (eap_library.npz and
# sweep_replay_task<kkkk>/topo_00000/mea_iter_0000<s>.npz) and
# <campaign>/replay_figures_<UTC>/.
#
# Exit status: 0 ok; 2 a missing file (this folder's scripts, the programs of
# hpc/MEA Traces/ and hpc/replay_compare/), a RECORDINGS folder without its
# index, a bad setting of its own, PREPARE failed; the launcher's own status
# when it is not 0 (2, 3, 4, 5: see launch_replay.sh); 4 no replay job id in
# the launcher's output, or the post-processing job not submitted.
# Pure ASCII, LF line endings.
# =============================================================================
set -u

DRYRUN="${DRYRUN:-0}"
_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LAUNCHER="${_HERE}/launch_replay.sh"
POST_JOB="${_HERE}/submit_windows_post.sh"
DRIVER="${_HERE}/replay_sets.py"
MEA_SRC="$(cd "${_HERE}/../.." && pwd)/MEA Traces"
FIG_SRC="$(cd "${_HERE}/../.." && pwd)/replay_compare"

POST_QUEUE="${POST_QUEUE:-cpu}"
POST_NCPUS="${POST_NCPUS:-24}"
POST_WALLTIME="${POST_WALLTIME:-04:00:00}"
RECORDINGS="${RECORDINGS:-}"
MEA_ARGS="${MEA_ARGS:-"--n_side 3 --pitch 60 --edge 25 --fs 10110.09"}"
FIG_ARGS="${FIG_ARGS:-}"
PREPARE="${PREPARE:-0}"

# --- 1. the files of the chain ------------------------------------------------
for f in "$LAUNCHER" "$POST_JOB" "$DRIVER" \
         "${MEA_SRC}/process_campaign.py" "${MEA_SRC}/eap_template_library.py" \
         "${FIG_SRC}/make_replay_figures.py"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
if [ -n "$RECORDINGS" ]; then
    if [ ! -f "${RECORDINGS}/recorded_windows_index.csv" ]; then
        echo "ERROR: RECORDINGS=${RECORDINGS} holds no recorded_windows_index.csv (SPEC Block 16)." >&2
        exit 2
    fi
    RECORDINGS="$(cd "$RECORDINGS" && pwd)"
fi
if ! [ "$POST_NCPUS" -ge 1 ] 2>/dev/null; then
    echo "ERROR: POST_NCPUS=${POST_NCPUS} is not a positive integer." >&2
    exit 2
fi
if [ "$PREPARE" != "0" ] && [ "$PREPARE" != "1" ]; then
    echo "ERROR: PREPARE=${PREPARE}: 0 or 1." >&2
    exit 2
fi
NL='
'
case "${RECORDINGS}${MEA_ARGS}${FIG_ARGS}" in
    *"$NL"*) echo "ERROR: RECORDINGS, MEA_ARGS or FIG_ARGS holds a line break." >&2; exit 2 ;;
esac
case "$_HERE" in
    *,*) echo "ERROR: ${_HERE} holds ',' (the qsub -v separator)." >&2; exit 2 ;;
esac

# --- 2. PREPARE=1: the pipeline copy of APPLY_LCDUP.txt step 0, then the patches
PIPELINE_FILES="HPC_main_sweep.py HPC_single_run.py ASD_fun_BD_cpp.py aggregate_sweep.py burst_metrics.py burst_plots.py synapse_pdist.csv"
if [ "$PREPARE" = "1" ]; then
    if [ -f "${_HERE}/HPC_main_sweep.py" ]; then
        echo "[prepare] ${_HERE}/HPC_main_sweep.py exists: nothing copied, no patch run."
    else
        _PARENT="$(cd "${_HERE}/.." && pwd)"
        for f in $PIPELINE_FILES; do
            if [ -e "${_HERE}/${f}" ]; then
                echo "[prepare] ${f} exists here: kept as it is."
            elif [ -f "${_PARENT}/${f}" ]; then
                cp "${_PARENT}/${f}" "${_HERE}/${f}" || { echo "ERROR: copying ${f} failed." >&2; exit 2; }
                echo "[prepare] copied ${f} from ${_PARENT}"
            else
                echo "ERROR: ${_PARENT}/${f} not found: cannot prepare the pipeline copy." >&2
                exit 2
            fi
        done
        for p in apply_freeze_patch.py apply_box_patch.py; do
            [ -f "${_HERE}/${p}" ] || { echo "ERROR: missing ${_HERE}/${p}" >&2; exit 2; }
            echo "[prepare] python3 ${p}"
            ( cd "$_HERE" && python3 "$p" ) || { echo "ERROR: ${p} failed (see above)." >&2; exit 2; }
        done
    fi
fi

# --- 3. the replay launcher, in this environment ---------------------------------
echo "============================================================"
echo "[windows] step 1 of 2: the replay (launch_replay.sh)"
exec 3>&1
LOUT="$(bash "$LAUNCHER" | tee /dev/fd/3; exit "${PIPESTATUS[0]}")"
LRC=$?
exec 3>&-
if [ "$LRC" -ne 0 ]; then
    echo "ERROR: launch_replay.sh exited ${LRC}; nothing more is submitted." >&2
    exit "$LRC"
fi
CAMPAIGN="$(printf '%s\n' "$LOUT" | sed -n 's/^campaign folder : //p' | tail -1)"
L_CONDA="$(printf '%s\n' "$LOUT" | sed -n 's/^conda env       : //p' | tail -1)"
if [ -z "$CAMPAIGN" ]; then
    echo "ERROR: no 'campaign folder :' line in the launcher's output." >&2
    exit 4
fi
CONDA_ENV_POST="${L_CONDA:-${CONDA_ENV:-brian_final}}"
PLAN="${CAMPAIGN}/replay_plan.json"
POST_ENV="${CAMPAIGN}/windows_post.env"
MEA_DIR="${CAMPAIGN}/mea"
case "$POST_ENV" in
    *,*) echo "ERROR: ${POST_ENV} holds ',' (the qsub -v separator)." >&2; exit 2 ;;
esac

echo "============================================================"
echo "[windows] step 2 of 2: post-processing (submit_windows_post.sh), after the replay job"
echo "queue / cores   : ${POST_QUEUE}, ${POST_NCPUS} cores (MEA runs at once), walltime ${POST_WALLTIME}"
echo "settings file   : ${POST_ENV}"
echo "  PLAN=${PLAN}"
echo "  CAMPAIGN=${CAMPAIGN}"
echo "  CONDA_ENV=${CONDA_ENV_POST}"
echo "  POST_NCPUS=${POST_NCPUS}"
echo "  RECORDINGS=${RECORDINGS}"
echo "  MEA_ARGS=${MEA_ARGS}"
echo "  FIG_ARGS=${FIG_ARGS}"
echo "  MEA_DIR=${MEA_DIR}"
POST_VARS="REPO_DIR=${_HERE},POST_ENV=${POST_ENV}"

if [ "$DRYRUN" = "1" ]; then
    echo "    [dry run] qsub -q ${POST_QUEUE} -l select=1:ncpus=${POST_NCPUS},walltime=${POST_WALLTIME} -W depend=afterany:<replay job id> -v \"${POST_VARS}\" ${POST_JOB}"
    echo "[dry run] the post-processing job is not submitted and ${POST_ENV} is not written."
    exit 0
fi

# --- 4. the replay job id, the settings file, ONE dependent job ----------------
RJID="$(printf '%s\n' "$LOUT" | sed -n 's/^stop    : qdel \([^[:space:]][^[:space:]]*\)[[:space:]]*$/\1/p' | tail -1)"
if [ -z "$RJID" ]; then
    echo "ERROR: no line 'stop    : qdel <job id>' in the launcher's output: the post-processing job is not submitted." >&2
    exit 4
fi
if [ ! -d "$CAMPAIGN" ]; then
    echo "ERROR: ${CAMPAIGN} not found after the launch (replay job ${RJID})." >&2
    exit 4
fi
{
    printf '%s=%s\n' PLAN "$PLAN"
    printf '%s=%s\n' CAMPAIGN "$CAMPAIGN"
    printf '%s=%s\n' CONDA_ENV "$CONDA_ENV_POST"
    printf '%s=%s\n' POST_NCPUS "$POST_NCPUS"
    printf '%s=%s\n' RECORDINGS "$RECORDINGS"
    printf '%s=%s\n' MEA_ARGS "$MEA_ARGS"
    printf '%s=%s\n' FIG_ARGS "$FIG_ARGS"
    printf '%s=%s\n' MEA_DIR "$MEA_DIR"
} > "$POST_ENV" || {
    echo "ERROR: cannot write ${POST_ENV}; the replay job ${RJID} is queued (qdel ${RJID} to stop it)." >&2
    exit 4
}
echo "settings        : ${POST_ENV} written"

PJID=$(qsub -q "$POST_QUEUE" -l "select=1:ncpus=${POST_NCPUS},walltime=${POST_WALLTIME}" \
            -W "depend=afterany:${RJID}" -v "$POST_VARS" "$POST_JOB")
QRC=$?
if [ "$QRC" -ne 0 ] || [ -z "$PJID" ]; then
    echo "ERROR: submitting the post-processing job failed (exit ${QRC}); the replay job ${RJID} is queued." >&2
    echo "       by hand: qsub -q ${POST_QUEUE} -l select=1:ncpus=${POST_NCPUS},walltime=${POST_WALLTIME} -W depend=afterany:${RJID} -v \"${POST_VARS}\" ${POST_JOB}" >&2
    exit 4
fi

# --- 5. summary -----------------------------------------------------------------
echo "============================================================"
echo "replay job      : ${RJID}   (log ~/replay_sets.o<number>)"
echo "post job        : ${PJID}   (log ~/windows_post.o<number>; starts when the replay job ends, ok or not)"
echo "outputs         : ${CAMPAIGN}/replay_index.csv, replay_report.txt"
echo "                  ${MEA_DIR}/sweep_replay_task<kkkk>/topo_00000/mea_iter_0000<s>.npz"
echo "                  ${CAMPAIGN}/replay_figures_<UTC>/"
echo "stop all: qdel ${RJID} ${PJID}"
