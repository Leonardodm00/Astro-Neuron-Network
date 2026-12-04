#!/bin/bash
#PBS -S /bin/bash
#PBS -N windows_post
#PBS -k eo
##########################################################################
# Post-processing job of the replay chain (SPEC Block 19): verify, the
# virtual MEA on every replayed run, Figures A and B. DO NOT qsub this by
# hand: simulate_windows.sh writes <campaign>/windows_post.env and submits
# this job with -W depend=afterany:<replay job id>.
#
#   (a) replay_sets.py verify --plan PLAN   (refreshes replay_index.csv and
#       replay_report.txt); no run ok -> exit 3
#   (b) virtual MEA: MEA_DIR/eap_library.npz built once when absent; then
#       process_campaign.py on each sweep_replay_task* folder that holds
#       topo_*/iter_*.npz (name exactly sweep_replay_task<digits>: a
#       <name>.partial-<UTC> folder is never processed nor counted), POST_NCPUS at a time, log MEA_DIR/<sweep>.log; a
#       sweep whose every iter_*.npz has its mea_iter_*.npz is skipped; a
#       failed MEA run is counted and named, and the job goes on
#   (c) make_replay_figures.py -> CAMPAIGN/replay_figures_<UTC>; failure -> exit 3
#   (d) last line: [windows] done: <a> of <b> planned runs ok, <c> MEA files,
#       <d> sweep folder(s) with a failed MEA run, figures in <folder>
# Exit status: 0 when a = b and d = 0; 1 when the figures were written but
# a < b or d > 0; 2 a refused start (a missing file or variable); 3 as above.
#
# Variables (qsub -v, or the environment for bash):
#     REPO_DIR      the LindaColloDUP folder (required)
#     POST_ENV      <campaign>/windows_post.env (required): lines KEY=VALUE,
#                   read as text (never sourced): PLAN, CAMPAIGN, CONDA_ENV,
#                   POST_NCPUS, RECORDINGS, MEA_ARGS, FIG_ARGS, MEA_DIR
#     DRYRUN=1      print the steps and exit
#     SKIP_CONDA=1  use python3 from PATH (tests outside davinci)
#     ROADMAP_DISABLE=1  no roadmap marker
#
# Every value the job needs is copied into a WP_* variable BEFORE the
# environment is activated, and only WP_* variables are read after it:
# conda's activation scripts export variables of their own (its compiler
# packages export BUILD and HOST; Block 14, job 2100916).
# Pure ASCII, LF line endings.
##########################################################################
set -u

WP_REPO_DIR="${REPO_DIR:-}"
WP_POST_ENV="${POST_ENV:-}"
WP_DRYRUN="${DRYRUN:-0}"
WP_SKIP_CONDA="${SKIP_CONDA:-0}"
WP_ROADMAP_OFF="${ROADMAP_DISABLE:-0}"

if [ -z "$WP_REPO_DIR" ] || [ -z "$WP_POST_ENV" ]; then
    echo "ERROR: REPO_DIR and POST_ENV must be set: submit via simulate_windows.sh." >&2
    exit 2
fi
if [ ! -f "$WP_POST_ENV" ]; then
    echo "ERROR: settings file ${WP_POST_ENV} not found." >&2
    exit 2
fi

# ---- the settings file, read as text: KEY=VALUE, the value is everything
# after the first '=' (it may hold spaces and '=') -------------------------
WP_PLAN=""; WP_CAMPAIGN=""; WP_CONDA_ENV=""; WP_NCPUS=""
WP_RECORDINGS=""; WP_MEA_ARGS=""; WP_FIG_ARGS=""; WP_MEA_DIR=""
WP_SEEN=" "
while IFS= read -r WP_LINE || [ -n "$WP_LINE" ]; do
    case "$WP_LINE" in
        ''|'#'*) continue ;;
        *=*) ;;
        *) echo "ERROR: ${WP_POST_ENV}: line without '=': ${WP_LINE}" >&2; exit 2 ;;
    esac
    WP_KEY="${WP_LINE%%=*}"
    WP_VAL="${WP_LINE#*=}"
    case "$WP_KEY" in
        PLAN) WP_PLAN="$WP_VAL" ;;
        CAMPAIGN) WP_CAMPAIGN="$WP_VAL" ;;
        CONDA_ENV) WP_CONDA_ENV="$WP_VAL" ;;
        POST_NCPUS) WP_NCPUS="$WP_VAL" ;;
        RECORDINGS) WP_RECORDINGS="$WP_VAL" ;;
        MEA_ARGS) WP_MEA_ARGS="$WP_VAL" ;;
        FIG_ARGS) WP_FIG_ARGS="$WP_VAL" ;;
        MEA_DIR) WP_MEA_DIR="$WP_VAL" ;;
        *) echo "ERROR: ${WP_POST_ENV}: unknown key ${WP_KEY}" >&2; exit 2 ;;
    esac
    WP_SEEN="${WP_SEEN}${WP_KEY} "
done < "$WP_POST_ENV"
for WP_K in PLAN CAMPAIGN CONDA_ENV POST_NCPUS RECORDINGS MEA_ARGS FIG_ARGS MEA_DIR; do
    case "$WP_SEEN" in
        *" ${WP_K} "*) ;;
        *) echo "ERROR: ${WP_POST_ENV} lacks the key ${WP_K}." >&2; exit 2 ;;
    esac
done
if [ -z "$WP_PLAN" ] || [ -z "$WP_CAMPAIGN" ] || [ -z "$WP_CONDA_ENV" ] \
   || [ -z "$WP_NCPUS" ] || [ -z "$WP_MEA_DIR" ]; then
    echo "ERROR: ${WP_POST_ENV}: PLAN, CAMPAIGN, CONDA_ENV, POST_NCPUS and MEA_DIR must not be empty." >&2
    exit 2
fi

WP_DRIVER="${WP_REPO_DIR}/replay_sets.py"
WP_MEA_SRC="${WP_REPO_DIR}/../../MEA Traces"
WP_FIG_SRC="${WP_REPO_DIR}/../../replay_compare"
WP_MEA_PROG="${WP_MEA_SRC}/process_campaign.py"
WP_LIB_PROG="${WP_MEA_SRC}/eap_template_library.py"
WP_FIG_PROG="${WP_FIG_SRC}/make_replay_figures.py"
for f in "$WP_DRIVER" "$WP_MEA_PROG" "$WP_LIB_PROG" "$WP_FIG_PROG" "$WP_PLAN"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
if [ ! -d "$WP_CAMPAIGN" ]; then
    echo "ERROR: campaign folder ${WP_CAMPAIGN} not found." >&2
    exit 2
fi
if ! [ "$WP_NCPUS" -ge 1 ] 2>/dev/null; then
    echo "ERROR: POST_NCPUS=${WP_NCPUS} is not a positive integer." >&2
    exit 2
fi
if [ -n "$WP_RECORDINGS" ] && [ ! -f "${WP_RECORDINGS}/recorded_windows_index.csv" ]; then
    echo "ERROR: ${WP_RECORDINGS}/recorded_windows_index.csv not found." >&2
    exit 2
fi
read -r -a WP_MEA_ARR <<< "$WP_MEA_ARGS"
read -r -a WP_FIG_ARR <<< "$WP_FIG_ARGS"
WP_LIB="${WP_MEA_DIR}/eap_library.npz"
WP_FIG_OUT="${WP_CAMPAIGN}/replay_figures_$(date -u +%Y%m%dT%H%M%SZ)"
cd "$WP_REPO_DIR" || exit 2

echo "windows post job | host $(hostname) | job ${PBS_JOBID:-none}"
echo "plan       : ${WP_PLAN}"
echo "campaign   : ${WP_CAMPAIGN}"
echo "mea        : ${WP_MEA_DIR} (${WP_NCPUS} at once; options: ${WP_MEA_ARGS:-<none>})"
echo "recordings : ${WP_RECORDINGS:-<none: recording rows empty>}"
echo "figures    : ${WP_FIG_OUT} (options: ${WP_FIG_ARGS:-<none>})"
if [ "$WP_DRYRUN" = "1" ]; then
    echo "[windows] (a) [dry run] python ${WP_DRIVER} verify --plan ${WP_PLAN}"
    echo "[windows] (b) [dry run] python ${WP_LIB_PROG} --out ${WP_LIB}   (only when absent)"
    echo "[windows] (b) [dry run] for each sweep_replay_task* with runs: python ${WP_MEA_PROG} --campaign <sweep> --out ${WP_MEA_DIR}/<sweep name> --library ${WP_LIB} --workers 1 ${WP_MEA_ARGS}"
    echo "[windows] (c) [dry run] python ${WP_FIG_PROG} --campaign ${WP_CAMPAIGN} --mea ${WP_MEA_DIR} --out ${WP_FIG_OUT}${WP_RECORDINGS:+ --recordings ${WP_RECORDINGS}} ${WP_FIG_ARGS}"
    exit 0
fi

# ---- environment: from here on only WP_* variables are read ---------------
if [ "$WP_SKIP_CONDA" = "1" ]; then
    WP_PY="$(command -v python3 || true)"
else
    set +u                               # module/conda hooks may read unset variables
    module load python
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$WP_CONDA_ENV" || { echo "ERROR: conda activate ${WP_CONDA_ENV} failed." >&2; exit 2; }
    set -u
    # The interpreter comes from CONDA_PREFIX, never from a bare python on PATH
    # (a module-loaded system python can win on PATH; Blocks 4, 6 and 14).
    WP_PY="${CONDA_PREFIX:-}/bin/python"
fi
if [ -z "$WP_PY" ] || [ ! -x "$WP_PY" ]; then
    echo "ERROR: no usable python (${WP_PY:-none})." >&2
    exit 2
fi
"$WP_PY" -c "import sys, numpy, scipy, pandas, matplotlib; print('[env]', sys.executable, '| numpy', numpy.__version__, '| scipy', scipy.__version__, '| pandas', pandas.__version__, '| matplotlib', matplotlib.__version__)" \
    || { echo "ERROR: ${WP_PY} lacks numpy, scipy, pandas or matplotlib." >&2; exit 2; }
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MPLBACKEND=Agg

# Roadmap marker (specs/roadmap/hpc_status.sh, stage I16 of specs/roadmap/ANN.yaml):
# inside a PBS job only, it pushes "running" at the start and "done" or
# "failed" at the end to the hpc-status branch of origin. It never fails the
# job; ROADMAP_DISABLE=1 turns it off; runs outside PBS skip it.
ROADMAP_HELPER="${WP_REPO_DIR}/../../../specs/roadmap/hpc_status.sh"
if [ -n "${PBS_JOBID:-}" ] && [ "$WP_ROADMAP_OFF" != "1" ] && [ -f "$ROADMAP_HELPER" ]; then
    export ROADMAP_STAGE=I16
    export ROADMAP_N_TASKS="1"
    export ROADMAP_SCRIPT="hpc/Phenomenological_finalv1/LindaColloDUP/submit_windows_post.sh"
    . "$ROADMAP_HELPER" || true
    roadmap_job_start
    trap 'roadmap_job_end $?' EXIT
fi

wp_finish() {                            # $1 exit status; conda deactivated first
    if [ "$WP_SKIP_CONDA" != "1" ]; then
        set +u; conda deactivate; set -u
    fi
    exit "$1"
}

# ---- (a) verify ---------------------------------------------------------------
echo "[windows] (a) verify: ${WP_DRIVER} verify --plan ${WP_PLAN}"
WP_VOUT="$("$WP_PY" "$WP_DRIVER" verify --plan "$WP_PLAN" 2>&1)"
WP_VRC=$?
printf '%s\n' "$WP_VOUT"
WP_VLINE="$(printf '%s\n' "$WP_VOUT" | grep '^\[replay\] verify: ' | tail -1)"
WP_A="$(printf '%s\n' "$WP_VLINE" | sed -n 's/^\[replay\] verify: \([0-9][0-9]*\) of \([0-9][0-9]*\) planned runs ok.*$/\1/p')"
WP_B="$(printf '%s\n' "$WP_VLINE" | sed -n 's/^\[replay\] verify: \([0-9][0-9]*\) of \([0-9][0-9]*\) planned runs ok.*$/\2/p')"
if [ -z "$WP_A" ] || [ -z "$WP_B" ]; then
    echo "[windows] (a) verify exited ${WP_VRC} without its summary line: no run can be used." >&2
    echo "[windows] stopped: verify failed; nothing processed."
    wp_finish 3
fi
echo "[windows] (a) verify exit ${WP_VRC}: ${WP_A} of ${WP_B} planned runs ok"
if [ "$WP_A" -lt 1 ]; then
    echo "[windows] stopped: 0 of ${WP_B} planned runs ok; no MEA run, no figure (see ${WP_CAMPAIGN}/replay_report.txt)."
    wp_finish 3
fi

# ---- (b) the virtual MEA --------------------------------------------------------
mkdir -p "$WP_MEA_DIR" || { echo "[windows] stopped: cannot create ${WP_MEA_DIR}."; wp_finish 3; }
if [ -f "$WP_LIB" ]; then
    echo "[windows] (b) template library: ${WP_LIB} exists, kept"
else
    echo "[windows] (b) template library: building ${WP_LIB}"
    ( cd "$WP_MEA_DIR" && "$WP_PY" "$WP_LIB_PROG" --out "$WP_LIB" )
    if [ $? -ne 0 ] || [ ! -f "$WP_LIB" ]; then
        echo "[windows] stopped: the template library could not be built; no MEA run, no figure."
        wp_finish 3
    fi
fi

wp_is_sweep() {                          # $1 folder name: exactly sweep_replay_task<digits>
    case "$1" in
        sweep_replay_task*) ;;
        *) return 1 ;;
    esac
    case "${1#sweep_replay_task}" in
        ''|*[!0-9]*) return 1 ;;
    esac
    return 0
}
WP_TODO=()
WP_N_SKIP=0
for WP_SW in "$WP_CAMPAIGN"/sweep_replay_task*; do
    [ -d "$WP_SW" ] || continue
    WP_NAME="$(basename "$WP_SW")"
    # only sweep_replay_task<digits>: a <name>.partial-<UTC> folder (Block 15)
    # holds the runs of an interrupted attempt and is never processed (amendment 5)
    wp_is_sweep "$WP_NAME" || { echo "[windows] (b) ${WP_NAME}: not a sweep_replay_task<digits> folder, ignored"; continue; }
    WP_N_IT=0
    WP_N_MISS=0
    for WP_IT in "$WP_SW"/topo_*/iter_*.npz; do
        [ -f "$WP_IT" ] || continue
        WP_N_IT=$((WP_N_IT + 1))
        WP_TOPO="$(basename "$(dirname "$WP_IT")")"
        [ -f "${WP_MEA_DIR}/${WP_NAME}/${WP_TOPO}/mea_$(basename "$WP_IT")" ] || WP_N_MISS=$((WP_N_MISS + 1))
    done
    if [ "$WP_N_IT" -eq 0 ]; then
        echo "[windows] (b) ${WP_NAME}: no run, nothing to do"
    elif [ "$WP_N_MISS" -eq 0 ]; then
        echo "[windows] (b) ${WP_NAME}: all ${WP_N_IT} run(s) have their MEA file, skipped"
        WP_N_SKIP=$((WP_N_SKIP + 1))
    else
        WP_TODO+=("$WP_SW")
    fi
done
echo "[windows] (b) ${#WP_TODO[@]} sweep folder(s) to process, ${WP_N_SKIP} already done, ${WP_NCPUS} at once"

wp_mea_one() {                           # $1 sweep folder; the exit status is the log's last line
    local name log
    name="$(basename "$1")"
    log="${WP_MEA_DIR}/${name}.log"
    "$WP_PY" "$WP_MEA_PROG" --campaign "$1" --out "${WP_MEA_DIR}/${name}" --library "$WP_LIB" \
        --workers 1 ${WP_MEA_ARR[@]+"${WP_MEA_ARR[@]}"} > "$log" 2>&1
    echo "[windows] process_campaign exit $?" >> "$log"
}
for WP_SW in ${WP_TODO[@]+"${WP_TODO[@]}"}; do
    while [ "$(jobs -rp | wc -l)" -ge "$WP_NCPUS" ]; do
        wait -n 2>/dev/null || sleep 1
    done
    echo "[windows] (b) MEA: $(basename "$WP_SW")"
    wp_mea_one "$WP_SW" &
done
wait

WP_FAILED=()
for WP_SW in ${WP_TODO[@]+"${WP_TODO[@]}"}; do
    WP_NAME="$(basename "$WP_SW")"
    WP_LAST="$(tail -n 1 "${WP_MEA_DIR}/${WP_NAME}.log" 2>/dev/null)"
    if [ "$WP_LAST" != "[windows] process_campaign exit 0" ]; then
        WP_FAILED+=("$WP_NAME")
        echo "[windows] (b) FAILED MEA run: ${WP_NAME} (${WP_LAST:-no log}; see ${WP_MEA_DIR}/${WP_NAME}.log)"
    fi
done
WP_C=0
for WP_F in "$WP_MEA_DIR"/sweep_replay_task*/topo_*/mea_iter_*.npz; do
    [ -f "$WP_F" ] || continue
    wp_is_sweep "$(basename "$(dirname "$(dirname "$WP_F")")")" && WP_C=$((WP_C + 1))
done
WP_D=${#WP_FAILED[@]}
echo "[windows] (b) ${WP_C} MEA file(s); ${WP_D} sweep folder(s) with a failed MEA run${WP_FAILED[@]+: ${WP_FAILED[*]}}"

# ---- (c) figures ----------------------------------------------------------------
WP_FIG_ARGV=(--campaign "$WP_CAMPAIGN" --mea "$WP_MEA_DIR" --out "$WP_FIG_OUT")
[ -n "$WP_RECORDINGS" ] && WP_FIG_ARGV+=(--recordings "$WP_RECORDINGS")
[ "${#WP_FIG_ARR[@]}" -gt 0 ] && WP_FIG_ARGV+=("${WP_FIG_ARR[@]}")
echo "[windows] (c) figures: ${WP_FIG_PROG} ${WP_FIG_ARGV[*]}"
"$WP_PY" "$WP_FIG_PROG" "${WP_FIG_ARGV[@]}"
WP_FRC=$?
if [ "$WP_FRC" -ne 0 ]; then
    echo "[windows] stopped: make_replay_figures.py exited ${WP_FRC}; ${WP_A} of ${WP_B} planned runs ok, ${WP_C} MEA files, ${WP_D} sweep folder(s) with a failed MEA run."
    wp_finish 3
fi

# ---- (d) summary ----------------------------------------------------------------
WP_EXIT=0
if [ "$WP_A" -ne "$WP_B" ] || [ "$WP_D" -gt 0 ]; then
    WP_EXIT=1
fi
echo "[windows] done: ${WP_A} of ${WP_B} planned runs ok, ${WP_C} MEA files, ${WP_D} sweep folder(s) with a failed MEA run, figures in ${WP_FIG_OUT}"
wp_finish "$WP_EXIT"
