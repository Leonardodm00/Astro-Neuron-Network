#!/bin/bash
# =============================================================================
# launch_window_replays.sh -- one simulation per row of a hierarchy's sets file,
# the wells first (SPEC Block 23; decision log D-023). First use: DUP15 DIV 35,
# hier_parameter_sets.csv, 292 rows (16 wells + 276 recorded windows), 180 s each.
#
# Run on the login node, in the brian_final environment, from anywhere:
#
#     conda activate brian_final
#     DRYRUN=1 bash launch_window_replays.sh     # checks everything, submits nothing
#     bash launch_window_replays.sh              # the plan, then three jobs
#
#   wr_wells     the first level of LEVELS (the 16 wells), one job
#   wr_windows   the other levels, a job array; it may start once wr_wells has
#                started (-W depend=after)
#   wr_post      when both have ended: reads every run back (replay_index.csv,
#                replay_report.txt), then the virtual MEA of every run
#                (submit_windows_post.sh, SPEC Block 19; its Figures A and B off)
# The figures, one page per recorded window, are launch_window_figures.sh's
# (hpc/replay_compare/, SPEC Block 24).
#
# The code that runs is campaign n02's: a copy of the root pipeline with the
# three patches, built here, checked against n02's sha256 and kept in
# <campaign>/lib/. This folder's own HPC_main_sweep.py is neither read nor
# changed. A parameter outside n02's prior box (U_0_sr above 0.7) runs as given.
#
# Settings (environment = default):
#   TAG             dup15div35_hier  -> campaign_replay_<tag>/ in this folder
#   HIER_DIR        /davinci-1/home/ldellamea/runs/dup15div35/regions_p3/looks/N/hier
#                   (hier_parameter_sets.csv and hier_windows.csv)
#   CLASS_NAMES     plate1481,plate2013,plate2816   the condition of cls 0, 1, 2
#   LEVELS          well,window     the levels to run, the first one first
#   QUEUE           intel (48-core nodes; cpu has them too)
#   WELL_NCPUS 16, WELL_MEM 64gb
#   WIN_NCPUS 48, WIN_MEM 180gb     cores and memory of one array task
#   ROUNDS          1   runs per core, one after the other: 2 halves the number of
#                       tasks and doubles their time
#   WALLTIME        04:00:00   (a 180 s run at conn_prob 0.2 took 12 min on one
#                   sandbox core, 2026-12-22; the time grows with conn_prob, up to
#                   about 21 min at 0.4 there; davinci with a full node: not timed)
#   POST_QUEUE (QUEUE), POST_NCPUS 24, POST_MEM 96gb, POST_WALLTIME 02:00:00
#                   (the virtual MEA of a run: 7 s on one sandbox core)
#   MEA_ARGS        "--n_side 3 --pitch 60 --edge 25 --fs 10110.09"  (DUP15HD)
#   SIMTIME 180 (s), C_MAX 350 (um), CONDA_ENV brian_final
#   SEED_SCAN_TREE  /davinci-1/home/ldellamea/ANN (the seed guard, Block 7)
#   SEED_BASE_OVERRIDE <n>          replay a launch's seeds
#   ALLOW_OTHER_CODE=1              go on when the code is not n02's
#   DRYRUN=1        prints the plan's summary and the qsub lines; submits nothing,
#                   leaves no campaign folder (the seed span stays reserved in the
#                   ledger with the note DRYRUN-not-submitted)
#
# Exit status: 0 ok; 2 a missing file, no usable python; 4 the code is not
# n02's, bad settings, an existing campaign, the plan refused, a failed
# submission; 5 the seed allocation. Pure ASCII, LF line endings.
# =============================================================================
set -u

DRYRUN="${DRYRUN:-0}"
_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
_ROOT="$(cd "${_HERE}/.." && pwd)"
DRIVER="${_HERE}/replay_sets.py"
WORKER="${_HERE}/submit_replay.sh"
POST_JOB="${_HERE}/submit_windows_post.sh"
SEED_ALLOC="${_HERE}/seed_alloc.py"

TAG="${TAG:-dup15div35_hier}"
HIER_DIR="${HIER_DIR:-/davinci-1/home/ldellamea/runs/dup15div35/regions_p3/looks/N/hier}"
CLASS_NAMES="${CLASS_NAMES:-plate1481,plate2013,plate2816}"
LEVELS="${LEVELS:-well,window}"
QUEUE="${QUEUE:-intel}"
WELL_NCPUS="${WELL_NCPUS:-16}"; WELL_MEM="${WELL_MEM:-64gb}"
WIN_NCPUS="${WIN_NCPUS:-48}";   WIN_MEM="${WIN_MEM:-180gb}"
ROUNDS="${ROUNDS:-1}"
WALLTIME="${WALLTIME:-04:00:00}"
POST_QUEUE="${POST_QUEUE:-$QUEUE}"
POST_NCPUS="${POST_NCPUS:-24}"; POST_MEM="${POST_MEM:-96gb}"
POST_WALLTIME="${POST_WALLTIME:-02:00:00}"
MEA_ARGS="${MEA_ARGS:-"--n_side 3 --pitch 60 --edge 25 --fs 10110.09"}"
SIMTIME="${SIMTIME:-180}"
C_MAX="${C_MAX:-350}"
CONDA_ENV="${CONDA_ENV:-brian_final}"
SEED_SCAN_TREE="${SEED_SCAN_TREE:-/davinci-1/home/ldellamea/ANN}"
ALLOW_OTHER_CODE="${ALLOW_OTHER_CODE:-0}"

SETS_CSV="${HIER_DIR}/hier_parameter_sets.csv"
WINDOWS_CSV="${HIER_DIR}/hier_windows.csv"
PIPELINE_FILES="HPC_main_sweep.py HPC_single_run.py ASD_fun_BD_cpp.py aggregate_sweep.py burst_metrics.py burst_plots.py synapse_pdist.csv"
PATCHES="apply_freeze_patch.py apply_box_patch.py apply_n02_ranges_patch.py"
# sha256 of campaign n02's files (HANDOFF_2026-12-12_ANN_reply_to_SBI_n02_facts.md, section 7)
N02_SHA="e7a6aa4094c6eff0f85fefbc66ac3f8b5ce3d3e1f33258ae186e00d7ae467adc  HPC_main_sweep.py
a6b93cef23564de49d873054b7229e2311855aa3c0f524a7ad1f363de0110873  HPC_single_run.py
24ce0c3bf535e5a7e15a56bf24ec73db062901890ec140a942da699e761e7638  ASD_fun_BD_cpp.py
2845430bbccc1bcc74da815c78ffcc1f5bf28300c38281a47efd08b8c18efd0e  synapse_pdist.csv"

# --- 1. files and settings ------------------------------------------------------
for f in "$DRIVER" "$WORKER" "$POST_JOB" "$SEED_ALLOC" "$SETS_CSV" "$WINDOWS_CSV"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
for f in $PIPELINE_FILES; do
    [ -f "${_ROOT}/${f}" ] || { echo "ERROR: missing ${_ROOT}/${f}" >&2; exit 2; }
done
for f in $PATCHES; do
    [ -f "${_HERE}/${f}" ] || { echo "ERROR: missing ${_HERE}/${f}" >&2; exit 2; }
done
for v in WELL_NCPUS WIN_NCPUS ROUNDS POST_NCPUS; do
    if ! [ "${!v}" -ge 1 ] 2>/dev/null; then
        echo "ERROR: ${v}=${!v} is not a positive integer." >&2; exit 4
    fi
done
if ! printf '%s' "$TAG" | grep -Eq '^[A-Za-z0-9_.-]+$'; then
    echo "ERROR: TAG='${TAG}' may hold only letters, digits, '_', '.', '-'." >&2; exit 4
fi
case "$LEVELS" in
    *,*) ;;
    *) echo "ERROR: LEVELS=${LEVELS}: name at least two levels, the first to run first." >&2; exit 4 ;;
esac
CAMPAIGN="${_HERE}/campaign_replay_${TAG}"
PLAN="${CAMPAIGN}/replay_plan.json"
case "${_HERE}${CONDA_ENV}" in
    *,*|*' '*) echo "ERROR: ${_HERE} or CONDA_ENV holds ',' or a space (qsub -v)." >&2; exit 4 ;;
esac
if [ -e "$CAMPAIGN" ]; then
    if [ "$DRYRUN" = "1" ]; then
        echo "WARNING: ${CAMPAIGN} already exists: the real launch would be refused." >&2
    else
        echo "ERROR: ${CAMPAIGN} already exists; choose a new TAG." >&2; exit 4
    fi
fi
PY="$(command -v python3 || true)"
if [ -z "$PY" ] || ! "$PY" -c "import numpy, pandas, brian2" >/dev/null 2>&1; then
    echo "ERROR: the active python (${PY:-none}) cannot import numpy, pandas and brian2." >&2
    echo "       Run  conda activate ${CONDA_ENV}  first." >&2
    exit 2
fi

# --- 2. campaign n02's code, in a copy of its own ------------------------------------
STAGE="$(mktemp -d "${_HERE}/.window_replays.XXXXXX")" || { echo "ERROR: no staging folder." >&2; exit 2; }
trap 'rm -rf "$STAGE"' EXIT
mkdir "${STAGE}/lib"
for f in $PIPELINE_FILES; do
    cp "${_ROOT}/${f}" "${STAGE}/lib/${f}" || { echo "ERROR: copying ${f} failed." >&2; exit 2; }
done
for p in $PATCHES; do
    OUT="$("$PY" "${_HERE}/${p}" --file "${STAGE}/lib/HPC_main_sweep.py" 2>&1)" || {
        printf '%s\n' "$OUT" >&2; echo "ERROR: ${p} failed on the copy." >&2; exit 4; }
done
rm -f "${STAGE}"/lib/*.bak-*
echo "------------------------------------------------------------"
CODE="campaign n02's (4 of 4 sha256 equal)"
if ! CHECK="$(cd "${STAGE}/lib" && printf '%s\n' "$N02_SHA" | sha256sum -c - 2>&1)"; then
    printf '%s\n' "$CHECK" | grep -v ': OK$' >&2
    if [ "$ALLOW_OTHER_CODE" != "1" ]; then
        echo "ERROR: the root pipeline of this clone, patched, is not campaign n02's." >&2
        echo "       ALLOW_OTHER_CODE=1 runs it all the same." >&2
        exit 4
    fi
    CODE="NOT campaign n02's (ALLOW_OTHER_CODE=1)"
fi
echo "code            : ${CODE}"

# --- 3. the sets against that code; the levels' ranges ----------------------------------
PLAN_OPTS=(--sets "$SETS_CSV" --windows "$WINDOWS_CSV" --class_names "$CLASS_NAMES"
           --levels "$LEVELS" --tag "$TAG" --out "$CAMPAIGN" --simtime "$SIMTIME" --c_max "$C_MAX")
DRY_OUT="$("$PY" -W ignore "$DRIVER" plan "${PLAN_OPTS[@]}" --lib_dir "${STAGE}/lib" --seed_base 0 --dry)"
DRY_RC=$?
printf '%s\n' "$DRY_OUT" | grep -v -e '^\[replay\] seed_master' -e '^\[replay\] library'
if [ "$DRY_RC" -ne 0 ]; then
    echo "ERROR: the plan was refused (exit ${DRY_RC}); see the problems above." >&2; exit 4
fi
N_VEC="$(printf '%s\n' "$DRY_OUT" | sed -n 's/^\[replay\] n_vectors=\([0-9][0-9]*\)$/\1/p')"
FIRST="${LEVELS%%,*}"
N_FIRST="$(printf '%s\n' "$DRY_OUT" | sed -n "s/^\[replay\] range ${FIRST}=0:\([0-9][0-9]*\)\$/\1/p")"
N_SEEDS="$(printf '%s\n' "$DRY_OUT" | sed -n 's/^\[replay\] runs  *: [0-9][0-9]* vectors x \([0-9][0-9]*\) seeds.*$/\1/p')"
if [ -z "$N_VEC" ] || [ -z "$N_FIRST" ] || [ -z "$N_SEEDS" ] || [ "$N_FIRST" -ge "$N_VEC" ]; then
    echo "ERROR: could not read the ranges from the plan's summary." >&2; exit 4
fi
if [ "$WELL_NCPUS" -lt "$N_SEEDS" ] || [ "$WIN_NCPUS" -lt "$N_SEEDS" ]; then
    echo "ERROR: fewer cores than run seeds per set (${N_SEEDS})." >&2; exit 4
fi
WELL_JOBS=$(( WELL_NCPUS / N_SEEDS ))
WIN_JOBS=$(( WIN_NCPUS / N_SEEDS ))
N_REST=$(( N_VEC - N_FIRST ))
N_TASKS=$(( (N_REST + WIN_JOBS * ROUNDS - 1) / (WIN_JOBS * ROUNDS) ))
CHUNK=$(( (N_REST + N_TASKS - 1) / N_TASKS ))

# --- 4. seeds: one seed_master per set (as launch_replay.sh) ------------------------------
SEED_LEDGER="${_HERE}/artifacts/seed_ledger.tsv"
LAUNCH_ID="$(date -u +%Y%m%dT%H%M%SZ)-$(head -c4 /dev/urandom | od -An -tx1 | tr -d ' \n')"
DRYNOTE=""
[ "$DRYRUN" = "1" ] && DRYNOTE="DRYRUN-not-submitted"
LAUNCH_BASE=$("$PY" "$SEED_ALLOC" --span "$N_VEC" --seed-max 2147483647 \
    --root "$_HERE" --ledger "$SEED_LEDGER" --scan-tree "$SEED_SCAN_TREE" \
    --launch-id "$LAUNCH_ID" --tag "replay_${TAG}" \
    ${DRYNOTE:+--note "$DRYNOTE"} \
    ${SEED_BASE_OVERRIDE:+--override "$SEED_BASE_OVERRIDE"})
if [ -z "$LAUNCH_BASE" ]; then
    echo "ERROR: seed_alloc.py failed to allocate a seed range." >&2; exit 5
fi

# --- 5. what will be submitted ---------------------------------------------------------
LIB="${CAMPAIGN}/lib"
VARS="REPO_DIR=${_HERE},LIB_DIR=${LIB},PLAN=${PLAN},CONDA_ENV=${CONDA_ENV},REPLAY_TAG=${TAG},ROADMAP_DISABLE=1"
V_FIRST="${VARS},JOBS=${WELL_JOBS},RANGE_FROM=0,RANGE_TO=${N_FIRST},CHUNK=${N_FIRST}"
V_REST="${VARS},JOBS=${WIN_JOBS},RANGE_FROM=${N_FIRST},RANGE_TO=${N_VEC},CHUNK=${CHUNK}"
POST_ENV="${CAMPAIGN}/windows_post.env"
MEA_DIR="${CAMPAIGN}/mea"
V_POST="REPO_DIR=${_HERE},POST_ENV=${POST_ENV},ROADMAP_DISABLE=1"
Q_FIRST=(-N wr_wells -q "$QUEUE" -l "select=1:ncpus=${WELL_NCPUS}:mem=${WELL_MEM},walltime=${WALLTIME}")
Q_REST=(-N wr_windows -q "$QUEUE" -l "select=1:ncpus=${WIN_NCPUS}:mem=${WIN_MEM},walltime=${WALLTIME}")
[ "$N_TASKS" -gt 1 ] && Q_REST+=(-J "0-$((N_TASKS - 1))")
Q_POST=(-N wr_post -q "$POST_QUEUE" -l "select=1:ncpus=${POST_NCPUS}:mem=${POST_MEM},walltime=${POST_WALLTIME}")

echo "============================================================"
echo "campaign folder : ${CAMPAIGN}"
echo "sets file       : ${SETS_CSV}"
echo "Launch ID       : ${LAUNCH_ID}"
echo "Seed range      : [${LAUNCH_BASE}, $((LAUNCH_BASE + N_VEC)))  (seed_master = base + vector index)"
echo "runs            : ${N_VEC} sets x ${N_SEEDS} seed(s), ${SIMTIME} s, one topology per set"
echo "1. wr_wells     : level ${FIRST}, ${N_FIRST} sets; ${QUEUE}, ${WELL_NCPUS} cores, ${WALLTIME}"
echo "2. wr_windows   : the other levels, ${N_REST} sets in ${N_TASKS} task(s) of up to ${CHUNK}; ${QUEUE}, ${WIN_NCPUS} cores each, ${WALLTIME}"
echo "3. wr_post      : read back + virtual MEA; ${POST_QUEUE}, ${POST_NCPUS} cores, ${POST_WALLTIME}"
echo "conda env       : ${CONDA_ENV}"
echo "============================================================"
if [ "$DRYRUN" = "1" ]; then
    echo "    [dry run] qsub ${Q_FIRST[*]} -v \"${V_FIRST}\" ${WORKER}"
    echo "    [dry run] qsub ${Q_REST[*]} -W depend=after:<wr_wells> -v \"${V_REST}\" ${WORKER}"
    echo "    [dry run] qsub ${Q_POST[*]} -W depend=afterany:<wr_wells>:<wr_windows> -v \"${V_POST}\" ${POST_JOB}"
    echo "[dry run] nothing submitted, no campaign folder left. Re-run without DRYRUN=1 to launch."
    exit 0
fi

# --- 6. the campaign folder: the code copy, the plan, the post job's settings --------------
mkdir "$CAMPAIGN" && mv "${STAGE}/lib" "$LIB" || { echo "ERROR: cannot create ${CAMPAIGN}." >&2; exit 4; }
rm -rf "${LIB}/__pycache__"
"$PY" -W ignore "$DRIVER" plan "${PLAN_OPTS[@]}" --lib_dir "$LIB" --seed_base "$LAUNCH_BASE" > /dev/null \
    && [ -f "$PLAN" ] || { echo "ERROR: writing the plan failed (${CAMPAIGN})." >&2; exit 4; }
{
    printf '%s=%s\n' PLAN "$PLAN"
    printf '%s=%s\n' CAMPAIGN "$CAMPAIGN"
    printf '%s=%s\n' CONDA_ENV "$CONDA_ENV"
    printf '%s=%s\n' POST_NCPUS "$POST_NCPUS"
    printf '%s=%s\n' RECORDINGS ""
    printf '%s=%s\n' MEA_ARGS "$MEA_ARGS"
    printf '%s=%s\n' FIG_ARGS "--no_fig_a --no_fig_b"
    printf '%s=%s\n' MEA_DIR "$MEA_DIR"
} > "$POST_ENV" || { echo "ERROR: cannot write ${POST_ENV}." >&2; exit 4; }
echo "plan            : ${PLAN}"

# --- 7. three submissions ----------------------------------------------------------------
PROV="${CAMPAIGN}/PROVENANCE_${LAUNCH_ID}.txt"
write_provenance() {      # also when a later job was refused (its id: none): the queued ones go on
    {
        echo "Window replays, provenance (SPEC Block 23, D-023)"
        echo "tag            : ${TAG}"
        echo "launch_id      : ${LAUNCH_ID}"
        echo "clone          : ${_HERE} ($(git -C "$_HERE" log -1 --format=%h 2>/dev/null || echo 'commit unknown'))"
        echo "code           : ${CODE}"
        echo "seed_range     : [${LAUNCH_BASE}, $((LAUNCH_BASE + N_VEC)))"
        echo "simtime / c_max: ${SIMTIME} s / ${C_MAX} um"
        echo "jobs           : ${JF} ${JR} ${JP}"
        echo "wells range    : 0:${N_FIRST}; the rest ${N_FIRST}:${N_VEC} in ${N_TASKS} task(s) of ${CHUNK}"
        echo "sha256         :"
        ( cd "$LIB" && sha256sum $PIPELINE_FILES )
        ( cd "$_HERE" && sha256sum replay_sets.py launch_window_replays.sh submit_replay.sh submit_windows_post.sh seed_alloc.py )
        sha256sum "$SETS_CSV" "$WINDOWS_CSV"
    } > "$PROV" 2>&1 || echo "WARNING: could not write ${PROV}" >&2
    echo "provenance      : ${PROV}"
}
JF=$(qsub "${Q_FIRST[@]}" -v "$V_FIRST" "$WORKER") || JF=""
if [ -z "$JF" ]; then
    echo "ERROR: wr_wells was not submitted; the plan stays in ${CAMPAIGN}." >&2; exit 4
fi
echo "    wr_wells    -> ${JF}"
JR=$(qsub "${Q_REST[@]}" -W "depend=after:${JF}" -v "$V_REST" "$WORKER") || JR=""
if [ -z "$JR" ]; then
    echo "WARNING: qsub refused  -W depend=after:${JF} ; submitting wr_windows without it." >&2
    JR=$(qsub "${Q_REST[@]}" -v "$V_REST" "$WORKER") || JR=""
fi
if [ -z "$JR" ]; then
    JR=none; JP=none
    write_provenance
    echo "ERROR: wr_windows was not submitted, nor wr_post; wr_wells (${JF}) is queued. By hand:" >&2
    echo "  qsub ${Q_REST[*]} -v \"${V_REST}\" ${WORKER}" >&2
    echo "and, when both have ended:" >&2
    echo "  qsub ${Q_POST[*]} -v \"${V_POST}\" ${POST_JOB}" >&2
    echo "stop all: qdel ${JF}"
    exit 4
fi
echo "    wr_windows  -> ${JR}"
JP=$(qsub "${Q_POST[@]}" -W "depend=afterany:${JF}:${JR}" -v "$V_POST" "$POST_JOB") || JP=""
if [ -z "$JP" ]; then
    JP=none
    write_provenance
    echo "ERROR: wr_post was not submitted; the runs are queued. By hand, when they have ended:" >&2
    echo "  qsub ${Q_POST[*]} -v \"${V_POST}\" ${POST_JOB}" >&2
    echo "stop all: qdel ${JF} ${JR}"
    exit 4
fi
echo "    wr_post     -> ${JP}"
write_provenance
echo "logs            : ~/wr_wells.o*, ~/wr_windows.o*, ~/wr_post.o*"
echo "progress        : ls -d ${CAMPAIGN}/sweep_replay_task*/topo_00000/iter_00000.json | wc -l   (of ${N_VEC})"
echo "stop all: qdel ${JF} ${JR} ${JP}"
