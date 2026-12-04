#!/bin/bash
# =============================================================================
# launch_replay.sh -- replay of prescribed parameter vectors (SPEC Block 15,
# decision log D-006, D-007): one topology per distinct vector of the sets
# file, N_SEEDS run seeds each, with this folder's freeze-patched pipeline.
#
# Run on the login node, in the brian_final environment (the plan imports the
# pipeline), from anywhere:
#
#     conda activate brian_final
#     REFRACTORY_CLAMP=yes DRYRUN=1 bash launch_replay.sh   # plan summary + qsub line
#     REFRACTORY_CLAMP=yes bash launch_replay.sh            # plan, then ONE job
#     SEED_BASE_OVERRIDE=<n> ...                            # replay a launch's seeds
#
# This file is the SINGLE SOURCE OF TRUTH for the replay's settings: it writes
# them into <campaign>/replay_plan.json (replay_sets.py plan), and the job
# (submit_replay.sh) reads the plan. Settings (environment = default):
#   REPLAY_TAG      lcdup15_n01_A1sets  -> campaign_replay_<tag>/ in this folder
#   SETS_CSV        /davinci-1/home/ldellamea/runs/linddup/first_look/ann/ann_parameter_sets.csv
#   QUEUE cpu, NCPUS 48, WALLTIME 12:00:00, N_SEEDS 2, CONDA_ENV brian_final
#   SIMTIME 180 (s), C_MAX 350 (um), LIMIT (optional: the first LIMIT vectors)
#   PLAN_EXTRA      extra options of  replay_sets.py plan, space-separated, given
#                   to both plan calls (default empty), e.g. --no_named_check
#   REFRACTORY_CLAMP yes|no, no default: must match ASD_fun_BD_cpp.py
#   SEED_SCAN_TREE  /davinci-1/home/ldellamea/ANN (the seed guard, Block 7)
#   DRYRUN=1        prints the plan summary and the qsub line; submits nothing,
#                   writes no plan (the seed span is still reserved in the
#                   ledger with the note DRYRUN-not-submitted, as launch_LCDUP.sh)
# The job runs  replay_sets.py run --all --jobs NCPUS/N_SEEDS, then verify,
# and exits with verify's status.
#
# Exit status: 0 ok; 2 a missing file, the freeze patch missing, no usable
# python; 3 REFRACTORY_CLAMP unset or not yes/no; 4 REFRACTORY_CLAMP disagrees
# with the file, bad settings, an existing campaign folder, the plan refused;
# 5 seed allocation (allocator missing or old, scan tree missing, no free span).
# Pure ASCII, LF line endings.
# =============================================================================
set -u

DRYRUN="${DRYRUN:-0}"
_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$_HERE"
WORKER="${_HERE}/submit_replay.sh"
DRIVER="${_HERE}/replay_sets.py"

REPLAY_TAG="${REPLAY_TAG:-lcdup15_n01_A1sets}"
SETS_CSV="${SETS_CSV:-/davinci-1/home/ldellamea/runs/linddup/first_look/ann/ann_parameter_sets.csv}"
QUEUE="${QUEUE:-cpu}"
NCPUS="${NCPUS:-48}"
WALLTIME="${WALLTIME:-12:00:00}"
N_SEEDS="${N_SEEDS:-2}"
CONDA_ENV="${CONDA_ENV:-brian_final}"
LIMIT="${LIMIT:-}"
SIMTIME="${SIMTIME:-180}"
C_MAX="${C_MAX:-350}"
PLAN_EXTRA="${PLAN_EXTRA:-}"

for f in "${REPO_DIR}/HPC_main_sweep.py" "${REPO_DIR}/HPC_single_run.py" \
         "${REPO_DIR}/ASD_fun_BD_cpp.py" "${REPO_DIR}/synapse_pdist.csv" "$WORKER" "$DRIVER"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
if ! grep -q "def _apply_freeze(" "${REPO_DIR}/HPC_main_sweep.py"; then
    echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py has no --freeze support." >&2
    echo "       Run  python3 apply_freeze_patch.py  in this folder first." >&2
    exit 2
fi
if [ ! -f "$SETS_CSV" ]; then
    echo "ERROR: sets file ${SETS_CSV} not found (set SETS_CSV)." >&2
    exit 2
fi
SETS_CSV="$(cd "$(dirname "$SETS_CSV")" && pwd)/$(basename "$SETS_CSV")"

# Neuron-model variant: is V held at VR during t_ref? (as launch_LCDUP.sh)
REFRACTORY_CLAMP="${REFRACTORY_CLAMP:-}"
N_DV=$(grep -Ec '^[[:space:]]*dV/dt[[:space:]]*=' "${REPO_DIR}/ASD_fun_BD_cpp.py")
if [ "$N_DV" != "1" ]; then
    echo "ERROR: ${N_DV} dV/dt lines in ASD_fun_BD_cpp.py (expected 1): cannot tell the model variant." >&2
    exit 4
fi
DV_LINE="$(grep -E '^[[:space:]]*dV/dt[[:space:]]*=' "${REPO_DIR}/ASD_fun_BD_cpp.py" | sed 's/^[[:space:]]*//')"
if printf '%s' "$DV_LINE" | grep -Eq ':[[:space:]]*volt[[:space:]]*\(unless refractory\)[[:space:]]*$'; then
    CLAMP_STATE="yes"
else
    CLAMP_STATE="no"
fi
if [ "$REFRACTORY_CLAMP" != "yes" ] && [ "$REFRACTORY_CLAMP" != "no" ]; then
    echo "REFUSING TO LAUNCH: REFRACTORY_CLAMP must be set to yes or no." >&2
    echo "  ASD_fun_BD_cpp.py currently: V held at VR during t_ref = ${CLAMP_STATE}" >&2
    exit 3
fi
if [ "$REFRACTORY_CLAMP" != "$CLAMP_STATE" ]; then
    echo "ERROR: REFRACTORY_CLAMP=${REFRACTORY_CLAMP}, but in ASD_fun_BD_cpp.py V held during t_ref = ${CLAMP_STATE}:" >&2
    echo "       ${DV_LINE}" >&2
    exit 4
fi

# --- settings ---------------------------------------------------------------
if ! [ "$NCPUS" -ge 1 ] 2>/dev/null || ! [ "$N_SEEDS" -ge 1 ] 2>/dev/null; then
    echo "ERROR: NCPUS=${NCPUS} and N_SEEDS=${N_SEEDS} must be positive integers." >&2
    exit 4
fi
JOBS=$(( NCPUS / N_SEEDS ))
if [ "$JOBS" -lt 1 ]; then
    echo "ERROR: NCPUS=${NCPUS} < N_SEEDS=${N_SEEDS}: no vector fits on the node." >&2
    exit 4
fi
if [ -n "$LIMIT" ] && ! [ "$LIMIT" -ge 1 ] 2>/dev/null; then
    echo "ERROR: LIMIT=${LIMIT} is not a positive integer." >&2
    exit 4
fi
if ! printf '%s' "$REPLAY_TAG" | grep -Eq '^[A-Za-z0-9_.-]+$'; then
    echo "ERROR: REPLAY_TAG='${REPLAY_TAG}' may hold only letters, digits, '_', '.', '-'." >&2
    exit 4
fi
CAMPAIGN="${REPO_DIR}/campaign_replay_${REPLAY_TAG}"
PLAN="${CAMPAIGN}/replay_plan.json"
case "${REPO_DIR}${PLAN}${CONDA_ENV}" in
    *,*) echo "ERROR: a path or CONDA_ENV holds ',' (the qsub -v separator)." >&2; exit 4 ;;
esac
if [ "$DRYRUN" != "1" ] && [ -e "$CAMPAIGN" ]; then
    echo "ERROR: ${CAMPAIGN} already exists; choose a new REPLAY_TAG." >&2
    exit 4
fi
if [ "$DRYRUN" = "1" ] && [ -e "$CAMPAIGN" ]; then
    echo "WARNING: ${CAMPAIGN} already exists: the real launch would be refused." >&2
fi

# --- the active python (brian_final, activated by the user) ----------------
PY="$(command -v python3 || true)"
if [ -z "$PY" ] || ! "$PY" -c "import numpy, pandas, brian2" >/dev/null 2>&1; then
    echo "ERROR: the active python (${PY:-none}) cannot import numpy, pandas and brian2." >&2
    echo "       Run  conda activate ${CONDA_ENV}  first." >&2
    exit 2
fi

PLAN_OPTS=(--sets "$SETS_CSV" --lib_dir "$REPO_DIR" --out "$CAMPAIGN" --tag "$REPLAY_TAG"
           --n_seeds "$N_SEEDS" --simtime "$SIMTIME" --c_max "$C_MAX")
[ -n "$LIMIT" ] && PLAN_OPTS+=(--limit "$LIMIT")
if [ -n "$PLAN_EXTRA" ]; then
    read -r -a _EXTRA <<< "$PLAN_EXTRA"
    PLAN_OPTS+=("${_EXTRA[@]}")
fi

# --- 1. check the sets file against the library and count the vectors ------
echo "------------------------------------------------------------"
DRY_OUT="$("$PY" "$DRIVER" plan "${PLAN_OPTS[@]}" --seed_base 0 --dry)"
DRY_RC=$?
printf '%s\n' "$DRY_OUT" | grep -v '^\[replay\] seed_master'
if [ "$DRY_RC" -ne 0 ]; then
    echo "ERROR: the plan was refused (exit ${DRY_RC}); see the problems above." >&2
    exit 4
fi
N_VEC="$(printf '%s\n' "$DRY_OUT" | sed -n 's/^\[replay\] n_vectors=\([0-9][0-9]*\)$/\1/p')"
if [ -z "$N_VEC" ] || [ "$N_VEC" -lt 1 ]; then
    echo "ERROR: could not read the number of vectors from the plan summary." >&2
    exit 4
fi

# --- 2. seed allocation: span = number of vectors (as launch_LCDUP.sh) ----------
SEED_SCAN_TREE="${SEED_SCAN_TREE:-/davinci-1/home/ldellamea/ANN}"
SEED_MAX=2147483647
SEED_LEDGER="${REPO_DIR}/artifacts/seed_ledger.tsv"
SEED_ALLOC="${REPO_DIR}/seed_alloc.py"
LAUNCH_SPAN="$N_VEC"
LAUNCH_ID="$(date -u +%Y%m%dT%H%M%SZ)-$(head -c4 /dev/urandom | od -An -tx1 | tr -d ' \n')"
if [ -n "${SEED_BASE_OVERRIDE:-}" ]; then
    echo "!! SEED_BASE_OVERRIDE=${SEED_BASE_OVERRIDE} -- REPLAY OF A LAUNCH'S SEEDS."
fi
DRYNOTE=""
[ "$DRYRUN" = "1" ] && DRYNOTE="DRYRUN-not-submitted"
if [ -f "$SEED_ALLOC" ] && ! grep -q -- "--scan-tree" "$SEED_ALLOC"; then
    echo "ERROR: ${SEED_ALLOC} cannot check other launch folders (no --scan-tree):" >&2
    echo "       restore the package's own with  git checkout -- seed_alloc.py  (in ${REPO_DIR})" >&2
    exit 5
fi
if [ -f "$SEED_ALLOC" ] && command -v python3 >/dev/null 2>&1; then
    LAUNCH_BASE=$(python3 "$SEED_ALLOC" \
        --span "$LAUNCH_SPAN" --seed-max "$SEED_MAX" \
        --root "$REPO_DIR" --ledger "$SEED_LEDGER" \
        --scan-tree "$SEED_SCAN_TREE" \
        --launch-id "$LAUNCH_ID" --tag "replay_${REPLAY_TAG}" \
        ${DRYNOTE:+--note "$DRYNOTE"} \
        ${SEED_BASE_OVERRIDE:+--override "$SEED_BASE_OVERRIDE"})
    if [ -z "$LAUNCH_BASE" ]; then
        echo "ERROR: seed_alloc.py failed to allocate a seed range." >&2
        echo "       Inspect with: python3 $SEED_ALLOC --root $REPO_DIR --ledger $SEED_LEDGER --scan-tree $SEED_SCAN_TREE --report" >&2
        exit 5
    fi
else
    echo "ERROR: seed_alloc.py or python3 unavailable -- refusing to launch without" >&2
    echo "       a disjointness check (git checkout -- seed_alloc.py in ${REPO_DIR})." >&2
    exit 5
fi

VARS="REPO_DIR=${REPO_DIR},PLAN=${PLAN},JOBS=${JOBS},CONDA_ENV=${CONDA_ENV}"
VARS="${VARS},REPLAY_TAG=${REPLAY_TAG},LAUNCH_ID=${LAUNCH_ID}"

echo "============================================================"
echo "Replay campaign : ${REPLAY_TAG}"
echo "campaign folder : ${CAMPAIGN}"
echo "sets file       : ${SETS_CSV}"
echo "Launch ID       : ${LAUNCH_ID}"
echo "Seed range      : [${LAUNCH_BASE}, $((LAUNCH_BASE + LAUNCH_SPAN)))  (seed_master = base + vector_idx)"
echo "Seed guard      : this folder and every launch folder under ${SEED_SCAN_TREE}"
echo "V clamp (t_ref) : ${CLAMP_STATE}   [${DV_LINE}]"
echo "vectors / seeds : ${N_VEC} x ${N_SEEDS} runs, one topology per vector"
echo "simtime / c_max : ${SIMTIME} s / ${C_MAX} um"
echo "job             : ${QUEUE}, ${NCPUS} cores, ${JOBS} vectors at once, walltime ${WALLTIME}"
echo "conda env       : ${CONDA_ENV}"
[ -n "$PLAN_EXTRA" ] && echo "plan options    : ${PLAN_EXTRA}"
echo "============================================================"

if [ "$DRYRUN" = "1" ]; then
    echo "    [dry run] qsub -q ${QUEUE} -l select=1:ncpus=${NCPUS},walltime=${WALLTIME} -v \"${VARS}\" ${WORKER}"
    echo "[dry run] nothing submitted, no plan written. Re-run without DRYRUN=1 to launch."
    exit 0
fi

# --- 3. the plan, then one job -------------------------------------------------
"$PY" "$DRIVER" plan "${PLAN_OPTS[@]}" --seed_base "$LAUNCH_BASE" > /dev/null || {
    echo "ERROR: writing the plan failed." >&2; exit 4; }
[ -f "$PLAN" ] || { echo "ERROR: ${PLAN} was not written." >&2; exit 4; }
echo "plan            : ${PLAN}"

jid=$(qsub -q "$QUEUE" -l "select=1:ncpus=${NCPUS},walltime=${WALLTIME}" -v "$VARS" "$WORKER")
QSUB_RC=$?
if [ "$QSUB_RC" -ne 0 ] || [ -z "$jid" ]; then
    echo "ERROR: qsub failed (exit ${QSUB_RC}); the plan stays in ${CAMPAIGN}." >&2
    exit 4
fi
echo "            -> ${jid}"

PROV="${CAMPAIGN}/PROVENANCE_${LAUNCH_ID}.txt"
{
    echo "Replay provenance (SPEC Block 15)"
    echo "replay_tag     : ${REPLAY_TAG}"
    echo "launch_id      : ${LAUNCH_ID}"
    echo "repo_dir       : ${REPO_DIR}"
    echo "sets_csv       : ${SETS_CSV}"
    echo "seed_range     : [${LAUNCH_BASE}, $((LAUNCH_BASE + LAUNCH_SPAN)))"
    echo "seed guard     : this folder and every launch folder under ${SEED_SCAN_TREE}"
    echo "v_clamp_tref   : ${CLAMP_STATE}"
    echo "dV/dt line     : ${DV_LINE}"
    echo "vectors/seeds  : ${N_VEC} x ${N_SEEDS}"
    echo "simtime / c_max: ${SIMTIME} s / ${C_MAX} um"
    echo "plan options   : ${PLAN_EXTRA:-<none>}"
    echo "job            : ${jid} (${QUEUE}, ${NCPUS} cores, jobs ${JOBS}, ${WALLTIME})"
    echo "sha256         :"
    ( cd "$REPO_DIR" && sha256sum HPC_main_sweep.py HPC_single_run.py ASD_fun_BD_cpp.py \
        synapse_pdist.csv replay_sets.py launch_replay.sh submit_replay.sh seed_alloc.py "$SETS_CSV" )
} > "$PROV" 2>&1 || echo "WARNING: could not write ${PROV}" >&2
echo "provenance: ${PROV}"
echo "check   : python3 ${DRIVER} verify --plan ${PLAN}"
echo "stop    : qdel ${jid}"
