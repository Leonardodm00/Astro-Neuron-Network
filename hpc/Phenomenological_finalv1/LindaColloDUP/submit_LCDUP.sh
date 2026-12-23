#!/bin/bash
#PBS -S /bin/bash
#PBS -N lcdup_campaign
#PBS -k eo
##########################################################################
# LindaColloDUP campaign worker -- neurons only (MODE=Neuronal), all
# excitatory, 13 free axes (the rest frozen with --freeze).
#
# Derived from MEAMA/submit_MEAMA.sh (2026-10-29). DO NOT qsub this
# directly: submit via launch_LCDUP.sh, which resolves REPO_DIR on the login
# node and injects every campaign setting with qsub -v.
#
# WHAT IS INJECTED (qsub -v):
#   REPO_DIR            absolute path of the LindaColloDUP folder   [REQUIRED]
#   NODETAG             queue tag, prevents output-dir collisions   [REQUIRED]
#   FREEZE_ENC          freeze list, ',' sent as ':' and '=' as '@' [REQUIRED]
#   SEED_BASE           SEED_MASTER = SEED_BASE + PBS_ARRAY_INDEX
#   CAMPAIGN_TAG, N_TOPOLOGIES, N_PARAMS_PER_WORKER, C_MAX, SIMTIME,
#   DENSITY, DENSITY_ASTRO, MODE, SWEEP_GROUP, CONN_RULE, CONN_PERIODIC,
#   CONN_PROB_LO, CONN_PROB_HI, STOA_GATE_LO, STOA_GATE_HI, CONDA_ENV
#   RANGES              n03, n02 or n01 (SPEC Blocks 18 and 30): when set, the
#                       rows of Sigma, tauA, Omega_d, g_nmda, delta_gA and x0
#                       of HPC_main_sweep.py are checked as the launcher does
#                       (exit 2 on a mismatch)
# The defaults below equal the launcher's and are only used if this file
# is submitted by hand.
##########################################################################

set -u

if [ -z "${NODETAG:-}" ]; then
    echo "ERROR: submit via launch_LCDUP.sh (NODETAG must be passed with qsub -v)." >&2
    exit 2
fi
if [ -z "${FREEZE_ENC:-}" ]; then
    echo "ERROR: FREEZE_ENC not set: refusing to run the full neuron_synapse group." >&2
    exit 2
fi
REPO_DIR="${REPO_DIR:-${PBS_O_WORKDIR:-$PWD}}"
if [ ! -f "${REPO_DIR}/HPC_main_sweep.py" ]; then
    echo "ERROR: REPO_DIR=${REPO_DIR} does not contain HPC_main_sweep.py." >&2
    exit 2
fi
if ! grep -q "def _apply_freeze(" "${REPO_DIR}/HPC_main_sweep.py"; then
    echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py lacks the --freeze patch." >&2
    exit 2
fi
if [ "$(grep -cF "[LindaColloDUP box 2026-10-30]" "${REPO_DIR}/HPC_main_sweep.py")" != "2" ]; then
    echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py lacks the g_ampa/g_nmda box patch (apply_box_patch.py)." >&2
    exit 2
fi
# Ranges (SPEC Block 18): only when the launcher forwarded RANGES; the same
# check as launch_LCDUP.sh. A hand submission without RANGES skips it.
RANGES_LINE=""
if [ -n "${RANGES:-}" ]; then
    RANGES_MARK="[LindaColloDUP n02 ranges 2026-12-04]"
    RANGES_DISCARD="LOG_PARAMS.discard(0)   # ${RANGES_MARK} Sigma stays linear on [1, 15] mV (D-009)"
    if [ "$RANGES" != "n03" ] && [ "$RANGES" != "n02" ] && [ "$RANGES" != "n01" ]; then
        echo "ERROR: RANGES=${RANGES}: must be n03 (apply_n02_ranges_patch.py, then apply_n03_x0_patch.py), n02 (apply_n02_ranges_patch.py) or n01 (unpatched copy)." >&2
        exit 2
    fi
    # the five rows below: n03 wants n02's boxes
    if [ "$RANGES" = "n01" ]; then RANGES_FIVE="n01"; else RANGES_FIVE="n02"; fi
    RANGES_OUT=""
    RANGES_BAD=""
    # index:name:n01 lo:n01 hi:n02 lo:n02 hi:unit
    for _r in "0:Sigma:3:15:1:15:mV" "4:tauA:10:2000:3:20000:ms" "10:Omega_d:0.1:4.5:0.02:4.5:1/s" \
              "15:g_nmda:0.01:10:0.01:30:nS" "16:delta_gA:0.005:10:0.005:30:nS"; do
        IFS=':' read -r _ri _rn _l1 _h1 _l2 _h2 _ru <<< "$_r"
        _rows="$(sed -nE "s/^[[:space:]]*\(([^,]+),[[:space:]]*([^)]+)\).*#[[:space:]]*${_ri}[[:space:]]+${_rn}([^A-Za-z0-9_].*)?\$/\1 \2/p" \
            "${REPO_DIR}/HPC_main_sweep.py")"
        _n=$(printf '%s' "$_rows" | grep -c .)
        if [ "$_n" != "1" ]; then
            echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py has ${_n} ${_rn} rows (\"# ${_ri} ${_rn}\"; expected 1)." >&2
            echo "       (apply_n02_ranges_patch.py and this check need each of the four rows once)" >&2
            exit 2
        fi
        if [ "$RANGES_FIVE" = "n02" ]; then _wl="$_l2"; _wh="$_h2"; else _wl="$_l1"; _wh="$_h1"; fi
        _box="$(printf '%s\n' "$_rows" | awk '{printf "[%g, %g]", $1+0, $2+0}')"
        _ok="$(printf '%s\n' "$_rows" | awk -v a="$_wl" -v b="$_wh" '{print ($1+0 == a+0 && $2+0 == b+0) ? "ok" : "no"}')"
        [ "$_ok" = "ok" ] || RANGES_BAD="${RANGES_BAD}${RANGES_BAD:+, }${_rn} ${_box} (want [${_wl}, ${_wh}])"
        _piece="${_rn} ${_box} ${_ru}"
        [ "$_rn" = "Sigma" ] && _piece="${_piece} (linear)"
        RANGES_OUT="${RANGES_OUT}${RANGES_OUT:+; }${_piece}"
    done
    N_RMARK=$(grep -oF "$RANGES_MARK" "${REPO_DIR}/HPC_main_sweep.py" | wc -l | tr -d ' ')
    if grep -qxF "$RANGES_DISCARD" "${REPO_DIR}/HPC_main_sweep.py"; then N_RDISC=1; else N_RDISC=0; fi
    if [ "$RANGES_FIVE" = "n02" ]; then
        [ "$N_RMARK" = "6" ] || RANGES_BAD="${RANGES_BAD}${RANGES_BAD:+, }${N_RMARK} of 6 markers"
        [ "$N_RDISC" = "1" ] || RANGES_BAD="${RANGES_BAD}${RANGES_BAD:+, }no LOG_PARAMS.discard(0) line"
    else
        [ "$N_RMARK" = "0" ] || RANGES_BAD="${RANGES_BAD}${RANGES_BAD:+, }${N_RMARK} n02 markers (expected none)"
    fi
    if [ -n "$RANGES_BAD" ]; then
        echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py does not hold the RANGES=${RANGES} boxes: ${RANGES_BAD}." >&2
        if [ "$RANGES_FIVE" = "n02" ]; then
            echo "       Run  python3 apply_n02_ranges_patch.py  in this folder (campaign n02, D-009)," >&2
            echo "       or set RANGES=n01 with a copy that apply_n02_ranges_patch.py has not patched." >&2
        else
            echo "       RANGES=n01 needs a copy that apply_n02_ranges_patch.py has not patched: restore" >&2
            echo "       HPC_main_sweep.py.bak-n02ranges-* or copy the pipeline again (APPLY_LCDUP.txt step 0)." >&2
        fi
        exit 2
    fi
    # x0 (SPEC Block 30, D-047): campaign n03 draws it from [0.01, 0.5]
    # (apply_n03_x0_patch.py); n02 and n01 from the registry's [0.05, 0.5].
    X0_MARK="[LindaColloDUP n03 x0 2026-12-23]"
    _rows="$(sed -nE "s/^[[:space:]]*\(([^,]+),[[:space:]]*([^)]+)\).*#[[:space:]]*17[[:space:]]+x0([^A-Za-z0-9_].*)?\$/\1 \2/p" \
        "${REPO_DIR}/HPC_main_sweep.py")"
    _n=$(printf '%s' "$_rows" | grep -c .)
    if [ "$_n" != "1" ]; then
        echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py has ${_n} x0 rows (\"# 17 x0\"; expected 1)." >&2
        exit 2
    fi
    if [ "$RANGES" = "n03" ]; then _wl="0.01"; _wn="1"; else _wl="0.05"; _wn="0"; fi
    X0_BOX="$(printf '%s\n' "$_rows" | awk '{printf "[%g, %g]", $1+0, $2+0}')"
    _ok="$(printf '%s\n' "$_rows" | awk -v a="$_wl" -v b="0.5" '{print ($1+0 == a+0 && $2+0 == b+0) ? "ok" : "no"}')"
    N_X0MARK=$(grep -oF "$X0_MARK" "${REPO_DIR}/HPC_main_sweep.py" | wc -l | tr -d ' ')
    if [ "$_ok" != "ok" ] || [ "$N_X0MARK" != "$_wn" ]; then
        echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py does not hold the RANGES=${RANGES} box of x0: x0 ${X0_BOX} with ${N_X0MARK} marker(s) (want [${_wl}, 0.5] with ${_wn})." >&2
        if [ "$RANGES" = "n03" ]; then
            echo "       Run  python3 apply_n03_x0_patch.py  in this folder (campaign n03, D-047)." >&2
        else
            echo "       RANGES=${RANGES} needs a copy that apply_n03_x0_patch.py has not patched: restore" >&2
            echo "       HPC_main_sweep.py.bak-n03x0-* or copy the pipeline again (APPLY_LCDUP.txt step 0)," >&2
            echo "       or set RANGES=n03." >&2
        fi
        exit 2
    fi
    if [ "$RANGES" = "n03" ]; then RANGES_OUT="${RANGES_OUT}; x0 ${X0_BOX}"; fi
    RANGES_LINE="${RANGES_OUT} (RANGES=${RANGES})"
fi
if [ -n "${SEED_BASE:-}" ] && ! [ "$SEED_BASE" -ge 0 ] 2>/dev/null; then
    echo "ERROR: SEED_BASE=${SEED_BASE} is not a non-negative integer." >&2
    exit 2
fi
IDX="${PBS_ARRAY_INDEX:-0}"

# --- injected settings (defaults = launch_LCDUP.sh defaults) ---------------
CAMPAIGN_TAG="${CAMPAIGN_TAG:-lcdup15_rho1300_neur_n03}"   # as launch_LCDUP.sh (n02 until 2026-12-23; n01 until 2026-12-04)
N_TOPOLOGIES="${N_TOPOLOGIES:-32}"
N_PARAMS_PER_WORKER="${N_PARAMS_PER_WORKER:-1}"
C_MAX="${C_MAX:-350}"
SIMTIME="${SIMTIME:-180}"
DENSITY="${DENSITY:-1300}"
DENSITY_ASTRO="${DENSITY_ASTRO:-0}"
MODE="${MODE:-Neuronal}"
SWEEP_GROUP="${SWEEP_GROUP:-neuron_synapse}"
CONN_RULE="${CONN_RULE:-flat}"
CONN_PERIODIC="${CONN_PERIODIC:-0}"
CONN_PROB_LO="${CONN_PROB_LO:-0.01}"
CONN_PROB_HI="${CONN_PROB_HI:-0.4}"   # as launch_LCDUP.sh (0.5 until 2026-11-02)
STOA_GATE_LO="${STOA_GATE_LO:-1.0}"
STOA_GATE_HI="${STOA_GATE_HI:-1.0}"
FREEZE="$(printf '%s' "$FREEZE_ENC" | tr ':@' ',=')"

# --- fixed simulator configuration (as MEAMA, except NA) -------------------
NN=115                               # ignored: DENSITY is always set here
NA=0                                 # no astrocytes; keeps job_args.json Na = 0
DISPL_BIAS=20
TOPOLOGY_MODE="wallach"              # astrocyte wiring: not built in Neuronal mode
GJ_DIST=200
GJ_MAX_DIST=150
STOA_CUTOFF=70
STOA_SIGMA=200
SEED_STOA_GATE=71
SEED_DEVICE=50
SEED_NEURON=39
SEED_SYNAPSE=35
SEED_ASTRO=60
DPI=150
# --------------------------------------------------------------------------

CAMPAIGN_ROOT="${REPO_DIR}/campaign_${CAMPAIGN_TAG}"
OUTPUT_DIR="${CAMPAIGN_ROOT}/sweep_${NODETAG}_task$(printf '%04d' ${IDX})"
SCRIPT_PATH="${REPO_DIR}/HPC_main_sweep.py"
LIB_DIR="${REPO_DIR}"

cd "$REPO_DIR" || exit 2
# Environment. LCDUP_NO_ENV=1 skips module/conda activation, for checking
# this script inside an already-active environment; the launcher never sets it.
CONDA_ENV="${CONDA_ENV:-brian_final}"
if [ -z "${LCDUP_NO_ENV:-}" ]; then
    set +u                           # module/conda hooks may read unset variables
    module load python
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || {
        echo "ERROR: conda activate ${CONDA_ENV} failed." >&2; exit 2; }
    set -u
    # The interpreter comes from CONDA_PREFIX, never from a bare `python` on
    # PATH: on davinci a module-loaded system python can win on PATH even
    # after a successful `conda activate` (seen by MEAMA's job script,
    # 2026-08-31, which resolves it the same way).
    PY="${CONDA_PREFIX:-}/bin/python"
    if [ ! -x "$PY" ]; then
        echo "ERROR: ${PY} is not an executable python (CONDA_PREFIX=${CONDA_PREFIX:-unset})." >&2
        exit 2
    fi
    "$PY" - <<'PYCHK' || { echo "ERROR: ${CONDA_ENV} is not usable (${PY})." >&2; exit 2; }
import os, sys, urllib, pathlib
p = os.environ.get('CONDA_PREFIX', '')
assert p and sys.executable.startswith(p), \
    f"python is {sys.executable}, not from CONDA_PREFIX={p}"
import brian2, numpy
print(f"[env] {sys.executable} | brian2 {brian2.__version__} | numpy {numpy.__version__}")
PYCHK
else
    PY="python"
    echo "[env] LCDUP_NO_ENV=1 -- using the ambient python, NOT ${CONDA_ENV}."
fi
# Roadmap marker (specs/roadmap/hpc_status.sh, stage I4 of specs/roadmap/ANN.yaml):
# inside a PBS job only, the first task pushes "running" to the hpc-status
# branch of origin and the last one "done" or "failed". It never fails the job;
# ROADMAP_DISABLE=1 turns it off; runs outside PBS (probes, tests) skip it.
ROADMAP_HELPER="${REPO_DIR}/../../../specs/roadmap/hpc_status.sh"
if [ -n "${PBS_JOBID:-}" ] && [ "${ROADMAP_DISABLE:-0}" != "1" ] && [ -f "$ROADMAP_HELPER" ]; then
    export ROADMAP_STAGE=I4
    export ROADMAP_N_TASKS="${ROADMAP_N_TASKS:-1}"
    export ROADMAP_SCRIPT="hpc/Phenomenological_finalv1/LindaColloDUP/submit_LCDUP.sh"
    . "$ROADMAP_HELPER" || true
    roadmap_job_start
    trap 'roadmap_job_end "${EXIT_CODE:-$?}"' EXIT
fi
mkdir -p "$OUTPUT_DIR"

if [ -n "${PBS_NCPUS:-}" ]; then N_WORKERS="$PBS_NCPUS"; else N_WORKERS=$(nproc); fi
export OMP_NUM_THREADS=1
export MAKEFLAGS="-j1"

if [ -n "${TMPDIR:-}" ]; then
    SCRATCH_ROOT="${TMPDIR}/brian2_${CAMPAIGN_TAG}_${NODETAG}_${IDX}"
else
    SCRATCH_ROOT="${OUTPUT_DIR}/_scratch"
fi
mkdir -p "$SCRATCH_ROOT"

if [ -n "${SEED_BASE:-}" ]; then
    SEED_MASTER=$(( SEED_BASE + IDX ))
    SEED_SOURCE="launcher base ${SEED_BASE} + idx ${IDX}"
else
    SEED_MASTER=""
    SEED_SOURCE="NOT SET -- worker derives from PBS_JOBID/OS entropy"
fi

echo "============================================================"
echo "LindaColloDUP campaign / node / task : ${CAMPAIGN_TAG} / ${NODETAG} / ${IDX}"
echo "Node / JobID / Queue   : $(hostname) / ${PBS_JOBID:-?} / ${PBS_O_QUEUE:-?}"
echo "REPO_DIR               : ${REPO_DIR}"
echo "N_WORKERS (= ncpus)    : $N_WORKERS"
echo "N_TOPOLOGIES           : $N_TOPOLOGIES   k=$N_PARAMS_PER_WORKER"
echo "sims this task         : $((N_TOPOLOGIES * N_WORKERS * N_PARAMS_PER_WORKER))"
echo "C_MAX / SIMTIME        : ${C_MAX} um / ${SIMTIME} s"
echo "density n / a          : ${DENSITY} / ${DENSITY_ASTRO} per mm^2"
echo "MODE / SWEEP_GROUP     : $MODE / $SWEEP_GROUP"
echo "FREEZE                 : $FREEZE"
echo "dV/dt (model variant)  : $(grep -m1 -E '^[[:space:]]*dV/dt[[:space:]]*=' "${REPO_DIR}/ASD_fun_BD_cpp.py" | sed 's/^[[:space:]]*//')"
echo "CONN_RULE / conn_prob  : $CONN_RULE (periodic=$CONN_PERIODIC) / U[${CONN_PROB_LO}, ${CONN_PROB_HI}]"
[ -n "$RANGES_LINE" ] && echo "ranges         : ${RANGES_LINE}"
echo "LAUNCH_ID              : ${LAUNCH_ID:-<not set>}"
echo "SEED_MASTER            : ${SEED_MASTER:-<deferred>}   ($SEED_SOURCE)"
echo "Output dir             : $OUTPUT_DIR"
echo "============================================================"

ARGS=(
    --out_dir              "$OUTPUT_DIR"
    --lib_dir              "$LIB_DIR"
    --scratch_root         "$SCRATCH_ROOT"
    --n_workers            "$N_WORKERS"
    --n_topologies         "$N_TOPOLOGIES"
    --n_params_per_worker  "$N_PARAMS_PER_WORKER"
    --conn_prob_lo         "$CONN_PROB_LO"
    --conn_prob_hi         "$CONN_PROB_HI"
    --conn_rule            "$CONN_RULE"
    --simtime              "$SIMTIME"
    --mode                 "$MODE"
    --sweep_group          "$SWEEP_GROUP"
    --freeze               "$FREEZE"
    --Nn                   "$NN"
    --Na                   "$NA"
    --density              "$DENSITY"
    --density_astro        "$DENSITY_ASTRO"
    --c_max                "$C_MAX"
    --displ_bias           "$DISPL_BIAS"
    --topology_mode        "$TOPOLOGY_MODE"
    --gj_dist              "$GJ_DIST"
    --gj_max_dist          "$GJ_MAX_DIST"
    --stoa_cutoff          "$STOA_CUTOFF"
    --stoa_gate_lo         "$STOA_GATE_LO"
    --stoa_gate_hi         "$STOA_GATE_HI"
    --seed_stoa_gate       "$SEED_STOA_GATE"
    --stoa_sigma           "$STOA_SIGMA"
    --seed_device          "$SEED_DEVICE"
    --seed_neuron          "$SEED_NEURON"
    --seed_synapse         "$SEED_SYNAPSE"
    --seed_astro           "$SEED_ASTRO"
    --dpi                  "$DPI"
)
[ -n "$SEED_MASTER" ] && ARGS+=(--seed_master "$SEED_MASTER")
[ "$CONN_PERIODIC" -eq 1 ] && ARGS+=(--conn_periodic)

"$PY" "$SCRIPT_PATH" "${ARGS[@]}"
EXIT_CODE=$?

echo "[post] rebuilding manifest for ${NODETAG}/task${IDX} ..."
"$PY" "$SCRIPT_PATH" --rebuild_manifest_only --out_dir "$OUTPUT_DIR" || true

if [ -z "${LCDUP_NO_ENV:-}" ]; then set +u; conda deactivate; set -u; fi
sleep 5s
exit $EXIT_CODE
