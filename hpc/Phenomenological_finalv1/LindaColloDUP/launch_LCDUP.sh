#!/bin/bash
# =============================================================================
# launch_LCDUP.sh -- LindaColloDUP campaign launcher (neurons only, all
# excitatory: MODE=Neuronal, no astrocytes).
#
# Derived from MEAMA/launch_MEAMA.sh (2026-10-29). Run from anywhere:
#
#     SIZING_CONFIRMED=1 REFRACTORY_CLAMP=yes DRYRUN=1 bash launch_LCDUP.sh   # print every qsub
#     SIZING_CONFIRMED=1 REFRACTORY_CLAMP=yes bash launch_LCDUP.sh            # launch
#     SEED_BASE_OVERRIDE=<n> ...                         # replay a launch's seeds
#     PILOT=1 SIZING_CONFIRMED=1 REFRACTORY_CLAMP=yes [DRYRUN=1] bash launch_LCDUP.sh   # the pilot (n03)
#
# Campaign n03 (2026-12-23; decision log D-046, D-047; specs/SPEC.md Block 30):
# n02 run again with rule A (asynchronous release opens the postsynaptic
# receptors; required), EC50_ampa and EC50_nmda held at 6.4 and 3.87 mM, x0
# drawn from [0.01, 0.5] (apply_n03_x0_patch.py), on one cfd, ten intel and
# five cpu nodes, after a pilot of 960 runs (PILOT=1). To relaunch with n02's
# settings: RANGES=n02 CAMPAIGN_TAG=<new tag> QUEUES_SPEC=intel:48:7
# FREEZE=Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,alpha_syn,O_G,Omega_G
# on a copy without the x0 patch (the code is then still the clone's, rule A
# included: n02's own code is the pipeline before main 462ffc3).
#
# REFRACTORY_CLAMP has no default: say yes if ASD_fun_BD_cpp.py was patched
# with apply_refractory_clamp.py (V held at VR during t_ref), no if it was
# not. The launcher reads the file and refuses when the answer disagrees.
#
# This file is the SINGLE SOURCE OF TRUTH for every campaign setting: the
# worker (submit_LCDUP.sh) receives all of them with qsub -v and has no
# competing constants. Unlike MEAMA, CONN_PROB_LO/HI and the freeze list are
# forwarded too.
#
# The folder is self-contained: the pipeline (HPC_main_sweep.py etc., copies
# of the clone's root files since 2026-10-31 (37-D; 38-D since 2026-11-04),
# earlier of the cluster's
# MEAMA/ folder, patched with
# apply_freeze_patch.py and apply_box_patch.py, and for campaign n02
# apply_n02_ranges_patch.py), the seed ledger and the
# campaign output all live in the folder that holds this script. Since
# 2026-10-30 that folder is hpc/Phenomenological_finalv1/LindaColloDUP/ of the
# git clone on davinci; .gitignore keeps the pipeline copies and the output
# out of git (never run "git clean -x" there). seed_alloc.py comes with git,
# not from MEAMA/: its seed guard also covers every launch folder under
# SEED_SCAN_TREE (default the cluster's ANN folder).
# =============================================================================
set -u

DRYRUN="${DRYRUN:-0}"
_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$_HERE"
WORKER="${_HERE}/submit_LCDUP.sh"

for f in "${REPO_DIR}/HPC_main_sweep.py" "${REPO_DIR}/HPC_single_run.py" \
         "${REPO_DIR}/ASD_fun_BD_cpp.py" "${REPO_DIR}/synapse_pdist.csv" "$WORKER"; do
    [ -f "$f" ] || { echo "ERROR: missing ${f}" >&2; exit 2; }
done
if ! grep -q "def _apply_freeze(" "${REPO_DIR}/HPC_main_sweep.py"; then
    echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py has no --freeze support." >&2
    echo "       Run  python3 apply_freeze_patch.py  in this folder first." >&2
    exit 2
fi
# g_ampa / g_nmda boxes widened to [0.01, 10] nS (decided 2026-10-30)
N_BOX=$(grep -cF "[LindaColloDUP box 2026-10-30]" "${REPO_DIR}/HPC_main_sweep.py")
if [ "$N_BOX" != "2" ]; then
    echo "ERROR: ${REPO_DIR}/HPC_main_sweep.py lacks the g_ampa/g_nmda box patch (${N_BOX} of 2 markers)." >&2
    echo "       Run  python3 apply_box_patch.py  in this folder first." >&2
    exit 2
fi
G_BOXES="$(sed -nE 's/^[[:space:]]*\(([^,]+),[[:space:]]*([^)]+)\).*#[[:space:]]*[0-9]+[[:space:]]+(g_ampa|g_nmda)[[:space:]].*/\3 [\1, \2] nS/p' \
    "${REPO_DIR}/HPC_main_sweep.py" | sed 's/[[:space:]]\{2,\}/ /g' | paste -sd ';' - | sed 's/;/; /g')"

# ===========================================================================
# SIZING -- per-simulation cost differs from MEAMA (Neuronal, Nn=159); see
# claude/LindaColloDUP_Campaign_Operations.md section 5 for the estimate
# behind 32 (about 1,600-2,000 s per topology, from MEAMA campaign 1's
# measured 1,350 s per topology scaled by a sandbox cost ratio). Re-size from
# the first tasks' measured time per topology (APPLY_LCDUP.txt step 10).
# ===========================================================================
SIZING_CONFIRMED="${SIZING_CONFIRMED:-0}"

# --- pilot (campaign n03; SPEC Block 30, D-047) -------------------------------
# PILOT=1: about 1000 runs before the launch, as a campaign of its own
# (<tag>_pilot): 5 intel tasks of 4 topologies x 48 parameter vectors = 960
# runs of 20 networks. Each of the five settings below keeps a value given in
# the environment; without PILOT=1 their defaults are the ones they had.
PILOT="${PILOT:-0}"
if [ "$PILOT" != "0" ] && [ "$PILOT" != "1" ]; then
    echo "ERROR: PILOT=${PILOT}: must be 0 or 1." >&2
    exit 4
fi
if [ "$PILOT" = "1" ]; then
    _D_QUEUES="intel:48:5"; _D_NTOPO=4; _D_TARGET=960; _D_HEADROOM=100; _D_WALLTIME="08:00:00"
else
    _D_QUEUES="cfd:192:1 intel:48:10 cpu:48:5"; _D_NTOPO=32; _D_TARGET=1000000; _D_HEADROOM=200; _D_WALLTIME="24:00:00"
fi

C_MAX="${C_MAX:-350}"                # um, culture side (as MEAMA)
SIMTIME="${SIMTIME:-180}"            # s, biological time per simulation
N_TOPOLOGIES_WORKER="${N_TOPOLOGIES_WORKER:-$_D_NTOPO}"   # topologies per task: 32 (~14-18 h, estimate); pilot 4
K_PARAMS="${K_PARAMS:-1}"            # parameter vectors per worker per topology (as MEAMA)
WALLTIME="${WALLTIME:-$_D_WALLTIME}"     # 24:00:00 as MEAMA; pilot 08:00:00
TARGET="${TARGET:-$_D_TARGET}"          # 1000000 as MEAMA; pilot 960
HEADROOM_PCT="${HEADROOM_PCT:-$_D_HEADROOM}"  # 200 as MEAMA; pilot 100

# --- population: neurons only -------------------------------------------------
# rho_neuron = RHO_TOTAL * (1 - ASTRO_FRAC); ASTRO_FRAC must stay 0 here.
RHO_TOTAL="${RHO_TOTAL:-1300}"       # cells/mm^2 -> 1300 neurons/mm^2
ASTRO_FRAC="${ASTRO_FRAC:-0}"

# --- campaign configuration ---------------------------------------------------
CAMPAIGN_TAG="${CAMPAIGN_TAG:-lcdup15_rho1300_neur_n03}"   # n02 until 2026-12-23 (SPEC Block 30); n01 until 2026-12-04 (SPEC Block 18)
if [ "$PILOT" = "1" ]; then CAMPAIGN_TAG="${CAMPAIGN_TAG}_pilot"; fi
CONDA_ENV="${CONDA_ENV:-brian_final}"
MODE="${MODE:-Neuronal}"
SWEEP_GROUP="${SWEEP_GROUP:-neuron_synapse}"
# Axes taken out of SWEEP_GROUP: NAME = held at its nominal value,
# NAME=VALUE = held at VALUE (natural units). Leaves 13 free axes.
# VA, VR at the registry values (decided 2026-10-30; equal to the nominals).
# EC50_ampa and EC50_nmda held at 6.4 and 3.87 mM since campaign n03
# (2026-12-23, D-046); n01 and n02 held them at the nominals, 8.6 and 3.0 mM
# (the two names without a value).
FREEZE="${FREEZE:-Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa=6.4,EC50_nmda=3.87,alpha_syn,O_G,Omega_G}"
CONN_RULE="${CONN_RULE:-flat}"
CONN_PERIODIC="${CONN_PERIODIC:-0}"
CONN_PROB_LO="${CONN_PROB_LO:-0.01}" # conn_prob ~ U[LO, HI], one draw per topology (decided 2026-10-30)
CONN_PROB_HI="${CONN_PROB_HI:-0.4}"  # 0.5 until 2026-11-02; lowered after the range check (decided 2026-11-02)
STOA_GATE_LO="${STOA_GATE_LO:-1.0}"  # astrocyte contact gate: off (no astrocytes)
STOA_GATE_HI="${STOA_GATE_HI:-1.0}"
# Ranges of Sigma, tauA, Omega_d, g_nmda, delta_gA (SPEC Block 18; decided
# 2026-12-04, D-009, D-016): n02 = the handoff's extended boxes, set in HPC_main_sweep.py by
# apply_n02_ranges_patch.py; n01 = n01's boxes, an unpatched copy. The rows of
# the file must hold the boxes RANGES names.
# n03 (SPEC Block 30; decided 2026-12-23, D-047) = n02's five boxes and x0 on
# [0.01, 0.5], set by apply_n03_x0_patch.py; for n02 and n01 the row of x0 must
# be the registry's [0.05, 0.5].
RANGES="${RANGES:-n03}"

# --- Queues: "name:ncpus:concurrency" -------------------------------------------
# Decided 2026-11-02: one cfd node (AMD EPYC, 192 cores) and four 48-core cpu
# nodes at once. [2026-12-04, D-016: about 600 cores, one of them a cfd node:
# eight cpu nodes, 192 + 8 x 48 = 576 cores.] Until then as MEAMA: intel:48:2 and cpu:48:2. The target is
# split by ncpus x concurrency (192 each here: half the simulations per queue).
# [corrected 2026-12-04 19:37, D-018: n02 runs on 336 cores, all intel: seven
# 48-core intel nodes at once; the cfd + cpu split above is not used.]
# [2026-12-23, D-047, campaign n03: one cfd node, ten intel nodes and five cpu
# nodes at once, 192 + 480 + 240 = 912 cores. The list is a setting since then:
# QUEUES_SPEC, space-separated name:ncpus:concurrency items; n02's list was
# "intel:48:7"; the pilot's default is "intel:48:5".]
# Unset or empty: the default, as for the other settings. The items may be
# separated by any blank, a line break included. A queue name may come once:
# NODETAG is the queue name, so two arrays of one queue would write the same
# task folders (sweep_<name>_task<k>). [SPEC Block 30, amendment 1]
QUEUES_SPEC="${QUEUES_SPEC:-$_D_QUEUES}"
QUEUES_SPEC="$(printf '%s' "$QUEUES_SPEC" | tr '\n\t\r' '   ')"
read -r -a QUEUES <<< "$QUEUES_SPEC"
if [ "${#QUEUES[@]}" -lt 1 ]; then
    echo "ERROR: QUEUES_SPEC is empty: give name:ncpus:concurrency items." >&2
    exit 4
fi
_q_seen=" "
for q in "${QUEUES[@]}"; do
    if ! printf '%s' "$q" | grep -Eq '^[A-Za-z0-9_]+:[1-9][0-9]*:[1-9][0-9]*$'; then
        echo "ERROR: QUEUES_SPEC item '${q}' is not name:ncpus:concurrency." >&2
        exit 4
    fi
    _q_name="${q%%:*}"
    case "$_q_seen" in
        *" ${_q_name} "*)
            echo "ERROR: QUEUES_SPEC names the queue '${_q_name}' twice: its two job arrays would write" >&2
            echo "       the same task folders (sweep_${_q_name}_task<k>). Give each queue once." >&2
            exit 4 ;;
    esac
    _q_seen="${_q_seen}${_q_name} "
done
# ===========================================================================

# --- ranges: read from the folder's HPC_main_sweep.py (SPEC Block 18) ---------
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
        echo "       (apply_n02_ranges_patch.py and this check need each of the five rows once)" >&2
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

# --- guards -----------------------------------------------------------------
if [ "$SIZING_CONFIRMED" != "1" ]; then
    echo "REFUSING TO LAUNCH: SIZING_CONFIRMED=0." >&2
    echo "  N_TOPOLOGIES_WORKER=${N_TOPOLOGIES_WORKER} is an estimate (see the" >&2
    echo "  operations doc). Re-run with SIZING_CONFIRMED=1 once you accept it." >&2
    exit 3
fi
# Neuron-model variant: is V held at VR during t_ref? (see apply_refractory_clamp.py)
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
    echo "  (without the clamp, neurons driven above VT during t_ref go to NaN and fall" >&2
    echo "  silent; see the operations doc). Patch with apply_refractory_clamp.py, or not," >&2
    echo "  then re-run with REFRACTORY_CLAMP=yes|no matching the file." >&2
    exit 3
fi
if [ "$REFRACTORY_CLAMP" != "$CLAMP_STATE" ]; then
    echo "ERROR: REFRACTORY_CLAMP=${REFRACTORY_CLAMP}, but in ASD_fun_BD_cpp.py V held during t_ref = ${CLAMP_STATE}:" >&2
    echo "       ${DV_LINE}" >&2
    exit 4
fi
# Receptor rule of asynchronous release (SPEC Blocks 26, 27, 30): since
# 2026-12-22 the library names it in ASYNC_RECEPTOR_SCHEME. Campaign n03
# (RANGES=n03) requires rule A; every run's records carry the scheme anyway.
ASYNC_REQUIRED="ruleA-v1-2026-12-22"
N_SCHEME=$(grep -Ec "^ASYNC_RECEPTOR_SCHEME[[:space:]]*=[[:space:]]*'[^']*'" "${REPO_DIR}/ASD_fun_BD_cpp.py")
if [ "$N_SCHEME" -gt 1 ]; then
    echo "ERROR: ${N_SCHEME} ASYNC_RECEPTOR_SCHEME lines in ASD_fun_BD_cpp.py (expected at most 1)." >&2
    exit 4
fi
if [ "$N_SCHEME" = "1" ]; then
    ASYNC_SCHEME="$(sed -nE "s/^ASYNC_RECEPTOR_SCHEME[[:space:]]*=[[:space:]]*'([^']*)'.*/\1/p" "${REPO_DIR}/ASD_fun_BD_cpp.py")"
else
    ASYNC_SCHEME="none (library without ASYNC_RECEPTOR_SCHEME)"
fi
if [ "$RANGES" = "n03" ] && [ "$ASYNC_SCHEME" != "$ASYNC_REQUIRED" ]; then
    echo "ERROR: campaign n03 runs with rule A (${ASYNC_REQUIRED}), but ASD_fun_BD_cpp.py has: ${ASYNC_SCHEME}." >&2
    echo "       Copy the pipeline again from the clone's root folder after git pull (APPLY_LCDUP.txt step 0)." >&2
    exit 4
fi
if [ "$MODE" != "Neuronal" ]; then
    echo "ERROR: this launcher is for MODE=Neuronal (got ${MODE})." >&2
    exit 4
fi
if [ "$(awk -v f="$ASTRO_FRAC" 'BEGIN{print (f==0) ? 1 : 0}')" != "1" ]; then
    echo "ERROR: ASTRO_FRAC=${ASTRO_FRAC}: no astrocytes are built in Neuronal mode; keep 0." >&2
    exit 4
fi
if [ "$(awk -v a="$STOA_GATE_LO" -v b="$STOA_GATE_HI" \
        'BEGIN{print (a==1.0 && b==1.0) ? 1 : 0}')" != "1" ]; then
    echo "ERROR: STOA_GATE_LO/HI must both be 1.0 in Neuronal mode (the gate is never read)." >&2
    exit 4
fi
if [ "$(awk -v a="$CONN_PROB_LO" -v b="$CONN_PROB_HI" \
        'BEGIN{print (a>=0 && a<=b && b<=1) ? 1 : 0}')" != "1" ]; then
    echo "ERROR: need 0 <= CONN_PROB_LO <= CONN_PROB_HI <= 1." >&2
    exit 4
fi
# FREEZE travels through qsub -v, whose list separator is ','. It is sent with
# ',' -> ':' and '=' -> '@' and decoded by the worker; so the list may contain
# only names, '=', '-', '.', digits, letters and '_' (write 1e3, not 1e+3).
if ! printf '%s' "$FREEZE" | grep -Eq '^[A-Za-z0-9_]+(=-?[0-9.]+([eE]-?[0-9]+)?)?(,[A-Za-z0-9_]+(=-?[0-9.]+([eE]-?[0-9]+)?)?)*$'; then
    echo "ERROR: FREEZE='${FREEZE}' is not a list of NAME or NAME=NUMBER items." >&2
    exit 4
fi
FREEZE_ENC="$(printf '%s' "$FREEZE" | tr ',=' ':@')"
if [ "$DRYRUN" != "1" ] && [ -e "${REPO_DIR}/campaign_${CAMPAIGN_TAG}" ]; then
    echo "ERROR: ${REPO_DIR}/campaign_${CAMPAIGN_TAG} already exists; choose a new CAMPAIGN_TAG." >&2
    exit 4
fi

DENSITY=$(awk -v r="$RHO_TOTAL" -v f="$ASTRO_FRAC" 'BEGIN{printf "%.6g", r*(1-f)}')
DENSITY_ASTRO=0
NN_EXP=$(awk -v c="$C_MAX" -v rn="$DENSITY" 'BEGIN{a=(c/1000)^2; printf "%d", int(rn*a+0.5)}')

total_weight=0
for q in "${QUEUES[@]}"; do
    IFS=':' read -r name nc conc <<< "$q"
    total_weight=$(( total_weight + nc * conc ))
done

# ===========================================================================
# SEED ALLOCATION -- one verified-disjoint range per launch, against this
# folder's campaigns and its own ledger (artifacts/seed_ledger.tsv), and,
# since 2026-10-30, against every campaign and ledger of every launch folder
# under SEED_SCAN_TREE: a fresh folder in the git clone has no history of its
# own. A scan tree that does not exist refuses the launch (exit 5).
# ===========================================================================
SEED_SCAN_TREE="${SEED_SCAN_TREE:-/davinci-1/home/ldellamea/ANN}"
SEED_MAX=2147483647
SEED_SPACING=100000
SEED_LEDGER="${REPO_DIR}/artifacts/seed_ledger.tsv"
SEED_ALLOC="${REPO_DIR}/seed_alloc.py"
LAUNCH_SPAN=$(( ${#QUEUES[@]} * SEED_SPACING ))
LAUNCH_ID="$(date -u +%Y%m%dT%H%M%SZ)-$(head -c4 /dev/urandom | od -An -tx1 | tr -d ' \n')"

if [ -n "${SEED_BASE_OVERRIDE:-}" ]; then
    echo "!! SEED_BASE_OVERRIDE=${SEED_BASE_OVERRIDE} -- REPLAY MODE."
fi
DRYNOTE=""
[ "$DRYRUN" = "1" ] && DRYNOTE="DRYRUN-not-submitted"
if [ -f "$SEED_ALLOC" ] && ! grep -q -- "--scan-tree" "$SEED_ALLOC"; then
    echo "ERROR: ${SEED_ALLOC} cannot check other launch folders (no --scan-tree):" >&2
    echo "       an old copy, e.g. MEAMA's. Restore the package's own with" >&2
    echo "       git checkout -- seed_alloc.py   (in ${REPO_DIR})" >&2
    exit 5
fi
if [ -f "$SEED_ALLOC" ] && command -v python3 >/dev/null 2>&1; then
    LAUNCH_BASE=$(python3 "$SEED_ALLOC" \
        --span "$LAUNCH_SPAN" --seed-max "$SEED_MAX" \
        --root "$REPO_DIR" --ledger "$SEED_LEDGER" \
        --scan-tree "$SEED_SCAN_TREE" \
        --launch-id "$LAUNCH_ID" --tag "$CAMPAIGN_TAG" \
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

echo "============================================================"
echo "LindaColloDUP campaign : ${CAMPAIGN_TAG}"
if [ "$PILOT" = "1" ]; then
    echo "pilot          : yes (queues, topologies per task, target, headroom and walltime at the pilot's defaults unless given)"
fi
echo "REPO_DIR       : ${REPO_DIR}"
echo "Launch ID      : ${LAUNCH_ID}"
echo "Seed range     : [${LAUNCH_BASE}, $((LAUNCH_BASE + LAUNCH_SPAN)))"
echo "Ledger         : ${SEED_LEDGER}"
echo "Seed guard     : this folder and every launch folder under ${SEED_SCAN_TREE}"
echo "------------------------------------------------------------"
echo "mode/group/rule: ${MODE} / ${SWEEP_GROUP} / ${CONN_RULE} (periodic=${CONN_PERIODIC})"
echo "freeze         : ${FREEZE}"
echo "V clamp (t_ref): ${CLAMP_STATE}   [${DV_LINE}]"
echo "async release  : ${ASYNC_SCHEME}"
echo "conn_prob      : U[${CONN_PROB_LO}, ${CONN_PROB_HI}] per topology"
echo "g boxes        : ${G_BOXES}"
echo "ranges         : ${RANGES_LINE}"
echo "well / simtime : ${C_MAX} um / ${SIMTIME} s"
echo "density        : ${DENSITY} neurons/mm^2, no astrocytes -> Nn=${NN_EXP}"
echo "sizing         : N_TOPOLOGIES=${N_TOPOLOGIES_WORKER}  k=${K_PARAMS}  walltime ${WALLTIME}"
echo "conda env      : ${CONDA_ENV}"
echo "target         : ${TARGET} sims  (headroom ${HEADROOM_PCT}%)"
echo "============================================================"
echo

QDEL_IDS=""
GRAND_MAX=0
_q_index=0
for q in "${QUEUES[@]}"; do
    IFS=':' read -r name nc conc <<< "$q"
    sb=$(( LAUNCH_BASE + _q_index * SEED_SPACING ))
    _q_index=$(( _q_index + 1 ))

    weight=$(( nc * conc ))
    sims_q=$(( TARGET * weight / total_weight ))
    yield_q=$(( N_TOPOLOGIES_WORKER * nc * K_PARAMS ))
    ntasks=$(( (sims_q * HEADROOM_PCT / 100 + yield_q - 1) / yield_q ))
    [ "$ntasks" -lt 1 ] && ntasks=1
    hi=$(( sb + ntasks - 1 ))
    GRAND_MAX=$(( GRAND_MAX + ntasks * yield_q ))

    printf "  %-6s : %4d tasks  (<=%2d at once, %3dc)  seeds %d-%d  ~%d target sims\n" \
        "$name" "$ntasks" "$conc" "$nc" "$sb" "$hi" "$sims_q"

    VARS="REPO_DIR=${REPO_DIR},NODETAG=${name},SEED_BASE=${sb},CONDA_ENV=${CONDA_ENV}"
    VARS="${VARS},LAUNCH_ID=${LAUNCH_ID},CAMPAIGN_TAG=${CAMPAIGN_TAG}"
    VARS="${VARS},N_TOPOLOGIES=${N_TOPOLOGIES_WORKER},N_PARAMS_PER_WORKER=${K_PARAMS}"
    VARS="${VARS},C_MAX=${C_MAX},SIMTIME=${SIMTIME}"
    VARS="${VARS},DENSITY=${DENSITY},DENSITY_ASTRO=${DENSITY_ASTRO}"
    VARS="${VARS},MODE=${MODE},SWEEP_GROUP=${SWEEP_GROUP},FREEZE_ENC=${FREEZE_ENC}"
    VARS="${VARS},CONN_RULE=${CONN_RULE},CONN_PERIODIC=${CONN_PERIODIC}"
    VARS="${VARS},CONN_PROB_LO=${CONN_PROB_LO},CONN_PROB_HI=${CONN_PROB_HI}"
    VARS="${VARS},STOA_GATE_LO=${STOA_GATE_LO},STOA_GATE_HI=${STOA_GATE_HI}"
    VARS="${VARS},RANGES=${RANGES}"
    VARS="${VARS},ROADMAP_N_TASKS=${ntasks}"     # array size, for the roadmap marker

    if [ "$DRYRUN" = "1" ]; then
        if [ "$ntasks" -gt 1 ]; then
            echo "    [dry run] qsub -q ${name} -l select=1:ncpus=${nc},walltime=${WALLTIME} \\"
            echo "              -J 0-$((ntasks-1))%${conc} -v \"${VARS}\" ${WORKER}"
        else
            echo "    [dry run] qsub -q ${name} -l select=1:ncpus=${nc},walltime=${WALLTIME} \\"
            echo "              -v \"${VARS}\" ${WORKER}"
        fi
        continue
    fi

    if [ "$ntasks" -gt 1 ]; then
        jid=$(qsub -q "$name" \
            -l "select=1:ncpus=${nc},walltime=${WALLTIME}" \
            -J "0-$((ntasks-1))%${conc}" \
            -v "$VARS" "$WORKER")
    else
        jid=$(qsub -q "$name" \
            -l "select=1:ncpus=${nc},walltime=${WALLTIME}" \
            -v "$VARS" "$WORKER")
    fi
    echo "            -> ${jid}"
    QDEL_IDS="${QDEL_IDS} \"${jid}\""
done

echo
if [ "$DRYRUN" = "1" ]; then
    echo "[dry run] nothing submitted. Re-run without DRYRUN=1 to launch."
    exit 0
fi

# Provenance: which model variant and which file versions this launch used.
PROV="${REPO_DIR}/campaign_${CAMPAIGN_TAG}/PROVENANCE_${LAUNCH_ID}.txt"
mkdir -p "${REPO_DIR}/campaign_${CAMPAIGN_TAG}"
{
    echo "LindaColloDUP campaign provenance"
    echo "campaign_tag   : ${CAMPAIGN_TAG}"
    echo "launch_id      : ${LAUNCH_ID}"
    echo "repo_dir       : ${REPO_DIR}"
    echo "seed_range     : [${LAUNCH_BASE}, $((LAUNCH_BASE + LAUNCH_SPAN)))"
    echo "seed guard     : this folder and every launch folder under ${SEED_SCAN_TREE}"
    echo "mode / group   : ${MODE} / ${SWEEP_GROUP}"
    echo "freeze         : ${FREEZE}"
    echo "v_clamp_tref   : ${CLAMP_STATE}"
    echo "dV/dt line     : ${DV_LINE}"
    echo "async release  : ${ASYNC_SCHEME}"
    echo "pilot          : ${PILOT}"
    echo "density / well : ${DENSITY} neurons/mm^2, Nn=${NN_EXP} / ${C_MAX} um"
    echo "simtime        : ${SIMTIME} s"
    echo "conn_prob      : U[${CONN_PROB_LO}, ${CONN_PROB_HI}] (${CONN_RULE})"
    echo "g boxes        : ${G_BOXES}"
    echo "ranges         : ${RANGES_LINE}"
    echo "sizing         : N_TOPOLOGIES=${N_TOPOLOGIES_WORKER} k=${K_PARAMS} walltime ${WALLTIME}"
    echo "queues         : ${QUEUES[*]}"
    echo "jobs           :${QDEL_IDS}"
    echo "sha256         :"
    ( cd "$REPO_DIR" && sha256sum HPC_main_sweep.py HPC_single_run.py ASD_fun_BD_cpp.py \
        synapse_pdist.csv launch_LCDUP.sh submit_LCDUP.sh seed_alloc.py )
} > "$PROV" 2>&1 || echo "WARNING: could not write ${PROV}" >&2
echo "provenance: ${PROV}"
echo "maximum yield if every task runs to completion: ${GRAND_MAX} sims"
echo "monitor : cd ${REPO_DIR} && python3 aggregate_sweep.py campaign_${CAMPAIGN_TAG} --target ${TARGET} | tail -3"
echo "stop all: qdel${QDEL_IDS}"
