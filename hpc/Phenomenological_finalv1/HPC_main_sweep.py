#!/usr/bin/env python3
# =============================================================================
# HPC_main_sweep.py
#
# Nested random-search driver:  (random topology)  ×  (random parameters).
#
# ARCHITECTURE
# ------------
# Outer loop (in the parent process, pure numpy):
#   For each topology iteration k:
#     • draw conn_prob_k ~ U(--conn_prob_lo, --conn_prob_hi)
#     • derive topology seeds from the master RNG
#     • build the topology with HPC_single_run.build_topology   (~1–5 s)
#     • save topology.npz + spatial_layout.png + topology_meta.json
#     • sample (n_workers × n_params_per_worker) parameter vectors
#     • split them across n_workers chunks
#     • spawn a multiprocessing.Pool (spawn context, NOT fork) and dispatch
#       one chunk per worker
#     • after the pool joins, rebuild manifest.json from per-iter JSONs
#
# Inner (each worker, separate Python process via spawn):
#   • set_device('cpp_standalone', build_on_run=False, directory=worker_dir)
#     device.reinit(); device.activate(build_on_run=False)
#   • build the network from the *shared* topology arrays; the draws made
#     before the run (V(0), bias_unit, astrocyte IC jitter) use this
#     topology's network seeds (SPEC Block 11)
#   • compile ONCE
#   • for each parameter vector in the worker's chunk:
#         device.run(run_args={...params..., Run_seed_holder.run_seed: seed_run})
#         (the binary reseeds its generators with seed_run before the run and
#          writes back the seed it applied; checked after the run)
#         harvest spk_N_t / spk_N_i / spk_A_t / spk_A_i
#         atomic write of iter_<NN>.npz   (spike data + params + conn_prob)
#         atomic write of iter_<NN>.json  (metadata, used for manifest rebuild)
#
# WALLTIME ROBUSTNESS
# -------------------
# Each completed (topology, param) pair is fully on disk *before* the next
# one starts.  If the PBS scheduler kills the job mid-sweep, every iter file
# that exists in <out_dir>/topo_*/iter_*.npz is a valid, replayable result.
# A consolidating manifest rebuild can be triggered post-hoc with
#     python HPC_main_sweep.py --rebuild_manifest_only --out_dir <DIR>
#
# DEPENDENCIES
# ------------
# • HPC_single_run.py     (build_topology, save_topology, plot_spatial_layout,
#                          _resolve_syn_pdist_csv) — one source of truth for
#                          the geometry, so this script never duplicates the
#                          topology code.
# • ASD_fun_BD_cpp.py     (Neuronal_Network, Astrocyte_Group, Gliotransmission,
#                          Synapse_to_astro, Astro_to_Syn)
# • synapse_pdist.csv     (Sholl chi²(4) PDF — auto-discovered in --lib_dir)
#
# USAGE
# -----
#   python HPC_main_sweep.py --out_dir /scratch/<user>/sweep_$JOBID \
#                            --lib_dir . \
#                            --n_workers $PBS_NCPUS \
#                            --n_topologies 100 \
#                            --n_params_per_worker 1 \
#                            --conn_prob_lo 0.1 --conn_prob_hi 0.6 \
#                            --simtime 180 --mode Full
#
# See submit_main_sweep.sh for the PBS wrapper.
# =============================================================================

import argparse
import json
import multiprocessing as mp
import os
import sys
import time
import traceback
from pathlib import Path

import matplotlib
matplotlib.use('Agg')                   # non-interactive backend
import numpy as np


# =============================================================================
# Reuse the pass-1 topology builder from HPC_single_run.py
# (kept as one source of truth; never copy-pasted)
# =============================================================================
# We add the script's own directory to sys.path so the import works even when
# the job's working directory has been changed by the PBS prologue.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from HPC_single_run import (                                         # noqa: E402
    build_topology,
    save_topology,
    plot_spatial_layout,
    _resolve_syn_pdist_csv,
    resolve_population_from_density,
    PARAM_NAMES, PARAM_UNITS, NOMINAL_PARAMS,
    SWEEP_GROUPS, resolve_sweep_group,
    # SPEC Block 29: the astrocyte model (calcium set, exogenous IP3 flux)
    ASTRO_SET_DEFAULT, ASTRO_EXO_FLUX_DEFAULT, EXO_FLUX_PARAMS,
    add_astro_model_args, astro_model_kwargs, astro_model_record_keys,
    # SPEC Block 11: per-network seeds and the per-run seed applied in main()
    derive_network_seeds, validate_run_seed, install_run_seed, check_run_seed,
    SeedNotAppliedError, RNG_SCHEME, RUN_SEED_HOLDER,
    # SPEC Block 12: the SIC keys of the records; Block 13: the astrocyte IC key
    sic_record_keys, astro_ic_record_keys,
    async_receptor_record_keys,   # SPEC Block 27: the receptor-rule key
)

# ---------------------------------------------------------------------------
# REGISTRY CONSISTENCY GUARD  (idempotent)
# HPC_single_run.py now exports the full 35-D Doorn/Bucket-A registry (I_inj at
# idx 34; frozen nominals VT=-48, gL=0.9). This guard is a NO-OP in that case.
# It only self-heals if an OLDER 34-D HPC_single_run.py is ever swapped back in,
# so the sweep can never silently run on a stale/short registry.
# ---------------------------------------------------------------------------
# codes: REG-REPAIR-01
PARAM_NAMES    = list(PARAM_NAMES)
PARAM_UNITS    = list(PARAM_UNITS)
NOMINAL_PARAMS = np.asarray(NOMINAL_PARAMS, dtype=np.float64).copy()
if 'I_inj' not in PARAM_NAMES:                       # stale 34-D registry -> repair
    PARAM_NAMES.append('I_inj')
    PARAM_UNITS.append('pA')
    NOMINAL_PARAMS[12] = 2.0       # DeltaT  frozen (Bucket-A quartet)
    NOMINAL_PARAMS[13] = -51.0     # VT      frozen (GROUNDED Gunhanlar AP thr -50.9)
    NOMINAL_PARAMS[30] = 1.15      # gL      frozen (GROUNDED Halliwell R_in=0.87 GOhm)
    NOMINAL_PARAMS = np.append(NOMINAL_PARAMS, 4.0)  # idx 34 I_inj nominal (~mid of [1,7.5])
if 'Cm' not in PARAM_NAMES:                          # stale 35-D registry -> repair
    PARAM_NAMES.append('Cm')
    PARAM_UNITS.append('pF')
    NOMINAL_PARAMS = np.append(NOMINAL_PARAMS, 17.25) # idx 35 Cm nominal (tau_m=15 ms at gl=1.15)
if 'O_N' not in PARAM_NAMES:                         # stale 36-D registry -> repair
    PARAM_NAMES.append('O_N')
    PARAM_UNITS.append('1/(uM*s)')
    NOMINAL_PARAMS = np.append(NOMINAL_PARAMS, 0.003)  # idx 36 O_N nominal (0.3 until 2026-12-22; SPEC Block 29)
if 'g_sic' not in PARAM_NAMES:                       # stale 37-D registry -> repair (SPEC Block 12)
    PARAM_NAMES.append('g_sic')
    PARAM_UNITS.append('nS')
    NOMINAL_PARAMS = np.append(NOMINAL_PARAMS, 40.6)  # idx 37 g_sic nominal (calibrated, Kovacs & Pal 2017)
assert len(PARAM_NAMES) == len(PARAM_UNITS) == NOMINAL_PARAMS.shape[0] == 38, \
    "registry must be 38-D (names/units/nominal); check HPC_single_run.py"

# ---------------------------------------------------------------------------
# FREEZE OVERRIDE  (Doorn / Bucket-A refit — 2026-06)
# DeltaT (idx 12), VT (idx 13), gL (idx 30) are frozen at their Doorn-scale
# nominals and must NOT appear in any active sweep group.  Their PARAM_BOUNDS
# rows are set to point intervals above so the sampler never moves them.
# We override the SWEEP_GROUPS imported from HPC_single_run.py (which still
# has these three axes in NEURON_PARAMS from its pre-freeze definition).
# I_inj (idx 34) replaces the heterogeneity role of gL in the neuron group.
# ---------------------------------------------------------------------------
# codes: REG-GROUP-01
_FROZEN = {'DeltaT', 'VT', 'gL'}
_idx    = {name: i for i, name in enumerate(PARAM_NAMES)}

# codes: REG-GROUP-01
def _grp(names):
    return sorted(_idx[n] for n in names if n in _idx)

# codes: REG-GROUP-01
_NEURON_FREE   = [n for n in
                  ['Sigma', 'gbarA', 'delta_gA', 'tauA',
                   'VA', 'DeltaA', 'VR', 'I_inj', 'Cm']
                  if n in _idx]
_SYNAPSE_FREE  = [PARAM_NAMES[i]
                  for i in SWEEP_GROUPS.get('synapse', [])
                  if PARAM_NAMES[i] not in _FROZEN]
_ASTRO_FREE    = [PARAM_NAMES[i]
                  for i in SWEEP_GROUPS.get('astro', [])
                  if PARAM_NAMES[i] not in _FROZEN]

# Giulia astro-table freezes (Full tripartite campaign, 2026-08): I_Theta and
# omega_I (the gliorelease tanh threshold/steepness) are frozen at their
# nominals (0.3 uM / 0.05 uM), exactly as in the Giulia O_N campaign's
# parameter table. _ASTRO_FREE already contains O_N (idx 36) via the base
# 'astro' group once HPC_single_run exports it (the guard above repairs a
# stale registry). Applied ONLY to the 'tripartite' group so the base
# astro/all groups still expose every axis for other runs.
# codes: REG-GROUP-01
_ASTRO_TABLE_FROZEN = {'I_Theta', 'omega_I'}
_ASTRO_TABLE_FREE   = [n for n in _ASTRO_FREE if n not in _ASTRO_TABLE_FROZEN]

# codes: REG-GROUP-01
SWEEP_GROUPS = {
    'neuron':         _grp(_NEURON_FREE),
    'synapse':        _grp(_SYNAPSE_FREE),
    'astro':          _grp(_ASTRO_FREE),
    'neuron_synapse': _grp(_NEURON_FREE + _SYNAPSE_FREE),
    'tripartite':     _grp(_NEURON_FREE + _SYNAPSE_FREE + _ASTRO_TABLE_FREE),
    'all':            _grp(_NEURON_FREE + _SYNAPSE_FREE + _ASTRO_FREE),
}


# codes: REG-GROUP-01
def resolve_sweep_group(name):                                       # noqa: F811
    if name not in SWEEP_GROUPS:
        raise ValueError(
            f"unknown --sweep_group {name!r}; choices: {sorted(SWEEP_GROUPS)}")
    return sorted(SWEEP_GROUPS[name])


# =============================================================================
# CONNECTIVITY-PARAMETER RECORDING: swept / consumed / fixed / inert
# =============================================================================
# Governing principle: RECORD WHAT WAS CONSUMED, NOT MERELY WHAT WAS SAMPLED,
# and where the two differ, say so in the record itself. Deleting a value is
# not sufficient on its own: a silently absent key is indistinguishable from a
# key that a future reader forgot to write, so every omission is DECLARED.
#
# Why this exists. Under --conn_rule weibull the connectivity comes from the
# stretched-exponential kernel and the resulting edge list is handed to the
# network builder explicitly. Two branches therefore never execute:
#   * build_topology()   takes its 'weibull' branch, not the Bernoulli branch
#                        that reads conn_prob (HPC_single_run.py);
#   * Neuronal_Network() takes its isinstance(connections, list) branch, so
#                        S.connect(p=params_Syn['conn_prob'], ...) is dead
#                        code (ASD_fun_BD_cpp.py).
# A conn_prob value drawn under that rule is CAUSALLY INERT: it varies, it is
# recorded, and it changes nothing, so p(x | theta) does not depend on it.
# That is more dangerous than a constant, not less. A constant axis gives a
# degenerate (delta) prior that breaks a density estimator loudly; an inert
# axis is learned CORRECTLY as p(theta_j | x) = p(theta_j) for each fixed x,
# so nothing crashes while flow capacity is spent on a coordinate carrying no
# information, SBC passes trivially on it, and posterior contraction along it
# is zero by construction. A variance scan cannot tell the two apart: the
# column varies perfectly well, it is simply uninformative about x.

# The value carried in ASD_fun_BD_cpp.get_Synparam()'s parameter dictionary.
# Under the weibull rule this constant is passed through INSTEAD of a draw, so
# that no None ever reaches a Brian2 namespace: get_Synparam() ends with an
# unconditional params.update(kwargs) and its result is splatted into the
# Synapses namespace, so a None would be injected verbatim into a code path
# that has never carried one. Never read under weibull; declared as fixed AND
# inert by build_axis_declaration() below. Keep in sync with get_Synparam.
CONN_PROB_LIBRARY_DEFAULT = 0.107

# Which topology-level connectivity axes are causally live, per rule.
# codes: REC-CONN-01
CONN_AXES_BY_RULE = {
    'flat':    ('conn_prob',),
    'weibull': ('p0_conn', 'd0_conn', 'beta_conn'),
}


def conn_record_keys(conn_rule, conn_prob, p0_conn, d0_conn, beta_conn):
    """
    Return exactly the connectivity keys that are causally live under
    `conn_rule`, as a dict of name -> float.

    Keys that are not live are ABSENT rather than NaN or JSON null. A NaN in a
    numeric column propagates silently through anything that does not
    explicitly check for it, and 'k in job_args' is true for a null; an absent
    key raises instead. 'conn_rule' is always written alongside these, so a
    consumer branches on it rather than guessing from the key set.
    """
    # codes: REC-CONN-01
    if conn_rule == 'flat':
        return {'conn_prob': float(conn_prob)}
    if conn_rule == 'weibull':
        return {'p0_conn':   float(p0_conn),
                'd0_conn':   float(d0_conn),
                'beta_conn': float(beta_conn)}
    raise ValueError(f"unknown conn_rule {conn_rule!r}; expected 'flat' or 'weibull'")


def stoa_gate_record_keys(mode, stoa_gate_p):
    """
    Return the astrocyte-contact-gate keys that are causally live under `mode`,
    as a dict of name -> float. Mirrors conn_record_keys: under mode='Neuronal'
    no Astrocyte / Synapse_to_astro / Astro_to_Syn group exists, so the gate is
    never read -- the key is then ABSENT rather than NaN or JSON null (a NaN
    propagates silently; 'k in record' is true for a null; absence raises).
    """
    # codes: REC-GATE-01
    if mode == 'Full':
        return {'stoa_gate_p': float(stoa_gate_p)}
    return {}


def build_axis_declaration(args, active_idx):
    """
    Declare, at launch time, which axes were SWEPT, which the simulator
    actually CONSUMES, which are held FIXED, and which are INERT (drawn but
    not read, or deliberately not drawn).

    This information is known here and is unrecoverable from the output
    afterwards without re-reading the simulator source, which is precisely why
    it is written rather than re-derived downstream. Mirrored into
    job_args.json ('_axis_declaration') and manifest.json ('axis_declaration').

    Returns a JSON-serialisable dict.
    """
    # codes: REC-AXES-01
    active_names = [PARAM_NAMES[i] for i in sorted(active_idx)]
    inactive_idx = sorted(set(range(N_DIMS)) - set(active_idx))

    swept, consumed, fixed, inert = {}, [], {}, {}

    # ---- run_args axes (the 36-D registry) ---------------------------------
    for name in active_names:
        k = PARAM_NAMES.index(name)
        swept[name] = {
            'level': 'run_args',
            'low':   float(PARAM_BOUNDS[k][0]),
            'high':  float(PARAM_BOUNDS[k][1]),
            'log':   bool(k in LOG_PARAMS),
        }
    for k in inactive_idx:
        fixed[PARAM_NAMES[k]] = float(NOMINAL_PARAMS[k])

    # Astrocyte axes are inert whenever mode != 'Full': no Astrocyte_Group,
    # Gliotransmission or Synapse_to_astro object is instantiated, so nothing
    # reads them. Listed only when they were actually swept -- with
    # --sweep_group neuron_synapse they are frozen instead, and appear in
    # fixed_axes above.
    astro_inert = ([n for n in active_names if n in _ASTRO_FREE]
                   if args.mode != 'Full' else [])
    for name in astro_inert:
        inert[name] = ('swept but never read: mode=%s instantiates no '
                       'astrocyte, gliotransmission or synapse-to-astrocyte '
                       'group, so no astrocyte parameter reaches the network '
                       'state' % args.mode)
    consumed.extend(n for n in active_names if n not in astro_inert)

    # The set-point of the exogenous IP3 flux (SPEC Block 29) is in no sweep
    # group: fixed above, and with the flux off also read by nothing.
    # getattr defaults keep callers with hand-made args (smoke tests) valid.
    astro_set      = getattr(args, 'astro_set', ASTRO_SET_DEFAULT)
    astro_exo_flux = getattr(args, 'astro_exo_flux', ASTRO_EXO_FLUX_DEFAULT)
    if args.mode == 'Full' and astro_exo_flux == 'off':
        for name in EXO_FLUX_PARAMS:
            inert[name] = ('fixed and never read: the exogenous IP3 flux is off '
                           '(--astro_exo_flux off), so no equation contains it')

    # ---- topology-level connectivity axes ----------------------------------
    if args.conn_rule not in CONN_AXES_BY_RULE:
        raise ValueError(f"unknown conn_rule {args.conn_rule!r}")
    live = CONN_AXES_BY_RULE[args.conn_rule]
    dead = tuple(n for rule, names in CONN_AXES_BY_RULE.items()
                 for n in names if rule != args.conn_rule)

    if args.conn_rule == 'flat':
        swept['conn_prob'] = {'level': 'topology',
                              'low':   float(args.conn_prob_lo),
                              'high':  float(args.conn_prob_hi),
                              'log':   False}
    else:
        # SPEC Block 32: the box main() draws from, --*_lo/_hi options included
        kernel_box = _apply_kernel_overrides(args)
        for j, name in enumerate(('p0_conn', 'd0_conn', 'beta_conn')):
            swept[name] = {'level': 'topology',
                           'low':   float(kernel_box[j][0]),
                           'high':  float(kernel_box[j][1]),
                           'log':   False}
    consumed.extend(live)

    for name in dead:
        if name == 'conn_prob':
            inert[name] = (
                'NOT DRAWN under conn_rule=weibull. The kernel supplies the '
                'edge list, so build_topology takes its weibull branch and '
                'Neuronal_Network takes its explicit-edge-list branch, '
                'leaving S.connect(p=conn_prob) dead. Held at the '
                'get_Synparam library default and never read.')
            fixed[name] = float(CONN_PROB_LIBRARY_DEFAULT)
        else:
            inert[name] = ('NOT DRAWN under conn_rule=flat: the '
                           'stretched-exponential kernel is not used.')

    # ---- astrocyte contact gate (topology-level; see build_topology) -------
    # Swept iff mode=Full AND lo < hi; fixed iff mode=Full AND lo == hi;
    # inert (NOT DRAWN) under mode=Neuronal, where no astrocyte group exists.
    # getattr defaults keep older callers (fake-args smoke tests) valid.
    _g_lo = float(getattr(args, 'stoa_gate_lo', 1.0))
    _g_hi = float(getattr(args, 'stoa_gate_hi', 1.0))
    if not (0.0 <= _g_lo <= _g_hi <= 1.0):
        raise ValueError(
            f"stoa gate prior [{_g_lo}, {_g_hi}] must satisfy 0 <= lo <= hi <= 1")
    if args.mode == 'Full':
        if _g_lo < _g_hi:
            swept['stoa_gate_p'] = {'level': 'topology',
                                    'low':   _g_lo,
                                    'high':  _g_hi,
                                    'log':   False}
        else:
            fixed['stoa_gate_p'] = _g_lo
        consumed.append('stoa_gate_p')
    else:
        inert['stoa_gate_p'] = (
            'NOT DRAWN under mode=%s: no astrocyte, gliotransmission or '
            'synapse-to-astrocyte group is instantiated, so the contact gate '
            'is never read. Held at 1.0 (gate off).' % args.mode)
        fixed['stoa_gate_p'] = 1.0

    # conn_periodic is a campaign-level switch, read only by the weibull
    # kernel's minimum-image distance computation.
    fixed['conn_periodic'] = bool(args.conn_periodic)
    if args.conn_rule == 'weibull':
        consumed.append('conn_periodic')
    else:
        inert['conn_periodic'] = ('not read under conn_rule=flat: the flat '
                                  'Bernoulli rule is distance-independent')

    # Independent sample size along topology-level axes is the number of
    # topologies, NOT the number of rows: theta_topo is drawn once per
    # topology and every row within that topology shares it exactly.
    return {
        'schema_version':          1,
        'generated_by':            'HPC_main_sweep.build_axis_declaration',
        'mode':                    args.mode,
        # SPEC Block 29: absent under Neuronal; a Full-mode declaration without
        # them comes from a campaign before 2026-12-22 (AM, with the flux)
        **astro_model_record_keys(args.mode, astro_set, astro_exo_flux),
        'sweep_group':             args.sweep_group,
        'conn_rule':               args.conn_rule,
        'n_swept':                 len(swept),
        'n_consumed':              len(consumed),
        'n_topology_level_swept':  sum(1 for v in swept.values()
                                       if v['level'] == 'topology'),
        'n_topologies_requested':  int(args.n_topologies),
        'swept_axes':              swept,
        'consumed_axes':           sorted(consumed),
        'fixed_axes':              fixed,
        'inert_axes':              inert,
    }


# =============================================================================
# Parameter sampling — 30-D box (expanded from the original 14-D)
# =============================================================================

# (low, high) for each of the 35 parameters, in the same order as PARAM_NAMES.
# Rows 12/13/30 (DeltaT/VT/gL) are FROZEN (never sampled) but kept for index
# alignment; row 34 (I_inj) is the new swept per-neuron bias SCALE.
PARAM_BOUNDS = np.array([
    (3.0,    15.0),     # 0  Sigma      [mV]   noise amplitude   (LINEAR: log10(15/3)=0.70 < 1;
                        #                      restored to the v1-v9 box. Lowering lo to 1.0
                        #                      makes the span >= 1 decade and FLIPS this axis
                        #                      to log via the LOG_PARAMS rule below.)
    (0.01,   10.0),     # 1  gbarA      [nS]   max subthreshold adaptation g_barA      (log)  [widened for swept-Cm regime]
    (2.0,    150.0),     # 2  EC50_ampa  [mmole]  brackets B_tot 0.2-2.5 mM
    (0.5,    50.0),     # 3  EC50_nmda  [mmole]  brackets B_tot 0.2-2.5 mM
    (10.0,   2000.0),   # 4  tauA       [ms]   adaptation time constant tau_A          (log)
    (1e-4,   0.05),     # 5  U_0_ar     [dimensionless]  async release prob
    (0.1,    1.0),      # 6  U_max      [1/ms]
    (0.01,   0.7),      # 7  U_0_sr     [dimensionless]  (log). Was (0.1, 1.0) until 2026-11-03
                        #                       (author; specs/SPEC.md section 4).
    (0.1,    4.5),      # 8  Omega_f_sr [1/s]
    (0.1,    4.5),      # 9  Omega_f_ar [1/s]
    (0.1,    4.5),      # 10 Omega_d    [1/s]
    (0.1,    1.0),      # 11 alpha_syn  [dimensionless]
    (2.0,    2.0),      # 12 DeltaT     [mV]   FROZEN at 2 mV (spike-initiation slope; Bucket-A quartet)
    (-51.0, -51.0),     # 13 VT         [mV]   FROZEN at -51.0 mV (GROUNDED Gunhanlar AP thr -50.9; gap=7.2mV)
    (0.01,    5.0),     # 14 g_ampa     [nS]   restored to the v1-v9 box (was 0.05 lo: 'widened x5 for swept Cm')
    (0.01,    5.0),     # 15 g_nmda     [nS]   restored to the v1-v9 box (was hi 1.0: 'Doorn Table 1 [0, 1]')
    (0.005,   10.0),    # 16 delta_gA   [nS]   restored to the v1-v9 box (was [0.001, 4.0]: 'recalibrated for swept Cm')  (log)
    (0.05,   0.5),      # 17 x0         [dimensionless]  quantal vesicle size
    (0.1,    10.0),     # 18 O_G        [1/(uM s)]  mGluR binding rate
    (1e-3,   1e-1),     # 19 Omega_G    [1/s]   mGluR inactivation
    (0.1,    5.0),      # 20 O_beta     [uM/s]  PLCbeta gain
    (1.0,    15.0),     # 21 O_3K       [uM/s]  IP3-3K rate
    (0.01,   1.0),      # 22 Omega_5P   [1/s]   IP3-5P degradation
    (0.3,    1.0),      # 23 I_bias     [uM]    IP3 exogenous set-point; CAPPED 1.5->1.0
                        #                       per the Giulia table ('keep astro neuron-driven').
                        #                       In no sweep group since 2026-12-22 (D-039): the
                        #                       exogenous flux is off, nothing reads it (Block 29).
    (0.1,    10.0),     # 24 F          [uM/s]  GJ permeability (and the exogenous flux when on)
    (0.1,    1.0),      # 25 I_Theta    [uM]    tanh threshold
    (0.01,   0.5),      # 26 omega_I    [uM]    tanh steepness
    (0.1,    2.0),      # 27 C_Theta    [uM]    exocytosis Ca2+ threshold
    (0.1,    0.9),      # 28 U_A        [dimensionless]  gliotransmitter release prob
    (50.0,   1000.0),   # 29 G_T        [mM]    total gliotransmitter
    (1.15,    1.15),    # 30 gL         [nS]   FROZEN at 1.15 nS (GROUNDED Halliwell R_in=0.87 GOhm; Bucket-A)
    (-73.0,  -38.0),    # 31 VA         [mV]   subthreshold adaptation activation V_A  (linear; shifted -3.0 to track VT)
    (0.1,    15.0),     # 32 DeltaA     [mV]   subthreshold adaptation slope Delta_A>0 (log)
    (-68.2,  -48.2),    # 33 VR         [mV]   reset potential V_R                     (linear; shifted -3.2 to track El)
    (4.5,    7.5),      # 34 I_inj      [pA]   restored to the v1-v9 box (was lo 2: 'Doorn scale dV=I_inj*u/g_L')  (linear)
    (9.2,    34.5),     # 35 Cm         [pF]   SWEPT: tau_m=Cm/gl in [8,30] ms at gl=1.15 nS (linear -> uniform tau_m)
    (0.001,  0.1),      # 36 O_N        [1/(uM*s)]  astrocyte mGluR binding -- KEY neuron->astro axis
                        #                       (2-decade span -> log). Set by the author on 2026-12-22
                        #                       (D-039, SPEC Block 29), with the FM calcium set and no
                        #                       exogenous flux. Was (0.0001, 1.0) from 2026-10-31 and
                        #                       (0.03, 3.0) (Giulia table) before. RK4's bound: O_N < ~2.2
                        #                       with the median drive of Block 10.
    (4.0,    400.0),    # 37 g_sic      [nS]  SIC conductance per astrocyte-neuron pair (log): a decade
                        #                       either side of the calibrated 40.6 nS (author, 2026-11-04;
                        #                       specs/SPEC.md Block 12). Read only in Full mode.
], dtype=np.float64)

N_DIMS = PARAM_BOUNDS.shape[0]
assert PARAM_BOUNDS.shape == (38, 2)

# =============================================================================
# Log parametrisation:  sampling coordinate  +  storage / inference coordinate
# =============================================================================
# Two DISTINCT operations, made mutually consistent here:
#
#   (1) Log SAMPLING — *where draws land*. Under LINEAR uniform sampling on a
#       multi-decade range (e.g. [1e-3, 1e-1]) ~90% of draws land in the top
#       decade, systematically under-covering the LOW end — which for several
#       axes is the pathological regime (slow mGluR inactivation -> sustained
#       astrocyte activation; low IP3 degradation -> IP3 accumulation; weak SFA;
#       near-abolished async release; synaptic hypofunction; weak GJ drive).
#       Drawing log-uniformly balances coverage per decade.
#
#   (2) Log TRANSFORMATION (parametrisation) — *the coordinate downstream SBI
#       reasons in*. We carry log-axes as their NATURAL LOG, theta = ln(value),
#       so inference operates on a well-conditioned, ~O(1)-scaled space rather
#       than one mixing 1e-4 with 5e2. The simulator is ALWAYS fed NATURAL units;
#       the inversion value = exp(theta) happens in theta_to_natural() in the
#       parent, right before each worker pack is built. run_args is therefore
#       byte-for-byte unaffected.
#
# These are the SAME act viewed from either side of exp(): a uniform draw in
# theta IS the log-uniform draw in natural units. PARAM_BOUNDS stays in NATURAL
# units throughout; PARAM_BOUNDS_THETA (below) is its image in theta-space and
# is what the SBI prior box (e.g. sbi.utils.BoxUniform) must be defined over.
#
# WHICH AXES ARE LOG — every axis spanning >= 1 decade (log10 hi/lo >= 1.0).
# This applies the stated coverage criterion mechanically rather than by hand.
# Flag an axis LOG iff BOTH bounds are strictly positive AND it spans >= 1
# decade. The positivity guard makes it impossible to log-transform a
# negative-bound axis (mV voltages VT / VA / VR) or a sign-straddling one.
# codes: PRI-LOGAX-01
LOG_PARAMS = {
    int(k) for k in range(N_DIMS)
    if PARAM_BOUNDS[k, 0] > 0.0 and PARAM_BOUNDS[k, 1] > 0.0
    and np.log10(PARAM_BOUNDS[k, 1] / PARAM_BOUNDS[k, 0]) >= 1.0
}

# =============================================================================
# Weibull connectivity-kernel prior  (TOPOLOGY parameters, NOT run_args)
# =============================================================================
# p(d) = p0_conn * exp( -(d / d0_conn)**beta_conn ),  d in micrometres.
#
# These three parameters rebuild the wiring GRAPH (they decide which synapses
# exist), so they belong in the OUTER topology loop alongside conn_prob — NOT in
# the N_DIMS-wide run_args vector, which only retunes *dynamical* coefficients on
# an already-compiled binary. Putting them in PARAM_BOUNDS would (a) break the
# `assert PARAM_BOUNDS.shape == (34, 2)` above and (b) silently mis-map every
# run_args index. They are drawn per topology ONLY when --conn_rule weibull.
#
# NOTE on the prior envelope: this box is TRIMMED to the region that reaches a
# size-invariant in-degree distribution at or below a 1 mm^2 (L=1000 um) culture
# under PERIODIC (minimum-image) boundaries, per the in-degree convergence study
# (indeg_convergence_summary.csv, consecutive framing). Within this box every
# (p0, d0, beta) draw converges by <=750 um (margin under 1 mm^2), with zero
# reference/consecutive framing disagreement and mean_k(1mm^2)/mean_k(asymptote)
# in [0.96, 1.02]. The boundary facts that set the box:
#   * beta < 0.8 does not converge by 1 mm^2 except at d0=20  -> beta_lo = 0.8
#   * d0 > ~60 um needs beta=1.0 (and fails at high p0)       -> d0_hi  = 40 (safe
#     for the FULL p0 range; raise toward 60 only if you also fix beta=1.0)
#   * p0 only scales mean in-degree (~linearly) and is convergence-safe across
#     [0.05, 1.0] inside this (d0, beta) box                  -> p0 kept wide
# CAVEAT (realism vs convergence): physically realistic cortical reach
# (d0 ~ 100-200 um) does NOT converge by 1 mm^2 (d0=150 needs ~1.5 mm, d0=200
# ~3 mm). Training at 1 mm^2 therefore forces SHORT-range kernels. To admit
# longer d0, enlarge the training culture and re-trim against that L.
# ALTERNATIVE box (fix the tail to a pure exponential, gain a little d0 reach):
#   beta in [1.0, 1.0], d0 in [20, 60], p0 in [0.05, 1.0]  (also fully convergent)
# Override any axis at run time with --p0_lo/_hi, --d0_lo/_hi, --beta_lo/_hi.
# Order: (p0_conn, d0_conn [um], beta_conn).
KERNEL_BOUNDS = np.array([
    (0.1, 1.0),     # p0_conn   [dimensionless]  p(0); scales mean in-degree
    (60.0, 300.0),    # d0_conn   [um]             SHORT range (convergence by 1 mm^2)
    (1,  2.0),     # beta_conn [dimensionless]  light tail (1 == plain exponential)
], dtype=np.float64)
KERNEL_NAMES = ['p0_conn', 'd0_conn', 'beta_conn']


def sample_kernel_vector(rng, bounds=None):
    """Draw (p0_conn, d0_conn, beta_conn) uniformly from `bounds`.

    Parameters
    ----------
    rng : np.random.Generator
        The master RNG (so the kernel draw stays on the reproducible stream).
    bounds : (3, 2) ndarray or None
        Per-axis (lo, hi). Defaults to the module-level KERNEL_BOUNDS. Pass an
        overridden copy (see _apply_kernel_overrides) so CLI prior overrides take
        effect WITHOUT mutating the module constant.
    """
    # codes: PRI-KERDRW-01
    b = KERNEL_BOUNDS if bounds is None else bounds
    return rng.uniform(b[:, 0], b[:, 1])


def _apply_kernel_overrides(args):
    """Return a COPY of KERNEL_BOUNDS with any provided per-axis CLI overrides
    (--p0_lo/_hi, --d0_lo/_hi, --beta_lo/_hi) applied. The module constant is
    left untouched so this stays pure and testable.

    Raises ValueError (SPEC Block 33, D-060) for an edge that is not finite,
    for an edge of p0_conn outside [0, 1], and for a low edge above its high
    edge."""
    # codes: PRI-KERBOX-02
    b = KERNEL_BOUNDS.copy()
    for row, (lo_attr, hi_attr) in enumerate(
            [('p0_lo', 'p0_hi'), ('d0_lo', 'd0_hi'), ('beta_lo', 'beta_hi')]):
        lo = getattr(args, lo_attr, None)
        hi = getattr(args, hi_attr, None)
        if lo is not None:
            b[row, 0] = lo
        if hi is not None:
            b[row, 1] = hi
        for edge, value in (('lo', b[row, 0]), ('hi', b[row, 1])):
            if not np.isfinite(value):
                raise ValueError(
                    f"kernel prior row {row} ({KERNEL_NAMES[row]}): "
                    f"{edge}={value} is not finite"
                )
        if row == 0:
            for edge, value in (('lo', b[row, 0]), ('hi', b[row, 1])):
                if not 0.0 <= value <= 1.0:
                    raise ValueError(
                        f"kernel prior row {row} ({KERNEL_NAMES[row]}): "
                        f"{edge}={value} is outside [0, 1]"
                    )
        if b[row, 0] > b[row, 1]:
            raise ValueError(
                f"kernel prior row {row} ({KERNEL_NAMES[row]}): "
                f"lo={b[row, 0]} > hi={b[row, 1]}"
            )
    return b

# ── Optional overrides (uncomment to apply) ──────────────────────────────────
# • If your pathology is strictly hyperexcitable (E/I imbalance toward
#   excitation), you may prefer LINEAR g_ampa/g_nmda so the sweep weights toward
#   strong conductances rather than splitting coverage with the hypofunction
#   tail (these two span ~2.2 decades and are log under the rule above):
# LOG_PARAMS -= {PARAM_NAMES.index('g_ampa'), PARAM_NAMES.index('g_nmda')}
#
# • Bounded probabilities / fractions: flat-in-VALUE (linear) is at least as
#   defensible a prior as flat-in-log. Under the >=1.0 rule, U_0_sr / U_max /
#   alpha_syn (all 0.1–1.0, exactly one decade) are LOG while U_A (0.1–0.9,
#   0.95 decade) is LINEAR — an asymmetry you may want to remove. Uncomment to
#   force all bounded fractions linear for consistency:
# LOG_PARAMS -= {PARAM_NAMES.index(_n) for _n in ('U_0_sr', 'U_max', 'alpha_syn')}

# Safety: the log transform requires a strictly positive lower bound.
# codes: PRI-LOGAX-01
for _k in LOG_PARAMS:
    assert PARAM_BOUNDS[_k, 0] > 0.0, (
        f"LOG_PARAMS axis {_k} ({PARAM_NAMES[_k]}) has non-positive lower bound "
        f"{PARAM_BOUNDS[_k, 0]}; cannot log-transform.")

# The base of the log is a free choice (it only rescales the theta axis); we use
# NATURAL LOG, matching the sbi-package convention. Recorded in the manifest as
# 'log_transform': 'natural_log' so inference-time inversion is unambiguous.
# codes: PRI-THBOX-01
LOG_BASE = 'natural'


# codes: PRI-THBOX-01
def _compute_param_bounds_theta() -> np.ndarray:
    """PARAM_BOUNDS mapped into the theta (inference) coordinate: natural-log
    bounds on log-axes, natural-unit bounds on linear axes. Computed once at
    import (cheap, deterministic, re-derived identically in spawned workers)."""
    b = PARAM_BOUNDS.astype(np.float64).copy()
    for k in LOG_PARAMS:
        b[k, 0] = np.log(PARAM_BOUNDS[k, 0])
        b[k, 1] = np.log(PARAM_BOUNDS[k, 1])
    return b


# theta-space bounds: this is the box the SBI prior is defined over.
# codes: PRI-THBOX-01
PARAM_BOUNDS_THETA = _compute_param_bounds_theta()


# codes: PRI-TONAT-01
def theta_to_natural(theta: np.ndarray) -> np.ndarray:
    """Invert the theta parametrisation to NATURAL units for the simulator:
    value = exp(theta) on log-axes, identity on linear axes. run_args is built
    from the returned vector, so the simulator never sees log coordinates."""
    nat = np.asarray(theta, dtype=np.float64).copy()
    for k in LOG_PARAMS:
        nat[k] = np.exp(nat[k])
    return nat


# codes: PRI-TOTHET-01
def natural_to_theta(nat: np.ndarray) -> np.ndarray:
    """Inverse of theta_to_natural: theta = ln(value) on log-axes, identity on
    linear axes. Used to freeze inactive sweep-group axes at NOMINAL_PARAMS in a
    coordinate consistent with the stored theta SBI label."""
    th = np.asarray(nat, dtype=np.float64).copy()
    for k in LOG_PARAMS:
        th[k] = np.log(th[k])
    return th


# codes: PRI-DRAW-01
def sample_theta(rng: np.random.Generator) -> np.ndarray:
    """Draw a single 30-D vector in theta (inference) coordinates: uniform in
    NATURAL LOG on log-axes (ln(lo)..ln(hi)), uniform linear on the rest. A
    uniform draw here is exactly the intended log-uniform prior on the natural
    parameter. STORE THIS VECTOR as the SBI training label; feed
    theta_to_natural(theta) to the simulator."""
    return rng.uniform(PARAM_BOUNDS_THETA[:, 0], PARAM_BOUNDS_THETA[:, 1])


def sample_param_vector(rng: np.random.Generator) -> np.ndarray:
    """DEPRECATED backward-compat shim. Returns a NATURAL-unit draw, equal in
    distribution to the legacy sampler (log-uniform is base-independent). New
    code should use sample_theta() + theta_to_natural() so the theta label can
    be stored alongside the natural-unit vector."""
    return theta_to_natural(sample_theta(rng))


# Import-time correctness guard: the theta<->natural inversion must reproduce
# PARAM_BOUNDS exactly at both bound edges (catches any base/exp mismatch).
# codes: PRI-TONAT-01
assert np.allclose(theta_to_natural(PARAM_BOUNDS_THETA[:, 0]), PARAM_BOUNDS[:, 0]) \
   and np.allclose(theta_to_natural(PARAM_BOUNDS_THETA[:, 1]), PARAM_BOUNDS[:, 1]), \
    "theta<->natural inversion is inconsistent with PARAM_BOUNDS"


# =============================================================================
# Atomic JSON write (used for manifest + per-iter sidecars)
# =============================================================================

def _atomic_write_json(path, data) -> None:
    """
    Write JSON atomically: data goes to <path>.tmp, then os.replace makes the
    swap atomic so a SIGKILL mid-write can never leave a partial file.
    """
    tmp = str(path) + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(data, f, indent=2, default=str)
    os.replace(tmp, str(path))


def _append_failure_jsonl(topo_dir, record: dict) -> None:
    """
    Atomic-append a single failure record to <topo_dir>/_failures.jsonl.

    JSONL is used (not a per-iter JSON) so concurrent appends from workers
    within the same topology can interleave safely: POSIX guarantees that
    write() calls smaller than PIPE_BUF (≥4096 bytes) on a file opened in
    O_APPEND mode are atomic with respect to each other.  A failure record
    stays well under that limit.

    No iter_<NN>.npz / iter_<NN>.json is ever written for a discarded run,
    so the main dataset only ever contains clean simulations.
    """
    path = os.path.join(topo_dir, '_failures.jsonl')
    line = json.dumps(record, default=str) + '\n'
    if len(line.encode('utf-8')) >= 4000:
        # Truncate fields that are likely the culprits (error_msg, traceback)
        # to keep the line atomically writable.
        for k in ('traceback', 'error_msg'):
            if k in record and isinstance(record[k], str):
                record[k] = record[k][:1500] + '...[truncated]'
        line = json.dumps(record, default=str) + '\n'
    with open(path, 'a') as f:
        f.write(line)


# =============================================================================
# SPEC Block 29: one campaign folder, one astrocyte model
# =============================================================================

# codes: KEEP-MIXAST-01
def _job_astro_model(job_args):
    """The astrocyte model of a task from its job_args.json (a dict): None for a
    task without astrocytes (mode other than Full), else (calcium set, flux).
    A Full-mode task without the two keys ran before they existed: ('AM', 'on')."""
    if job_args.get('mode') != 'Full':
        return None
    return (job_args.get('astro_set', 'AM'), job_args.get('astro_exo_flux', 'on'))


# codes: KEEP-MIXAST-01
def refuse_mixed_astro_models(out_dir, mode, astro_set, astro_exo_flux):
    """Stop (SystemExit) when this Full-mode task would write into a campaign
    folder that holds Full-mode tasks of another astrocyte model.

    Looked at: this task's own job_args.json, if a former run left one, and
    those of its sibling tasks <campaign>/sweep_*_task*/ (the launchers'
    naming). Only for an out_dir that has that naming itself; a task under
    Neuronal has no astrocytes and is not checked. Returns the number of
    job_args.json files read."""
    root = Path(out_dir).resolve()
    if mode != 'Full' or not (root.name.startswith('sweep_') and '_task' in root.name):
        return 0
    mine, n = (astro_set, astro_exo_flux), 0
    for ja in sorted(root.parent.glob('sweep_*_task*/job_args.json')):
        try:
            other = _job_astro_model(json.loads(ja.read_text()))
        except Exception:
            continue
        n += 1
        if other is not None and other != mine:
            raise SystemExit(
                f'ERROR: {root.parent} holds runs of another astrocyte model: {ja.parent.name} has calcium set '
                f'{other[0]}, exogenous IP3 flux {other[1]}; this task has {mine[0]}, {mine[1]}. Runs of two '
                f'models are not pooled (SPEC Block 29): give the new campaign its own CAMPAIGN_TAG.')
    return n


# =============================================================================
# Manifest (re)builder — walks the output tree and aggregates per-iter JSONs
# =============================================================================

def rebuild_manifest(out_dir) -> dict:
    """
    Walk <out_dir>/topo_*/iter_*.json and write a fresh manifest.json that
    bijectively indexes every completed simulation in the job.

    Safe to call at any time: it's a pure function of what's on disk, so a
    walltime kill never leaves the manifest stale beyond the most-recent
    topology that didn't complete.
    """
    # codes: REC-MANIF-01
    root = Path(out_dir)
    topo_dirs = sorted([p for p in root.glob('topo_*') if p.is_dir()])

    topologies = []
    n_total_runs = 0
    n_total_failures = 0
    for td in topo_dirs:
        topo_meta_path = td / 'topology_meta.json'
        topo_meta = {}
        if topo_meta_path.exists():
            try:
                topo_meta = json.loads(topo_meta_path.read_text())
            except Exception as e:
                topo_meta = {'_topology_meta_error': str(e)}

        iter_jsons = sorted(td.glob('iter_*.json'))
        iters = []
        for j in iter_jsons:
            try:
                iters.append(json.loads(j.read_text()))
            except Exception as e:
                iters.append({'_error': str(e), '_path': str(j)})

        # Aggregate discarded-simulation records (one JSON per line) ---------
        fail_path = td / '_failures.jsonl'
        failures = []
        if fail_path.exists():
            try:
                with open(fail_path) as fh:
                    for line in fh:
                        line = line.strip()
                        if not line:
                            continue
                        try:
                            failures.append(json.loads(line))
                        except Exception as e:
                            failures.append({'_parse_error': str(e),
                                             '_raw': line[:200]})
            except Exception as e:
                failures = [{'_failures_jsonl_error': str(e)}]

        topologies.append({
            **topo_meta,
            'topo_dir':                 str(td.relative_to(root)),
            'n_iterations_completed':   len(iters),
            'n_iterations_discarded':   len(failures),
            'iterations':               iters,
            'discarded_iterations':     failures,
        })
        n_total_runs     += len(iters)
        n_total_failures += len(failures)

    # Surface sweep-group provenance (which axes varied) from job_args.json.
    # codes: REC-MANIF-01
    sweep_group      = 'all'
    active_indices   = list(range(N_DIMS))
    axis_declaration = None
    _ja = root / 'job_args.json'
    # codes: KEEP-OLDMAN-01 REC-MANIF-01
    if _ja.exists():
        try:
            _jd = json.loads(_ja.read_text())
        except Exception:
            _jd = {}
        # SPEC Block 29: the version, the boxes and the groups written below are
        # those of THIS code. A Full-mode task without the astrocyte-model keys
        # ran with the former registry (O_N on [1e-4, 1], I_bias free): its
        # manifest is rebuilt only by the code that ran it.
        if _jd.get('mode') == 'Full' and 'astro_set' not in _jd:
            raise SystemExit(
                f'ERROR: {root} is a Full-mode task of before 2026-12-22 (no astro_set in its job_args.json): '
                f'this code would stamp its manifest with today\'s astrocyte model and O_N box. Its manifest.json '
                f'is left as it is; rebuild it only with the pipeline copy that ran it (SPEC Block 29).')
        try:
            sweep_group    = _jd.get('_sweep_group', sweep_group)
            active_indices   = _jd.get('_active_indices', active_indices)
            axis_declaration = _jd.get('_axis_declaration', axis_declaration)
        except Exception:
            pass

    manifest = {
        'manifest_version':                 7,        # v1=14-D HH; v2=30-D HH; v3=34-D CAdEx;
                                                      # v4=+axis_declaration, rule-dependent conn keys
                                                      # v5=37-D (+O_N), +stoa contact gate axis
                                                      # v6=38-D (+g_sic), the SIC and driven astro ICs
                                                      # v7=the astrocyte model recorded (Block 29); FM,
                                                      #    no exogenous flux and I_bias in no group
        'n_dims':                           int(N_DIMS),
        'updated_at':                       time.strftime('%Y-%m-%dT%H:%M:%S'),
        'job_id':                           os.environ.get('PBS_JOBID', ''),
        'host':                             os.environ.get('HOSTNAME', ''),
        'n_topologies_completed_or_partial': len(topo_dirs),
        'n_total_runs':                     n_total_runs,
        'n_total_failures_discarded':       n_total_failures,
        'param_names':                      PARAM_NAMES,
        'param_units':                      PARAM_UNITS,
        'param_bounds':                     PARAM_BOUNDS.tolist(),
        'sweep_group':                      sweep_group,
        'active_indices':                   sorted(int(i) for i in active_indices),
        'active_param_names':               [PARAM_NAMES[i] for i in sorted(active_indices)],
        # Authoritative swept/consumed/fixed/inert statement for this run. Read
        # THIS rather than inferring the label axis set from column variance:
        # a causally inert axis varies perfectly well and a variance scan
        # cannot distinguish it from an informative one.
        'axis_declaration':                 axis_declaration,
        # ── theta (inference) coordinate: SBI prior box + provenance ──────────
        # Build the prior over THESE bounds (BoxUniform(low=col0, high=col1)),
        # train on the per-iter 'theta' arrays, and map posterior samples back
        # with value = exp(theta) on log_param_indices. 'params' stays natural.
        'param_bounds_theta':               PARAM_BOUNDS_THETA.tolist(),
        'log_transform':                    LOG_BASE,   # 'natural' -> ln / exp
        'log_params':                       sorted(PARAM_NAMES[k] for k in LOG_PARAMS),
        'log_param_indices':                sorted(int(k) for k in LOG_PARAMS),
        'theta_storage_keys':               {'npz': 'theta', 'json': 'theta'},
        'topologies':                       topologies,
    }
    _atomic_write_json(root / 'manifest.json', manifest)
    return manifest


# =============================================================================
# Worker entry point
# (Imports Brian2 inside the function so the parent process never touches it,
#  and so multiprocessing-spawn imports are clean.)
# =============================================================================

def _worker_entry(pack: dict) -> list:
    """
    Run one worker's chunk of parameter vectors against a single topology.

    Pack keys
    ---------
    worker_id        : int   — used for the unique cpp_standalone scratch dir
    topo             : dict  — output of HPC_single_run.build_topology
    topo_idx         : int
    topo_dir         : str   — output directory for this topology
    conn_prob        : float — the outer-loop's conn_prob_k
    conn_rule        : str   — 'flat' | 'weibull' (provenance for the saved
                       outputs; the topology is already built, so this is
                       recorded, not re-applied)
    conn_periodic    : bool  — weibull minimum-image flag (provenance)
    p0_conn,d0_conn,beta_conn : float — the weibull kernel params for this
                       topology (NaN under the flat rule); recorded per sim
    stoa_gate_p      : float -- this topology's astrocyte contact-gate keep
                       probability (provenance only: the topology arrays are
                       already gated; recorded per sim, ABSENT under Neuronal)
    params_list      : (k, 30) ndarray — NATURAL units; built into run_args
    theta_list       : (k, 30) ndarray — inference coords (ln on log-axes);
                       stored verbatim as the SBI label, never used in run_args
    iter_indices     : list[int]   — local iter indices for the saved filenames
    seed_runs        : list[int]   — one fresh seed_run per parameter vector,
                       in [0, 2**31 - 1); applied inside the binary and read
                       back after each run (SPEC Block 11)
    topo_seed_base   : int   -- the topology's seed root; with cli['seed_device']
                       it gives the network-level seeds (derive_network_seeds)
    cli              : dict — flattened CLI args needed by the worker
    scratch_root     : str  — root for per-worker cpp_standalone build dirs

    Returns
    -------
    list of dicts (one per parameter vector) with summary stats.
    """
    worker_id     = pack['worker_id']
    topo          = pack['topo']
    topo_idx      = pack['topo_idx']
    topo_dir      = pack['topo_dir']
    conn_prob     = pack['conn_prob']
    conn_rule     = pack['conn_rule']
    conn_periodic = pack['conn_periodic']
    p0_conn       = pack['p0_conn']
    d0_conn       = pack['d0_conn']
    beta_conn     = pack['beta_conn']
    stoa_gate_p   = pack.get('stoa_gate_p', 1.0)   # provenance; topology already gated
    params_list   = pack['params_list']
    theta_list    = pack['theta_list']
    iter_indices  = pack['iter_indices']
    seed_runs     = pack['seed_runs']
    cli           = pack['cli']
    scratch_root  = pack['scratch_root']
    # SPEC Block 11: no silent default -- a pack without its topology's seed root
    # is refused, and every run seed is checked before anything is built.
    # codes: RNG-NET-01
    if 'topo_seed_base' not in pack:
        raise KeyError("pack has no 'topo_seed_base': the network-level seeds "
                       "cannot be derived (SPEC Block 11)")
    topo_seed_base = int(pack['topo_seed_base'])
    net_seeds      = derive_network_seeds(cli['seed_device'], topo_seed_base)
    # codes: RNG-RUN-01
    seed_runs      = [validate_run_seed(s) for s in seed_runs]
    if len(seed_runs) != len(params_list):
        raise ValueError('pack has %d seed_runs for %d parameter vectors'
                         % (len(seed_runs), len(params_list)))
    # SPEC Block 29: the astrocyte model of this sweep (calcium set, exogenous flux)
    # codes: SWP-ASTMOD-01
    astro_set      = cli.get('astro_set', ASTRO_SET_DEFAULT)
    astro_exo_flux = cli.get('astro_exo_flux', ASTRO_EXO_FLUX_DEFAULT)
    astro_kw       = astro_model_kwargs(astro_set, astro_exo_flux)

    # ── Brian2 device init (per the exact pattern requested) ─────────────────
    worker_scratch = os.path.join(scratch_root, f'worker_{worker_id:03d}')
    os.makedirs(worker_scratch, exist_ok=True)

    from brian2 import (set_device, get_device, devices, start_scope,
                        defaultclock, Network, SpikeMonitor, NeuronGroup,
                        second, ms, mV, nS, pA, pF, mmole, umole, msiemens, cm, um,
                        BrianLogger, Function, DEFAULT_FUNCTIONS)

    # codes: SWP-DEVICE-01
    set_device('cpp_standalone', build_on_run=False, directory=worker_scratch)
    device = get_device()
    device.reinit()
    device.activate(build_on_run=False)

    BrianLogger.suppress_hierarchy('brian2.devices')
    BrianLogger.suppress_hierarchy('brian2.parsing')

    # codes: SWP-DEVICE-01
    start_scope()
    # Network-level draws (V(0), bias_unit) from this topology's build seed
    # (SPEC Block 11): the same in every run on this topology, different
    # between topologies. The run-level draws follow seed_run (below).
    # codes: RNG-NET-01
    devices.device.seed(net_seeds['seed_build'])
    # codes: SWP-DT-01
    defaultclock.dt = 0.05 * ms

    # ── Library import (inside worker so spawn re-imports cleanly) ──────────
    lib_dir = cli['lib_dir'] or os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, lib_dir)
    from ASD_fun_BD_cpp import (Neuronal_Network, Astrocyte_Group,
                                Gliotransmission, Synapse_to_astro,
                                Astro_to_Syn,
                                Astro_to_Neuron_SIC, SIC_SCHEME,   # Block 12
                                astro_driven_ics, astro_ic_phases,  # Block 13
                                ASTRO_IC_SCHEME, ASTRO_IC_PARAMS,
                                ASYNC_RECEPTOR_SCHEME)              # Blocks 26, 27

    # ── Binomial_fun (BINV: inverse-transform sampling) ─────────────────────
    # Draws k ~ Binomial(n, p) by inverting the Binomial CDF with a SINGLE
    # uniform draw, walking the pmf recurrence
    #     pmf_{k+1} = pmf_k * (n - k)/(k + 1) * p/(1 - p),  pmf_0 = (1 - p)^n
    # and returning the first k whose accumulated cdf exceeds U ~ Uniform(0, 1).
    #
    # Replaces the former Bernoulli-sum loop (n rand() draws per call).
    # Validated statistically equivalent on cpp_standalone across the nominal
    # (n, p) grid and in the async-release network (KS p >= 0.3 on C_async(T)
    # and int Y_S dt). Consumes exactly ONE rand() per call regardless of n.
    # q^n built with a loop of n <= floor(1/x0) products (5 at x0 = 0.2, 100 at
    # x0 = 0.01), no <cmath>/pow needed. At small x0 n is almost never 0, so the
    # sampler draws for every synapse at almost every step and makes the run
    # longer; one pow call costs about as much as the loop, so the code is
    # deliberately left as it is (specs/SPEC.md Block 27; D-032, D-033).
    # codes: SWP-BINOM-01
    def _binom_py(n, p, _vectorisation_idx):
        n = int(n)
        if n <= 0 or p <= 0.0:
            return 0
        if p >= 1.0:
            return n
        q = 1.0 - p
        r = p / q
        pmf = q ** n
        cdf = pmf
        U = np.random.rand()
        k = 0
        while U > cdf and k < n:
            k += 1
            pmf *= ((n - k + 1) / k) * r
            cdf += pmf
        return k

    # codes: SWP-BINOM-01
    Binomial_fun = Function(
        _binom_py, arg_units=[1, 1], return_unit=1,
        stateless=False, auto_vectorise=True,
    )
    Binomial_fun.implementations.add_implementation(
        'cython',
        '''
cdef double Binomial_fun(int n, double p, _vectorisation_idx):
    cdef double q, r, pmf, cdf, U
    cdef int k, i
    if n <= 0 or p <= 0.0:
        return 0.0
    if p >= 1.0:
        return <double>n
    q = 1.0 - p
    r = p / q
    pmf = 1.0
    for i in range(n):
        pmf = pmf * q
    cdf = pmf
    U = rand(_vectorisation_idx)
    k = 0
    while U > cdf and k < n:
        k = k + 1
        pmf = pmf * (<double>(n - k + 1) / <double>k) * r
        cdf = cdf + pmf
    return <double>k
''',
        dependencies={'rand': DEFAULT_FUNCTIONS['rand']},
    )
    Binomial_fun.implementations.add_implementation(
        'cpp',
        '''
double Binomial_fun(int n, double p, int _vectorisation_idx) {
    if (n <= 0 || p <= 0.0) return 0.0;
    if (p >= 1.0) return (double)n;
    double q = 1.0 - p;
    double r = p / q;
    double pmf = 1.0;
    for (int i = 0; i < n; ++i) pmf *= q;       // q^n, n small
    double cdf = pmf;
    double U = rand(_vectorisation_idx);         // exactly ONE draw
    int k = 0;
    while (U > cdf && k < n) {
        k += 1;
        pmf *= ((double)(n - k + 1) / (double)k) * r;
        cdf += pmf;
    }
    return (double)k;
}
''',
        dependencies={'rand': DEFAULT_FUNCTIONS['rand']},
    )

    # codes: SWP-RUN-01
    simtime = cli['simtime'] * second
    # codes: SWP-POS-01
    syn_positions = np.column_stack([topo['S_x_syn'], topo['S_y_syn']])

    # ── Build groups ────────────────────────────────────────────────────────
    # codes: SWP-NEUR-01
    N, S = Neuronal_Network(
        cli['Nn'],
        Syn_pdist=None,
        ics=False,
        Simulated_network=cli['mode'],
        Decay_type='Double_exp',
        synapse_type='facilitating',
        conn_prob_=conn_prob,                       # flat: this topology's draw;
                                                    # weibull: library default,
                                                    # never read (dead branch)
        seed_neu=net_seeds['seed_ic_neuron'],     # Block 11 (positions are
        seed_syn=net_seeds['seed_ic_synapse'],    # overridden below)
        connections=[topo['S_i'], topo['S_j']],
        Binomial_fun=Binomial_fun,
        syn_positions=syn_positions,
    )
    # codes: SWP-BIAS-01
    N.bias_unit = '(rand() - 0.5)'   # FROZEN per-neuron unit pattern; I_inj scale set via run_args
    # codes: SWP-POS-01
    N.x = topo['N_pos'][:, 0] * um
    N.y = topo['N_pos'][:, 1] * um

    # codes: SWP-NET-01
    SpikesN = SpikeMonitor(N, name='Spike_monitor_N')
    net = Network()

    # codes: SWP-ASTMOD-01 SWP-ATOS-01 SWP-GLIO-01 SWP-LINKED-01 SWP-NET-01
    # codes: SWP-POS-01 SWP-SIC-01 SWP-STOA-01
    if cli['mode'] == 'Full':
        Astro, GJ = Astrocyte_Group(
            cli['Na'], 'Full',
            seed_astro=net_seeds['seed_ic_astro'],   # IC jitter, Block 11
            ics='steady',
            connections=[topo['GJ_i'], topo['GJ_j']],
            **astro_kw,                              # calcium set, exogenous flux: Block 29
        )
        Astro.x_astro = topo['A_pos'][:, 0] * um
        Astro.y_astro = topo['A_pos'][:, 1] * um

        GT = Gliotransmission(cli['Na'], Astro,
                              ics='jitter', seed_astro=net_seeds['seed_ic_astro'])

        StoA, Connections_list = Synapse_to_astro(
            S, Astro,
            connections=[topo['StoA_i'], topo['StoA_j']],
        )
        AtoS = Astro_to_Syn(GT, S, connections=Connections_list)

        # Slow inward current, always on in Full mode (SPEC Block 12); raises
        # if the neuron group was built without r_sic_tot.
        SIC = Astro_to_Neuron_SIC(GT, N, connections=[topo['SIC_i'], topo['SIC_j']])
        n_sic_pairs = int(len(topo['SIC_i']))   # from the pair list, not len(SIC) (standalone)

        # SPEC Block 13: which astrocytes have a synapse link (after the gate),
        # and the network-level phase of each on a driven limit cycle
        # (seed_ic_astro; used only where the driven state is a cycle)
        astro_linked = np.zeros(int(cli['Na']), dtype=bool)
        astro_linked[np.unique(np.asarray(topo['StoA_j'], dtype=np.int64))] = True
        astro_phases = astro_ic_phases(int(cli['Na']), net_seeds['seed_ic_astro'])

        SpikesA = SpikeMonitor(Astro, name='Spike_monitor_A')
        net.add([N, S, Astro, GJ, GT, StoA, AtoS, SIC, SpikesN, SpikesA])
    else:
        SpikesA = None
        n_sic_pairs = 0
        net.add([N, S, SpikesN])

    # -- Run seed (SPEC Block 11) --------------------------------------------
    # After the last initial value, before net.run(): every device.run() below
    # reseeds Brian2's generators from run_args[Run_seed_holder.run_seed] inside
    # main(), and the binary writes back the seed it applied. (device.seed()
    # cannot do this: it only edits main() for the next build.)
    # codes: RNG-INST-01
    SeedHolder = install_run_seed(device, NeuronGroup)
    net.add(SeedHolder)

    # ── Compile ONCE ────────────────────────────────────────────────────────
    t0_compile = time.time()
    # codes: SWP-DEVICE-01
    net.run(simtime)
    device.build(run=False, directory=None)
    t_compile = time.time() - t0_compile

    # Every run below gets its own seed_run (draws made during the run) on top
    # of this topology's frozen network-level draws: 'fresh' noise per run.
    noise_mode = 'fresh'
    print(f'[worker {worker_id:03d}] topo_{topo_idx:05d}: build seed '
          f"{net_seeds['seed_build']} (topo_seed_base {topo_seed_base}); "
          f'{len(seed_runs)} run seeds, each applied in the binary and read back '
          f'(SPEC Block 11)', flush=True)

    # ── Inner loop: device.run() once per parameter vector ──────────────────
    # Each iteration is wrapped in try/except.  A run that crashes the
    # cpp_standalone binary, raises a Brian2 exception, or yields non-finite
    # spike times is DISCARDED: no iter_<NN>.npz and no iter_<NN>.json are
    # written.  Only a one-line record goes to <topo_dir>/_failures.jsonl
    # so the corner of parameter space that triggered the pathology is still
    # recoverable post-hoc, without polluting the main dataset.
    summaries = []
    # codes: KEEP-ABORT-01
    n_consecutive_failures = 0
    # codes: KEEP-ABORT-01
    MAX_CONSECUTIVE_FAILURES = 5    # bail out if the binary appears broken

    # codes: KEEP-ABORT-01 KEEP-DISC-01 KEEP-NONFIN-01 KEEP-SEED-01 REC-NPZ-01
    # codes: REC-SIDE-01 RNG-APPLY-01 STA-ACTIVE-01 STA-ASTRO-01 STA-ISICV-01
    # codes: STA-NRATE-01 STA-NSPK-01 STA-RATE-01 STA-RATECV-01 STA-SPIKES-01
    # codes: SWP-ARGAST-01 SWP-ARGEXO-01 SWP-ARGNEU-01 SWP-ASTIC-01 SWP-RUN-01
    for params, theta, iter_idx, seed_run in zip(
            params_list, theta_list, iter_indices, seed_runs):
        params = np.asarray(params, dtype=np.float64)   # NATURAL units (run_args)
        theta  = np.asarray(theta,  dtype=np.float64)   # inference label (stored)

        run_args = {
            # ---- Synapse group (present in both Neuronal and Full) ----
            net['Synapse'].U_0_ar:     params[5],
            net['Synapse'].Umax:       params[6] / ms,
            net['Synapse'].U_0_sr:     params[7],
            net['Synapse'].Omega_f_sr: params[8] / second,
            net['Synapse'].Omega_f_ar: params[9] / second,
            net['Synapse'].Omega_d:    params[10] / second,
            net['Synapse'].alpha_syn:  params[11],
            net['Synapse'].EC50_ampa:  params[2] * mmole,   # was Xi_ampa: params/mmole
            net['Synapse'].EC50_nmda:  params[3] * mmole,   # was Xi_nmda: params/mmole
            net['Synapse'].x0:         params[17],
            net['Synapse'].O_G:        params[18] / umole / second,
            net['Synapse'].Omega_G:    params[19] / second,
            # ---- Neuron group: CAdEx intrinsic axes (present in both modes) ----
            net['Neuron'].sigma:       params[0]  * mV,
            net['Neuron'].gbarA:       params[1]  * nS,
            net['Neuron'].tauA:        params[4]  * ms,
            net['Neuron'].DeltaT:      params[12] * mV,
            net['Neuron'].VT:          params[13] * mV,
            net['Neuron'].delta_gA:    params[16] * nS,
            net['Neuron'].gl:          params[30] * nS,
            net['Neuron'].VA:          params[31] * mV,
            net['Neuron'].DeltaA:      params[32] * mV,
            net['Neuron'].VR:          params[33] * mV,
            net['Neuron'].g_ampa:      params[14] * nS,
            net['Neuron'].g_nmda:      params[15] * nS,
            net['Neuron'].I_inj:       params[34] * pA,   # swept per-neuron bias SCALE
            net['Neuron'].Cm:          params[35] * pF,   # SWEPT membrane capacitance (tau_m axis)
        }

        # Astrocyte + gliotransmission axes: only in Full mode (groups absent in
        # Neuronal mode; targeting them would KeyError).
        if cli['mode'] == 'Full':
            run_args.update({
                net['Astrocyte'].O_beta:      params[20] * umole / second,
                net['Astrocyte'].O_3K:        params[21] * umole / second,
                net['Astrocyte'].Omega_5P:    params[22] / second,
                net['Astrocyte'].F:           params[24] * umole / second,
                net['Astrocyte'].I_Theta:     params[25] * umole,
                net['Astrocyte'].omega_I:     params[26] * umole,
                net['Gliot_release'].C_Theta: params[27] * umole,
                net['Gliot_release'].U_A:     params[28],
                net['Gliot_release'].G_T:     params[29] * mmole,
                net['Astrocyte'].O_N:         params[36] / umole / second,
                net['Neuron'].g_sic:          params[37] * nS,   # SIC, SPEC Block 12
            })
            if astro_kw['exo_flux']:     # SPEC Block 29: axis 23, read only with the flux on
                run_args[net['Astrocyte'].I_bias] = params[23] * umole

        # ──────────────────────────────────────────────────────────────────
        # Per-parameter try/except: a crash here MUST NOT abort the rest of
        # the worker's chunk, and MUST NOT write any iter_*.npz/iter_*.json.
        # ──────────────────────────────────────────────────────────────────
        # SPEC Block 11: this run's seed travels in run_args; the binary reseeds
        # every generator with it just before the network runs and writes back
        # the value it applied, checked right after the run.
        run_args[net[RUN_SEED_HOLDER].run_seed] = int(seed_run)

        try:
            if cli['mode'] == 'Full':
                # SPEC Block 13: every astrocyte starts from the driven state
                # for this run's parameters (no synchronous onset release); a
                # failure here discards the run like any other.
                _a_par = {n: float(params[PARAM_NAMES.index(n)]) for n in ASTRO_IC_PARAMS}
                _ics, _ = astro_driven_ics(_a_par, astro_linked, astro_phases, **astro_kw)
                run_args.update({
                    net['Astrocyte'].Gamma_A: _ics['Gamma_A'],
                    net['Astrocyte'].I:       _ics['I'] * umole,
                    net['Astrocyte'].C:       _ics['C'] * umole,
                    net['Astrocyte'].h:       _ics['h'],
                })
            t0_run = time.time()
            device.run(run_args=run_args)
            check_run_seed(net, seed_run)     # raises SeedNotAppliedError
            t_run = time.time() - t0_run

            # Harvest --------------------------------------------------------
            spk_N_t = np.asarray(net['Spike_monitor_N'].t / second, dtype=np.float32)
            spk_N_i = np.asarray(net['Spike_monitor_N'].i,          dtype=np.int32)
            if SpikesA is not None:
                spk_A_t = np.asarray(net['Spike_monitor_A'].t / second, dtype=np.float32)
                spk_A_i = np.asarray(net['Spike_monitor_A'].i,          dtype=np.int32)
            else:
                spk_A_t = np.array([], dtype=np.float32)
                spk_A_i = np.array([], dtype=np.int32)

            # Numerical-pathology check: NaN or +/-Inf in spike TIMES is the
            # signature of overflow/underflow in the integrator.  A finite
            # but huge spike count is NOT discarded — that's a legitimate
            # (if extreme) physiological regime; only non-finite is.
            if len(spk_N_t) and not np.isfinite(spk_N_t).all():
                bad = int((~np.isfinite(spk_N_t)).sum())
                raise FloatingPointError(
                    f'spk_N_t has {bad} non-finite entries (overflow/underflow)'
                )
            if len(spk_A_t) and not np.isfinite(spk_A_t).all():
                bad = int((~np.isfinite(spk_A_t)).sum())
                raise FloatingPointError(
                    f'spk_A_t has {bad} non-finite entries (overflow/underflow)'
                )

        except Exception as e:
            # ───── Discard: do NOT write iter_*.npz or iter_*.json ─────────
            n_consecutive_failures += 1
            fail_record = {
                'topo_idx':    int(topo_idx),
                'iter_idx':    int(iter_idx),
                'worker_id':   int(worker_id),
                'conn_rule':   conn_rule,
                'conn_periodic': bool(conn_periodic),
                **conn_record_keys(conn_rule, conn_prob,
                                   p0_conn, d0_conn, beta_conn),
                **stoa_gate_record_keys(cli['mode'], stoa_gate_p),
                **astro_model_record_keys(cli['mode'], astro_set, astro_exo_flux),
                'params':      params.tolist(),
                'theta':       theta.tolist(),
                'param_names': PARAM_NAMES,
                'seed_run':    int(seed_run),
                'error_type':  type(e).__name__,
                'error_msg':   str(e)[:500],
                'traceback':   traceback.format_exc(),
                'timestamp':   time.strftime('%Y-%m-%dT%H:%M:%S'),
            }
            try:
                _append_failure_jsonl(topo_dir, fail_record)
            except Exception:
                pass    # never let the failure-log itself become a failure

            summaries.append({
                'ok':         False,
                'discarded':  True,
                'worker_id':  worker_id,
                'topo_idx':   topo_idx,
                'iter_idx':   iter_idx,
                'error_type': type(e).__name__,
                'error_msg':  str(e)[:200],
            })

            # SPEC Block 11: a seed the binary did not apply is a defect of the
            # build, not of this parameter vector, so every later run of this
            # binary would be wrong too: stop the chunk and flag it; the parent
            # stops the sweep.
            if isinstance(e, SeedNotAppliedError):
                summaries.append({
                    'ok':           False,
                    'seed_failure': True,
                    'worker_id':    worker_id,
                    'topo_idx':     topo_idx,
                    'iter_indices': [int(iter_idx)],
                    'error':        'SeedNotAppliedError: ' + str(e)[:300],
                })
                return [{'t_compile_s': float(t_compile),
                         'worker_id': worker_id,
                         'topo_idx':  topo_idx,
                         'n_runs_completed': sum(
                             1 for s in summaries if s.get('ok')),
                         'n_runs_discarded': sum(
                             1 for s in summaries if s.get('discarded')),
                         'aborted_early': True}] + summaries

            # If the cpp_standalone binary itself is broken (e.g. SIGSEGV
            # left the device in a corrupt state), every subsequent
            # device.run() call in this worker is doomed.  Bail out of the
            # chunk rather than spinning through every parameter vector.
            if n_consecutive_failures >= MAX_CONSECUTIVE_FAILURES:
                summaries.append({
                    'ok':       False,
                    'worker_id': worker_id,
                    'topo_idx':  topo_idx,
                    'note':     (f'aborting worker chunk after '
                                 f'{n_consecutive_failures} consecutive failures '
                                 f'— binary likely corrupt'),
                })
                return [{'t_compile_s': float(t_compile),
                         'worker_id': worker_id,
                         'topo_idx':  topo_idx,
                         'n_runs_completed': sum(
                             1 for s in summaries if s.get('ok')),
                         'n_runs_discarded': sum(
                             1 for s in summaries if s.get('discarded')),
                         'aborted_early': True}] + summaries
            continue

        # ───── Success path: save .npz + .json ─────────────────────────────
        n_consecutive_failures = 0

        # SPEC Block 11: seed_run was applied by the binary and read back
        # (check_run_seed above), so the recorded value is the one that ran.
        seed_run_saved = int(seed_run)

        npz_name = f'iter_{iter_idx:05d}.npz'
        npz_path = os.path.join(topo_dir, npz_name)
        np.savez_compressed(
            npz_path,
            params=params,                       # NATURAL units (human/biophysical)
            theta=theta,                         # inference coords (SBI training label)
            conn_rule=np.array(conn_rule),       # topology provenance (NOT in theta)
            conn_periodic=np.bool_(conn_periodic),
            # Only the causally live connectivity keys under this rule. Absent
            # is deliberate and declared; NaN would propagate silently.
            **{_k: np.float64(_v) for _k, _v in
               conn_record_keys(conn_rule, conn_prob,
                                p0_conn, d0_conn, beta_conn).items()},
            # Astrocyte contact gate (topology-level; ABSENT under Neuronal).
            **{_k: np.float64(_v) for _k, _v in
               stoa_gate_record_keys(cli['mode'], stoa_gate_p).items()},
            topo_idx=np.int32(topo_idx),
            seed_run=np.int64(seed_run_saved),   # applied in the binary, read back
            noise_mode=np.array(noise_mode),     # 'fresh' (Block 11)
            # SPEC Block 11: the seeds of this run's two levels of randomness
            seed_verified=np.bool_(True),
            topo_seed_base=np.int64(topo_seed_base),
            seed_build=np.int64(net_seeds['seed_build']),
            seed_ic_neuron=np.int64(net_seeds['seed_ic_neuron']),
            seed_ic_synapse=np.int64(net_seeds['seed_ic_synapse']),
            seed_ic_astro=np.int64(net_seeds['seed_ic_astro']),
            rng_scheme=np.array(RNG_SCHEME),
            # SPEC Block 29: the astrocyte model (ABSENT under Neuronal)
            **{_k: np.array(_v) for _k, _v in
               astro_model_record_keys(cli['mode'], astro_set, astro_exo_flux).items()},
            # SPEC Block 12: SIC provenance; Block 13: the astrocytes' initial
            # state (both ABSENT under Neuronal)
            **{_k: np.array(_v) for _k, _v in
               sic_record_keys(cli['mode'], n_sic_pairs, SIC_SCHEME).items()},
            **{_k: np.array(_v) for _k, _v in
               astro_ic_record_keys(cli['mode'], ASTRO_IC_SCHEME).items()},
            # SPEC Block 27: the receptor rule of the library (in both modes)
            **{_k: np.array(_v) for _k, _v in
               async_receptor_record_keys(ASYNC_RECEPTOR_SCHEME).items()},
            spk_N_t=spk_N_t, spk_N_i=spk_N_i,
            spk_A_t=spk_A_t, spk_A_i=spk_A_i,
        )

        # Save the matching JSON sidecar (used for manifest rebuild) --------
        Nn = int(cli['Nn'])
        Na = int(cli['Na']) if cli['mode'] == 'Full' else 0

        # ── Across-cell / within-cell dispersion monitors ──────────────────
        # Computed from the already-harvested per-neuron spike train. MONITORING
        # conveniences, mirrored in the SBI feature extractor (aggregate_sweep.py).
        # across_cell_rate_cv = std_j(r_j)/mean_j(r_j) is the discriminating
        # feature for I_inj (static, across-cell); mean_isi_cv is the
        # discriminating feature for Sigma (temporal, within-cell). Both are
        # recomputable post-hoc from spk_N_i / spk_N_t (no re-simulation needed).
        _T_sim   = float(cli['simtime'])
        _counts  = np.bincount(spk_N_i, minlength=Nn).astype(np.float64)   # per-neuron, incl. zeros
        _rates   = _counts / _T_sim                                        # Hz per neuron
        _mu_rate = float(_rates.mean())
        _across_cell_rate_cv = float(_rates.std() / _mu_rate) if _mu_rate > 0 else 0.0
        _frac_active         = float((_rates > 0.1).mean())
        # within-cell ISI CV, averaged over neurons with >= 3 spikes:
        _isi_cvs = []
        _order   = np.argsort(spk_N_i, kind='stable')
        _si, _st = spk_N_i[_order], spk_N_t[_order]
        for _j in range(Nn):
            _tj = _st[_si == _j]
            if _tj.size >= 3:
                _d = np.diff(np.sort(_tj))
                if _d.mean() > 0:
                    _isi_cvs.append(_d.std() / _d.mean())
        _mean_isi_cv = float(np.mean(_isi_cvs)) if _isi_cvs else 0.0

        sidecar = {
            'topo_idx':           int(topo_idx),
            'iter_idx':           int(iter_idx),
            'worker_id':          int(worker_id),
            'conn_rule':          conn_rule,
            'conn_periodic':      bool(conn_periodic),
            **conn_record_keys(conn_rule, conn_prob,
                               p0_conn, d0_conn, beta_conn),
            **stoa_gate_record_keys(cli['mode'], stoa_gate_p),
            'params':             params.tolist(),
            'theta':              theta.tolist(),
            'param_names':        PARAM_NAMES,
            'seed_run':           seed_run_saved,
            'noise_mode':         noise_mode,
            # SPEC Block 11
            'seed_verified':      True,
            'topo_seed_base':     int(topo_seed_base),
            'seed_build':         int(net_seeds['seed_build']),
            'seed_ic_neuron':     int(net_seeds['seed_ic_neuron']),
            'seed_ic_synapse':    int(net_seeds['seed_ic_synapse']),
            'seed_ic_astro':      int(net_seeds['seed_ic_astro']),
            'rng_scheme':         RNG_SCHEME,
            # SPEC Block 29: the astrocyte model
            **astro_model_record_keys(cli['mode'], astro_set, astro_exo_flux),
            # SPEC Blocks 12 and 13
            **sic_record_keys(cli['mode'], n_sic_pairs, SIC_SCHEME),
            **astro_ic_record_keys(cli['mode'], ASTRO_IC_SCHEME),
            **async_receptor_record_keys(ASYNC_RECEPTOR_SCHEME),   # Block 27
            'n_neuronal_spikes':  int(len(spk_N_t)),
            'n_astrocyte_events': int(len(spk_A_t)),
            'mean_FR_Hz':         float(len(spk_N_t) / (cli['simtime'] * max(Nn, 1))),
            'across_cell_rate_cv': _across_cell_rate_cv,   # discriminating feature for I_inj
            'frac_active':         _frac_active,
            'mean_isi_cv':         _mean_isi_cv,           # discriminating feature for Sigma
            'mean_astro_rate_Hz': (
                float(len(spk_A_t) / (cli['simtime'] * max(Na, 1)))
                if cli['mode'] == 'Full' and Na > 0 else None
            ),
            't_compile_s':        float(t_compile),
            't_run_s':            float(t_run),
            'npz_relpath':        os.path.relpath(npz_path, start=cli['out_dir']),
        }
        json_path = os.path.join(topo_dir, f'iter_{iter_idx:05d}.json')
        _atomic_write_json(json_path, sidecar)

        summaries.append({
            'ok':           True,
            'worker_id':    worker_id,
            'topo_idx':     topo_idx,
            'iter_idx':     iter_idx,
            'n_spk_N':      int(len(spk_N_t)),
            'n_spk_A':      int(len(spk_A_t)),
            't_run_s':      float(t_run),
        })

    n_ok        = sum(1 for s in summaries if s.get('ok'))
    n_discarded = sum(1 for s in summaries if s.get('discarded'))
    return [{'t_compile_s':       float(t_compile),
             'worker_id':         worker_id,
             'topo_idx':          topo_idx,
             'n_runs_completed':  n_ok,
             'n_runs_discarded':  n_discarded}] + summaries


def _worker_entry_wrapped(pack: dict) -> list:
    """
    Exception-safe shell around _worker_entry: a worker crash returns a
    failure record instead of taking down the whole pool.
    """
    # codes: KEEP-CRASH-01
    try:
        return _worker_entry(pack)
    except Exception as e:
        return [{
            'ok':         False,
            'worker_id':  pack.get('worker_id', -1),
            'topo_idx':   pack.get('topo_idx',  -1),
            'iter_indices': pack.get('iter_indices', []),
            'error':      str(e),
            'traceback':  traceback.format_exc(),
        }]


# =============================================================================
# CLI
# =============================================================================

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=(
            'HPC nested random sweep:\n'
            '  outer iter -> draw conn_prob and a fresh topology\n'
            '  inner sweep -> n_workers parallel sims with random 30-D '
            'biophysical parameters.\n'
            'Each completed simulation is saved before the next starts, '
            'so walltime kills are safe.'
        ),
    )

    # Paths -------------------------------------------------------------------
    p.add_argument('--out_dir', required=True)
    p.add_argument('--lib_dir', default=None,
                   help='Directory holding ASD_fun_BD_cpp.py and synapse_pdist.csv.')
    p.add_argument('--syn_pdist_csv', default=None,
                   help='Explicit path to synapse_pdist.csv (overrides auto-discovery).')

    # Sweep size --------------------------------------------------------------
    p.add_argument('--n_workers', type=int, default=None,
                   help='Number of parallel workers per topology. '
                        'Default: $PBS_NCPUS, then $OMP_NUM_THREADS, then os.cpu_count().')
    p.add_argument('--n_topologies', type=int, default=10_000,
                   help='Upper bound on outer iterations. The loop normally '
                        'exits when PBS walltime kills it; this is a safety cap. '
                        '(Default: %(default)s)')
    p.add_argument('--n_params_per_worker', type=int, default=1,
                   help='Number of parameter vectors each worker runs serially '
                        'after compiling once. (Default: %(default)s — one '
                        'parameter vector per worker per topology, matching '
                        'the "max parallelism" design.)')

    # conn_prob sampling ------------------------------------------------------
    p.add_argument('--conn_prob_lo', type=float, default=0.1)
    p.add_argument('--conn_prob_hi', type=float, default=0.6)

    # Connectivity rule (neuron->neuron) --------------------------------------
    p.add_argument('--conn_rule', default='flat', choices=['flat', 'weibull'],
                   help='Neuron->neuron wiring rule for EVERY topology in the '
                        'sweep. "flat" (default): distance-independent Bernoulli '
                        'with conn_prob ~ U[--conn_prob_lo, --conn_prob_hi]. '
                        '"weibull": distance kernel p(d)=p0*exp(-(d/d0)**beta), '
                        'with (p0_conn, d0_conn, beta_conn) drawn per topology '
                        'from the kernel prior (KERNEL_BOUNDS or the --*_lo/_hi '
                        'overrides below). The kernel params are TOPOLOGY '
                        'parameters and are recorded per simulation; they are '
                        'NOT part of the run_args vector.')
    p.add_argument('--conn_periodic', action='store_true',
                   help='[conn_rule=weibull] use minimum-image (flat-torus) '
                        'distances for the kernel instead of bounded Euclidean.')
    # Optional per-axis overrides of the kernel prior (else KERNEL_BOUNDS).
    # An invalid box stops the sweep before anything is written (SPEC Block 33).
    _kernel_help = ('[conn_rule=weibull] %s edge of the box of %s (default: '
                    'KERNEL_BOUNDS). Must be finite%s; a low edge above its '
                    'high edge is refused.')
    p.add_argument('--p0_lo',   type=float, default=None,
                   help=_kernel_help % ('low', 'p0_conn', ' and in [0, 1]'))
    p.add_argument('--p0_hi',   type=float, default=None,
                   help=_kernel_help % ('high', 'p0_conn', ' and in [0, 1]'))
    p.add_argument('--d0_lo',   type=float, default=None,
                   help=_kernel_help % ('low', 'd0_conn [um]', ''))
    p.add_argument('--d0_hi',   type=float, default=None,
                   help=_kernel_help % ('high', 'd0_conn [um]', ''))
    p.add_argument('--beta_lo', type=float, default=None,
                   help=_kernel_help % ('low', 'beta_conn', ''))
    p.add_argument('--beta_hi', type=float, default=None,
                   help=_kernel_help % ('high', 'beta_conn', ''))

    # Topology hyperparameters (fixed across the outer loop) ------------------
    p.add_argument('--Nn',          type=int,   default=100,
                   help='Number of neurons. Overridden if --density is given.')
    p.add_argument('--Na',          type=int,   default=43,
                   help='Number of astrocytes (Full mode). Overridden/scaled if '
                        '--density is given.')
    p.add_argument('--density',     type=float, default=None, metavar='PER_MM2',
                   help='Areal NEURON density [neurons/mm^2]. If set, Nn is '
                        'DERIVED as round(density*(c_max/1000)^2) and held fixed '
                        'across c_max -- the scale-invariance prerequisite. '
                        'Overrides --Nn for EVERY topology in the sweep.')
    p.add_argument('--density_astro', type=float, default=None, metavar='PER_MM2',
                   help='Areal ASTROCYTE density [astrocytes/mm^2]. If omitted '
                        'while --density is set, Na is scaled to preserve the '
                        '--Na:--Nn ratio.')
    p.add_argument('--c_max',       type=float, default=1100.0, metavar='UM')
    p.add_argument('--displ_bias',  type=float, default=15.0,   metavar='UM')
    p.add_argument('--topology_mode', default='wallach',
                   choices=['wallach', 'distance'],
                   help='Astrocyte connectivity rule (Wallach 2014 joint '
                        'Voronoi or legacy distance-based). '
                        'Default: %(default)s.')
    p.add_argument('--gj_dist',     type=float, default=200.0,  metavar='UM',
                   help='[topology_mode=distance only] KDTree radius for '
                        'GJC. Default: %(default)s.')
    p.add_argument('--gj_max_dist', type=float, default=150.0,  metavar='UM',
                   help='[topology_mode=wallach only] Soft distance cap on '
                        'top of the Voronoi rule. Default: %(default)s.')
    p.add_argument('--stoa_cutoff', type=float, default=70.0,   metavar='UM')
    p.add_argument('--stoa_gate_lo', type=float, default=1.0, metavar='P',
                   help='Astrocyte contact gate prior LOW edge. Per topology, '
                        'stoa_gate_p ~ U[lo, hi]; each VIABLE synapse->astrocyte '
                        'link is then kept i.i.d. with that probability (both '
                        'directions gated together). lo == hi == 1.0 (default) '
                        'switches the gate off (no draw; bit-identical to '
                        'pre-gate campaigns). Read only under --mode Full.')
    p.add_argument('--stoa_gate_hi', type=float, default=1.0, metavar='P',
                   help='Astrocyte contact gate prior HIGH edge (see '
                        '--stoa_gate_lo).')
    p.add_argument('--seed_stoa_gate', type=int, default=71,
                   help='Per-topology gate seed offset: the gate Bernoulli '
                        'stream is seeded with (topo_seed_base + this) so it is '
                        'dedicated -- never shared with the neuron/synapse/'
                        'astro position streams.')
    p.add_argument('--stoa_sigma',  type=float, default=200.0,  metavar='UM',
                   help='[topology_mode=distance only] σ of the Gaussian '
                        'StoA acceptance. Default: %(default)s.')

    # Simulation --------------------------------------------------------------
    p.add_argument('--simtime', type=float, default=180.0, metavar='SECONDS')
    p.add_argument('--mode', default='Full', choices=['Full', 'Neuronal'])
    add_astro_model_args(p)      # --astro_set, --astro_exo_flux (SPEC Block 29)
    p.add_argument('--sweep_group', default='all',
                   choices=sorted(SWEEP_GROUPS.keys()),
                   help="Which parameter group is FREE (drawn from the prior); "
                        "every other axis is frozen at its nominal value. "
                        "'neuron' varies only the 10 CAdEx intrinsic axes. "
                        "(Default: %(default)s.)")

    # Seeds -------------------------------------------------------------------
    p.add_argument('--seed_master',  type=int, default=None,
                   help='Master seed for all outer-loop randomness (conn_prob, '
                        'topology seeds, parameter vectors, seed_runs). '
                        'Default: derived from PBS_JOBID for reproducibility.')
    p.add_argument('--seed_device',  type=int, default=50,
                   help='With each topology\'s topo_seed_base, the root of the '
                        'network-level seeds (draws made before the run: V(0), '
                        'bias_unit, astrocyte IC jitter; SPEC Block 11).')
    p.add_argument('--seed_neuron',  type=int, default=39)
    p.add_argument('--seed_synapse', type=int, default=35)
    p.add_argument('--seed_astro',   type=int, default=60)

    # Output options ----------------------------------------------------------
    p.add_argument('--dpi', type=int, default=150,
                   help='DPI for spatial-layout PNGs. (Default: %(default)s)')
    p.add_argument('--scratch_root', default=None,
                   help='Root for per-worker cpp_standalone build dirs. '
                        'Default: $TMPDIR/brian2_sweep_$JOBID, fallback '
                        '<out_dir>/_scratch.')

    # Maintenance mode --------------------------------------------------------
    p.add_argument('--rebuild_manifest_only', action='store_true',
                   help='Skip the sweep; just walk <out_dir> and rebuild '
                        'manifest.json from per-iter JSONs.')

    return p


# codes: SWP-NWORK-01
def _resolve_n_workers(args) -> int:
    if args.n_workers is not None and args.n_workers > 0:
        return int(args.n_workers)
    for var in ('PBS_NCPUS', 'PBS_NP', 'OMP_NUM_THREADS'):
        if var in os.environ:
            try:
                v = int(os.environ[var])
                if v > 0:
                    return v
            except ValueError:
                pass
    return int(os.cpu_count() or 1)


# codes: RNG-MASTER-01
def _resolve_seed_master(args) -> int:
    if args.seed_master is not None:
        return int(args.seed_master)
    job_id = os.environ.get('PBS_JOBID', '')
    head = job_id.split('.')[0]
    if head.isdigit():
        return (int(head) * 1_000_003) % (2**31 - 1)
    # No PBS_JOBID — use OS entropy.  Print it so the run is replayable.
    return int.from_bytes(os.urandom(4), 'little') % (2**31 - 1)


def _print_banner(args, n_workers, seed_master) -> None:
    print('=' * 72)
    print('HPC_main_sweep — nested topology × parameter random search')
    print('=' * 72)
    print(f'  out_dir              : {args.out_dir}')
    print(f'  lib_dir              : {args.lib_dir}')
    print(f'  mode                 : {args.mode}   Nn={args.Nn}  Na={args.Na}')
    print(f'  c_max                : {args.c_max} µm')
    print(f'  simtime              : {args.simtime} s')
    print(f'  conn_prob range      : [{args.conn_prob_lo}, {args.conn_prob_hi}]')
    print(f'  conn_rule            : {args.conn_rule}'
          + (f'   (kernel drawn per-topology; periodic={args.conn_periodic})'
             if args.conn_rule == 'weibull' else '   (flat Bernoulli)'))
    print(f'  topology_mode        : {args.topology_mode}')
    print(f'  topology fixed args  : displ_bias={args.displ_bias} gj_dist={args.gj_dist} '
          f'gj_max_dist={args.gj_max_dist} '
          f'stoa_cutoff={args.stoa_cutoff} stoa_sigma={args.stoa_sigma}')
    if args.mode == 'Full':
        print(f'  astrocyte model      : calcium set {args.astro_set}, exogenous IP3 '
              f'flux {args.astro_exo_flux}')
        _glo, _ghi = float(args.stoa_gate_lo), float(args.stoa_gate_hi)
        print('  stoa contact gate    : '
              + (f'stoa_gate_p ~ U[{_glo}, {_ghi}] per topology'
                 if _glo < _ghi else
                 (f'FIXED at {_glo}' if _glo < 1.0 else 'OFF (p = 1.0)')))
    else:
        print('  stoa contact gate    : inert (mode=Neuronal; not drawn)')
    print(f'  n_workers            : {n_workers}')
    print(f'  n_params_per_worker  : {args.n_params_per_worker}')
    print(f'  sims per topology    : {n_workers * args.n_params_per_worker}')
    print(f'  max n_topologies     : {args.n_topologies}')
    print(f'  seed_master          : {seed_master}')
    print(f'  PBS_JOBID            : {os.environ.get("PBS_JOBID", "(none)")}')
    print('=' * 72, flush=True)


# =============================================================================
# Main
# =============================================================================

def main():
    parser = build_parser()
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    # ── Rebuild-only mode ────────────────────────────────────────────────────
    if args.rebuild_manifest_only:
        m = rebuild_manifest(args.out_dir)
        print(f'[rebuild] manifest.json updated  '
              f'({m["n_topologies_completed_or_partial"]} topologies, '
              f'{m["n_total_runs"]} total runs)')
        return

    # Kernel prior for the weibull rule (a COPY of KERNEL_BOUNDS with any CLI
    # --*_lo/_hi overrides applied). Built here, before anything is written
    # into the output folder, so that an invalid box (SPEC Block 33) stops the
    # sweep at once under either rule; the box is used only under
    # --conn_rule weibull.
    # codes: PRI-KERBOX-02
    kernel_bounds = _apply_kernel_overrides(args)

    # ── Resolve the sweep-group mask (which axes are FREE vs FROZEN) ─────────
    # codes: PRI-FREEZE-01
    active_idx    = resolve_sweep_group(args.sweep_group)
    inactive_idx  = sorted(set(range(N_DIMS)) - set(active_idx))
    nominal_theta = natural_to_theta(np.asarray(NOMINAL_PARAMS, dtype=np.float64))
    print(f"[main] sweep_group={args.sweep_group!r}: {len(active_idx)} free axes "
          f"{[PARAM_NAMES[i] for i in active_idx]}; "
          f"{len(inactive_idx)} frozen at nominal.")

    # codes: SWP-NWORK-01
    n_workers   = _resolve_n_workers(args)
    # codes: RNG-MASTER-01
    seed_master = _resolve_seed_master(args)

    # Fixed-density population sizing (no-op unless --density is given). Done
    # BEFORE the banner so the printed Nn/Na reflect what every topology builds.
    # codes: SWP-POP-01
    args.Nn, args.Na = resolve_population_from_density(
        args.Nn, args.Na, args.c_max,
        density=args.density, density_astro=args.density_astro)

    _print_banner(args, n_workers, seed_master)

    # SPEC Block 29: before anything is written, one campaign folder, one astrocyte model
    # codes: KEEP-MIXAST-01
    refuse_mixed_astro_models(args.out_dir, args.mode, args.astro_set, args.astro_exo_flux)

    # Surface the swept/consumed/inert split at launch, so an inert axis is
    # visible in the .o file rather than discovered months later downstream.
    _axis_decl = build_axis_declaration(args, active_idx)
    print(f"[main] axes: {_axis_decl['n_swept']} swept, "
          f"{_axis_decl['n_consumed']} consumed by the simulator, "
          f"{len(_axis_decl['fixed_axes'])} fixed, "
          f"{len(_axis_decl['inert_axes'])} inert.")
    for _name, _why in sorted(_axis_decl['inert_axes'].items()):
        print(f"[main]   INERT {_name}: {_why}")

    # ── Save the resolved CLI args at the job root (for replay) ──────────────
    # codes: REC-JARGS-01
    args_dict = vars(args).copy()
    args_dict['_resolved_n_workers']   = n_workers
    args_dict['_resolved_seed_master'] = seed_master
    args_dict['_pbs_jobid']            = os.environ.get('PBS_JOBID', '')
    args_dict['_hostname']             = os.environ.get('HOSTNAME', '')
    args_dict['_started_at']           = time.strftime('%Y-%m-%dT%H:%M:%S')
    args_dict['_sweep_group']          = args.sweep_group
    args_dict['_active_indices']       = active_idx
    args_dict['_active_param_names']   = [PARAM_NAMES[i] for i in active_idx]
    # Record what the simulator CONSUMES, not merely what the sweep SAMPLES.
    # Known only here; unrecoverable from the output afterwards.
    args_dict['_axis_declaration']     = build_axis_declaration(args, active_idx)
    _atomic_write_json(os.path.join(args.out_dir, 'job_args.json'), args_dict)

    # ── Scratch root for cpp_standalone build dirs ───────────────────────────
    if args.scratch_root is not None:
        scratch_root = args.scratch_root
    elif 'TMPDIR' in os.environ:
        scratch_root = os.path.join(
            os.environ['TMPDIR'],
            f'brian2_sweep_{os.environ.get("PBS_JOBID","local").split(".")[0]}',
        )
    else:
        scratch_root = os.path.join(args.out_dir, '_scratch')
    os.makedirs(scratch_root, exist_ok=True)
    print(f'[main] cpp_standalone build dirs under: {scratch_root}')

    # ── Resolve synapse_pdist.csv once (passed to every topology build) ─────
    # codes: SWP-TOPO-01
    syn_prob_csv = _resolve_syn_pdist_csv(args)

    # ── Master RNG drives ALL stochasticity in the outer loop ────────────────
    # codes: RNG-MASTER-01
    master_rng = np.random.default_rng(seed_master)

    if args.conn_rule == 'weibull':
        print('[main] conn_rule=weibull | kernel prior (p0, d0[um], beta) = '
              f'{[tuple(row) for row in kernel_bounds.tolist()]}'
              f' | periodic={args.conn_periodic}')

    # ── multiprocessing context: spawn, NOT fork.  Critical for Brian2:
    #    fork would inherit half-initialised Cython / matplotlib state into
    #    the children and cause subtle hangs.  Spawn re-imports cleanly.
    ctx = mp.get_context('spawn')

    # codes: SWP-NWORK-01
    sims_per_topo = n_workers * args.n_params_per_worker

    # ─────────────────────────────────────────────────────────────────────────
    # OUTER LOOP — one iteration per (random topology, random conn_prob)
    # ─────────────────────────────────────────────────────────────────────────
    # codes: KEEP-SEED-01 KEEP-TOPO-01 PRI-CONNP-01 PRI-DRAW-01 PRI-FREEZE-01
    # codes: PRI-GATEP-01 PRI-KERDRW-01 PRI-TONAT-01 REC-TMETA-01 RNG-RUN-01
    # codes: RNG-TOPOFF-01 RNG-TROOT-01 STA-TOPO-01 SWP-CHUNK-01 SWP-TOPO-01
    for topo_idx in range(args.n_topologies):

        topo_dir = os.path.join(args.out_dir, f'topo_{topo_idx:05d}')
        os.makedirs(topo_dir, exist_ok=True)

        # 1) Outer-loop random draws -----------------------------------------
        # conn_prob is drawn ONLY under the flat rule, where build_topology's
        # Bernoulli branch actually reads it. Under weibull it would be a
        # causally inert draw -- recorded, varying, and connected to nothing
        # (see build_axis_declaration above) -- so it is not drawn at all, and
        # the library default is passed through instead of a None (which
        # get_Synparam would inject verbatim into the Brian2 namespace).
        #
        # DELIBERATE CONSEQUENCE: this changes master_rng consumption under
        # weibull, so weibull campaigns launched after this change are NOT
        # seed-reproducible against campaigns launched before it. Flat runs are
        # bit-identical to before: same draw, same position in the stream.
        if args.conn_rule == 'flat':
            conn_prob   = float(master_rng.uniform(args.conn_prob_lo,
                                                   args.conn_prob_hi))
        else:
            conn_prob   = CONN_PROB_LIBRARY_DEFAULT     # never read; see above
        # Weibull kernel draw. GUARDED by the rule: under 'flat' we do NOT touch
        # master_rng here, so the seed stream (hence topo_seed_base and every
        # per-topology seed) is byte-identical to a pre-feature flat run. Under
        # 'weibull' the three kernel params are drawn from kernel_bounds; this
        # shifts the stream relative to flat (a controlled flat-vs-weibull
        # position comparison would need a dedicated generator -- not needed for
        # a production sweep).
        if args.conn_rule == 'weibull':
            p0_k, d0_k, beta_k = (
                float(v) for v in sample_kernel_vector(master_rng, kernel_bounds)
            )
        else:
            p0_k = d0_k = beta_k = float('nan')   # recorded, but unused for wiring
        # Astrocyte contact gate draw. GUARDED like the kernel draw above: the
        # gate consumes master_rng ONLY when it is actually swept (mode=Full
        # and lo < hi), so every gate-off campaign -- including all existing
        # Neuronal campaigns -- keeps a byte-identical seed stream.
        # DELIBERATE CONSEQUENCE: a gated campaign is NOT seed-reproducible
        # against a pre-gate campaign (same policy as the weibull kernel draw).
        if args.mode == 'Full' and float(args.stoa_gate_lo) < float(args.stoa_gate_hi):
            stoa_gate_p_k = float(master_rng.uniform(args.stoa_gate_lo,
                                                     args.stoa_gate_hi))
        elif args.mode == 'Full':
            stoa_gate_p_k = float(args.stoa_gate_lo)    # fixed (lo == hi)
        else:
            stoa_gate_p_k = 1.0                         # never read; see decl.
        topo_seed_base  = int(master_rng.integers(0, 2**31 - 1))
        seed_neuron_k   = (topo_seed_base + args.seed_neuron)  % (2**31 - 1)
        seed_synapse_k  = (topo_seed_base + args.seed_synapse) % (2**31 - 1)
        seed_astro_k    = (topo_seed_base + args.seed_astro)   % (2**31 - 1)
        seed_gate_k     = (topo_seed_base + args.seed_stoa_gate) % (2**31 - 1)

        # 2) Pass-1 numpy topology -------------------------------------------
        t0 = time.time()
        try:
            topo = build_topology(
                Nn=args.Nn,
                Na=(args.Na if args.mode == 'Full' else 0),
                c_max=args.c_max,
                conn_prob=conn_prob,
                syn_prob_csv=syn_prob_csv,
                displ_bias=args.displ_bias,
                gj_dist=args.gj_dist,
                stoa_cutoff=args.stoa_cutoff,
                stoa_sigma=args.stoa_sigma,
                seed_neuron=seed_neuron_k,
                seed_synapse=seed_synapse_k,
                seed_astro=seed_astro_k,
                mode=args.mode,
                topology_mode=args.topology_mode,
                gj_max_dist=args.gj_max_dist,
                conn_rule=args.conn_rule,
                p0_conn=p0_k,
                d0_conn=d0_k,
                beta_conn=beta_k,
                conn_periodic=args.conn_periodic,
                stoa_gate_p=stoa_gate_p_k,
                seed_stoa_gate=seed_gate_k,
            )
        except Exception as e:
            print(f'[main] topo_{topo_idx:05d}: FAILED to build topology '
                  f'(conn_rule={args.conn_rule}): {e}', flush=True)
            traceback.print_exc()
            continue
        t_topo = time.time() - t0

        save_topology(topo, topo_dir)
        plot_spatial_layout(
            topo, c_max=args.c_max, mode=args.mode,
            out_path=os.path.join(topo_dir, 'spatial_layout.png'),
            dpi=args.dpi,
            topology_mode=args.topology_mode,
            also_connectivity=True,
        )

        # 3) Topology metadata (sidecar) -------------------------------------
        Na_eff = int(args.Na) if args.mode == 'Full' else 0
        topo_meta = {
            'topo_idx':          int(topo_idx),
            'conn_rule':         args.conn_rule,
            'conn_periodic':     bool(args.conn_periodic),
            # Exactly the keys that are causally live under this rule. The
            # rest are ABSENT, not NaN and not JSON null. Branch on
            # 'conn_rule'; see manifest.json 'axis_declaration' for the
            # authoritative swept/consumed/fixed/inert statement.
            **conn_record_keys(args.conn_rule, conn_prob, p0_k, d0_k, beta_k),
            # Astrocyte contact gate: ABSENT under Neuronal (never read there).
            **stoa_gate_record_keys(args.mode, stoa_gate_p_k),
            'topo_seed_base':    int(topo_seed_base),
            'seed_neuron':       int(seed_neuron_k),
            'seed_synapse':      int(seed_synapse_k),
            'seed_astro':        int(seed_astro_k),
            # SPEC Block 11: the network-level seeds the workers derive from
            # (seed_device, topo_seed_base); each run's seed is in its sidecar.
            **{_k: int(_v) for _k, _v in
               derive_network_seeds(args.seed_device, topo_seed_base).items()},
            'rng_scheme':        RNG_SCHEME,
            'Nn':                int(args.Nn),
            'Na':                Na_eff,
            'c_max':             float(args.c_max),
            'displ_bias':        float(args.displ_bias),
            'topology_mode':     args.topology_mode,
            'gj_dist':           float(args.gj_dist),
            'gj_max_dist':       float(args.gj_max_dist),
            'stoa_cutoff':       float(args.stoa_cutoff),
            'stoa_sigma':        float(args.stoa_sigma),
            'seed_stoa_gate':    int(seed_gate_k),
            'n_synapses':        int(len(topo['S_i'])),
            'n_gj_links':        int(len(topo['GJ_i'])),
            'n_stoa_links':      int(len(topo['StoA_i'])),
            'n_stoa_viable':     int(len(topo.get('StoA_viable_i',
                                                  topo['StoA_i']))),
            # SPEC Block 12: SIC pairs (ABSENT under Neuronal)
            **({'n_sic_pairs': int(len(topo['SIC_i']))}
               if args.mode == 'Full' else {}),
            'p_eff_actual':      float(len(topo['S_i']) / max(args.Nn * (args.Nn - 1), 1)),
            't_topo_build_s':    float(t_topo),
            'mode':              args.mode,
            'simtime_s':         float(args.simtime),
        }
        _atomic_write_json(os.path.join(topo_dir, 'topology_meta.json'), topo_meta)

        # 4) Sample sims_per_topo vectors in theta (inference) space, then
        #    invert to NATURAL units for the simulator. theta is the SBI label;
        #    param (natural) is what run_args is built from. Deriving natural
        #    solely via theta_to_natural() keeps the two coordinates consistent
        #    by construction (no chance of desync in the worker pack).
        theta_matrix = np.array(
            [sample_theta(master_rng) for _ in range(sims_per_topo)]
        )
        param_matrix = np.array(
            [theta_to_natural(th) for th in theta_matrix]
        )

        # ── Sweep-group mask ────────────────────────────────────────────────
        # Freeze the inactive axes at their nominal value so this campaign
        # varies ONLY the requested group (e.g. --sweep_group neuron). run_args
        # still injects all N_DIMS values; the frozen ones equal NOMINAL_PARAMS.
        # theta is frozen in the consistent (ln) coordinate so the stored SBI
        # label matches the natural vector exactly.
        if inactive_idx:
            param_matrix[:, inactive_idx] = NOMINAL_PARAMS[inactive_idx]
            theta_matrix[:, inactive_idx] = nominal_theta[inactive_idx]

        seed_runs = master_rng.integers(0, 2**31 - 1, size=sims_per_topo)

        # 5) Split into n_workers chunks (round-robin) -----------------------
        tasks = []
        cli_dict = {
            'lib_dir':       args.lib_dir,
            'out_dir':       args.out_dir,
            'simtime':       float(args.simtime),
            'mode':          args.mode,
            'Nn':            int(args.Nn),
            'Na':            int(args.Na),
            'seed_device':   int(args.seed_device),
            'seed_neuron':   int(args.seed_neuron),
            'seed_synapse':  int(args.seed_synapse),
            'seed_astro':    int(args.seed_astro),
            'astro_set':      args.astro_set,         # SPEC Block 29
            'astro_exo_flux': args.astro_exo_flux,
        }
        for w in range(n_workers):
            chunk_idxs = list(range(w, sims_per_topo, n_workers))
            if not chunk_idxs:
                continue
            tasks.append({
                'worker_id':    w,
                'topo':         topo,
                'topo_idx':     topo_idx,
                'topo_dir':     topo_dir,
                'conn_prob':    conn_prob,
                'conn_rule':    args.conn_rule,
                'conn_periodic': bool(args.conn_periodic),
                'p0_conn':      p0_k,
                'd0_conn':      d0_k,
                'beta_conn':    beta_k,
                'stoa_gate_p':  stoa_gate_p_k,
                'params_list':  [param_matrix[i] for i in chunk_idxs],
                'theta_list':   [theta_matrix[i] for i in chunk_idxs],
                'iter_indices': chunk_idxs,
                'seed_runs':    [int(seed_runs[i]) for i in chunk_idxs],
                'topo_seed_base': int(topo_seed_base),   # SPEC Block 11
                'cli':          cli_dict,
                'scratch_root': scratch_root,
            })

        # 6) Dispatch ---------------------------------------------------------
        _conn_desc = (f'conn_prob = {conn_prob:.4f}'
                      if args.conn_rule == 'flat'
                      else f'kernel p0={p0_k:.3f} d0={d0_k:.1f} beta={beta_k:.2f}')
        _gate_desc = (f' | gate p={stoa_gate_p_k:.3f}'
                      if args.mode == 'Full' and stoa_gate_p_k < 1.0 else '')
        print(f'\n[main] topo_{topo_idx:05d} | {_conn_desc}{_gate_desc} | '
              f'n_syn={len(topo["S_i"])}, n_gj={len(topo["GJ_i"])}, '
              f'n_stoa={len(topo["StoA_i"])}'
              + (f'/{len(topo["StoA_viable_i"])} viable'
                 if args.mode == 'Full' and stoa_gate_p_k < 1.0 else ''),
              flush=True)
        print(f'[main]   launching {len(tasks)} workers × '
              f'{args.n_params_per_worker} params each '
              f'= {sims_per_topo} simulations  (topo built in {t_topo:.2f} s)',
              flush=True)

        t0_pool = time.time()
        try:
            with ctx.Pool(n_workers) as pool:
                all_results = pool.map(_worker_entry_wrapped, tasks)
        except KeyboardInterrupt:
            print('[main] KeyboardInterrupt — rebuilding manifest and exiting.')
            rebuild_manifest(args.out_dir)
            return
        t_pool = time.time() - t0_pool

        # 7) Report this topology's batch ------------------------------------
        n_ok = 0
        n_fail = 0          # worker-level (whole chunk) failures
        n_discarded = 0     # per-parameter discards (overflow / underflow / etc.)
        n_seed_fail = 0     # SPEC Block 11: a run seed the binary did not apply
        compile_times = []
        run_times = []
        for worker_results in all_results:
            for r in worker_results:
                if not isinstance(r, dict):
                    continue
                if 't_compile_s' in r:
                    compile_times.append(r['t_compile_s'])
                    continue
                if r.get('discarded'):
                    n_discarded += 1
                    continue
                if r.get('ok', False):
                    n_ok += 1
                    run_times.append(r.get('t_run_s', 0.0))
                else:
                    n_fail += 1
                    if r.get('seed_failure'):
                        n_seed_fail += 1
                    print(f'[main]   WORKER FAILURE iter={r.get("iter_indices", "?")} '
                          f'worker={r.get("worker_id", -1)}: {r.get("error", "?")}',
                          flush=True)
                    if 'traceback' in r:
                        print(r['traceback'], flush=True)

        if compile_times:
            print(f'[main]   compile times (s): '
                  f'min={min(compile_times):.1f} mean={np.mean(compile_times):.1f} '
                  f'max={max(compile_times):.1f}', flush=True)
        if run_times:
            print(f'[main]   per-run times (s): '
                  f'min={min(run_times):.1f} mean={np.mean(run_times):.1f} '
                  f'max={max(run_times):.1f}', flush=True)
        print(f'[main]   topo_{topo_idx:05d} done: '
              f'{n_ok} ok / {n_discarded} discarded / {n_fail} worker-failed '
              f'in {t_pool:.1f} s wall', flush=True)

        # 8) Rebuild manifest after each topology ----------------------------
        try:
            rebuild_manifest(args.out_dir)
        except Exception as e:
            print(f'[main]   manifest rebuild failed (non-fatal): {e}', flush=True)

        # SPEC Block 11: never continue a sweep whose run seeds are not applied.
        if n_seed_fail:
            print(f'[main] FATAL: {n_seed_fail} worker(s) of topo_{topo_idx:05d} '
                  f'read back a run seed different from the requested one '
                  f'(SeedNotAppliedError, details in {topo_dir}/_failures.jsonl). '
                  f'Stopping the sweep.', flush=True)
            sys.exit(3)

    print('\n[done] outer loop exhausted args.n_topologies '
          f'({args.n_topologies}) without walltime kill.')
    rebuild_manifest(args.out_dir)


if __name__ == '__main__':
    main()
