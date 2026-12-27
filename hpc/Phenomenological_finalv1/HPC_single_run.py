#!/usr/bin/env python3
# =============================================================================
# HPC_single_run.py
#
# Self-contained, zero-precomputed-files simulation of the neuron+astrocyte
# network for a single parameter set on an HPC node.
#
# ARCHITECTURE — two-pass approach
# ─────────────────────────────────
# Pass 1  (pure numpy, no Brian2)
#   Computes all topology from scratch:
#     • neuron positions    (uniform random in [0, c_max]²)
#     • synapse (i,j) pairs (Bernoulli with conn_prob, no autapses)
#     • synapse bouton positions (Gaussian around post-soma, σ = bouton_sigma)
#     • astrocyte positions (uniform random)
#     • gap-junction (i,j) pairs (KDTree radius = gj_dist)
#     • synapse→astrocyte (i,j) pairs (Gaussian p, cutoff = stoa_cutoff)
#   No Brian2 device is ever touched in this pass.
#
# Pass 2  (Brian2 cpp_standalone)
#   set_device → device.reinit → start_scope.
#   All groups are built with explicit (i=..., j=...) lists from pass 1 and
#   numpy assignment of positions.  No state variable is ever read back before
#   the C++ binary runs, so the cpp_standalone limitation does not apply.
#
# OUTPUTS (all written to --out_dir)
#   iter_0000000.npz       spike times and indices for neurons and astrocytes
#   topology.npz           full topology from pass 1 (positions, (i,j) arrays)
#   spatial_layout.png     top-down view of neurons / astrocytes / synapse
#                            boutons, with GJ and StoA links overlaid
#   raster_neurons.png     neuronal raster + population firing-rate trace
#   raster_astrocytes.png  astrocyte Ca²⁺ event raster + event-rate trace
#   run_summary.txt        parameter vector, spike statistics, wall-clock times
#
# USAGE
#   python HPC_single_run.py --out_dir /path/to/results [options]
#   python HPC_single_run.py --help
#
# See submit_single_run.sh for the SLURM wrapper.
# =============================================================================

import argparse
import os
import sys
import textwrap
import time as _wall

# Non-interactive backend — mandatory on HPC nodes (no display).
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np


# =============================================================================
# CLI
# =============================================================================

# codes: REG-AXES-01
PARAM_NAMES = [
    'Sigma', 'gbarA',                            # 0-1   Neuron  (was Sigma, g_AHP)
    'EC50_ampa', 'EC50_nmda', 'tauA',            # 2-4   Syn, Syn, Neuron (was Tau_Ca)
    'U_0_ar', 'U_max', 'U_0_sr',                 # 5-7   Synapse
    'Omega_f_sr', 'Omega_f_ar', 'Omega_d',       # 8-10  Synapse
    'alpha_syn',                                 # 11    Synapse
    'DeltaT', 'VT',                              # 12-13 Neuron  (was g_na, g_kd)
    'g_ampa', 'g_nmda',                          # 14-15 Synapse (set on neuron)
    'delta_gA',                                  # 16    Neuron  (was alpha_Ca)
    'x0',                                        # 17    Synapse
    'O_G', 'Omega_G',                            # 18-19 Synapse
    'O_beta', 'O_3K', 'Omega_5P', 'I_bias',      # 20-23 Astrocyte
    'F', 'I_Theta', 'omega_I',                   # 24-26 Astrocyte
    'C_Theta', 'U_A', 'G_T',                     # 27-29 Gliot_release
    'gL', 'VA', 'DeltaA', 'VR',                  # 30-33 Neuron  (NEW: CAdEx)
    'I_inj',                                     # 34    Neuron  (swept per-neuron bias SCALE)
    'Cm',                                        # 35    Neuron  (SWEPT membrane capacitance; tau_m axis, gl frozen)
    'O_N',                                       # 36    Astrocyte (mGluR glutamate-binding rate; ported from the Giulia run)
    'g_sic',                                     # 37    Astrocyte->neuron SIC conductance per pair (SPEC Block 12)
]

# codes: REG-AXES-01
PARAM_UNITS = [
    'mV', 'nS',
    'mmole', 'mmole', 'ms',
    '(dimensionless)', '1/ms', '(dimensionless)',
    '1/s', '1/s', '1/s',
    '(dimensionless)',
    'mV', 'mV',
    'nS', 'nS',
    'nS',
    '(dimensionless)',
    '1/(uM·s)', '1/s',
    'uM/s', 'uM/s', '1/s', 'uM',
    'uM/s', 'uM', 'uM',
    'uM', '(dimensionless)', 'mM',
    'nS', 'mV', 'mV', 'mV',
    'pA',
    'pF',
    '1/(uM*s)',
    'nS',
]

# Nominal parameter vector.  Each entry is used as the default when the
# corresponding CLI flag is omitted.
NOMINAL_PARAMS = np.array([
    4.0,        # 0  Sigma          mV
    0.9,        # 1  gbarA          nS    (ḡ_A; Doorn scale x g_L ratio)
    8.6,        # 2  EC50_ampa      mmole  (kappa/mu-reconciled; raw P&K 27.2)
    3.0,        # 3  EC50_nmda      mmole  (kappa/mu-reconciled; raw P&K  9.5)
    200.0,      # 4  tauA           ms    (τ_A, adaptation time constant)
    0.003,      # 5  U_0_ar         (dimensionless)
    0.5,        # 6  U_max          1/ms
    0.15,       # 7  U_0_sr         (dimensionless)
    2.0,        # 8  Omega_f_sr     1/s
    1.42857,    # 9  Omega_f_ar     1/s   (= 1/0.7)
    2.0,        # 10 Omega_d        1/s
    1.0,        # 11 alpha_syn      (dimensionless)
    2.0,        # 12 DeltaT         mV    (Δ_T, FROZEN Bucket-A quartet)
    -51.0,      # 13 VT             mV    (spike threshold, FROZEN; GROUNDED Gunhanlar -50.9; gap=7.2mV)
    0.3,        # 14 g_ampa         nS    (Doorn Table 1 scale)
    0.3,        # 15 g_nmda         nS    (Doorn Table 1 scale)
    0.135,      # 16 delta_gA       nS    (δg_A; Doorn scale, mid-log of wide bounds)
    0.2,        # 17 x0             (dimensionless)  quantal vesicle size
    1.5,        # 18 O_G            1/(uM·s)  mGluR binding rate
    0.00833,    # 19 Omega_G        1/s   mGluR inactivation (= 0.5/60)
    1.0,        # 20 O_beta         uM/s  PLCbeta gain
    4.5,        # 21 O_3K           uM/s  IP3-3K rate
    0.1,        # 22 Omega_5P       1/s   IP3-5P degradation
    0.8,        # 23 I_bias         uM    IP3 exogenous set-point (read only with --astro_exo_flux on)
    2.0,        # 24 F              uM/s  GJ permeability (and of the exogenous flux when it is on)
    0.3,        # 25 I_Theta        uM    tanh threshold
    0.05,       # 26 omega_I        uM    tanh steepness
    0.5,        # 27 C_Theta        uM    exocytosis Ca2+ threshold
    0.6,        # 28 U_A            (dimensionless)  gliotransmitter release prob
    200.0,      # 29 G_T            mM    total gliotransmitter
    1.15,       # 30 gL             nS    (leak conductance g_L, FROZEN; GROUNDED Halliwell R_in=0.87 GOhm)
    -48.0,      # 31 VA             mV    (subthreshold adaptation activation; shifted -3.0 to track VT -48->-51)
    5.0,        # 32 DeltaA         mV    (Δ_A, subthreshold adaptation slope, > 0)
    -58.2,      # 33 VR             mV    (reset potential; shifted -3.2 to track El -55->-58.2)
    4.0,        # 34 I_inj          pA    (per-neuron bias SCALE; mid of [1,7.5])
    17.25,      # 35 Cm             pF    (SWEPT; nominal tau_m=15 ms at gl=1.15 nS)
    0.003,      # 36 O_N            1/(uM*s)  astrocyte mGluR glutamate-binding rate (0.3, De Pitta's default, until 2026-12-22: SPEC Block 29)
    40.6,       # 37 g_sic          nS    SIC conductance per pair (SPEC Block 12; calibrated to Kovacs & Pal 2017)
])

# =============================================================================
# Sweep groups — which axes are FREE for a given campaign
# =============================================================================
# Defined by NAME and resolved to indices via PARAM_NAMES, so they auto-track
# any future re-ordering of the parameter vector. A campaign run with
# --sweep_group <g> draws only SWEEP_GROUPS[<g>] from the prior; every other
# axis is frozen at its NOMINAL_PARAMS value (run_args still injects all of them).
# codes: REG-GROUP-01
NEURON_PARAMS  = ['Sigma', 'gbarA', 'delta_gA', 'tauA',
                  'VA', 'DeltaA', 'VR', 'I_inj', 'Cm']        # 9 free CAdEx axes (Cm carries tau_m)
FROZEN_PARAMS  = ['DeltaT', 'VT', 'gL']                      # Bucket-A quartet, frozen at NOMINAL
SYNAPSE_PARAMS = ['EC50_ampa', 'EC50_nmda', 'U_0_ar', 'U_max', 'U_0_sr',
                  'Omega_f_sr', 'Omega_f_ar', 'Omega_d', 'alpha_syn',
                  'g_ampa', 'g_nmda', 'x0', 'O_G', 'Omega_G']
ASTRO_PARAMS   = ['O_beta', 'O_3K', 'Omega_5P', 'F', 'I_Theta',
                  'omega_I', 'C_Theta', 'U_A', 'G_T', 'O_N', 'g_sic']
# The set-point of the exogenous IP3 flux. The flux is off by default (D-039,
# 2026-12-22; SPEC Block 29), so no equation contains I_bias and it belongs to no
# sweep group: a free axis that nothing reads would enter theta and mean nothing.
# It keeps its index, so vectors of earlier campaigns still line up.
# codes: REG-GROUP-01
EXO_FLUX_PARAMS = ['I_bias']


# codes: REG-GROUP-01
def _grp_idx(names):
    return sorted(PARAM_NAMES.index(n) for n in names)


# codes: REG-GROUP-01
SWEEP_GROUPS = {
    'all':            _grp_idx(NEURON_PARAMS + SYNAPSE_PARAMS + ASTRO_PARAMS),
    'neuron':         _grp_idx(NEURON_PARAMS),
    'synapse':        _grp_idx(SYNAPSE_PARAMS),
    'astro':          _grp_idx(ASTRO_PARAMS),
    'neuron_synapse': _grp_idx(NEURON_PARAMS + SYNAPSE_PARAMS),
}

# Partition sanity: neuron + synapse + astro + exo flux + frozen must tile {0..N-1} exactly once.
# codes: REG-GROUP-01
assert sorted(_grp_idx(NEURON_PARAMS + SYNAPSE_PARAMS + ASTRO_PARAMS + EXO_FLUX_PARAMS + FROZEN_PARAMS)) \
       == list(range(len(PARAM_NAMES))), "sweep-group partition does not tile PARAM_NAMES"


def resolve_sweep_group(name):
    """Return the sorted list of FREE (active) axis indices for a group name."""
    if name not in SWEEP_GROUPS:
        raise ValueError(
            f"unknown --sweep_group {name!r}; choices: {sorted(SWEEP_GROUPS)}")
    return sorted(SWEEP_GROUPS[name])


# =============================================================================
# The astrocyte model (SPEC Block 29): calcium set and exogenous IP3 flux
# =============================================================================
# The same defaults as ASD_fun_BD_cpp.ASTRO_SET_DEFAULT and
# ASTRO_EXO_FLUX_DEFAULT (smoke_test_astro_model.py holds them together).
# codes: REG-ASTRO-01
ASTRO_SET_DEFAULT = 'FM'           # 'FM' | 'AM'
ASTRO_EXO_FLUX_DEFAULT = 'off'     # 'off' | 'on'


def add_astro_model_args(p):
    """--astro_set and --astro_exo_flux, for the single run and the sweep."""
    p.add_argument('--astro_set', default=ASTRO_SET_DEFAULT, choices=['FM', 'AM'],
                   help='Calcium set of the astrocytes (Full mode): FM (K_P 0.05 uM, '
                        'O_delta 0.05 uM/s) or AM (K_P 0.1 uM, O_delta 0.01 uM/s), '
                        'the set of every run before 2026-12-22 (default: %(default)s).')
    p.add_argument('--astro_exo_flux', default=ASTRO_EXO_FLUX_DEFAULT, choices=['off', 'on'],
                   help='Exogenous IP3 flux toward I_bias on every astrocyte (Full mode). '
                        'on: the model of every run before 2026-12-22 '
                        '(default: %(default)s).')


# codes: REG-ASTRO-01
def astro_model_kwargs(astro_set, astro_exo_flux):
    """The two options as keyword arguments of the library's Astrocyte_Group,
    astro_driven_state and astro_driven_ics."""
    if astro_exo_flux not in ('off', 'on'):
        raise ValueError("astro_exo_flux must be 'off' or 'on', got %r" % (astro_exo_flux,))
    return dict(oscillations=astro_set, exo_flux=(astro_exo_flux == 'on'))


# codes: REC-KAST-01
def astro_model_record_keys(mode, astro_set, astro_exo_flux):
    """The astrocyte-model keys of a run's records (SPEC Block 29):
    {'astro_set': 'FM'|'AM', 'astro_exo_flux': 'off'|'on'} in Full mode, {}
    (absent) under Neuronal. A Full-mode record without them comes from a run
    before Block 29: AM, with the flux."""
    if mode == 'Full':
        return {'astro_set': str(astro_set), 'astro_exo_flux': str(astro_exo_flux)}
    return {}


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=textwrap.dedent("""\
            Two-pass, self-contained neuron+astrocyte simulation (cpp_standalone).

            Pass 1 — pure-numpy topology (positions, (i,j) arrays, bouton positions).
            Pass 2 — cpp_standalone build, compile, single run.

            All connectivity parameters are exposed on the CLI; no pre-computed
            connection directory is required.
        """),
    )

    # ── Paths ────────────────────────────────────────────────────────────────
    p.add_argument('--out_dir', required=True, metavar='PATH',
                   help='Output directory (created if absent).')
    p.add_argument('--lib_dir', default=None, metavar='PATH',
                   help='Directory containing ASD_fun_BD_cpp.py.  '
                        'Defaults to the directory of this script.')

    # ── Simulation ───────────────────────────────────────────────────────────
    p.add_argument('--simtime', type=float, default=180.0, metavar='SECONDS',
                   help='Simulated duration in seconds (default: %(default)s).')
    p.add_argument('--mode', default='Full',
                   choices=['Full', 'Neuronal'],
                   help='Network mode (default: %(default)s).')
    add_astro_model_args(p)

    # ── Population sizes ─────────────────────────────────────────────────────
    p.add_argument('--Nn', type=int, default=100,
                   help='Number of neurons (default: %(default)s). Overridden if '
                        '--density is given.')
    p.add_argument('--Na', type=int, default=43,
                   help='Number of astrocytes (default: %(default)s).  '
                        'Ignored when --mode=Neuronal. Overridden/scaled if '
                        '--density is given.')
    p.add_argument('--density', type=float, default=None, metavar='PER_MM2',
                   help='Areal NEURON density [neurons/mm^2]. If set, Nn is '
                        'DERIVED from the arena: Nn = round(density*(c_max/1000)^2), '
                        'so density is held fixed as c_max changes (the scale-'
                        'invariance prerequisite). Overrides --Nn.')
    p.add_argument('--density_astro', type=float, default=None, metavar='PER_MM2',
                   help='Areal ASTROCYTE density [astrocytes/mm^2] (Full mode). If '
                        'omitted while --density is set, Na is scaled to preserve '
                        'the --Na:--Nn ratio (astrocyte density also held fixed).')

    # ── Arena ────────────────────────────────────────────────────────────────
    p.add_argument('--c_max', type=float, default=1100.0, metavar='UM',
                   help='Side length of the square arena in µm (default: %(default)s).')

    # ── Synapse connectivity ──────────────────────────────────────────────────
    p.add_argument('--conn_prob', type=float, default=0.107, metavar='PROB',
                   help='Bernoulli connection probability for neuron→neuron '
                        'synapses (autapses excluded, default: %(default)s). '
                        'Used only when --conn_rule flat.')
    p.add_argument('--conn_rule', default='flat', choices=['flat', 'weibull'],
                   help='Neuron→neuron wiring rule. "flat" (default) uses the '
                        'distance-independent Bernoulli --conn_prob. "weibull" '
                        'uses the distance kernel p(d)=p0*exp(-(d/d0)**beta).')
    p.add_argument('--p0_conn', type=float, default=0.6, metavar='PROB',
                   help='[conn_rule=weibull] connection probability at d=0 '
                        '(default: %(default)s).')
    p.add_argument('--d0_conn', type=float, default=100.0, metavar='UM',
                   help='[conn_rule=weibull] kernel characteristic length [µm] '
                        '(default: %(default)s).')
    p.add_argument('--beta_conn', type=float, default=1.0, metavar='EXP',
                   help='[conn_rule=weibull] kernel stretch exponent '
                        '(1 = plain exponential; <1 heavier tail; '
                        'default: %(default)s).')
    p.add_argument('--conn_periodic', action='store_true',
                   help='[conn_rule=weibull] use minimum-image (flat-torus) '
                        'distances instead of bounded Euclidean.')
    p.add_argument('--syn_pdist_csv', default=None, metavar='PATH',
                   help='Path to the synapse_pdist.csv file (columns: '
                        'Syn_prob, Radius_val), produced by '
                        'generate_dendritic_arbour() in the library.  '
                        'If omitted, the script looks for synapse_pdist.csv '
                        'inside --lib_dir.')
    p.add_argument('--displ_bias', type=float, default=15.0, metavar='UM',
                   help='Constant µm offset added to every sampled distance '
                        'from the post-soma so the bouton never coincides '
                        'with the soma centre (default: %(default)s).')

    # ── Astrocyte connectivity ────────────────────────────────────────────────
    p.add_argument('--topology_mode', default='wallach',
                   choices=['wallach', 'distance'],
                   help='Rule for building astrocyte connectivity from cell '
                        'positions. "wallach" (Wallach et al. 2014, default) '
                        'uses the joint (neurons ∪ astrocytes) Voronoi '
                        'tessellation: GJC = Delaunay-adjacent astrocyte '
                        'pairs capped at --gj_max_dist; StoA = each bouton '
                        'is assigned to its nearest astrocyte within '
                        '--stoa_cutoff (strictly 1-to-1). "distance" is the '
                        'legacy rule (KDTree radius for GJC, per-astrocyte '
                        'Gaussian acceptance for StoA, may yield 1-syn → '
                        'many-astro). Default: %(default)s.')
    p.add_argument('--gj_dist', type=float, default=200.0, metavar='UM',
                   help='[topology_mode=distance only] KDTree radius for '
                        'gap-junction coupling between astrocytes '
                        '(µm, default: %(default)s).')
    p.add_argument('--gj_max_dist', type=float, default=150.0, metavar='UM',
                   help='[topology_mode=wallach only] Soft distance cap '
                        'applied on top of the Voronoi-adjacency rule; '
                        'astrocyte pairs farther than this are NOT GJ-coupled '
                        'even if their Voronoi cells are contiguous '
                        '(µm, default: %(default)s).')
    p.add_argument('--stoa_cutoff', type=float, default=70.0, metavar='UM',
                   help='Hard distance cutoff for synapse→astrocyte links '
                        '(µm, default: %(default)s).')
    p.add_argument('--stoa_sigma', type=float, default=200.0, metavar='UM',
                   help='[topology_mode=distance only] σ of the Gaussian '
                        'connection probability for synapse→astrocyte links '
                        '(µm, default: %(default)s).')
    p.add_argument('--stoa_gate_p', type=float, default=1.0, metavar='P',
                   help='Astrocyte contact gate: each VIABLE synapse->astrocyte '
                        'link produced by the topology rule is kept i.i.d. with '
                        'this probability (both directions gated together). '
                        '1.0 = gate off, bit-identical to pre-gate builds '
                        '(default: %(default)s).')
    p.add_argument('--seed_stoa_gate', type=int, default=71,
                   help='Dedicated seed for the contact-gate Bernoulli draws '
                        '(default: %(default)s).')

    # ── Seeds ────────────────────────────────────────────────────────────────
    p.add_argument('--seed_device',  type=int, default=50)
    p.add_argument('--seed_neuron',  type=int, default=39)
    p.add_argument('--seed_synapse', type=int, default=35)
    p.add_argument('--seed_astro',   type=int, default=60)
    p.add_argument('--seed_run',     type=int, default=None, metavar='INT',
                   help='Seed of the draws made during the run (membrane noise, '
                        'asynchronous release), applied inside the binary and '
                        'read back (SPEC Block 11). Omit to continue the '
                        'network-level stream of --seed_device.')

    # ── Swept parameters ─────────────────────────────────────────────────────
    g = p.add_argument_group('Swept parameters (units as noted; '
                             'defaults = nominal operating point)')
    g.add_argument('--Sigma',      type=float, default=None, metavar='mV')
    g.add_argument('--g_AHP',      type=float, default=None, metavar='nS')
    g.add_argument('--EC50_ampa',  type=float, default=None, metavar='mmole')
    g.add_argument('--EC50_nmda',  type=float, default=None, metavar='mmole')
    g.add_argument('--Tau_Ca',     type=float, default=None, metavar='s')
    g.add_argument('--U_0_ar',     type=float, default=None)
    g.add_argument('--U_max',      type=float, default=None, metavar='1/ms')
    g.add_argument('--U_0_sr',     type=float, default=None)
    g.add_argument('--Omega_f_sr', type=float, default=None, metavar='1/s')
    g.add_argument('--Omega_f_ar', type=float, default=None, metavar='1/s')
    g.add_argument('--Omega_d',    type=float, default=None, metavar='1/s')
    g.add_argument('--alpha_syn',  type=float, default=None)
    g.add_argument('--g_na',       type=float, default=None, metavar='COEFF',
                   help='g_na coefficient  (SI value = coeff × mS cm⁻² × area)')
    g.add_argument('--g_kd',       type=float, default=None, metavar='COEFF',
                   help='g_kd coefficient  (SI value = coeff × mS cm⁻² × area)')
    # NEW axes (idx 14-29)
    g.add_argument('--g_ampa',     type=float, default=None, metavar='nS')
    g.add_argument('--g_nmda',     type=float, default=None, metavar='nS')
    g.add_argument('--alpha_Ca',   type=float, default=None)
    g.add_argument('--x0',         type=float, default=None)
    g.add_argument('--O_G',        type=float, default=None, metavar='1/(uM·s)')
    g.add_argument('--Omega_G',    type=float, default=None, metavar='1/s')
    g.add_argument('--O_beta',     type=float, default=None, metavar='uM/s')
    g.add_argument('--O_3K',       type=float, default=None, metavar='uM/s')
    g.add_argument('--Omega_5P',   type=float, default=None, metavar='1/s')
    g.add_argument('--I_bias',     type=float, default=None, metavar='uM',
                   help='Set-point of the exogenous IP3 flux; refused unless '
                        '--astro_exo_flux on (nothing else reads it).')
    # NB: --F_gj (not --F) to avoid collision with argparse abbreviation / builtins;
    # maps internally to params[24] and net['Astrocyte'].F.
    g.add_argument('--F_gj',       type=float, default=None, metavar='uM/s',
                   dest='F_gj', help='Astrocyte GJ+exogenous permeability F (uM/s).')
    g.add_argument('--I_Theta',    type=float, default=None, metavar='uM')
    g.add_argument('--omega_I',    type=float, default=None, metavar='uM')
    g.add_argument('--C_Theta',    type=float, default=None, metavar='uM')
    g.add_argument('--U_A',        type=float, default=None)
    g.add_argument('--G_T',        type=float, default=None, metavar='mM')

    # ── Figure options ────────────────────────────────────────────────────────
    p.add_argument('--dpi', type=int, default=200,
                   help='DPI for saved figures (default: %(default)s).')

    return p


# codes: REG-CLI-01
def resolve_params(args) -> np.ndarray:
    """Merge CLI-supplied values onto the nominal parameter vector."""
    if args.I_bias is not None and args.astro_exo_flux != 'on':
        raise SystemExit('ERROR: --I_bias %g has no effect without the exogenous IP3 flux: '
                         'add --astro_exo_flux on, or drop it (SPEC Block 29)' % args.I_bias)
    p = NOMINAL_PARAMS.copy()
    cli_values = [
        args.Sigma, args.g_AHP,
        args.EC50_ampa, args.EC50_nmda, args.Tau_Ca,
        args.U_0_ar, args.U_max, args.U_0_sr,
        args.Omega_f_sr, args.Omega_f_ar, args.Omega_d,
        args.alpha_syn, args.g_na, args.g_kd,
        args.g_ampa, args.g_nmda,
        args.alpha_Ca,
        args.x0,
        args.O_G, args.Omega_G,
        args.O_beta, args.O_3K, args.Omega_5P, args.I_bias,
        args.F_gj, args.I_Theta, args.omega_I,
        args.C_Theta, args.U_A, args.G_T,
    ]
    for k, val in enumerate(cli_values):
        if val is not None:
            p[k] = val
    return p


# =============================================================================
# Fixed-density population sizing
# =============================================================================

def resolve_population_from_density(Nn, Na, c_max,
                                    density=None, density_astro=None,
                                    verbose=True):
    """Optionally derive population counts from fixed areal densities.

    Holds density rho = N / area fixed. For a square culture of side c_max [um],
    the area is (c_max / 1000)**2 mm^2, so N = round(density * area). This is the
    structural prerequisite for size-invariance: only when rho is held constant
    does a kernel's per-neuron in-degree distribution become independent of c_max
    (see the in-degree convergence study), so the same prior transfers across
    culture sizes.

    Parameters
    ----------
    Nn, Na : int
        Incoming neuron / astrocyte counts (the --Nn/--Na CLI values).
    c_max : float [um]
        Arena side length.
    density : float or None [neurons/mm^2]
        If None, Nn is returned unchanged (legacy behaviour). If given, Nn is
        derived from the arena and OVERRIDES the incoming Nn.
    density_astro : float or None [astrocytes/mm^2]
        If given (and density is given), Na is derived independently. If omitted
        while `density` is set, Na is scaled to PRESERVE the incoming Na:Nn ratio,
        so astrocyte density is held fixed too and a Full-mode network stays
        self-consistent across sizes.

    Returns
    -------
    (Nn_out, Na_out) : tuple[int, int]
    """
    # codes: TOP-SIZEN-01
    area_mm2 = (c_max / 1000.0) ** 2
    Nn_out, Na_out = int(Nn), int(Na)
    # codes: TOP-SIZEA-01
    if density is not None and density > 0:
        Nn_out = max(1, int(round(density * area_mm2)))
        if density_astro is not None and density_astro > 0:
            Na_out = max(0, int(round(density_astro * area_mm2)))
            astro_note = f"rho_astro={density_astro}/mm^2"
        elif Nn > 0:
            Na_out = max(0, int(round(Nn_out * (Na / Nn))))   # preserve Na:Nn ratio
            astro_note = f"Na:Nn ratio {Na}/{Nn} preserved"
        else:
            astro_note = "Na unchanged (incoming Nn==0)"
        if verbose:
            print(f"[density] rho_neuron={density}/mm^2  c_max={c_max}um  "
                  f"area={area_mm2:.4f}mm^2  ->  Nn={Nn_out}, Na={Na_out}  ({astro_note})")
    return Nn_out, Na_out


# =============================================================================
# Random-number seeding (SPEC Block 11)
# =============================================================================
# Two levels of randomness per simulation:
#   network level -- every draw made BEFORE the run: in the compiled binary
#     (V(0) = El + rand()*V0_span, bias_unit = rand() - 0.5) and in numpy (the
#     astrocyte IC jitter, the x_A jitter). Frozen per network: the same in every
#     run on one topology, different between topologies. Seeds from
#     derive_network_seeds(seed_device, network_key).
#   run level -- every draw made DURING the run (the membrane noise, the
#     asynchronous-release Binomial draws). From seed_run, applied by C++ that
#     install_run_seed() puts into main() just before the network runs, and read
#     back after the run by check_run_seed().
# Why not device.seed(seed_run): in cpp_standalone, device.seed() only appends a
# line to main() for the NEXT build (brian2/devices/cpp_standalone/device.py,
# seed() -> main_queue); called after device.build() it changes nothing, so a
# binary replayed with device.run(run_args=...) never sees it.

# codes: RNG-NETS-01
SEED_MAX = 2**31 - 1               # every seed handled here lies in [0, SEED_MAX - 1]
# codes: REC-NPZ-01
RNG_SCHEME = 'v2-2026-11-04'       # recorded with every run (Block 11)
# codes: RNG-INST-01
RUN_SEED_HOLDER = 'Run_seed_holder'
# codes: RNG-NETS-01
_NETWORK_SEED_TAGS = (('seed_build', 1), ('seed_ic_neuron', 2),
                      ('seed_ic_synapse', 3), ('seed_ic_astro', 4))

# C++ inserted into main() by install_run_seed(): after set_from_command_line()
# (the run's run_args), before the network runs. {seed} and {applied} are the
# holder's array names. A missing seed (-1) stops the binary (exit 97), so a run
# without its seed can never produce results.
# codes: RNG-RESEED-01
_RESEED_CPP = '''
{{
    // SPEC Block 11: reseed every generator from this run's seed (run_args)
    const long long _block11_seed = (long long) brian::{seed}[0];
    if (_block11_seed < 0) {{
        std::cerr << "[Block 11] run seed not set (" << _block11_seed
                  << "): refusing to run" << std::endl;
        return 97;
    }}
    for (size_t _i = 0; _i < brian::_random_generators.size(); _i++)
        brian::_random_generators[_i].seed(
            (unsigned long) (_block11_seed + (long long) _i));
    brian::{applied}[0] = (int32_t) _block11_seed;
}}
'''


class SeedNotAppliedError(RuntimeError):
    """The seed read back from the binary after a run is not the requested one."""


# codes: RNG-NETS-01
def derive_network_seeds(seed_device, network_key):
    """Seeds for the draws made before the run, one per purpose.

    Each is 1 + (first uint32 word of numpy SeedSequence([seed_device,
    network_key, tag])) mod (SEED_MAX - 1), tags 1-4: reproducible, distinct per
    network_key, and sharing no state with each other or with build_topology's
    generators (those are seeded with the raw seed_neuron / seed_synapse /
    seed_astro integers). network_key: the topology's topo_seed_base in the
    sweep, 0 in a single run. Returns {seed_build, seed_ic_neuron,
    seed_ic_synapse, seed_ic_astro}."""
    seed_device, network_key = int(seed_device), int(network_key)
    if seed_device < 0 or network_key < 0:
        raise ValueError('seed_device and network_key must be >= 0, got %d, %d'
                         % (seed_device, network_key))
    out = {}
    for name, tag in _NETWORK_SEED_TAGS:
        word = np.random.SeedSequence([seed_device, network_key, tag]).generate_state(
            1, dtype=np.uint32)[0]
        out[name] = 1 + int(word) % (SEED_MAX - 1)
    return out


# codes: RNG-VALID-01
def validate_run_seed(seed_run):
    """seed_run as int, checked to fit the holder (int32): 0 <= seed < SEED_MAX."""
    s = int(seed_run)
    if s != seed_run or not 0 <= s < SEED_MAX:
        raise ValueError('seed_run must be an integer in [0, %d), got %r'
                         % (SEED_MAX, seed_run))
    return s


# codes: RNG-INST-01
def install_run_seed(device, NeuronGroup, name=RUN_SEED_HOLDER):
    """Make every later device.run() reseed Brian2's generators from run_args.

    Call after the LAST initial-value statement and before net.run(); add the
    returned group to the Network; give each run run_args[holder.run_seed] =
    seed_run; after each run call check_run_seed(net, seed_run). Order inside
    main(): the initial values (network-level draws), set_from_command_line()
    (made explicit here, so that it precedes the reseed), the reseed, the run."""
    for attr in ('apply_run_args', 'insert_code', 'get_array_name'):
        if not callable(getattr(device, attr, None)):
            raise RuntimeError('this Brian2 device has no %s(): the run seed cannot '
                               'be applied (SPEC Block 11)' % attr)
    if getattr(device, 'run_args_applied', False):
        raise RuntimeError('run_args were applied before install_run_seed(): the '
                           'reseed would read the seed before it is set')
    holder = NeuronGroup(1, '''run_seed : integer (constant)
                               run_seed_applied : integer''', name=name)
    holder.run_seed = -1
    holder.run_seed_applied = -1
    device.apply_run_args()
    seed_arr = device.get_array_name(holder.variables['run_seed'], access_data=False)
    applied_arr = device.get_array_name(holder.variables['run_seed_applied'],
                                        access_data=False)
    device.insert_code('main', _RESEED_CPP.format(seed=seed_arr, applied=applied_arr))
    return holder


# codes: RNG-APPLY-01
def check_run_seed(net, seed_run, name=RUN_SEED_HOLDER):
    """After device.run(): the seed the binary applied must equal seed_run.

    Read from the file the binary wrote in this run, not through the variable:
    Brian2 caches run_seed_applied's build-time value (-1) and refreshes its
    cache only for variables set by run_args or written by its own code
    objects, which the inserted C++ is not."""
    from brian2 import get_device
    dev = get_device()
    var = net[name].variables['run_seed_applied']
    fname = os.path.join(dev.results_dir, dev.get_array_filename(var))
    applied = int(np.fromfile(fname, dtype=var.dtype)[0])
    if hasattr(dev, 'array_cache'):
        dev.array_cache[var] = None       # later reads through Brian2 reload too
    if applied != int(seed_run):
        raise SeedNotAppliedError('run seed %d requested, %d applied by the binary'
                                  % (int(seed_run), applied))
    return applied


# =============================================================================
# Pass 1 — pure-numpy topology builder
# =============================================================================

def build_topology(Nn, Na, c_max,
                   conn_prob,
                   syn_prob_csv, displ_bias,
                   gj_dist, stoa_cutoff, stoa_sigma,
                   seed_neuron, seed_synapse, seed_astro,
                   mode='Full',
                   topology_mode='wallach',
                   gj_max_dist=150.0,
                   conn_rule='flat',          # 'flat' (legacy default) | 'weibull'
                   p0_conn=0.6,               # [weibull] kernel p(0)
                   d0_conn=100.0,             # [weibull] kernel length scale [um]
                   beta_conn=1.0,             # [weibull] kernel stretch exponent
                   conn_periodic=False,       # [weibull] minimum-image torus
                   stoa_gate_p=1.0,           # astro contact gate: keep prob per VIABLE StoA link
                   seed_stoa_gate=None) -> dict:  # dedicated gate RNG seed (None => derived)
    """
    Build the full network topology using plain NumPy / SciPy.
    No Brian2 device is touched.

    Bouton placement follows the morphometric chi²(4) Sholl distribution
    loaded from `syn_prob_csv` (columns: Syn_prob, Radius_val).  For each
    synapse the distance from the post-soma is drawn from that PDF (plus
    `displ_bias` µm) and the bouton is placed along the line connecting
    the pre and post somata, moving toward the pre-soma — exactly
    mirroring `get_synapse_coordinates` in the library.

    Two topology rules for astrocyte connectivity are supported, selected
    by `topology_mode`:

      * 'wallach' (default, Wallach et al. 2014):
        GJC: Delaunay-adjacency in the JOINT (neurons ∪ astrocytes) Voronoi
             tessellation, capped at `gj_max_dist` µm.
        StoA: each bouton is assigned to its NEAREST astrocyte within
              `stoa_cutoff` µm — strictly 1 astrocyte per synapse.
        The `gj_dist` and `stoa_sigma` parameters are ignored.

      * 'distance' (legacy):
        GJC: every astrocyte pair within `gj_dist` µm is connected (KDTree
             radius query).
        StoA: every (synapse, astrocyte) pair within `stoa_cutoff` µm is
              independently accepted with probability
              p = exp(-d² / (2·stoa_sigma²)). A synapse may be linked to
              multiple astrocytes under this rule.
        The `gj_max_dist` parameter is ignored.

    Returns
    -------
    dict with keys
        N_pos       (Nn, 2) float64  — neuron (x, y) positions in µm
        S_i, S_j    (n_syn,) int32   — synapse pre/post indices
        S_x_syn     (n_syn,) float64 — bouton x position in µm
        S_y_syn     (n_syn,) float64 — bouton y position in µm
        A_pos       (Na, 2) float64  — astrocyte (x, y) positions in µm
        GJ_i, GJ_j  (n_gj,) int32    — gap-junction (bidirectional) pairs
        StoA_i      (n_sta,) int32   — synapse index  (→ astrocyte)
        StoA_j      (n_sta,) int32   — astrocyte index
        StoA_viable_i / StoA_viable_j : the PRE-GATE ("viable") StoA pair list.
        SIC_i, SIC_j (n_sic,) int32 -- astrocyte and neuron index of each
                    slow-inward-current pair (SPEC Block 12): Voronoi
                    neighbours in the joint tessellation, no distance cap,
                    in both topology modes; empty in Neuronal mode. Not
                    thinned by the contact gate.

    Astrocyte contact gate (stoa_gate_p). For each fixed topology, every viable
    (synapse, astrocyte) pair produced by the topology rule is RETAINED
    independently with probability stoa_gate_p in [0, 1] (i.i.d. Bernoulli per
    link, drawn on a DEDICATED generator seeded by seed_stoa_gate). Both the
    glutamate spillover direction (synapse -> astrocyte) and the reciprocal
    gliotransmission direction (astrocyte -> synapse) are built downstream from
    the SAME gated pair list, so a dropped link is dropped in both directions.
    stoa_gate_p >= 1.0 makes NO random draw: output arrays are bit-identical to
    the pre-gate behaviour (backward compatible with every existing campaign).
    """
    from scipy.spatial import KDTree

    # Validate the contact gate up front (fail fast in EVERY mode, before any
    # expensive work; the gate itself is applied only in the Full branch).
    # codes: TOP-GATE-01
    if not (0.0 <= float(stoa_gate_p) <= 1.0):
        raise ValueError(
            f"build_topology: stoa_gate_p={stoa_gate_p!r} outside [0, 1]."
        )

    print('\n[pass 1] Building topology (pure numpy) ...')
    t0 = _wall.time()

    # codes: RNG-TOPO-01
    rng_n = np.random.default_rng(seed_neuron)
    rng_s = np.random.default_rng(seed_synapse)
    rng_a = np.random.default_rng(seed_astro)

    # ── Neuron positions ──────────────────────────────────────────────────────
    # codes: TOP-NPOS-01
    N_pos = rng_n.uniform(0.0, c_max, (Nn, 2))

    # ── Synapse connectivity (neuron -> neuron) ───────────────────────────────
    # Two selectable rules. 'flat' is the legacy distance-independent Bernoulli
    # and is preserved verbatim, so a flat run is byte-identical to before. The
    # kernel params (p0_conn, d0_conn, beta_conn, conn_periodic) are IGNORED
    # under 'flat'. See ASD_fun_BD_cpp.weibull_connections for the kernel rule.
    # codes: TOP-FLAT-01 TOP-WEIB-01
    if conn_rule == 'flat':
        # Vectorised: draw a full Nn×Nn matrix, force the diagonal to fail.
        draw = rng_s.random((Nn, Nn))
        draw[np.arange(Nn), np.arange(Nn)] = 1.0
        S_i_arr, S_j_arr = np.where(draw < conn_prob)
        S_i = S_i_arr.astype(np.int32)
        S_j = S_j_arr.astype(np.int32)
    elif conn_rule == 'weibull':
        # Distance-dependent stretched-exponential kernel
        #   p(d) = p0_conn * exp(-(d/d0_conn)**beta_conn).
        # The helper reseeds from seed_synapse internally, keeping the
        # synapse-wiring randomness on the same seed as the flat rule. Note this
        # leaves rng_s unconsumed (the flat path consumes it via .random), so
        # the downstream bouton draws (which also use rng_s) start from a fresh
        # state under weibull; both rules remain fully deterministic given seeds.
        from ASD_fun_BD_cpp import weibull_connections
        S_i, S_j = weibull_connections(
            N_pos, p0=p0_conn, d0=d0_conn, beta=beta_conn,
            c_max=c_max, seed=seed_synapse, periodic=conn_periodic,
        )
    else:
        raise ValueError(
            f"conn_rule must be 'flat' or 'weibull', got {conn_rule!r}"
        )
    n_syn = len(S_i)

    # ── Synapse bouton positions (chi²(4) Sholl PDF from CSV) ─────────────────
    # Distance from the post-soma is drawn from the loaded PDF + displ_bias.
    # The bouton is then placed along the pre→post axis, on the post side,
    # at that distance from the post-soma.
    # codes: TOP-PDIST-01
    syn_prob   = np.asarray(syn_prob_csv['Syn_prob'].values,   dtype=np.float64)
    radius_val = np.asarray(syn_prob_csv['Radius_val'].values, dtype=np.float64)

    # Precompute normalised PDF and its non-zero support (used in every draw).
    prob_sum = syn_prob.sum()
    if prob_sum <= 0.0:
        raise ValueError("synapse_pdist.csv: all Syn_prob values are zero.")
    normalised = syn_prob / prob_sum
    valid_mask = normalised > 0.0
    valid_radii = radius_val[valid_mask]
    valid_probs = normalised[valid_mask]

    # codes: TOP-PDIST-01
    def _sample_distance():
        return rng_s.choice(valid_radii, p=valid_probs)

    # codes: TOP-BPOS-01
    S_x_syn = np.empty(n_syn, dtype=np.float64)
    S_y_syn = np.empty(n_syn, dtype=np.float64)

    # codes: TOP-BREJ-01
    MAX_TRIES = 50
    # codes: TOP-BMID-01
    n_fallback = 0
    # codes: TOP-BMID-01 TOP-BPOS-01 TOP-BREJ-01
    for k in range(n_syn):
        pre_pos  = N_pos[S_i[k]]
        post_pos = N_pos[S_j[k]]

        vec        = post_pos - pre_pos
        vec_length = np.linalg.norm(vec)

        # Degenerate case (two neurons at identical position): skip rejection
        # sampling and fall back to midpoint placement.
        if vec_length <= displ_bias:
            S_x_syn[k] = 0.5 * (pre_pos[0] + post_pos[0])
            S_y_syn[k] = 0.5 * (pre_pos[1] + post_pos[1])
            n_fallback += 1
            continue

        unit_vec = vec / vec_length

        # Rejection sample distance so that the bouton stays on the (pre, post)
        # segment.  Hard cap on tries to avoid pathological infinite loops.
        distance = _sample_distance() + displ_bias
        n_try = 1
        while distance > vec_length and n_try < MAX_TRIES:
            distance = _sample_distance() + displ_bias
            n_try += 1
        if distance > vec_length:
            distance = 0.5 * vec_length      # safe fallback
            n_fallback += 1

        # Move 'distance' along the unit vector from the post-syn neuron.
        new_pos = post_pos - unit_vec * distance
        S_x_syn[k] = new_pos[0]
        S_y_syn[k] = new_pos[1]

    if n_fallback:
        print(f'[pass 1] WARNING: {n_fallback}/{n_syn} synapses used the '
              f'midpoint fallback (pre/post somata closer than displ_bias '
              f'or rejection sampling exhausted).')

    # codes: TOP-NEUR-01
    if mode == 'Neuronal':
        # Astrocyte groups are not needed — return empty arrays.
        topo = dict(
            N_pos=N_pos,
            S_i=S_i, S_j=S_j, S_x_syn=S_x_syn, S_y_syn=S_y_syn,
            A_pos=np.empty((0, 2)),
            GJ_i=np.array([], dtype=np.int32),
            GJ_j=np.array([], dtype=np.int32),
            StoA_i=np.array([], dtype=np.int32),
            StoA_j=np.array([], dtype=np.int32),
            StoA_viable_i=np.array([], dtype=np.int32),
            StoA_viable_j=np.array([], dtype=np.int32),
            SIC_i=np.array([], dtype=np.int32),
            SIC_j=np.array([], dtype=np.int32),
        )
        _log_topology(topo, _wall.time() - t0, topology_mode=topology_mode)
        return topo

    # ── Astrocyte positions ───────────────────────────────────────────────────
    # codes: TOP-APOS-01
    A_pos = rng_a.uniform(0.0, c_max, (Na, 2))

    # Validate topology_mode early — fail fast in pass 1 rather than partway
    # through pass 2.
    if topology_mode not in ('wallach', 'distance'):
        raise ValueError(
            f"build_topology: unknown topology_mode={topology_mode!r}. "
            "Expected 'wallach' or 'distance'."
        )

    # ── Gap-junction connectivity ─────────────────────────────────────────────
    # codes: TOP-GJDST-01 TOP-GJVOR-01
    if topology_mode == 'wallach':
        # Joint Voronoi (≡ Delaunay) over neurons ∪ astrocytes; keep only
        # astrocyte–astrocyte edges; soft cap at `gj_max_dist` µm.
        # Wallach et al. 2014, Fig. 2; De Pittà & Berry 2019, ch. 7, eq. (7.9).
        from ASD_fun_BD_cpp import voronoi_astro_gj_pairs
        GJ_i, GJ_j = voronoi_astro_gj_pairs(N_pos, A_pos,
                                            gj_max_dist=gj_max_dist)
    else:
        # Legacy KDTree radius rule — every pair within `gj_dist` µm.
        tree_a = KDTree(A_pos)
        gj_pairs_set = tree_a.query_pairs(r=gj_dist)        # set of (i, j) with i < j
        if gj_pairs_set:
            gj_arr = np.array(sorted(gj_pairs_set), dtype=np.int32)
            # Make bidirectional.
            GJ_i = np.concatenate([gj_arr[:, 0], gj_arr[:, 1]])
            GJ_j = np.concatenate([gj_arr[:, 1], gj_arr[:, 0]])
        else:
            GJ_i = np.array([], dtype=np.int32)
            GJ_j = np.array([], dtype=np.int32)

    # ── Synapse → Astrocyte connectivity ──────────────────────────────────────
    # codes: TOP-SANEA-01
    bouton_pos = np.column_stack([S_x_syn, S_y_syn])    # (n_syn, 2)

    # codes: TOP-SAGAU-01
    if topology_mode == 'wallach':
        # Each bouton → nearest astrocyte within `stoa_cutoff`. By
        # construction every synapse appears at most once in StoA_i.
        from ASD_fun_BD_cpp import nearest_astro_for_synapse
        StoA_i, StoA_j = nearest_astro_for_synapse(
            bouton_pos, A_pos, stoa_cutoff=stoa_cutoff
        )
    else:
        # Legacy per-astrocyte Gaussian acceptance — a synapse may end up
        # linked to multiple astrocytes.
        tree_s     = KDTree(bouton_pos)
        candidates = tree_s.query_ball_point(A_pos, r=stoa_cutoff, workers=1)

        StoA_i_list, StoA_j_list = [], []
        for aj, syn_indices in enumerate(candidates):
            if not syn_indices:
                continue
            syn_idx = np.array(syn_indices, dtype=np.int32)
            d = np.linalg.norm(bouton_pos[syn_idx] - A_pos[aj], axis=1)
            p = np.exp(-(d ** 2) / (2.0 * stoa_sigma ** 2))
            accept = rng_s.random(len(syn_idx)) < p
            for si in syn_idx[accept]:
                StoA_i_list.append(si)
                StoA_j_list.append(aj)

        StoA_i = np.array(StoA_i_list, dtype=np.int32)
        StoA_j = np.array(StoA_j_list, dtype=np.int32)

    # -- Astrocyte contact gate ----------------------------------------------
    # Every VIABLE (synapse, astrocyte) pair from the topology rule above is
    # retained i.i.d. with probability stoa_gate_p (see docstring). The draw
    # lives on a DEDICATED generator: reusing seed_astro/seed_synapse integers
    # would replay the position/wiring streams as gate marks and correlate the
    # gate with the geometry. stoa_gate_p >= 1.0 consumes NO randomness, so a
    # gate-off run is bit-identical to the pre-gate code path. (Value range
    # already validated at function entry.)
    # codes: TOP-GATE-01
    StoA_viable_i = StoA_i.copy()
    StoA_viable_j = StoA_j.copy()
    # codes: RNG-GATE-01 TOP-GATE-01
    if float(stoa_gate_p) < 1.0 and len(StoA_i) > 0:
        if seed_stoa_gate is not None:
            rng_g = np.random.default_rng(int(seed_stoa_gate))
        else:
            # Deterministic but distinct from every other stream in this build.
            rng_g = np.random.default_rng([int(seed_astro),
                                           int(seed_synapse), 71])
        keep = rng_g.random(len(StoA_i)) < float(stoa_gate_p)
        StoA_i = StoA_i[keep]
        StoA_j = StoA_j[keep]

    # -- Slow-inward-current pairs (SPEC Block 12) ----------------------------
    # Every (astrocyte, neuron) whose cells share a border in the joint
    # Voronoi tessellation, with no distance cap, in both topology modes.
    # No random draw; independent of the synapses and of the contact gate.
    # codes: TOP-SIC-01
    from ASD_fun_BD_cpp import sic_pairs
    SIC_i, SIC_j = sic_pairs(N_pos, A_pos, max_dist=np.inf)   # no cap (author, 2026-11-04)

    # codes: REC-TOPO-01
    topo = dict(
        N_pos=N_pos,
        S_i=S_i, S_j=S_j, S_x_syn=S_x_syn, S_y_syn=S_y_syn,
        A_pos=A_pos,
        GJ_i=GJ_i, GJ_j=GJ_j,
        StoA_i=StoA_i, StoA_j=StoA_j,
        StoA_viable_i=StoA_viable_i, StoA_viable_j=StoA_viable_j,
        SIC_i=SIC_i, SIC_j=SIC_j,
    )
    _log_topology(topo, _wall.time() - t0, topology_mode=topology_mode)
    return topo


def _log_topology(topo: dict, elapsed: float, topology_mode: str = '') -> None:
    """Print a compact topology summary."""
    # codes: STA-PEFF-01
    n_syn  = len(topo['S_i'])
    # codes: STA-LINKS-01
    n_gj   = len(topo['GJ_i'])
    n_stoa = len(topo['StoA_i'])
    Na     = len(topo['A_pos'])
    Nn     = len(topo['N_pos'])
    print(f'[pass 1] Done in {elapsed:.2f} s')
    # codes: STA-PEFF-01
    print(f'         {Nn} neurons     {n_syn} synapses '
          f'(p_actual = {n_syn / max(Nn*(Nn-1), 1):.4f})')
    # codes: STA-LINKS-01
    if Na > 0:
        mode_tag = f' ({topology_mode})' if topology_mode else ''
        n_viable = len(topo.get('StoA_viable_i', topo['StoA_i']))
        gate_tag = (f' (gated: {n_stoa}/{n_viable} viable kept)'
                    if n_viable != n_stoa else '')
        print(f'         {Na} astrocytes  {n_gj} GJ links  '
              f'{n_stoa} StoA links{mode_tag}{gate_tag}')
        if 'SIC_i' in topo:
            n_sic = len(topo['SIC_i'])
            print(f'         {n_sic} SIC pairs '
                  f'({n_sic / max(Nn, 1):.2f} astrocytes per neuron, Block 12)')


# codes: REC-KASY-01
def async_receptor_record_keys(scheme):
    """Receptor-rule key of a run's records (SPEC Block 27), as a dict:
    {'async_receptor_scheme': str(scheme)}, in both modes; ValueError when scheme
    is None or an empty string. A record without the key comes from the earlier
    behaviour (only a presynaptic spike incremented the receptor variables) if
    the driver that wrote it writes the key, or if it was written before
    2026-12-22, when no library had the rule; a record of a keyless driver from
    that date on says nothing about the rule (SPEC Block 27, reading rule)."""
    if scheme is None or str(scheme) == '':
        raise ValueError('async_receptor_record_keys: the scheme of the library is empty '
                         '(%r)' % (scheme,))
    return {'async_receptor_scheme': str(scheme)}


# codes: REC-KSIC-01
def sic_record_keys(mode, n_sic_pairs, sic_scheme):
    """Slow-inward-current keys of a run's records (SPEC Block 12), as a dict.
    Full mode: {'sic_scheme': the scheme of the library the run imported,
    'n_sic_pairs': the number of SIC pairs}. Neuronal mode: {} (no SIC exists;
    the keys are ABSENT, as in stoa_gate_record_keys). A Full-mode record
    without 'sic_scheme' comes from a run before Block 12."""
    if mode == 'Full':
        return {'sic_scheme': str(sic_scheme), 'n_sic_pairs': int(n_sic_pairs)}
    return {}


# codes: REC-KIC-01
def astro_ic_record_keys(mode, astro_ic_scheme):
    """The astrocyte-initial-state key of a run's records (SPEC Block 13):
    {'astro_ic': scheme} in Full mode, {} (absent) under Neuronal. A Full-mode
    record without it started from the quiescent state."""
    if mode == 'Full':
        return {'astro_ic': str(astro_ic_scheme)}
    return {}


# codes: REC-TOPO-01
def save_topology(topo: dict, out_dir: str) -> str:
    """Save topology arrays so the run can be reproduced or inspected."""
    path = os.path.join(out_dir, 'topology.npz')
    np.savez_compressed(path, **topo)
    print(f'[pass 1] Topology saved → {path}')
    return path


# =============================================================================
# Pass 2 — cpp_standalone build + single run
# =============================================================================

def build_and_run(topo: dict, args, params: np.ndarray, sic=None,
                  record=None, astro_ic='driven') -> dict:
    """
    Build the cpp_standalone network from pre-computed topology arrays,
    compile, run once, and return the harvested spike data.

    Parameters
    ----------
    topo : dict
        Output of `build_topology`.
    args : argparse.Namespace
    params : np.ndarray  shape (38,)
    sic : None or False
        None (what main() passes): the slow inward current is on in Full mode
        (SPEC Block 12). False: off -- the SIC-off twin of a demonstration or
        an ablation (sic_demo.py); never used by the pipeline.
    record : None or dict
        None (what main() passes): spikes only. A dict adds state monitors
        (sic_demo.py): 'neurons' (indices) with 'dt_ms' -> V, and I_sic and
        r_sic_tot when the SIC is on, of those neurons; 'all_dt_ms' -> I_sic
        and r_sic_tot of every neuron (SIC on) and, in Full mode, C of every
        astrocyte and G_A of every release unit, and the release times
        (rel_t, rel_i). Returned under 'record' in plain units: t in s, V in
        mV, I in pA, C and G_A in uM.
    astro_ic : 'driven' (what main() uses) or 'quiescent'
        SPEC Block 13. 'driven': every astrocyte starts from the driven state
        for this run's parameters (astro_driven_ics, through run_args).
        'quiescent': the build-time isolated state of before, kept for the
        comparison of the tests only.

    Returns
    -------
    dict with spk_N_t, spk_N_i, spk_A_t, spk_A_i (numpy arrays),
         plus t_compile_s and t_run_s (floats), n_sic_pairs, sic_scheme,
         sic_on, and 'record' when record is given.

    The astrocyte model (SPEC Block 29) is args.astro_set and
    args.astro_exo_flux (build_parser's defaults: FM, off).
    """
    # codes: REG-ASTRO-01
    astro_kw = astro_model_kwargs(args.astro_set, args.astro_exo_flux)
    if sic not in (None, False):
        raise ValueError('build_and_run: sic must be None (on in Full mode) or False, '
                         'got %r' % (sic,))
    if astro_ic not in ('driven', 'quiescent'):
        raise ValueError("build_and_run: astro_ic must be 'driven' or 'quiescent', got %r"
                         % (astro_ic,))
    # ── Brian2 device setup (must precede start_scope and group creation) ────
    from brian2 import (
        set_device, get_device, devices, start_scope,
        defaultclock, Network,
        NeuronGroup, Synapses, SpikeMonitor, StateMonitor,
        second, ms, mV, nS, pA, pF, mmole, umole, msiemens, cm, um,
        BrianLogger, Function, DEFAULT_FUNCTIONS, Equations,
        linked_var, float32,
    )

    # codes: RUN-DEV-01
    set_device('cpp_standalone', build_on_run=False)
    device = get_device()
    device.reinit()
    device.activate(build_on_run=False)

    BrianLogger.suppress_hierarchy('brian2.devices')
    BrianLogger.suppress_hierarchy('brian2.parsing')

    # codes: RUN-DEV-01
    start_scope()
    # SPEC Block 11: network-level draws (V(0), bias_unit, astrocyte IC jitter)
    # from seeds derived from --seed_device (network_key 0 in a single run); the
    # run-level draws from --seed_run, applied by install_run_seed() below.
    # codes: RNG-BUILD-01
    net_seeds = derive_network_seeds(args.seed_device, 0)
    # codes: RNG-VALID-01
    seed_run = None if args.seed_run is None else validate_run_seed(args.seed_run)
    # codes: RNG-BUILD-01
    devices.device.seed(net_seeds['seed_build'])
    # codes: RUN-DT-01
    defaultclock.dt = 0.05 * ms

    print('\n[pass 2] Brian2 cpp_standalone: building groups ...')

    # ── Library import ────────────────────────────────────────────────────────
    lib_dir = args.lib_dir or os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, lib_dir)
    from ASD_fun_BD_cpp import (
        Neuronal_Network, Astrocyte_Group, Gliotransmission,
        Synapse_to_astro, Astro_to_Syn,
        Astro_to_Neuron_SIC, SIC_SCHEME,          # SPEC Block 12
        astro_driven_ics, astro_ic_phases,        # SPEC Block 13
        ASTRO_IC_SCHEME, ASTRO_IC_PARAMS,
        ASYNC_RECEPTOR_SCHEME,                    # SPEC Blocks 26, 27
    )

    # ── Binomial_fun (BINV: inverse-transform sampling) ────────────────────────
    # Draws k ~ Binomial(n, p) by inverting the Binomial CDF with a SINGLE
    # uniform draw, walking the pmf recurrence
    #     pmf_{k+1} = pmf_k * (n - k)/(k + 1) * p/(1 - p),  pmf_0 = (1 - p)^n
    # and returning the first k whose accumulated cdf exceeds U ~ Uniform(0, 1).
    #
    # This REPLACES the former Bernoulli-sum loop  k = sum_{i=1..n} 1[rand() < p].
    # Both are exact samplers of Binomial(n, p); validated statistically
    # equivalent on the cpp_standalone backend (KS p >= 0.5 across the nominal
    # (n, p) grid, and ensemble-equivalent C_async(T) / int Y_S dt in the
    # async-release network). BINV consumes exactly ONE rand() per call instead
    # of up to n, which is the source of the speed-up.
    #
    # q^n is built with a loop of n = floor(x_S/x0) <= floor(1/x0) products (5 at
    # x0 = 0.2, 100 at x0 = 0.01), so no <cmath>/pow dependency is injected into
    # the generated code. At small x0 n is almost never 0, so the sampler draws
    # for every synapse at almost every step and makes the run longer; one pow
    # call costs about as much as the loop, so the code is deliberately left as
    # it is (specs/SPEC.md Block 27; D-032, D-033). The cpp
    # implementation returns double (matches return_unit=1 and the /dt in the
    # `nar` synapse equation); the former returned int.
    # codes: RNG-BINOM-01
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

    # codes: RNG-BINOM-01
    Binomial_fun = Function(
        _binom_py,
        arg_units=[1, 1], return_unit=1,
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

    # codes: RUN-TIME-01
    simtime = args.simtime * second

    # ── Synapse positions as (N, 2) array in µm ───────────────────────────────
    # codes: RUN-POS-01
    syn_positions = np.column_stack([topo['S_x_syn'], topo['S_y_syn']])

    # ── Build neuronal network (explicit (i,j) lists from pass 1) ─────────────
    # codes: RNG-ICS-01 RUN-NEUNT-01
    N, S = Neuronal_Network(
        args.Nn,
        Syn_pdist=None,
        ics=False,
        Simulated_network=args.mode,
        Decay_type='Double_exp',
        synapse_type='facilitating',
        conn_prob_=args.conn_prob,
        seed_neu=net_seeds['seed_ic_neuron'],
        seed_syn=net_seeds['seed_ic_synapse'],
        connections=[topo['S_i'], topo['S_j']],
        Binomial_fun=Binomial_fun,
        syn_positions=syn_positions,
        sic=sic,                         # None: on in Full mode (Block 12)
    )
    # codes: RNG-BIAS-01
    N.bias_unit = '(rand() - 0.5)'   # FROZEN per-neuron unit pattern; I_inj scale set via params
    # codes: RUN-NEUNT-01
    sic_on = 'r_sic_tot' in N.variables

    # Override neuron positions with pass-1 values (µm → metre).
    # This is a set-only operation; we never read them back before run().
    # codes: RUN-POS-01
    N.x = topo['N_pos'][:, 0] * um
    N.y = topo['N_pos'][:, 1] * um

    # codes: REC-SPK-01
    SpikesN = SpikeMonitor(N, name='Spike_monitor_N')

    # codes: RUN-NET-01
    net = Network()

    # codes: REC-SPK-01 RNG-ICS-01 RUN-ASTRO-01 RUN-ATOS-01 RUN-GLIO-01
    # codes: RUN-NET-01 RUN-POS-01 RUN-SIC-01 RUN-STOA-01
    if args.mode == 'Full':
        # ── Astrocyte group ───────────────────────────────────────────────────
        Astro, GJ = Astrocyte_Group(
            args.Na, 'Full',
            seed_astro=net_seeds['seed_ic_astro'],
            ics='steady',
            connections=[topo['GJ_i'], topo['GJ_j']],
            **astro_kw,                      # calcium set, exogenous flux: Block 29
        )
        # Override astrocyte positions with pass-1 values.
        Astro.x_astro = topo['A_pos'][:, 0] * um
        Astro.y_astro = topo['A_pos'][:, 1] * um

        GT = Gliotransmission(args.Na, Astro,
                              ics='jitter', seed_astro=net_seeds['seed_ic_astro'])

        StoA, Connections_list = Synapse_to_astro(
            S, Astro,
            connections=[topo['StoA_i'], topo['StoA_j']],
        )
        AtoS = Astro_to_Syn(GT, S, connections=Connections_list)

        # Slow inward current, always on in Full mode (SPEC Block 12): raises
        # if the neuron group was built without r_sic_tot. Off only for the
        # SIC-off twin of a demonstration (sic=False).
        if sic_on:
            SIC = Astro_to_Neuron_SIC(GT, N, connections=[topo['SIC_i'], topo['SIC_j']])
            n_sic_pairs = int(len(topo['SIC_i']))   # from the pair list, not len(SIC) (standalone)
        else:
            SIC, n_sic_pairs = None, 0

        SpikesA = SpikeMonitor(Astro, name='Spike_monitor_A')

        # same object order as the sweep worker
        net.add([N, S, Astro, GJ, GT, StoA, AtoS] + ([SIC] if SIC is not None else [])
                + [SpikesN, SpikesA])

    else:   # Neuronal
        SpikesA = None
        n_sic_pairs = 0
        net.add([N, S, SpikesN])

    # State monitors for a demonstration (record=...; main() passes none).
    if record is not None:
        rec_idx = np.asarray(record.get('neurons', []), dtype=np.int32)
        v_vars = ['V'] + (['I_sic', 'r_sic_tot'] if sic_on else [])
        if rec_idx.size:
            net.add(StateMonitor(N, v_vars, record=rec_idx, dt=float(record['dt_ms']) * ms,
                                 name='Rec_neurons'))
        if record.get('all_dt_ms') is not None:
            all_dt = float(record['all_dt_ms']) * ms
            if sic_on:
                net.add(StateMonitor(N, ['I_sic', 'r_sic_tot'], record=True, dt=all_dt,
                                     name='Rec_neurons_all'))
            if args.mode == 'Full':
                net.add(StateMonitor(Astro, 'C', record=True, dt=all_dt, name='Rec_astro_C'))
                net.add(StateMonitor(GT, 'G_A', record=True, dt=all_dt, name='Rec_GA'))
        if args.mode == 'Full':
            net.add(SpikeMonitor(GT, name='Rec_release'))     # gliotransmitter releases

    # Run seed (SPEC Block 11): after the last initial value, before net.run().
    # codes: RNG-INST-01
    seed_holder = None
    if seed_run is not None:
        seed_holder = install_run_seed(device, NeuronGroup)
        net.add(seed_holder)

    # ── Compile ───────────────────────────────────────────────────────────────
    print('[pass 2] Compiling cpp_standalone binary ...')
    t0 = _wall.time()
    # codes: RUN-TIME-01
    net.run(simtime)
    device.build(run=False, directory=None)
    t_compile = _wall.time() - t0
    print(f'[pass 2] Compilation finished in {t_compile:.1f} s.')

    # ── Unpack parameter vector ───────────────────────────────────────────────
    # codes: REG-MNEU-01 REG-MSYN-01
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

    # ---- Astrocyte + gliotransmission axes: only in Full mode (groups absent
    #      in Neuronal mode; targeting them would KeyError). ----
    # codes: REG-MAST-01 REG-MIB-01 REG-MSIC-01 RNG-ICS-01 RUN-ASTIC-01
    if args.mode == 'Full':
        run_args.update({
            net['Astrocyte'].O_beta:     params[20] * umole / second,
            net['Astrocyte'].O_3K:       params[21] * umole / second,
            net['Astrocyte'].Omega_5P:   params[22] / second,
            net['Astrocyte'].F:          params[24] * umole / second,
            net['Astrocyte'].I_Theta:    params[25] * umole,
            net['Astrocyte'].omega_I:    params[26] * umole,
            net['Gliot_release'].C_Theta: params[27] * umole,
            net['Gliot_release'].U_A:     params[28],
            net['Gliot_release'].G_T:     params[29] * mmole,
            net['Astrocyte'].O_N:         params[36] / umole / second,
        })
        if astro_kw['exo_flux']:         # SPEC Block 29: axis 23, read only with the flux on
            run_args[net['Astrocyte'].I_bias] = params[23] * umole
        if sic_on:                       # SPEC Block 12: the SIC conductance, axis 37
            run_args[net['Neuron'].g_sic] = params[37] * nS
        if astro_ic == 'driven':         # SPEC Block 13: the driven initial state
            linked = np.zeros(args.Na, dtype=bool)
            linked[np.unique(np.asarray(topo['StoA_j'], dtype=np.int64))] = True
            a_par = {n: float(params[PARAM_NAMES.index(n)]) for n in ASTRO_IC_PARAMS}
            ics, _ = astro_driven_ics(a_par, linked,
                                      astro_ic_phases(args.Na, net_seeds['seed_ic_astro']),
                                      **astro_kw)
            run_args.update({
                net['Astrocyte'].Gamma_A: ics['Gamma_A'],
                net['Astrocyte'].I:       ics['I'] * umole,
                net['Astrocyte'].C:       ics['C'] * umole,
                net['Astrocyte'].h:       ics['h'],
            })

    # ── Execute ───────────────────────────────────────────────────────────────
    print(f'[pass 2] Executing binary '
          f'(simtime={args.simtime:.1f} s, seed_run={args.seed_run}) ...')
    t0 = _wall.time()

    # SPEC Block 11: the run seed travels in run_args and is applied by the C++
    # that install_run_seed() put into main(); check_run_seed() reads back the
    # seed the binary applied. Without --seed_run the run continues the
    # network-level stream (no reseed).
    # codes: RNG-APPLY-01
    if seed_holder is not None:
        run_args[seed_holder.run_seed] = seed_run
    # codes: RUN-TIME-01
    device.run(run_args=run_args)
    # codes: RNG-APPLY-01
    if seed_holder is not None:
        check_run_seed(net, seed_run)
        print(f'[pass 2] run seed {seed_run} applied (read back from the binary).')

    t_run = _wall.time() - t0
    ratio = t_run / args.simtime
    print(f'[pass 2] Done in {t_run:.1f} s  '
          f'(wall-clock/simulated ratio = {ratio:.2f}).')

    # ── Harvest spikes ────────────────────────────────────────────────────────
    # codes: REC-SPK-01
    spk_N_t = np.asarray(net['Spike_monitor_N'].t / second, dtype=np.float32)
    spk_N_i = np.asarray(net['Spike_monitor_N'].i,          dtype=np.int32)

    if SpikesA is not None:
        spk_A_t = np.asarray(net['Spike_monitor_A'].t / second, dtype=np.float32)
        spk_A_i = np.asarray(net['Spike_monitor_A'].i,          dtype=np.int32)
    else:
        spk_A_t = np.array([], dtype=np.float32)
        spk_A_i = np.array([], dtype=np.int32)

    # codes: REC-RUN-01
    return dict(
        spk_N_t=spk_N_t, spk_N_i=spk_N_i,
        spk_A_t=spk_A_t, spk_A_i=spk_A_i,
        t_compile_s=t_compile, t_run_s=t_run,
        seed_build=net_seeds['seed_build'],
        seed_ic_astro=net_seeds['seed_ic_astro'],
        seed_run_applied=(-1 if seed_run is None else seed_run),
        n_sic_pairs=int(n_sic_pairs), sic_scheme=SIC_SCHEME,   # Block 12
        sic_on=bool(sic_on),
        astro_ic=(ASTRO_IC_SCHEME if astro_ic == 'driven' else 'quiescent'),   # Block 13
        **async_receptor_record_keys(ASYNC_RECEPTOR_SCHEME),   # Block 27, both modes
        **({'record': _harvest_record(net, sic_on)} if record is not None else {}),
    )


def _harvest_record(net, sic_on):
    """State monitors of build_and_run(record=...) as plain arrays."""
    from brian2 import second, mV, pA, umole
    out = {}
    names = [o.name for o in net.objects]
    if 'Rec_neurons' in names:
        m = net['Rec_neurons']
        out['t_fine'] = np.asarray(m.t / second)
        out['idx_fine'] = np.asarray(m.record, dtype=np.int32)
        out['V'] = np.asarray(m.V / mV, dtype=np.float32)
        if sic_on:
            out['I_sic_fine'] = np.asarray(m.I_sic / pA, dtype=np.float32)
            out['r_sic_fine'] = np.asarray(m.r_sic_tot, dtype=np.float32)
    if 'Rec_neurons_all' in names:
        m = net['Rec_neurons_all']
        out['t_all'] = np.asarray(m.t / second)
        out['I_sic_all'] = np.asarray(m.I_sic / pA, dtype=np.float32)
        out['r_sic_all'] = np.asarray(m.r_sic_tot, dtype=np.float32)
    if 'Rec_release' in names:
        out['rel_t'] = np.asarray(net['Rec_release'].t / second)
        out['rel_i'] = np.asarray(net['Rec_release'].i, dtype=np.int32)
    if 'Rec_astro_C' in names:
        out['t_astro'] = np.asarray(net['Rec_astro_C'].t / second)
        out['C'] = np.asarray(net['Rec_astro_C'].C / umole, dtype=np.float32)
        out['G_A'] = np.asarray(net['Rec_GA'].G_A / umole, dtype=np.float32)
    return out


# =============================================================================
# Plots
# =============================================================================

_C_NEURON = '#1f4e79'
_C_ASTRO  = '#7b3f00'
_C_GRID   = '#d0d0d0'


def _style_axis(ax, simtime_s, n_units, ylabel, color):
    ax.set_xlim(0.0, simtime_s)
    ax.set_ylim(-0.5, max(n_units - 0.5, 0.5))
    ax.set_xlabel('Time (s)', fontsize=11, labelpad=4)
    ax.set_ylabel(ylabel, fontsize=11, labelpad=4)
    ax.tick_params(axis='both', labelsize=9)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(integer=True, nbins=6))
    ax.xaxis.set_major_locator(ticker.MaxNLocator(nbins=8))
    ax.grid(axis='x', color=_C_GRID, linewidth=0.6, linestyle='--', zorder=0)
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)
    ax.spines['left'].set_color(color)
    ax.spines['bottom'].set_color(color)
    ax.tick_params(colors=color)
    ax.xaxis.label.set_color(color)
    ax.yaxis.label.set_color(color)


def _add_rate_trace(ax, spk_t, simtime_s, n_units, color, bin_s, label):
    """Overlay a population mean firing-rate trace on a twin right axis."""
    # codes: STA-TRACE-01
    bins   = np.arange(0.0, simtime_s + bin_s, bin_s)
    counts, _ = np.histogram(spk_t, bins=bins)
    rate   = counts / (bin_s * max(n_units, 1))
    t_c    = 0.5 * (bins[:-1] + bins[1:])

    ax_r = ax.twinx()
    ax_r.plot(t_c, rate, color=color, alpha=0.45, linewidth=1.2, label=label)
    ax_r.set_ylabel('Mean FR (Hz)', fontsize=9, color=color, labelpad=4)
    ax_r.tick_params(axis='y', labelsize=8, colors=color)
    ax_r.set_ylim(bottom=0.0)
    for spine in ('top', 'left', 'bottom'):
        ax_r.spines[spine].set_visible(False)
    ax_r.spines['right'].set_color(color)
    return ax_r


def plot_neuronal_raster(spk_N_t, spk_N_i, simtime_s, Nn, params,
                         out_path, dpi=200):
    fig, ax = plt.subplots(figsize=(10, 4))
    fig.patch.set_facecolor('white')
    ax.set_facecolor('white')

    if len(spk_N_t):
        cmap  = plt.get_cmap('Blues')
        norm  = plt.Normalize(0, max(Nn - 1, 1))
        ax.scatter(spk_N_t, spk_N_i, c=cmap(norm(spk_N_i)),
                   s=2.5, linewidths=0, alpha=0.7, zorder=3, rasterized=True)
        _add_rate_trace(ax, spk_N_t, simtime_s, Nn,
                        _C_NEURON, bin_s=1.0, label='Mean FR')
    else:
        ax.text(0.5, 0.5, 'No neuronal spikes detected',
                ha='center', va='center', transform=ax.transAxes,
                fontsize=12, color='gray')

    _style_axis(ax, simtime_s, Nn, 'Neuron index', _C_NEURON)

    # codes: STA-MFRN-01
    n_spk   = len(spk_N_t)
    mean_fr = n_spk / (simtime_s * max(Nn, 1))
    ax.text(0.99, 0.97,
            f'{n_spk:,} spikes — mean FR = {mean_fr:.2f} Hz',
            ha='right', va='top', transform=ax.transAxes,
            fontsize=8.5, color=_C_NEURON,
            bbox=dict(fc='white', ec='none', alpha=0.75, pad=2))

    title_p = (f'σ={params[0]:.2f} mV   g_AHP={params[1]:.1f} nS   '
               f'g_na={params[12]:.1f}   g_kd={params[13]:.1f}   '
               f'α_syn={params[11]:.2f}')
    ax.set_title(f'Neuronal raster — {Nn} neurons, {simtime_s:.0f} s\n{title_p}',
                 fontsize=10, pad=8, color=_C_NEURON)

    plt.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches='tight')
    plt.close(fig)
    print(f'[plot] Neuronal raster → {out_path}')


def plot_astrocyte_raster(spk_A_t, spk_A_i, simtime_s, Na, params,
                          out_path, dpi=200):
    fig, ax = plt.subplots(figsize=(10, 3))
    fig.patch.set_facecolor('white')
    ax.set_facecolor('white')

    if len(spk_A_t):
        cmap = plt.get_cmap('Oranges')
        norm = plt.Normalize(0, max(Na - 1, 1))
        ax.scatter(spk_A_t, spk_A_i, c=cmap(norm(spk_A_i)),
                   s=22, marker='D', linewidths=0.4,
                   edgecolors='#4a2000', alpha=0.85,
                   zorder=3, rasterized=True)
        _add_rate_trace(ax, spk_A_t, simtime_s, Na,
                        _C_ASTRO, bin_s=5.0, label='Event rate')
    else:
        ax.text(0.5, 0.5, 'No astrocyte Ca²⁺ events detected',
                ha='center', va='center', transform=ax.transAxes,
                fontsize=12, color='gray')

    _style_axis(ax, simtime_s, Na, 'Astrocyte index', _C_ASTRO)

    # codes: STA-MFRA-01
    n_ev   = len(spk_A_t)
    mean_r = n_ev / (simtime_s * max(Na, 1))
    ax.text(0.99, 0.97,
            f'{n_ev:,} events — mean rate = {mean_r:.4f} Hz',
            ha='right', va='top', transform=ax.transAxes,
            fontsize=8.5, color=_C_ASTRO,
            bbox=dict(fc='white', ec='none', alpha=0.75, pad=2))

    title_p = (f'Tau_Ca={params[4]:.1f} s   '
               f'EC50_ampa={params[2]:.2f}   EC50_nmda={params[3]:.2f}   '
               f'α_syn={params[11]:.2f}')
    ax.set_title(f'Astrocyte Ca²⁺ events — {Na} cells, {simtime_s:.0f} s\n{title_p}',
                 fontsize=10, pad=8, color=_C_ASTRO)

    plt.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches='tight')
    plt.close(fig)
    print(f'[plot] Astrocyte raster → {out_path}')


# =============================================================================
# Topology visualisations
# =============================================================================
# Three complementary views are produced for every topology:
#   1) plot_spatial_layout  — 2D anatomy:    cells + boutons + Voronoi overlay
#   2) plot_spatial_connectivity — 2D wiring: cells + Voronoi + GJ + StoA links
#   3) plot_3d_layered_topology  — 3D layered: neurons / astrocytes z-stacked
#                                  with all link classes (single_run only)
# -----------------------------------------------------------------------------

# Visual palette — colour-blind safe (Wong, 2011), shared across all 3 plots.
_VIZ_NEURON_FACE  = '#1f4e79'   # deep blue
_VIZ_NEURON_EDGE  = '#0a2a40'
_VIZ_ASTRO_FACE   = '#2e7d32'   # green (Wallach Fig. 2 convention)
_VIZ_ASTRO_EDGE   = '#0e3010'
_VIZ_ASTRO_FILL   = '#a5d6a7'   # pale green fill for astrocyte Voronoi cells
_VIZ_NEURON_FILL  = '#fff7eb'   # warm cream fill for neuron Voronoi cells
_VIZ_BOUTON       = '#c62828'   # red dots
_VIZ_VORONOI      = '#9aa0a6'   # gray Voronoi ridges
_VIZ_GJ           = '#f9a825'   # amber GJ links
_VIZ_STOA         = '#6a1b9a'   # purple StoA links


def _voronoi_finite_polygons_2d(vor, radius=None):
    """
    Reconstruct infinite Voronoi regions in a 2D diagram into finite polygons,
    by clipping rays to a large bounding circle of radius `radius`.

    Adapted from a widely-used SciPy cookbook recipe
    (https://gist.github.com/pv/8036995). Returns (regions, vertices) where
    `regions` is a list of vertex-index lists (one polygon per input point),
    and `vertices` is the corresponding (n_vertices, 2) coordinate array.
    """
    if vor.points.shape[1] != 2:
        raise ValueError("voronoi_finite_polygons_2d requires 2D input")

    new_regions = []
    new_vertices = vor.vertices.tolist()
    center = vor.points.mean(axis=0)

    if radius is None:
        radius = float(vor.points.ptp().max()) * 2.0

    # Build ridge map: input point index → list of (other point, v1, v2)
    all_ridges = {}
    for (p1, p2), (v1, v2) in zip(vor.ridge_points, vor.ridge_vertices):
        all_ridges.setdefault(p1, []).append((p2, v1, v2))
        all_ridges.setdefault(p2, []).append((p1, v1, v2))

    for p1, region_idx in enumerate(vor.point_region):
        vertices = vor.regions[region_idx]
        if all(v >= 0 for v in vertices):
            new_regions.append(vertices)
            continue

        ridges = all_ridges.get(p1, [])
        new_region = [v for v in vertices if v >= 0]

        for p2, v1, v2 in ridges:
            if v2 < 0:
                v1, v2 = v2, v1
            if v1 >= 0:
                continue                   # already finite

            # Compute the missing endpoint by extending the bisector.
            t = vor.points[p2] - vor.points[p1]
            t /= np.linalg.norm(t)
            n = np.array([-t[1], t[0]])

            midpoint = vor.points[[p1, p2]].mean(axis=0)
            direction = np.sign(np.dot(midpoint - center, n)) * n
            far_point = vor.vertices[v2] + direction * radius

            new_region.append(len(new_vertices))
            new_vertices.append(far_point.tolist())

        # Sort polygon vertices counter-clockwise around their centroid.
        vs = np.asarray([new_vertices[v] for v in new_region])
        c  = vs.mean(axis=0)
        angles = np.arctan2(vs[:, 1] - c[1], vs[:, 0] - c[0])
        new_region = [new_region[i] for i in np.argsort(angles)]

        new_regions.append(new_region)

    return new_regions, np.asarray(new_vertices)


def _draw_voronoi_overlay(ax, N_pos, A_pos, c_max,
                          fill_astro=True, fill_neuron=False,
                          line_alpha=0.35, line_width=0.4):
    """
    Draw the JOINT Voronoi tessellation of neurons + astrocytes on `ax`,
    clipped to the [0, c_max]² arena. Astrocyte Voronoi cells are lightly
    tinted to make the astrocyte "anatomical domains" visible at a glance,
    in the spirit of Wallach et al. 2014, Fig. 2B/C.

    Cell positions must be supplied as (N, 2) numpy arrays in µm.
    """
    from scipy.spatial import Voronoi
    from matplotlib.patches import Polygon as MplPolygon
    from matplotlib.collections import PatchCollection

    Nn = int(len(N_pos))
    Na = int(len(A_pos))
    if Nn + Na < 3:
        return                                 # cannot build a Voronoi diagram

    points = np.vstack([N_pos, A_pos])
    try:
        vor = Voronoi(points)
    except Exception:
        return                                 # degenerate (all collinear etc.)

    regions, vertices = _voronoi_finite_polygons_2d(vor, radius=4.0 * c_max)

    # Clip polygons to the arena rectangle [0, c_max]² (Sutherland–Hodgman).
    arena = np.array([
        [0.0, 0.0], [c_max, 0.0], [c_max, c_max], [0.0, c_max]
    ])

    astro_patches  = []
    neuron_patches = []
    for pt_idx, region in enumerate(regions):
        if not region:
            continue
        poly = vertices[region]
        poly = _clip_polygon_to_rect(poly, 0.0, 0.0, c_max, c_max)
        if poly is None or len(poly) < 3:
            continue
        if pt_idx >= Nn:
            astro_patches.append(MplPolygon(poly, closed=True))
        else:
            neuron_patches.append(MplPolygon(poly, closed=True))

    if fill_neuron and neuron_patches:
        pc = PatchCollection(neuron_patches, facecolor=_VIZ_NEURON_FILL,
                             edgecolor=_VIZ_VORONOI,
                             linewidths=line_width, alpha=0.55, zorder=0.5)
        ax.add_collection(pc)
    if fill_astro and astro_patches:
        pc = PatchCollection(astro_patches, facecolor=_VIZ_ASTRO_FILL,
                             edgecolor=_VIZ_VORONOI,
                             linewidths=line_width, alpha=0.55, zorder=0.5)
        ax.add_collection(pc)

    if not (fill_astro or fill_neuron):
        # Pure outline mode — draw all polygons' edges in pale gray.
        pc = PatchCollection(astro_patches + neuron_patches,
                             facecolor='none',
                             edgecolor=_VIZ_VORONOI,
                             linewidths=line_width, alpha=line_alpha,
                             zorder=0.5)
        ax.add_collection(pc)


def _clip_polygon_to_rect(poly, xmin, ymin, xmax, ymax):
    """
    Sutherland–Hodgman polygon clipping against an axis-aligned rectangle.
    Returns the clipped polygon as an (n, 2) array, or None if the polygon
    lies entirely outside the rectangle.
    """
    def clip(subject, edge):
        if len(subject) == 0:
            return subject
        output = []
        s = subject[-1]
        for e in subject:
            if _inside(e, edge, xmin, ymin, xmax, ymax):
                if not _inside(s, edge, xmin, ymin, xmax, ymax):
                    output.append(_intersect(s, e, edge, xmin, ymin, xmax, ymax))
                output.append(e)
            elif _inside(s, edge, xmin, ymin, xmax, ymax):
                output.append(_intersect(s, e, edge, xmin, ymin, xmax, ymax))
            s = e
        return output

    subject = list(map(tuple, poly))
    for edge in ('left', 'right', 'bottom', 'top'):
        subject = clip(subject, edge)
        if not subject:
            return None
    return np.asarray(subject)


def _inside(p, edge, xmin, ymin, xmax, ymax):
    if edge == 'left':   return p[0] >= xmin
    if edge == 'right':  return p[0] <= xmax
    if edge == 'bottom': return p[1] >= ymin
    if edge == 'top':    return p[1] <= ymax
    raise ValueError(edge)


def _intersect(p1, p2, edge, xmin, ymin, xmax, ymax):
    # Parametric intersection of the segment p1→p2 with the clip edge.
    x1, y1 = p1
    x2, y2 = p2
    if   edge == 'left':   x, y = xmin, y1 + (y2 - y1) * (xmin - x1) / (x2 - x1)
    elif edge == 'right':  x, y = xmax, y1 + (y2 - y1) * (xmax - x1) / (x2 - x1)
    elif edge == 'bottom': x, y = x1 + (x2 - x1) * (ymin - y1) / (y2 - y1), ymin
    elif edge == 'top':    x, y = x1 + (x2 - x1) * (ymax - y1) / (y2 - y1), ymax
    return (x, y)


def _topology_summary_str(topo, mode, topology_mode=''):
    n_syn  = len(topo['S_i'])
    Nn     = len(topo['N_pos'])
    Na     = len(topo['A_pos']) if mode == 'Full' else 0
    n_gj_u = _count_undirected_pairs(topo.get('GJ_i', []), topo.get('GJ_j', []))
    n_stoa = len(topo.get('StoA_i', []))
    if mode == 'Full':
        tag = f' [{topology_mode}]' if topology_mode else ''
        n_sic = len(topo.get('SIC_i', []))
        return (f'{Nn} neurons · {Na} astrocytes · {n_syn} synapses · '
                f'{n_gj_u} GJ pairs · {n_stoa} StoA links{tag}'
                f' + {n_sic} SIC pairs')
    return f'{Nn} neurons · {n_syn} synapses (Neuronal mode)'


# codes: STA-GJU-01
def _count_undirected_pairs(I, J):
    seen = set()
    for i, j in zip(I, J):
        seen.add((int(min(i, j)), int(max(i, j))))
    return len(seen)


def plot_spatial_layout(topo: dict, c_max: float, mode: str,
                        out_path: str, dpi: int = 200,
                        topology_mode: str = '',
                        also_connectivity: bool = True):
    """
    Anatomy view (2D top-down): joint Voronoi tessellation of neurons +
    astrocytes (astrocyte cells tinted pale green), with all somata and
    boutons drawn on top. This is the "what does the tissue look like?"
    plot — connectivity is drawn on a separate companion figure (see
    `plot_spatial_connectivity` below), unless `also_connectivity=False`.

    Output written to `out_path`. If `also_connectivity=True` (default), the
    companion connectivity plot is written to the same directory with the
    filename derived from `out_path` (e.g. spatial_layout.png →
    spatial_connectivity.png).
    """
    from matplotlib.patches import Rectangle

    fig, ax = plt.subplots(figsize=(9.0, 9.0))
    fig.patch.set_facecolor('white')
    ax.set_facecolor('#fafafa')

    # ── Voronoi tessellation (neurons ∪ astrocytes) ─────────────────────────
    if mode == 'Full' and len(topo['A_pos']):
        _draw_voronoi_overlay(
            ax, topo['N_pos'], topo['A_pos'], c_max,
            fill_astro=True, fill_neuron=False,
            line_alpha=0.5, line_width=0.4,
        )

    # ── Arena boundary ───────────────────────────────────────────────────────
    ax.add_patch(Rectangle((0.0, 0.0), c_max, c_max,
                           fill=False, edgecolor='#666666',
                           linewidth=1.0, linestyle='--', alpha=0.7, zorder=1))

    # ── Boutons (small red dots) ─────────────────────────────────────────────
    n_syn = len(topo['S_i'])
    if n_syn:
        ax.scatter(topo['S_x_syn'], topo['S_y_syn'],
                   s=5, c=_VIZ_BOUTON, alpha=0.55, marker='.',
                   linewidths=0, zorder=2.5,
                   label=f'Boutons ({n_syn})',
                   rasterized=True)

    # ── Somata ───────────────────────────────────────────────────────────────
    if mode == 'Full' and len(topo['A_pos']):
        ax.scatter(topo['A_pos'][:, 0], topo['A_pos'][:, 1],
                   s=85, c=_VIZ_ASTRO_FACE, alpha=0.9, marker='D',
                   edgecolors=_VIZ_ASTRO_EDGE, linewidths=0.8, zorder=4,
                   label=f'Astrocytes ({len(topo["A_pos"])})')

    ax.scatter(topo['N_pos'][:, 0], topo['N_pos'][:, 1],
               s=70, c=_VIZ_NEURON_FACE, alpha=0.9, marker='o',
               edgecolors=_VIZ_NEURON_EDGE, linewidths=0.7, zorder=4,
               label=f'Neurons ({len(topo["N_pos"])})')

    # ── Frame & cosmetics ────────────────────────────────────────────────────
    pad = 0.04 * c_max
    ax.set_xlim(-pad, c_max + pad)
    ax.set_ylim(-pad, c_max + pad)
    ax.set_aspect('equal', adjustable='box')

    ax.set_xlabel('x (µm)', fontsize=11)
    ax.set_ylabel('y (µm)', fontsize=11)
    ax.tick_params(axis='both', labelsize=9)
    ax.grid(True, color='#ececec', linewidth=0.5, linestyle=':', zorder=0)
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)
    ax.spines['left'].set_color('#444444')
    ax.spines['bottom'].set_color('#444444')

    ax.set_title('Network anatomy — joint Voronoi tessellation\n'
                 + _topology_summary_str(topo, mode, topology_mode),
                 fontsize=11, pad=10, color='#222222')

    leg = ax.legend(loc='upper right', fontsize=9, framealpha=0.92,
                    facecolor='white', edgecolor='#cccccc')
    leg.set_zorder(5)

    plt.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches='tight')
    plt.close(fig)
    print(f'[plot] Spatial anatomy → {out_path}')

    # Companion connectivity figure
    if also_connectivity:
        base, ext = os.path.splitext(out_path)
        if base.endswith('_layout'):
            base = base[: -len('_layout')]
        conn_path = base + '_connectivity' + ext
        plot_spatial_connectivity(topo, c_max=c_max, mode=mode,
                                  out_path=conn_path, dpi=dpi,
                                  topology_mode=topology_mode)


def plot_spatial_connectivity(topo: dict, c_max: float, mode: str,
                              out_path: str, dpi: int = 200,
                              topology_mode: str = ''):
    """
    Connectivity view (2D top-down). Same arena + same Voronoi tessellation
    as `plot_spatial_layout`, but cells and boutons are desaturated and the
    GJ links (astrocyte ↔ astrocyte, amber) plus the StoA links (bouton →
    astrocyte, purple) are drawn on top to make the wiring legible.
    """
    from matplotlib.patches import Rectangle

    fig, ax = plt.subplots(figsize=(9.0, 9.0))
    fig.patch.set_facecolor('white')
    ax.set_facecolor('#fafafa')

    # Faint Voronoi backdrop (outline only, no fill).
    if mode == 'Full' and len(topo['A_pos']):
        _draw_voronoi_overlay(
            ax, topo['N_pos'], topo['A_pos'], c_max,
            fill_astro=False, fill_neuron=False,
            line_alpha=0.28, line_width=0.35,
        )

    ax.add_patch(Rectangle((0.0, 0.0), c_max, c_max,
                           fill=False, edgecolor='#666666',
                           linewidth=1.0, linestyle='--', alpha=0.7, zorder=1))

    # ── StoA links (bouton → astrocyte, drawn first, lightest) ──────────────
    if mode == 'Full' and len(topo.get('StoA_i', [])):
        for si, aj in zip(topo['StoA_i'], topo['StoA_j']):
            ax.plot([topo['S_x_syn'][si], topo['A_pos'][aj, 0]],
                    [topo['S_y_syn'][si], topo['A_pos'][aj, 1]],
                    color=_VIZ_STOA, alpha=0.35, linewidth=0.45, zorder=2)

    # ── GJ links (deduplicate bidirectional) ────────────────────────────────
    n_gj_unique = 0
    if mode == 'Full' and len(topo.get('GJ_i', [])):
        seen = set()
        for i, j in zip(topo['GJ_i'], topo['GJ_j']):
            key = (int(min(i, j)), int(max(i, j)))
            if key in seen:
                continue
            seen.add(key)
            ax.plot([topo['A_pos'][i, 0], topo['A_pos'][j, 0]],
                    [topo['A_pos'][i, 1], topo['A_pos'][j, 1]],
                    color=_VIZ_GJ, alpha=0.85, linewidth=1.6, zorder=3)
        n_gj_unique = len(seen)

    # ── Desaturated somata + boutons (background context) ───────────────────
    n_syn = len(topo['S_i'])
    if n_syn:
        ax.scatter(topo['S_x_syn'], topo['S_y_syn'],
                   s=3, c=_VIZ_BOUTON, alpha=0.25, marker='.',
                   linewidths=0, zorder=2.5, rasterized=True)

    if mode == 'Full' and len(topo['A_pos']):
        ax.scatter(topo['A_pos'][:, 0], topo['A_pos'][:, 1],
                   s=85, c=_VIZ_ASTRO_FACE, alpha=0.85, marker='D',
                   edgecolors=_VIZ_ASTRO_EDGE, linewidths=0.8, zorder=4)

    ax.scatter(topo['N_pos'][:, 0], topo['N_pos'][:, 1],
               s=55, c=_VIZ_NEURON_FACE, alpha=0.55, marker='o',
               edgecolors=_VIZ_NEURON_EDGE, linewidths=0.5, zorder=3.5)

    # ── Legend (proxy artists for the links) ────────────────────────────────
    from matplotlib.lines import Line2D
    legend_items = [
        Line2D([], [], color=_VIZ_GJ, linewidth=2.0,
               label=f'Astrocyte–astrocyte GJ ({n_gj_unique})'),
        Line2D([], [], color=_VIZ_STOA, linewidth=1.0, alpha=0.7,
               label=f'Bouton→astrocyte ({len(topo.get("StoA_i", []))})'),
        Line2D([], [], color=_VIZ_NEURON_FACE, marker='o', linewidth=0,
               markeredgecolor=_VIZ_NEURON_EDGE,
               label=f'Neurons ({len(topo["N_pos"])})'),
    ]
    if mode == 'Full' and len(topo['A_pos']):
        legend_items.insert(
            2,
            Line2D([], [], color=_VIZ_ASTRO_FACE, marker='D', linewidth=0,
                   markeredgecolor=_VIZ_ASTRO_EDGE,
                   label=f'Astrocytes ({len(topo["A_pos"])})'),
        )

    pad = 0.04 * c_max
    ax.set_xlim(-pad, c_max + pad)
    ax.set_ylim(-pad, c_max + pad)
    ax.set_aspect('equal', adjustable='box')

    ax.set_xlabel('x (µm)', fontsize=11)
    ax.set_ylabel('y (µm)', fontsize=11)
    ax.tick_params(axis='both', labelsize=9)
    ax.grid(True, color='#ececec', linewidth=0.5, linestyle=':', zorder=0)
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)
    ax.spines['left'].set_color('#444444')
    ax.spines['bottom'].set_color('#444444')

    ax.set_title('Network connectivity — GJ + synapse→astrocyte links\n'
                 + _topology_summary_str(topo, mode, topology_mode),
                 fontsize=11, pad=10, color='#222222')

    leg = ax.legend(handles=legend_items, loc='upper right', fontsize=9,
                    framealpha=0.92, facecolor='white', edgecolor='#cccccc')
    leg.set_zorder(5)

    plt.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches='tight')
    plt.close(fig)
    print(f'[plot] Spatial connectivity → {out_path}')


def plot_3d_layered_topology(topo: dict, c_max: float, mode: str,
                             out_path: str, dpi: int = 200,
                             topology_mode: str = ''):
    """
    3D layered view of the topology. Neurons live in the z = 0 plane,
    astrocytes in the z = +z_astro plane. All four link classes are drawn:

        • neuron ↔ neuron synapses   — green dashed, very faint
        • astrocyte ↔ astrocyte GJC  — amber, thick
        • bouton → astrocyte         — purple, thin, crossing planes
        • bouton dots                — red, in the neuron plane

    Cells in each plane are also outlined with their joint Voronoi
    tessellation, projected onto the corresponding z-plane.

    Pure numpy — no Brian2 dependency.
    """
    from mpl_toolkits.mplot3d import Axes3D                       # noqa: F401
    from matplotlib.patches import Rectangle
    import mpl_toolkits.mplot3d.art3d as art3d

    Z_NEU   = 0.0
    Z_ASTRO = 0.45 * c_max     # vertical separation set to ~half the arena;
                               # large enough to read, small enough that
                               # bouton→astrocyte links aren't near-vertical.

    fig = plt.figure(figsize=(11.5, 9.0))
    ax = fig.add_subplot(111, projection='3d')
    fig.patch.set_facecolor('white')
    try:
        ax.set_facecolor('white')
    except Exception:
        pass

    # Reduce panel/grid prominence so the data dominates.
    try:
        ax.xaxis.pane.set_facecolor((1, 1, 1, 0))
        ax.yaxis.pane.set_facecolor((1, 1, 1, 0))
        ax.zaxis.pane.set_facecolor((1, 1, 1, 0))
        ax.xaxis.pane.set_edgecolor('#dddddd')
        ax.yaxis.pane.set_edgecolor('#dddddd')
        ax.zaxis.pane.set_edgecolor('#dddddd')
    except Exception:
        pass
    ax.grid(True, linestyle=':', linewidth=0.4, color='#cccccc', alpha=0.6)

    # ── Voronoi tessellation, projected onto each plane ─────────────────────
    if mode == 'Full' and len(topo['A_pos']):
        _draw_voronoi_3d_at_z(ax, topo['N_pos'], topo['A_pos'], c_max,
                              z=Z_NEU,   which='neuron')
        _draw_voronoi_3d_at_z(ax, topo['N_pos'], topo['A_pos'], c_max,
                              z=Z_ASTRO, which='astro')

    # Plane outlines (thin gray rectangles flush with each z layer).
    for z, color in ((Z_NEU, '#999999'), (Z_ASTRO, '#999999')):
        rect = Rectangle((0.0, 0.0), c_max, c_max,
                         fill=False, edgecolor=color, linewidth=0.8,
                         linestyle='--', alpha=0.5)
        ax.add_patch(rect)
        art3d.pathpatch_2d_to_3d(rect, z=z, zdir='z')

    # ── Neuron ↔ neuron synapses (very faint, green dashed) ────────────────
    if len(topo['S_i']):
        for si, sj in zip(topo['S_i'], topo['S_j']):
            ax.plot([topo['N_pos'][si, 0], topo['N_pos'][sj, 0]],
                    [topo['N_pos'][si, 1], topo['N_pos'][sj, 1]],
                    [Z_NEU, Z_NEU],
                    color='#2e7d32', alpha=0.06,
                    linewidth=0.4, linestyle='--', zorder=1)

    # ── Bouton → astrocyte links (purple, crossing planes) ─────────────────
    if mode == 'Full' and len(topo.get('StoA_i', [])):
        for si, aj in zip(topo['StoA_i'], topo['StoA_j']):
            ax.plot([topo['S_x_syn'][si], topo['A_pos'][aj, 0]],
                    [topo['S_y_syn'][si], topo['A_pos'][aj, 1]],
                    [Z_NEU, Z_ASTRO],
                    color=_VIZ_STOA, alpha=0.45, linewidth=0.6, zorder=2)

    # ── Astrocyte ↔ astrocyte GJC (amber, thick, in the astro plane) ───────
    n_gj_unique = 0
    if mode == 'Full' and len(topo.get('GJ_i', [])):
        seen = set()
        for i, j in zip(topo['GJ_i'], topo['GJ_j']):
            key = (int(min(i, j)), int(max(i, j)))
            if key in seen:
                continue
            seen.add(key)
            ax.plot([topo['A_pos'][i, 0], topo['A_pos'][j, 0]],
                    [topo['A_pos'][i, 1], topo['A_pos'][j, 1]],
                    [Z_ASTRO, Z_ASTRO],
                    color=_VIZ_GJ, alpha=0.95, linewidth=2.0, zorder=3)
        n_gj_unique = len(seen)

    # ── Boutons in the neuron plane (red dots) ─────────────────────────────
    if len(topo['S_i']):
        ax.scatter(topo['S_x_syn'], topo['S_y_syn'],
                   np.full(len(topo['S_x_syn']), Z_NEU),
                   c=_VIZ_BOUTON, s=4, alpha=0.55,
                   marker='.', linewidths=0, zorder=4)

    # ── Neurons & astrocytes ───────────────────────────────────────────────
    ax.scatter(topo['N_pos'][:, 0], topo['N_pos'][:, 1],
               np.full(len(topo['N_pos']), Z_NEU),
               c=_VIZ_NEURON_FACE, s=55, alpha=0.95, marker='o',
               edgecolors=_VIZ_NEURON_EDGE, linewidths=0.7, zorder=5,
               label=f'Neurons ({len(topo["N_pos"])})')

    if mode == 'Full' and len(topo['A_pos']):
        ax.scatter(topo['A_pos'][:, 0], topo['A_pos'][:, 1],
                   np.full(len(topo['A_pos']), Z_ASTRO),
                   c=_VIZ_ASTRO_FACE, s=85, alpha=0.95, marker='D',
                   edgecolors=_VIZ_ASTRO_EDGE, linewidths=0.8, zorder=6,
                   label=f'Astrocytes ({len(topo["A_pos"])})')

    # ── Legend (proxy artists with link colours) ───────────────────────────
    from matplotlib.lines import Line2D
    proxies = [
        Line2D([], [], color=_VIZ_NEURON_FACE, marker='o', linewidth=0,
               markeredgecolor=_VIZ_NEURON_EDGE,
               label=f'Neurons ({len(topo["N_pos"])})'),
    ]
    if mode == 'Full' and len(topo['A_pos']):
        proxies += [
            Line2D([], [], color=_VIZ_ASTRO_FACE, marker='D', linewidth=0,
                   markeredgecolor=_VIZ_ASTRO_EDGE,
                   label=f'Astrocytes ({len(topo["A_pos"])})'),
            Line2D([], [], color=_VIZ_GJ, linewidth=2.0,
                   label=f'GJ links ({n_gj_unique})'),
            Line2D([], [], color=_VIZ_STOA, linewidth=1.0, alpha=0.7,
                   label=f'Bouton→astrocyte ({len(topo.get("StoA_i", []))})'),
        ]
    proxies.append(
        Line2D([], [], color='#2e7d32', linewidth=0.9, linestyle='--', alpha=0.55,
               label=f'Synapses ({len(topo["S_i"])})')
    )
    ax.legend(handles=proxies, loc='upper left', fontsize=9,
              framealpha=0.92, facecolor='white', edgecolor='#cccccc')

    # ── Axes ───────────────────────────────────────────────────────────────
    pad = 0.04 * c_max
    ax.set_xlim(-pad, c_max + pad)
    ax.set_ylim(-pad, c_max + pad)
    ax.set_zlim(-0.1 * c_max, Z_ASTRO + 0.1 * c_max)

    ax.set_xlabel('x (µm)', fontsize=10, labelpad=8)
    ax.set_ylabel('y (µm)', fontsize=10, labelpad=8)
    ax.set_zlabel('layer (a.u.)', fontsize=10, labelpad=4)

    ax.set_title('Layered network topology — neurons / astrocytes\n'
                 + _topology_summary_str(topo, mode, topology_mode),
                 fontsize=11, pad=14, color='#222222')

    # Slightly elevated view angle for readability.
    ax.view_init(elev=24, azim=-55)

    plt.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches='tight')
    plt.close(fig)
    print(f'[plot] 3D layered topology → {out_path}')


def _add_collection3d_fixed_limits(ax, collection):
    """Add a 3-D collection without autoscaling the axes (SPEC Block 34).

    The caller sets the axis limits itself. With polygons of different
    lengths matplotlib keeps the vertices in an array made with numpy.empty
    and autoscales on all of it, unused rows included, so the limits could
    come out NaN at random ("Axis limits cannot be NaN or Inf"). A
    matplotlib without the `autolim` parameter does not autoscale here.
    """
    try:
        ax.add_collection3d(collection, autolim=False)
    except TypeError as exc:
        if 'autolim' not in str(exc):
            raise
        ax.add_collection3d(collection)


def _draw_voronoi_3d_at_z(ax, N_pos, A_pos, c_max, z, which):
    """
    Project the joint (neurons ∪ astrocytes) Voronoi tessellation onto a
    horizontal plane at height z, drawing only the polygons of one cell
    class (`which='astro'` or `'neuron'`) as tinted polygons.
    """
    from scipy.spatial import Voronoi
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    Nn = int(len(N_pos))
    Na = int(len(A_pos))
    if Nn + Na < 3:
        return

    points = np.vstack([N_pos, A_pos])
    try:
        vor = Voronoi(points)
    except Exception:
        return

    regions, vertices = _voronoi_finite_polygons_2d(vor, radius=4.0 * c_max)

    polys_3d = []
    for pt_idx, region in enumerate(regions):
        if not region:
            continue
        if which == 'astro'  and pt_idx <  Nn:
            continue
        if which == 'neuron' and pt_idx >= Nn:
            continue
        poly = vertices[region]
        poly = _clip_polygon_to_rect(poly, 0.0, 0.0, c_max, c_max)
        if poly is None or len(poly) < 3:
            continue
        polys_3d.append([(p[0], p[1], z) for p in poly])

    if not polys_3d:
        return

    face = _VIZ_ASTRO_FILL if which == 'astro' else _VIZ_NEURON_FILL
    pc3 = Poly3DCollection(polys_3d, facecolors=face, edgecolors=_VIZ_VORONOI,
                           linewidths=0.3, alpha=0.32)
    _add_collection3d_fixed_limits(ax, pc3)


# =============================================================================
# Summary
# =============================================================================

def write_summary(path, args, params, topo, results):
    # codes: STA-PEFF-01
    n_syn  = len(topo['S_i'])
    # codes: STA-LINKS-01
    n_gj   = len(topo['GJ_i'])
    n_stoa = len(topo['StoA_i'])

    # codes: REC-KASY-01 STA-LINKS-01 STA-PEFF-01
    lines = [
        '=' * 62,
        'HPC_single_run — run summary',
        '=' * 62,
        '',
        '  Network',
        f'    Mode              : {args.mode}',
        *([f'    Astrocyte model   : calcium set {args.astro_set}, exogenous IP3 flux '
           f'{args.astro_exo_flux}'] if args.mode == 'Full' else []),
        f'    Nn / Na           : {args.Nn} / {args.Na}',
        f'    Synapses          : {n_syn}  '
        f'(p_eff = {n_syn / max(args.Nn*(args.Nn-1), 1):.4f}, '
        + (f'target = {args.conn_prob:.4f})' if args.conn_rule == 'flat'
           else 'rule = weibull)'),
        f'    Gap junctions     : {n_gj}',
        f'    SIC pairs         : {len(topo.get("SIC_i", []))}  (Block 12)',
        f'    Async receptors   : {results["async_receptor_scheme"]}  (Block 26)',
        f'    StoA links        : {n_stoa}'
        + (f'  (gate p={args.stoa_gate_p:.3f}: '
           f'{n_stoa}/{len(topo.get("StoA_viable_i", topo["StoA_i"]))} viable kept)'
           if float(args.stoa_gate_p) < 1.0 else ''),
        '',
        '  Connectivity geometry',
        f'    Arena             : [{args.c_max:.0f} µm]²',
        f'    conn_rule         : {args.conn_rule}',
        (f'    conn_prob         : {args.conn_prob}  (flat Bernoulli)'
         if args.conn_rule == 'flat' else
         f'    weibull kernel    : p0={args.p0_conn}  d0={args.d0_conn} µm  '
         f'beta={args.beta_conn}  periodic={args.conn_periodic}'),
        f'    bouton placement  : chi²(4) Sholl PDF from synapse_pdist.csv',
        f'    displ_bias        : {args.displ_bias} µm',
        f'    gj_dist           : {args.gj_dist} µm',
        f'    stoa_cutoff       : {args.stoa_cutoff} µm',
        f'    stoa_sigma        : {args.stoa_sigma} µm',
        '',
        '  Simulation',
        f'    Simtime           : {args.simtime:.1f} s',
        f'    seed_device       : {args.seed_device}',
        f'    seed_neuron       : {args.seed_neuron}',
        f'    seed_synapse      : {args.seed_synapse}',
        f'    seed_astro        : {args.seed_astro}',
        f'    seed_run          : {args.seed_run}',
        '',
        '  Parameter vector',
    ]

    for name, unit, val in zip(PARAM_NAMES, PARAM_UNITS, params):
        note = ('  (not read: the exogenous IP3 flux is off)'
                if name in EXO_FLUX_PARAMS and args.astro_exo_flux == 'off' else '')
        lines.append(f'    {name:<14s} = {val:>12.6g}  [{unit}]{note}')

    Nn, Na = args.Nn, args.Na
    spk_N_t = results['spk_N_t']
    spk_A_t = results['spk_A_t']

    # codes: STA-MFRA-01 STA-MFRN-01
    lines += [
        '',
        '  Spike statistics',
        f'    Neuronal spikes   : {len(spk_N_t):,}',
        f'    Mean neuron FR    : {len(spk_N_t) / (args.simtime * max(Nn, 1)):.4f} Hz',
        f'    Astro events      : {len(spk_A_t):,}',
        f'    Mean astro rate   : '
        f'{len(spk_A_t) / (args.simtime * max(Na, 1)):.6f} Hz',
        '',
        '  Wall-clock times',
        f'    Pass 1 (topology) : {results.get("t_topo_s", 0.0):.2f} s',
        f'    Pass 2 compile    : {results["t_compile_s"]:.1f} s',
        f'    Pass 2 run        : {results["t_run_s"]:.1f} s',
        f'    wc/sim ratio      : {results["t_run_s"] / args.simtime:.3f}',
        '',
        '  Output directory',
        f'    {args.out_dir}',
        '',
        '=' * 62,
    ]

    with open(path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print(f'[summary] Written → {path}')


# =============================================================================
# Entry point
# =============================================================================

# codes: TOP-PSRC-01
def _syn_pdist_candidates(args) -> list:
    """Ordered candidate paths for synapse_pdist.csv:
      1. explicit --syn_pdist_csv path
      2. <lib_dir>/synapse_pdist.csv
      3. <script_dir>/synapse_pdist.csv
    """
    candidates = []
    if getattr(args, 'syn_pdist_csv', None) is not None:
        candidates.append(args.syn_pdist_csv)
    lib_dir    = args.lib_dir or os.path.dirname(os.path.abspath(__file__))
    script_dir = os.path.dirname(os.path.abspath(__file__))
    candidates.append(os.path.join(lib_dir,    'synapse_pdist.csv'))
    candidates.append(os.path.join(script_dir, 'synapse_pdist.csv'))
    return candidates


# codes: TOP-PSRC-01
def _find_syn_pdist_csv(args):
    """Return the first existing synapse_pdist.csv candidate path, else None.
    Pure path resolution — does NOT load the file (used for run provenance so
    job_args.json can record the file actually used instead of a bare null)."""
    for path in _syn_pdist_candidates(args):
        if path and os.path.isfile(path):
            return path
    return None


def _resolve_syn_pdist_csv(args) -> 'pandas.DataFrame':
    """
    Locate and load synapse_pdist.csv (see _syn_pdist_candidates for the order).
    The resolved path is stashed in df.attrs['source_path'] for provenance.
    """
    # codes: TOP-PSRC-01
    import pandas as pd

    path = _find_syn_pdist_csv(args)
    if path is None:
        raise FileNotFoundError(
            'synapse_pdist.csv not found. Searched: '
            + '; '.join(c for c in _syn_pdist_candidates(args) if c)
            + '. Provide it via --syn_pdist_csv PATH or place it next to '
              'ASD_fun_BD_cpp.py.'
        )
    print(f'[pass 1] Loading synapse_pdist.csv from: {path}')
    df = pd.read_csv(path)
    for required in ('Syn_prob', 'Radius_val'):
        if required not in df.columns:
            raise ValueError(
                f"{path}: missing required column '{required}'. "
                f"Got columns: {list(df.columns)}")
    df.attrs['source_path'] = path
    return df


def main():
    parser = build_parser()
    args   = parser.parse_args()
    params = resolve_params(args)

    os.makedirs(args.out_dir, exist_ok=True)

    # ── Fixed-density population sizing (no-op unless --density is given) ─────
    # codes: TOP-CALL-01
    args.Nn, args.Na = resolve_population_from_density(
        args.Nn, args.Na, args.c_max,
        density=args.density, density_astro=args.density_astro)

    # ── Load Syn_pdist CSV (required for chi²(4) Sholl bouton placement) ─────
    syn_prob_csv = _resolve_syn_pdist_csv(args)

    # ── Pass 1: topology ─────────────────────────────────────────────────────
    t0_topo = _wall.time()
    # codes: TOP-CALL-01
    topo = build_topology(
        Nn=args.Nn, Na=(args.Na if args.mode == 'Full' else 0),
        c_max=args.c_max,
        conn_prob=args.conn_prob,
        syn_prob_csv=syn_prob_csv,
        displ_bias=args.displ_bias,
        gj_dist=args.gj_dist,
        stoa_cutoff=args.stoa_cutoff,
        stoa_sigma=args.stoa_sigma,
        seed_neuron=args.seed_neuron,
        seed_synapse=args.seed_synapse,
        seed_astro=args.seed_astro,
        mode=args.mode,
        topology_mode=args.topology_mode,
        gj_max_dist=args.gj_max_dist,
        conn_rule=args.conn_rule,
        p0_conn=args.p0_conn,
        d0_conn=args.d0_conn,
        beta_conn=args.beta_conn,
        conn_periodic=args.conn_periodic,
        stoa_gate_p=args.stoa_gate_p,
        seed_stoa_gate=args.seed_stoa_gate,
    )
    t_topo = _wall.time() - t0_topo
    save_topology(topo, args.out_dir)

    # ── Spatial layout plots (independent of pass 2 — done up-front so the
    #    user has a visual sanity check even if the simulation later fails) ──
    plot_spatial_layout(
        topo, c_max=args.c_max, mode=args.mode,
        out_path=os.path.join(args.out_dir, 'spatial_layout.png'),
        dpi=args.dpi,
        topology_mode=args.topology_mode,
        also_connectivity=True,
    )
    plot_3d_layered_topology(
        topo, c_max=args.c_max, mode=args.mode,
        out_path=os.path.join(args.out_dir, 'spatial_layout_3d.png'),
        dpi=args.dpi,
        topology_mode=args.topology_mode,
    )

    # ── Pass 2: build, compile, run ───────────────────────────────────────────
    results = build_and_run(topo, args, params)
    results['t_topo_s'] = t_topo

    # ── Save spike data ───────────────────────────────────────────────────────
    # codes: REC-NPZ-01
    npz_path = os.path.join(args.out_dir, 'iter_0000000.npz')
    np.savez_compressed(
        npz_path,
        params=params,
        spk_N_t=results['spk_N_t'],
        spk_N_i=results['spk_N_i'],
        spk_A_t=results['spk_A_t'],
        spk_A_i=results['spk_A_i'],
        # SPEC Block 11: the seed the binary applied (read back; -1 = no reseed)
        seed_run=np.int64(results['seed_run_applied']),
        seed_build=np.int64(results['seed_build']),
        seed_ic_astro=np.int64(results['seed_ic_astro']),
        seed_device=np.int64(args.seed_device),
        rng_scheme=np.array(RNG_SCHEME),
        # SPEC Block 29: the astrocyte model (absent under Neuronal)
        **{_k: np.array(_v) for _k, _v in
           astro_model_record_keys(args.mode, args.astro_set, args.astro_exo_flux).items()},
        # SPEC Block 12: SIC provenance (absent under Neuronal)
        **{_k: np.array(_v) for _k, _v in
           sic_record_keys(args.mode, results['n_sic_pairs'],
                           results['sic_scheme']).items()},
        # SPEC Block 13: the astrocytes' initial state (absent under Neuronal)
        **{_k: np.array(_v) for _k, _v in
           astro_ic_record_keys(args.mode, results['astro_ic']).items()},
        # SPEC Block 27: the receptor rule of the library (in both modes)
        **{_k: np.array(_v) for _k, _v in
           async_receptor_record_keys(results['async_receptor_scheme']).items()},
    )
    print(f'[data]  Spike data saved → {npz_path}')

    # ── Plots ─────────────────────────────────────────────────────────────────
    plot_neuronal_raster(
        results['spk_N_t'], results['spk_N_i'],
        args.simtime, args.Nn, params,
        out_path=os.path.join(args.out_dir, 'raster_neurons.png'),
        dpi=args.dpi,
    )
    if args.mode == 'Full':
        plot_astrocyte_raster(
            results['spk_A_t'], results['spk_A_i'],
            args.simtime, args.Na, params,
            out_path=os.path.join(args.out_dir, 'raster_astrocytes.png'),
            dpi=args.dpi,
        )

    # ── Summary ───────────────────────────────────────────────────────────────
    write_summary(
        os.path.join(args.out_dir, 'run_summary.txt'),
        args, params, topo, results,
    )

    print('\n[done] All outputs written to', args.out_dir)


if __name__ == '__main__':
    main()
