#!/usr/bin/env python3
"""neuron_sweep_analysis.py -- should Cm, VR or VA be freed? (SPEC Block 28, D-035, D-037)

Reads the chunk campaigns of the neuron sweep (one run per base vector x axis
x level, and one base run per vector) and scores every axis twice:

    E  effect share: the share of base vectors (networks) in which the axis
       changes a read-out by at least the minimal effect, among the read-outs
       whose level effect is significant across the vectors (Friedman test,
       Holm-adjusted over all the tested (axis, read-out) pairs)
    N  share not imitated: the share of base vectors in which a level of the
       axis moves the read-outs to a place that the sum of the other free
       axes' one-parameter displacement curves cannot reach

A candidate is freed when E >= e_min and N >= n_min (SweepRule).

    python3 neuron_sweep_analysis.py --campaigns 'campaign_replay_neursweep_c*' \
        --sets 'neursweep_sets/neursweep_c*.csv' \
        --manifest neursweep_sets/neursweep_manifest.json --out neursweep_results

--runs_csv FILE reads a runs table written earlier in place of the campaigns.
Writes runs.csv, z.csv, axis_tests.csv, network_effects.csv, imitation.csv,
scores.csv, scores.png, report.txt.  Exit status 0; 2 for bad arguments, a
missing or inconsistent input, or no base run.
Last line: "[neursweep-analysis] <n> runs, <b> base vectors; freed: <axes or
none>; summary in <out>".
Pure ASCII, LF line endings.
"""
import argparse
import glob
import json
import os
import sys
import time
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats
from scipy.interpolate import PchipInterpolator, PPoly
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import synaptic_sweep_analysis as SA   # noqa: E402

READOUTS = SA.RASTER + SA.ELECTRODES   # the twelve read-outs, j = 1 .. 12
N_LEVELS = 5                           # l = 0 .. 4, the design of the sweep
BASE = 'base'                          # sweep_axis of a base run
CANDIDATES = 'Cm,VR,VA'
REFERENCES = 'Sigma,gbarA,delta_gA,tauA'
PARAMS_PREFIX = 'params37_'
FLOOR = float(np.log10(SA.LOG_EPS))     # z of a log read-out that is 0
FLOOR_TOL = 1e-9                       # at the floor: z <= FLOOR + FLOOR_TOL
SAME_COORD = 1e-9                      # base point left out when this close to a level (of the box width)
TOL_STARTS = 1e-6                      # ftol, xtol, gtol of least_squares from every start (box scaled to [0, 1])
TOL_BEST = 1e-10                       # the same, when the smallest result is taken to convergence
LEVEL_RTOL = 1e-12                     # sets files against the manifest (both written with 17 digits)


@dataclass(frozen=True)
class SweepRule:
    """Settings of the rule (SPEC Block 28). All dimensionless."""
    q_max: float = 0.05        # level of the Holm-adjusted test across vectors
    fold_min: float = 1.2      # minimal effect of a log read-out (fold change)
    diff_min: float = 0.05     # minimal effect of a linear read-out (difference)
    min_blocks: int = 10       # vectors needed for a test across vectors
    min_readouts: int = 6      # read-outs needed to assess a level
    rms_min: float = 1.0       # a new level: rms displacement, in minimal effects
    u_min: float = 0.5         # a new level: share of D2 left after the best imitation
    e_min: float = 0.5         # decision: effect share
    n_min: float = 0.25        # decision: share not imitated


# ---------------------------------------------------------------- analysis ---

def minimal_effects(rule=SweepRule()):
    """(12,) array e_j on the z scale: log10(fold_min) or diff_min."""
    return np.array([rule.diff_min if k in SA.LINEAR else np.log10(rule.fold_min) for k in READOUTS])


def z_table(runs):
    """runs (Block 21's runs table) -> DataFrame: base, axis, level, n_runs and
    the twelve read-outs on Block 21's scale; base runs have axis 'base'.
    Several runs of one set_id are averaged on this scale, read-out by
    read-out over the runs that have it; n_runs counts them."""
    d = pd.DataFrame({'base': runs['base'].astype(str), 'axis': runs['axis'].astype(str),
                      'level': runs['level'].astype(np.int64)})
    for k in READOUTS:
        y = runs[k].astype(float).to_numpy()
        z = y if k in SA.LINEAR else np.log10(np.clip(y, 0, None) + SA.LOG_EPS)
        d[k] = np.where(np.isfinite(z), z, np.nan)
    g = d.groupby(['base', 'axis', 'level'], sort=True)
    out = g[READOUTS].mean()
    out.insert(0, 'n_runs', g.size().astype(np.int64))
    return out.reset_index()


def _cube(z, axis, bases, levels):
    """(B, L, 12) array of z of one axis; a run that is absent is all NaN."""
    idx = pd.MultiIndex.from_product([bases, levels], names=['base', 'level'])
    d = z[z['axis'] == axis].set_index(['base', 'level'])[READOUTS].reindex(idx)
    return d.to_numpy(dtype=float).reshape(len(bases), len(levels), len(READOUTS))


def _bases_axes(z):
    return sorted(set(z['base'])), [a for a in sorted(set(z['axis'])) if a != BASE]


# Custom: scipy has no Holm adjustment, and statsmodels is not known to be on
# the cluster. Checked: scipy.stats.false_discovery_control (BH and BY only),
# statsmodels.stats.multitest.multipletests (the reference in the smoke test).
def holm(p):
    """Holm-adjusted p-values: with the m tested p sorted increasingly,
    q_(i) = max over k <= i of min(1, (m - k + 1) p_(k)). NaN p (not tested)
    stay NaN and do not count in m."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    tested = np.flatnonzero(~np.isnan(p))
    order = tested[np.argsort(p[tested], kind='stable')]
    q[order] = np.maximum.accumulate(np.minimum(1.0, np.arange(order.size, 0, -1) * p[order]))
    return q


def axis_tests(z, rule=SweepRule()):
    """-> DataFrame: axis, readout, n_blocks, statistic, p, q (Friedman across
    the vectors; Holm over all the tested (axis, read-out) pairs of z)."""
    bases, axes = _bases_axes(z)
    rows = []
    for a in axes:
        cube = _cube(z, a, bases, range(N_LEVELS))
        for j, k in enumerate(READOUTS):
            y = cube[:, :, j]
            y = y[np.isfinite(y).all(axis=1)]
            stat = p = np.nan
            if len(y) >= rule.min_blocks:
                if np.all(y == y[:, :1]):      # every value tied within its block
                    p = 1.0
                else:
                    stat, p = stats.friedmanchisquare(*y.T)
            rows.append({'axis': a, 'readout': k, 'n_blocks': len(y), 'statistic': float(stat), 'p': float(p)})
    t = pd.DataFrame(rows, columns=['axis', 'readout', 'n_blocks', 'statistic', 'p'])
    t['q'] = holm(t['p'].to_numpy(dtype=float))
    return t


def network_effects(z, tests, rule=SweepRule()):
    """-> DataFrame: base, axis, effect, n_readouts_effect, largest_readout,
    largest_size. largest_size is the largest S_j(b, a) / e_j over the
    read-outs, significant or not, in minimal effects; NaN (and
    largest_readout '') when no S_j is defined."""
    bases, axes = _bases_axes(z)
    e = minimal_effects(rule)
    q = tests.pivot(index='axis', columns='readout', values='q').reindex(index=axes, columns=READOUTS)
    rows = []
    for a in axes:
        cube = _cube(z, a, bases, range(N_LEVELS))
        for b, y in zip(bases, cube):
            size = np.full(len(READOUTS), np.nan)
            ok = np.isfinite(y).sum(axis=0) >= 2
            size[ok] = np.nanmax(y[:, ok], axis=0) - np.nanmin(y[:, ok], axis=0)
            hit = (q.loc[a].to_numpy(dtype=float) < rule.q_max) & (size >= e)
            j = int(np.nanargmax(size / e)) if ok.any() else -1
            rows.append({'base': b, 'axis': a, 'effect': bool(hit.any()), 'n_readouts_effect': int(hit.sum()),
                         'largest_readout': READOUTS[j] if j >= 0 else '',
                         'largest_size': float(size[j] / e[j]) if j >= 0 else np.nan})
    return pd.DataFrame(rows, columns=['base', 'axis', 'effect', 'n_readouts_effect',
                                       'largest_readout', 'largest_size'])


def _coordinate(x, scale):
    """s_a(x): x on a linear axis, ln x on a logarithmic one."""
    x = np.asarray(x, dtype=float)
    if scale == 'linear':
        return x
    if scale == 'log':
        if np.any(~(x > 0)):
            raise ValueError('a logarithmic axis needs positive values, got %s' % x)
        return np.log(x)
    raise ValueError("scale must be 'linear' or 'log', got %r" % (scale,))


def _curve(s_levels, delta, s_base):
    """Displacement curve of a reference: (interpolant R -> R^J, t_lo, t_hi).
    s_levels (L,), delta (L, J) in minimal effects, s_base the coordinate of
    the base vector, where the displacement is 0."""
    s = np.append(s_levels, s_base)
    lo, hi = float(s.min()), float(s.max())
    if np.min(np.abs(s_levels - s_base)) <= SAME_COORD * (hi - lo):
        s, d = np.asarray(s_levels, float), delta
    else:
        d = np.vstack([delta, np.zeros(delta.shape[1])])
    order = np.argsort(s)
    return PchipInterpolator(s[order], d[order], axis=0), lo, hi


# Custom: no library function says how much of a displacement a sum of
# one-parameter curves can reproduce; built from PchipInterpolator and
# least_squares. Checked: scikit-learn's regressors (they fit across vectors,
# not the curve family of one vector).
def _best_imitation(target, curves, s_levels, s_base):
    """min over t in the box of || target - sum_r g_r(t_r) ||^2.

    target (J,); curves [(g_r, lo_r, hi_r)]; s_levels [(L,)], s_base [float].
    Starts: every t_r at its base coordinate; then each t_r in turn at each of
    its levels, the others at base; the smallest result is taken to
    convergence. Solved in u_r = (t_r - lo_r) / (hi_r -
    lo_r), the same problem with every side of the box of length 1.
    -> (rho2, t (|Q|,))"""
    n = len(curves)
    lo = np.array([c[1] for c in curves])
    width = np.array([c[2] for c in curves]) - lo
    # the |Q| curves as one piecewise polynomial of u_r + 2 r, evaluated in one
    # call; the last piece of a curve runs on to the start of the next one
    shift = 2.0 * np.arange(n)
    knots = [(c[0].x - c[1]) / (c[2] - c[1]) + d for c, d in zip(curves, shift)]
    scaled = [c[0].c * w ** np.arange(3, -1, -1)[:, None, None] for c, w in zip(curves, width)]
    g = PPoly(np.concatenate(scaled, axis=1), np.append(np.concatenate([k[:-1] for k in knots]), 2.0 * n))
    dg = g.derivative()

    def residual(u):
        return g(u + shift).sum(axis=0) - target

    def jacobian(u):
        return dg(u + shift).T

    u_base = np.clip((np.asarray(s_base, float) - lo) / width, 0.0, 1.0)
    starts = [u_base]
    for r in range(n):
        for s in s_levels[r]:
            u = u_base.copy()
            u[r] = np.clip((s - lo[r]) / width[r], 0.0, 1.0)
            starts.append(u)
    def solve(u, tol):
        return least_squares(residual, u, jac=jacobian, bounds=(0.0, 1.0), ftol=tol, xtol=tol, gtol=tol)

    best = min((solve(u, TOL_STARTS) for u in starts), key=lambda s: s.cost)
    best = min(best, solve(best.x, TOL_BEST), key=lambda s: s.cost)
    return 2.0 * float(best.cost), lo + best.x * width      # cost = rho2 / 2


def imitation(z, axis_values, manifest, axis, against, rule=SweepRule()):
    """Levels of `axis` against the displacement curves of the axes `against`.
    -> DataFrame: base, axis, level, n_readouts, rms, D2, rho2, U, new,
    at_floor, and t_<reference> (the best coordinate of each reference: its value on a
    linear axis, the ln of its value on a logarithmic one).
    at_floor: a log read-out used for the level is 0 (z at the floor of the
    log scale) in the level's run or in the base run.
    One row per base vector and level; a level that is not assessed (fewer
    than min_readouts read-outs) has NaN from rms on, new and at_floor False."""
    against = list(against)
    bases, _ = _bases_axes(z)
    levels = range(N_LEVELS)
    e = minimal_effects(rule)
    zb = _cube(z, BASE, bases, [0])                               # (B, 1, 12)
    zc = _cube(z, axis, bases, levels)
    target = (zc - zb) / e                                        # Delta(b, c, l)
    is_log = np.array([k not in SA.LINEAR for k in READOUTS])
    floor = is_log & ((zc <= FLOOR + FLOOR_TOL) | (zb <= FLOOR + FLOOR_TOL))     # NaN compares False
    refs = [(_cube(z, r, bases, levels) - zb) / e for r in against]
    scale = [manifest['axes'][r]['scale'] for r in against]
    s_levels = [_coordinate(manifest['axes'][r]['levels'], sc) for r, sc in zip(against, scale)]
    t_cols = ['t_%s' % r for r in against]
    rows = []
    for i, b in enumerate(bases):
        usable = np.isfinite(zb[i, 0])
        for d in refs:
            usable = usable & np.isfinite(d[i]).all(axis=0)
        s_base = None
        for lv in levels:
            use = usable & np.isfinite(target[i, lv])             # J(b, c, l)
            row = {'base': b, 'axis': axis, 'level': lv, 'n_readouts': int(use.sum()),
                   'rms': np.nan, 'D2': np.nan, 'rho2': np.nan, 'U': np.nan, 'new': False, 'at_floor': False}
            row.update({c: np.nan for c in t_cols})
            if use.sum() >= rule.min_readouts:
                if s_base is None:
                    s_base = [float(_coordinate(axis_values.loc[b, r], sc)) for r, sc in zip(against, scale)]
                y = target[i, lv, use]
                curves = [_curve(s, d[i][:, use], sb) for s, d, sb in zip(s_levels, refs, s_base)]
                rho2, t = _best_imitation(y, curves, s_levels, s_base)
                D2 = float(np.sum(y ** 2))
                U = rho2 / D2 if D2 > 0 else 0.0
                rms = float(np.sqrt(D2 / use.sum()))
                row.update({'rms': rms, 'D2': D2, 'rho2': rho2, 'U': U,
                            'new': bool(rms >= rule.rms_min and U >= rule.u_min),
                            'at_floor': bool(floor[i, lv, use].any())})
                row.update(zip(t_cols, (float(v) for v in t)))
            rows.append(row)
    return pd.DataFrame(rows, columns=['base', 'axis', 'level', 'n_readouts', 'rms', 'D2', 'rho2', 'U', 'new',
                                       'at_floor'] + t_cols)


def scores(effects, imit, candidates, references, rule=SweepRule()):
    """-> DataFrame: axis, role ('candidate' or 'reference'), E, n_E, N, n_N,
    N_no_floor, freed (False for every reference). n_E and n_N are the numbers
    of base vectors E and N are shares of (their denominators); a share of no
    vector is NaN. N_no_floor is N counting only the new levels that are not
    at_floor, over the same n_N; the decision uses N. imit: the rows of
    `imitation` for all the axes, concatenated."""
    rows = []
    for role, axes in (('candidate', candidates), ('reference', references)):
        for a in axes:
            f = effects[(effects['axis'] == a) & effects['largest_size'].notna()]
            d = imit[(imit['axis'] == a) & imit['D2'].notna()]
            m = d['new'].groupby(d['base']).any()
            m_no_floor = (d['new'] & ~d['at_floor']).groupby(d['base']).any()
            E = float(f['effect'].mean()) if len(f) else np.nan
            N = float(m.mean()) if len(m) else np.nan
            rows.append({'axis': a, 'role': role, 'E': E, 'n_E': len(f), 'N': N, 'n_N': len(m),
                         'N_no_floor': float(m_no_floor.mean()) if len(m) else np.nan,
                         'freed': bool(role == 'candidate' and E >= rule.e_min and N >= rule.n_min)})
    return pd.DataFrame(rows, columns=['axis', 'role', 'E', 'n_E', 'N', 'n_N', 'N_no_floor', 'freed'])


def analyse(z, axis_values, manifest, candidates, references, rule=SweepRule(), log=None):
    """The whole rule on a z table -> (tests, effects, imitation, scores).
    The pairs of the axes of the call are the family of the Holm adjustment."""
    axes = list(candidates) + list(references)
    z = z[z['axis'].isin(axes + [BASE])]
    tests = axis_tests(z, rule)
    effects = network_effects(z, tests, rule)
    parts = []
    for a in axes:
        t0 = time.time()
        parts.append(imitation(z, axis_values, manifest, a, [r for r in references if r != a], rule))
        if log:
            log('[neursweep-analysis] %s against the references: %d levels assessed, %.0f s'
                % (a, int(parts[-1]['D2'].notna().sum()), time.time() - t0))
    imit = pd.concat(parts, ignore_index=True)
    imit = imit[[c for c in imit.columns if not c.startswith('t_')] + ['t_%s' % r for r in references]]
    return tests, effects, imit, scores(effects, imit, candidates, references, rule)


def report_lines(runs, z, tests, imit, sc, rule=SweepRule()):
    """The text of report.txt, a list of lines."""
    bases, _ = _bases_axes(z)
    with_base = set(z.loc[z['axis'] == BASE, 'base'])
    no_base = [b for b in bases if b not in with_base]
    several = z[z['n_runs'] > 1]
    L = ['The neuron sweep (SPEC Block 28): should a fixed neuron parameter be freed?', '',
         'runs %d, base vectors %d' % (len(runs), len(bases)),
         'base vectors without a base run (not assessed for N): %d%s'
         % (len(no_base), ' (%s)' % ', '.join(no_base) if no_base else ''),
         'set_ids with more than one run (averaged on the z scale): %d%s'
         % (len(several), ', at most %d runs' % several['n_runs'].max() if len(several) else ''), '',
         'rule: freed when E >= %g and N >= %g' % (rule.e_min, rule.n_min),
         '  E: q < %g (Friedman across the vectors, at least %d of them; Holm over all tested pairs) and a'
         % (rule.q_max, rule.min_blocks),
         '     size of at least %g-fold (rates, durations) or %g (fractions, CV) in the network'
         % (rule.fold_min, rule.diff_min),
         '  N: a level with rms displacement >= %g minimal effects and U >= %g, on at least %d read-outs'
         % (rule.rms_min, rule.u_min, rule.min_readouts), '',
         '  %-10s %-10s %6s %5s %6s %5s %10s  %s'
          % ('axis', 'role', 'E', 'n_E', 'N', 'n_N', 'N_no_floor', 'freed')]
    for r in sc.itertuples():
        L.append('  %-10s %-10s %6.3f %5d %6.3f %5d %10.3f  %s'
                 % (r.axis, r.role, r.E, r.n_E, r.N, r.n_N, r.N_no_floor,
                    ('yes' if r.freed else 'no') if r.role == 'candidate' else '-'))
    L += ['  n_E, n_N: the base vectors the shares are computed on.',
          '  N_no_floor: N without the levels at which a rate or duration is 0 in the level\'s run or in the base run.', '',
          'levels not assessed for N (fewer than %d usable read-outs), of %d per axis:'
          % (rule.min_readouts, len(bases) * N_LEVELS)]
    for a in sc['axis']:
        m = imit[imit['axis'] == a]
        L.append('  %-10s %d' % (a, int(m['D2'].isna().sum())))
    L += ['', 'read-outs with q < %g, and read-outs tested, of %d:' % (rule.q_max, len(READOUTS))]
    for a in sc['axis']:
        t = tests[tests['axis'] == a]
        L.append('  %-10s %d of %d' % (a, int((t['q'] < rule.q_max).sum()), int(t['p'].notna().sum())))
    L += ['', 'What the numbers can and cannot say',
          '- With one seed per point, a network\'s change over five levels contains seed-to-seed',
          '  variation, which adds to S, to D2 and to rho2: E and N are biased upward for every axis',
          '  alike, so the thresholds are read against the references\' scores.',
          '- The test across the vectors sees a level effect only when its pattern over the five levels',
          '  is shared by the networks: an axis that raises a read-out in some networks and lowers it in',
          '  others can have E near 0 although every network changes.',
          '- q is Holm-adjusted over all tested (axis, read-out) pairs: the probability that any pair',
          '  without a level effect has q < 0.05 is at most 0.05.',
          '- The verdict is about these twelve read-outs.',
          '- Correlated read-outs (the five electrode statistics) weigh more than once in the norm.',
          '- N assumes that the displacements of the references add on the z scale; a one-at-a-time',
          '  sweep cannot test it.',
          '- The scores of the references are the yardstick; no decision is attached to them.']
    return L


# ---------------------------------------------------------------- plotting ---

def plot_scores(sc, path, rule=SweepRule()):
    """E against N, one point per axis, the two thresholds drawn."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    ax.axvspan(rule.e_min, 1.05, ymin=(rule.n_min + 0.05) / 1.1, color='0.93', zorder=0)
    ax.axvline(rule.e_min, color='0.4', ls='--', lw=1)
    ax.axhline(rule.n_min, color='0.4', ls='--', lw=1)
    # references open and larger, so that a candidate at the same point shows
    style = {'candidate': dict(marker='o', s=40, color='#0072B2', zorder=4),
             'reference': dict(marker='s', s=110, facecolors='none', edgecolors='#D55E00', linewidths=1.5, zorder=3)}
    text = {'candidate': '#0072B2', 'reference': '#A04000'}
    for role, kw in style.items():
        d = sc[sc['role'] == role]
        ax.scatter(d['E'], d['N'], label=role, **kw)
    placed = []
    for r in sc.dropna(subset=['E', 'N']).sort_values(['N', 'E']).itertuples():
        # points that coincide: stack their labels
        k = sum(abs(r.E - x) < 0.15 and abs(r.N - y) < 0.04 for x, y in placed)
        placed.append((r.E, r.N))
        right = r.E > 0.8
        ax.annotate(r.axis, (r.E, r.N), xytext=(-10 if right else 10, -4 - 12 * k), textcoords='offset points',
                    ha='right' if right else 'left', fontsize=9, color=text[r.role])
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel('E, share of networks with an effect')
    ax.set_ylabel('N, share of networks not imitated by the references')
    ax.set_title('Neuron axes: freed when E >= %g and N >= %g (shaded)' % (rule.e_min, rule.n_min), fontsize=10)
    ax.legend(loc='upper left', fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------- loading ---

def load_runs(campaigns, runs_csv=None):
    """The runs table, from runs_csv or from the campaigns matching a glob."""
    if runs_csv:
        runs = pd.read_csv(runs_csv, float_precision='round_trip')
    else:
        camps = sorted(glob.glob(campaigns))
        if not camps:
            raise ValueError('no campaign matches %s' % campaigns)
        rows = []
        for c in camps:
            r = SA.runs_of_campaign(c, SA.burst_readouts)
            print('[neursweep-analysis] %s: %d runs' % (os.path.basename(c), len(r)), flush=True)
            rows.extend(r)
        runs = pd.DataFrame(rows)
    missing = [c for c in ['base', 'axis', 'level'] + READOUTS if c not in runs.columns]
    if missing or not len(runs):
        raise ValueError('no run found' if not len(runs) else 'the runs table lacks %s' % missing)
    return runs


def load_manifest(path, axes):
    """The generator's manifest, checked for the axes of the call."""
    with open(path) as fh:
        man = json.load(fh)
    for a in axes:
        if a not in man.get('axes', {}):
            raise ValueError('axis %s is not in the manifest %s' % (a, path))
        m = man['axes'][a]
        lacking = [k for k in ('index', 'scale', 'levels') if k not in m]
        if lacking:
            raise ValueError('axis %s of the manifest lacks %s' % (a, lacking))
        s = _coordinate(m['levels'], m['scale'])
        if s.size != N_LEVELS or np.any(~(np.diff(s) > 0)):
            raise ValueError('axis %s of the manifest needs %d increasing levels' % (a, N_LEVELS))
    return man


def load_axis_values(pattern, manifest, axes):
    """One row per base vector (index base), one column per axis: its value in
    the base vector, from the base rows of the sets files; the levels of the
    swept rows are checked against the manifest."""
    files = sorted(glob.glob(pattern))
    if not files:
        raise ValueError('no sets file matches %s' % pattern)
    d = pd.concat([pd.read_csv(f, float_precision='round_trip') for f in files], ignore_index=True)
    cols = {'%s%d' % (PARAMS_PREFIX, int(manifest['axes'][a]['index'])): a for a in axes}
    missing = [c for c in ['sweep_base', 'sweep_axis', 'sweep_level', 'sweep_value'] + list(cols)
               if c not in d.columns]
    if missing:
        raise ValueError('the sets files lack the columns %s' % missing)
    for a in axes:
        g = d[d['sweep_axis'] == a]
        lv = g['sweep_level'].to_numpy(dtype=int)
        if np.any((lv < 0) | (lv >= N_LEVELS)) or not np.allclose(
                g['sweep_value'].to_numpy(dtype=float), np.asarray(manifest['axes'][a]['levels'], float)[lv],
                rtol=LEVEL_RTOL, atol=0.0):
            raise ValueError('the sets files and the manifest disagree on the levels of %s' % a)
    b = d[d['sweep_axis'] == BASE]
    v = b[list(cols)].rename(columns=cols).astype(float)
    v.insert(0, 'base', b['sweep_base'].astype(str))
    v = v.drop_duplicates()
    if v['base'].duplicated().any():
        raise ValueError('two different base rows for %s' % sorted(set(v.loc[v['base'].duplicated(), 'base'])))
    return v.set_index('base')


def _names(text):
    return [x.strip() for x in text.split(',') if x.strip()]


def main(argv=None):
    p = argparse.ArgumentParser(description='SPEC Block 28: the neuron sweep analysis.')
    p.add_argument('--campaigns', default=None, help='glob of the chunk campaign folders (quoted)')
    p.add_argument('--runs_csv', default=None, help='a runs table written earlier, in place of --campaigns')
    p.add_argument('--sets', required=True, help='glob of the sets files (quoted)')
    p.add_argument('--manifest', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--candidates', default=CANDIDATES)
    p.add_argument('--references', default=REFERENCES)
    a = p.parse_args(argv)
    cand, refs = _names(a.candidates), _names(a.references)
    rule = SweepRule()
    try:
        if not a.campaigns and not a.runs_csv:
            raise ValueError('give --campaigns or --runs_csv')
        # a reference is tested against the others, so two are the fewest
        if not cand or len(refs) < 2 or len(set(cand + refs)) != len(cand + refs):
            raise ValueError('at least one candidate and two references are needed, every axis named once')
        manifest = load_manifest(a.manifest, cand + refs)
        axis_values = load_axis_values(a.sets, manifest, cand + refs)
        runs = load_runs(a.campaigns, a.runs_csv)
        z = z_table(runs)
        bases = set(z.loc[z['axis'] == BASE, 'base'])
        if not bases:
            raise ValueError('no base run in the runs table')
        unknown = sorted(bases - set(axis_values.index))
        if unknown:
            raise ValueError('no base row in the sets files for %s' % unknown)
    except (OSError, ValueError, KeyError) as exc:
        print('ERROR: %s' % exc)
        return 2
    tests, effects, imit, sc = analyse(z, axis_values, manifest, cand, refs, rule,
                                       log=lambda s: print(s, flush=True))
    os.makedirs(a.out, exist_ok=True)
    for name, d in (('runs', runs), ('z', z), ('axis_tests', tests), ('network_effects', effects),
                    ('imitation', imit), ('scores', sc)):
        d.to_csv(os.path.join(a.out, name + '.csv'), index=False)
    plot_scores(sc, os.path.join(a.out, 'scores.png'), rule)
    lines = report_lines(runs, z, tests, imit, sc, rule)
    with open(os.path.join(a.out, 'report.txt'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    freed = list(sc.loc[sc['freed'], 'axis'])
    print('[neursweep-analysis] %d runs, %d base vectors; freed: %s; summary in %s'
          % (len(runs), runs['base'].nunique(), ', '.join(freed) if freed else 'none', a.out))
    return 0


if __name__ == '__main__':
    sys.exit(main())
