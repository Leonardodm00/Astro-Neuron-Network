#!/usr/bin/env python3
"""Smoke test for the neuron sweep analysis -- Block 28 in specs/SPEC.md.

Planted tables, fixed seeds, no simulation. The planted networks: every
reference r moves the twelve read-outs along its own direction d_r (rows of a
Hadamard matrix: entries +-1, mutually orthogonal, so every read-out is
affected and ||d_r||^2 = 12), by h_r(t) = A (tanh(k (2 u - 1)) - its value at
the base coordinate), u in [0, 1] the position of t in the axis's box.

Checks (the oracles N1 to N9 of the entry)
    test_known_answer    N1 exact imitation, and none
    test_reference       the search against brute force on a grid
    test_convergence     skipped: not a discretisation
    test_invariants      N2 the planted population, N3 the test across vectors
    test_timing          N2, the time
    test_missing_values  N4
    test_contract        N5 columns, dtypes, scale
    test_determinism     N5 a second call
    test_edge_cases      ties, base point on a level, runs of one set_id
    test_cli             N6
    test_ascii           N7
    test_holm            N8 the adjustment
    test_holm_reference  N8 against statsmodels, skipped where it is not installed
    test_floor           N9 the floor of the log scale

Run
    python3 smoke_test_neuron_sweep.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table.
        Exit code 1 if any check failed, errored or is still TODO.
    python3 -m pytest smoke_test_neuron_sweep.py -q

Debug
    A failed check_close() saves both arrays to artifacts/<check name>.npz.

Pure ASCII, LF line endings.
"""
from __future__ import annotations

import contextlib
import functools
import importlib.metadata
import io
import json
import os
import platform
import re
import sys
import tempfile
import time
import traceback
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import neuron_sweep_analysis as M       # noqa: E402
import synaptic_sweep_analysis as SA    # noqa: E402

SEED = 12345
REPORT_PACKAGES = ("numpy", "scipy", "pandas")
ARTIFACT_DIR = Path(__file__).resolve().parent / "artifacts"
_SAVED_ARTIFACTS = []  # files written by check_close during this run


# --------------------------------------------------------------- helpers ---

def make_rng(seed: int = SEED) -> np.random.Generator:
    """Fresh generator, to be passed explicitly to the code under test."""
    return np.random.default_rng(seed)


def check_close(name, actual, expected, rtol=1e-12, atol=0.0):
    """numpy.testing.assert_allclose that keeps the evidence on failure.

    On failure both arrays are saved to ARTIFACT_DIR/<name>.npz before the
    AssertionError propagates. Justify rtol and atol at the call site
    (float64 roundoff, discretisation-error estimate, statistical spread).
    """
    actual = np.asarray(actual)
    expected = np.asarray(expected)
    try:
        assert_allclose(actual, expected, rtol=rtol, atol=atol, err_msg=name)
    except AssertionError:
        ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name)
        path = ARTIFACT_DIR / f"{safe_name}.npz"
        np.savez(path, actual=actual, expected=expected)
        _SAVED_ARTIFACTS.append(path)
        raise


# the design of the sweep: registry index (any distinct integers), scale, box [SPEC Block 21, amendment 2]
AXES = {'Cm': (0, 'linear', 9.2, 34.5), 'VR': (3, 'linear', -68.2, -53.0), 'VA': (5, 'linear', -73.0, -38.0),
        'Sigma': (1, 'linear', 1.0, 15.0), 'gbarA': (4, 'log', 0.01, 10.0),
        'delta_gA': (7, 'log', 0.005, 30.0), 'tauA': (6, 'log', 3.0, 20000.0)}
CAND = ['Cm', 'VR', 'VA']
REFS = ['Sigma', 'gbarA', 'delta_gA', 'tauA']
AMP, STEEP = 2.0, 1.5       # A and k of the planted curves: rms at a box end about 1.8 to 3.6
E_MIN = np.array([0.05 if k in SA.LINEAR else np.log10(1.2) for k in M.READOUTS])   # e_j of the entry


def hadamard12():
    """12 x 12 Hadamard matrix (Paley construction on the residues mod 11)."""
    squares = {(i * i) % 11 for i in range(1, 11)}
    H = np.ones((12, 12))
    for i in range(11):
        for j in range(11):
            H[i + 1, j + 1] = -1.0 if i == j or (j - i) % 11 not in squares else 1.0
    assert np.array_equal(H @ H.T, 12 * np.eye(12))
    return H


H12 = hadamard12()
D_REF = {r: H12[i + 1] for i, r in enumerate(REFS)}
D_NEW = H12[6]                                     # orthogonal to every d_r


def make_manifest():
    axes = {}
    for a, (idx, scale, lo, hi) in AXES.items():
        x = np.linspace(lo, hi, 5) if scale == 'linear' else np.exp(np.linspace(np.log(lo), np.log(hi), 5))
        axes[a] = {'index': idx, 'scale': scale, 'box': [lo, hi], 'levels': x.tolist()}
    return {'design': 'neuron', 'axes': axes}


MAN = make_manifest()


def box(a):
    """(lo, width) of an axis in its coordinate."""
    _, scale, lo, hi = AXES[a]
    lo, hi = (lo, hi) if scale == 'linear' else (np.log(lo), np.log(hi))
    return lo, hi - lo


def value_at(a, u):
    lo, w = box(a)
    s = lo + u * w
    return s if AXES[a][1] == 'linear' else np.exp(s)


def h(u, u_base):
    return AMP * (np.tanh(STEEP * (2 * u - 1)) - np.tanh(STEEP * (2 * u_base - 1)))


def planted(n_base, rng, noise, u_base=None, cand=None):
    """(runs table, axis_values) of n_base networks. cand(u_base of this
    network) -> {candidate: (5, 12) Delta}; the noise (in minimal effects) is
    added to every z, the base run's included. u_base: base positions in the
    boxes (default uniform in [0.1, 0.9])."""
    rows, values = [], {}
    for i in range(n_base):
        b = 'w%d_J' % (i + 1)
        ub = {a: float(rng.uniform(0.1, 0.9)) for a in AXES} if u_base is None else dict(u_base)
        values[b] = {a: float(value_at(a, ub[a])) for a in AXES}
        z0 = np.where(E_MIN == 0.05, 0.5, rng.uniform(0.5, 1.0, 12))
        delta = {r: np.outer(h(np.linspace(0, 1, 5), ub[r]), D_REF[r]) for r in REFS}
        delta.update(cand(ub))
        delta[M.BASE] = np.zeros((1, 12))
        for a, d in delta.items():
            for lv, dl in enumerate(d):
                z = z0 + E_MIN * (dl + noise * rng.standard_normal(12))
                y = np.where(E_MIN == 0.05, z, 10.0 ** z - 1e-3)
                rows.append(dict({'campaign': 'c', 'set_id': '%s__%s_l%d' % (b, a, lv), 'base': b, 'axis': a,
                                  'level': lv, 'condition': 'x', 'seed_run': 1}, **dict(zip(M.READOUTS, y))))
    return pd.DataFrame(rows), pd.DataFrame.from_dict(values, orient='index').rename_axis('base')


def population_candidates(ub):
    """N2: Cm redundant (a mix of the curves of Sigma and gbarA, both sliding
    from 0.05 to 0.95 of their boxes), VR new (0 to rms 3 along D_NEW), VA null."""
    u = np.linspace(0.05, 0.95, 5)
    return {'Cm': np.outer(h(u, ub['Sigma']), D_REF['Sigma']) + np.outer(h(u, ub['gbarA']), D_REF['gbarA']),
            'VR': np.outer(np.linspace(0, 3, 5), D_NEW), 'VA': np.zeros((5, 12))}


@functools.lru_cache(maxsize=None)
def population(seed=SEED):
    """The planted population of N2 and its whole analysis, timed once."""
    runs, values = planted(40, make_rng(seed), 0.2, cand=population_candidates)
    t0, c0 = time.perf_counter(), time.process_time()
    z = M.z_table(runs)
    out = M.analyse(z, values, MAN, CAND, REFS)
    return (runs, values, z) + out + (time.perf_counter() - t0, time.process_time() - c0)


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    # N1. Base positions off the levels; t1, t2 on interior levels, where the
    # interpolant goes through the planted curve, so the exact residual is 0.
    ub = {a: 0.37 for a in AXES}
    pairs = [(1, 1), (1, 3), (3, 1), (2, 2), (3, 3)]
    u = np.linspace(0, 1, 5)

    def cand(ubase):
        return {'Cm': np.array([h(u[i], 0.37) * D_REF['Sigma'] + h(u[j], 0.37) * D_REF['gbarA'] for i, j in pairs]),
                'VR': np.outer(np.linspace(1.2, 3, 5), D_NEW), 'VA': np.zeros((5, 12))}
    runs, values = planted(1, make_rng(), 0.0, u_base=ub, cand=cand)
    z = M.z_table(runs)
    d = M.imitation(z, values, MAN, 'Cm', REFS)
    assert len(d) == 5 and (d['n_readouts'] == 12).all()
    worst = float((d['rho2'] / d['D2']).max())
    assert worst <= 1e-8, 'rho2/D2 %.3g' % worst          # the entry's tolerance
    err = 0.0
    for r, k in (('Sigma', 0), ('gbarA', 1)):
        lo, w = box(r)
        err = max(err, float(np.max(np.abs((d['t_%s' % r] - lo) / w - u[[q[k] for q in pairs]]))))
    assert err <= 1e-4, 'coordinate error %.3g of the box' % err   # the entry's tolerance
    assert not d['new'].any(), 'an exact imitation is new'
    # D2 = 12 (h1^2 + h2^2) since ||d_r||^2 = 12 and d_1 . d_2 = 0; roundoff
    # of z (about 1e-16 / e_j) and of 10^z only: 1e-11 leaves two decades
    expected = [12 * (h(u[i], 0.37) ** 2 + h(u[j], 0.37) ** 2) for i, j in pairs]
    check_close('known_D2', d['D2'], expected, rtol=1e-11)
    n = M.imitation(z, values, MAN, 'VR', REFS)
    assert (n['U'] >= 1 - 1e-8).all() and (n['U'] <= 1 + 1e-8).all(), n['U'].tolist()   # the entry's tolerance
    check_close('known_rms', n['rms'], np.linspace(1.2, 3, 5), rtol=1e-11)                # roundoff, as above
    assert n['new'].all()
    print('    N1: rho2/D2 <= %.1e, t error <= %.1e of the box, min U - 1 = %.1e' % (worst, err, n['U'].min() - 1))


def grid_minimum(Z, values, base, axis, level, pair, n=401):
    """Brute force: min of || Delta - g_1(t_1) - g_2(t_2) ||^2 on an n x n grid
    over the box of two references, written independently of the module."""
    zb = Z.loc[(base, 'base', 0)].to_numpy()
    y = (Z.loc[(base, axis, level)].to_numpy() - zb) / E_MIN
    G = []
    for a in pair:
        lo, w = box(a)
        x = values.loc[base, a]
        s = np.append(np.linspace(lo, lo + w, 5), x if AXES[a][1] == 'linear' else np.log(x))
        v = np.vstack([(Z.loc[(base, a)].to_numpy() - zb) / E_MIN, np.zeros(12)])
        o = np.argsort(s)
        G.append(PchipInterpolator(s[o], v[o])(np.linspace(lo, lo + w, n)))
    ra = y - G[0]                          # || ra_i - g_j ||^2, expanded
    return float((np.sum(ra ** 2, 1)[:, None] - 2 * ra @ G[1].T + np.sum(G[1] ** 2, 1)[None, :]).min())


def test_reference():
    # The search against brute force, two references. The grid's minimum is
    # above the true one by at most the error of half a cell: with a slope of
    # 2 A k sqrt(12) = 21 per box for each curve (up to twice that between two
    # knots with noise) and a half cell of 1/800, 2 x (42 / 800)^2 = 0.006 near
    # an exact fit, plus 2 rho x 0.0002 from the curvature: 0.02 leaves room.
    # Without noise the curves are monotone and the search may not be above
    # the grid (1e-9 D2: roundoff of the expanded square). With noise they
    # have bumps, and a search from fixed starts may stop in a side minimum:
    # an excess of 0.01 in U is allowed, small against the threshold 0.5.
    pair = ['Sigma', 'gbarA']
    for noise, allowed in ((0.0, 1e-9), (0.2, 0.01)):
        runs, values = planted(12, make_rng(), noise, cand=population_candidates)
        z = M.z_table(runs)
        Z = z.set_index(['base', 'axis', 'level'])[M.READOUTS]
        excess = []
        for axis in ('Cm', 'delta_gA'):
            for r in M.imitation(z, values, MAN, axis, pair).itertuples():
                grid = grid_minimum(Z, values, r.base, axis, r.level, pair)
                excess.append((r.rho2 - grid) / r.D2)
                assert r.rho2 <= grid + allowed * r.D2, (noise, r.base, axis, r.level, r.rho2, grid, r.D2)
                assert r.rho2 >= grid - 0.02 - 1e-3 * r.D2, (noise, r.base, axis, r.level, r.rho2, grid, r.D2)
        excess = np.array(excess)
        print('    noise %.1f: %d of %d levels above the grid by more than 1e-4 D2, at most by %.1e D2'
              % (noise, int((excess > 1e-4).sum()), excess.size, excess.max()))


def test_convergence():
    raise unittest.SkipTest('not a discretisation')


def test_invariants():
    # N2: the thresholds are the entry's
    _, _, _, tests, _, imit, sc, wall, cpu = population()
    s = sc.set_index('axis')
    print('    N2: whole analysis %.0f s wall, %.0f s CPU' % (wall, cpu))
    print('    ' + sc.to_string(index=False).replace('\n', '\n    '))
    top = imit[imit['axis'].isin(['Cm', 'VR'])].groupby(['axis', 'base'])['rms'].max().groupby('axis').median()
    print('    N2: median over the networks of the largest rms: Cm %.2f, VR %.2f' % (top['Cm'], top['VR']))
    assert s.loc['Cm', 'E'] >= 0.9 and s.loc['Cm', 'N'] <= 0.1, 'redundant'
    assert s.loc['VR', 'E'] >= 0.9 and s.loc['VR', 'N'] >= 0.9, 'new'
    assert s.loc['VA', 'E'] <= 0.05 and s.loc['VA', 'N'] <= 0.05, 'null'
    assert (s.loc[REFS, 'N'] >= 0.9).all(), 'references'
    assert sc.loc[sc['freed'], 'axis'].tolist() == ['VR']
    assert (imit['U'] >= 0).all() and (imit['U'] <= 1 + 1e-8).all()   # t = base gives rho2 = D2
    # N3
    q = tests.pivot(index='axis', columns='readout', values='q')
    assert (tests['n_blocks'] == 40).all()
    # the planted read-outs that change with the level: all twelve for the
    # references and VR; for Cm, whose two curves slide together, those where
    # d_Sigma and d_gbarA have the same sign (elsewhere the sum is constant)
    affected = pd.DataFrame(True, index=['VR'] + REFS, columns=M.READOUTS)
    affected.loc['Cm'] = D_REF['Sigma'] == D_REF['gbarA']
    assert int(affected.loc['Cm'].sum()) == 6
    assert (q.loc[affected.index, M.READOUTS] < 0.05).to_numpy()[affected.to_numpy(dtype=bool)].all(), \
        'a planted read-out missed'
    false = int((q.loc['VA'] < 0.05).sum())
    print('    N3: %d of 12 read-outs of the null axis have q < 0.05' % false)
    # Holm over all 84 pairs: at another seed this fails with probability <= 0.05
    assert false == 0, '%d false discoveries' % false


def test_timing():
    # N2: under two minutes on one core for the 40 networks. A busy
    # neighbour on a shared core inflates even the CPU time, so the cost of a
    # network is the fastest of three repeats, averaged over four networks.
    values, z = population()[1:3]
    cost = []
    for b in ('w1_J', 'w2_J', 'w3_J', 'w4_J'):
        one, reps = z[z['base'] == b], []
        for _ in range(3):
            c0 = time.process_time()
            for a in CAND + REFS:
                M.imitation(one, values, MAN, a, [r for r in REFS if r != a])
            reps.append(time.process_time() - c0)
        cost.append(min(reps))
    total = 40 * float(np.mean(cost))
    print('    N2: %.2f s per network, %.0f s for 40' % (np.mean(cost), total))
    assert total < 120, 'the analysis of 40 networks takes %.0f s' % total


def small(n=12, noise=0.2, seed=SEED):
    runs, values = planted(n, make_rng(seed), noise, cand=population_candidates)
    return runs, values


@functools.lru_cache(maxsize=None)
def small_analysed():
    """small(10) and its whole analysis, shared by the checks that only read it."""
    runs, values = small(10)
    z = M.z_table(runs)
    return (runs, values, z) + M.analyse(z, values, MAN, CAND, REFS)


def put_nan(runs, base, axis, level, readouts):
    m = (runs['base'] == base) & (runs['axis'] == axis) & (runs['level'] == level)
    assert m.sum() == 1
    runs.loc[m, readouts] = np.nan


def test_missing_values():
    # N4
    runs, values = small(12)
    put_nan(runs, 'w1_J', 'tauA', 2, ['pr_nibi_cv'])                    # one read-out, one reference run
    runs = runs[~((runs['base'] == 'w2_J') & (runs['axis'] == 'base'))]  # no base run
    put_nan(runs, 'w3_J', 'Sigma', 0, M.READOUTS[:7])                   # 5 usable read-outs left
    put_nan(runs, 'w4_J', 'Cm', 4, M.READOUTS[:6])                      # 6 left: assessed
    z = M.z_table(runs)
    d = M.imitation(z, values, MAN, 'Cm', REFS)
    n = d.pivot(index='base', columns='level', values='n_readouts')
    assert (n.loc['w1_J'] == 11).all() and (n.loc['w2_J'] == 0).all() and (n.loc['w3_J'] == 5).all()
    assert n.loc['w4_J'].tolist() == [12, 12, 12, 12, 6]
    assert (n.drop(index=['w1_J', 'w2_J', 'w3_J', 'w4_J']) == 12).all().all()
    done = d['D2'].notna()
    assert (done == (d['n_readouts'] >= 6)).all() and not d.loc[~done, 'new'].any()
    # tauA is not among the references of tauA: its own NaN costs that level only
    own = M.imitation(z, values, MAN, 'tauA', REFS[:3])
    assert own[own['base'] == 'w1_J']['n_readouts'].tolist() == [12, 12, 11, 12, 12]
    tests = M.axis_tests(z)
    sc = M.scores(M.network_effects(z, tests), d, ['Cm'], [])
    assert sc.loc[0, 'n_N'] == 10 and sc.loc[0, 'n_E'] == 12        # S needs no base run
    text = '\n'.join(M.report_lines(runs, z, tests, d, sc))
    assert 'without a base run (not assessed for N): 1 (w2_J)' in text, text
    # 12 blocks; 11 for the read-out that tauA lacks once
    t = tests.set_index(['axis', 'readout'])
    assert t.loc[('tauA', 'pr_nibi_cv'), 'n_blocks'] == 11 and t.loc[('VR', 'pr_nibi_cv'), 'n_blocks'] == 12
    # with 9 complete blocks p and q are NaN, with 10 they are not
    for b in ('w5_J', 'w6_J'):
        put_nan(runs, b, 'VR', 1, ['max_hz'])
    t10 = M.axis_tests(M.z_table(runs)).set_index(['axis', 'readout'])
    put_nan(runs, 'w7_J', 'VR', 1, ['max_hz'])
    t9 = M.axis_tests(M.z_table(runs)).set_index(['axis', 'readout'])
    k = ('VR', 'max_hz')
    assert t10.loc[k, 'n_blocks'] == 10 and np.isfinite(t10.loc[k, 'p']) and np.isfinite(t10.loc[k, 'q'])
    assert t9.loc[k, 'n_blocks'] == 9 and np.isnan(t9.loc[k, 'p']) and np.isnan(t9.loc[k, 'q'])
    # a run that is absent counts as a run without read-outs
    gone = runs[~((runs['base'] == 'w8_J') & (runs['axis'] == 'gbarA') & (runs['level'] == 3))]
    d = M.imitation(M.z_table(gone), values, MAN, 'Cm', REFS)
    assert (d.loc[d['base'] == 'w8_J', 'n_readouts'] == 0).all()


def kinds(d):
    return ''.join('s' if not isinstance(t, np.dtype) or t.kind == 'O' else t.kind for t in d.dtypes)


def test_contract():
    # N5
    runs, values, z, tests, eff, imit, sc = small_analysed()
    assert list(z.columns) == ['base', 'axis', 'level', 'n_runs'] + M.READOUTS and kinds(z) == 'ssii' + 'f' * 12
    assert len(z) == len(runs) == 10 * 36 and (z['n_runs'] == 1).all() and (z['axis'] == 'base').sum() == 10
    m = runs.merge(z, on=['base', 'axis', 'level'], suffixes=('', '_z'))
    for k in M.READOUTS:
        y = m[k].to_numpy()
        want = y if k in ('frac_active', 'pr_nibi_cv', 'pr_frac_spikes_outside_burst') else np.log10(y + 1e-3)
        assert np.array_equal(m[k + '_z'].to_numpy(), want), k
    assert list(tests.columns) == ['axis', 'readout', 'n_blocks', 'statistic', 'p', 'q'] and kinds(tests) == 'ssifff'
    assert len(tests) == 7 * 12
    assert list(eff.columns) == ['base', 'axis', 'effect', 'n_readouts_effect', 'largest_readout', 'largest_size']
    assert kinds(eff) == 'ssbisf' and len(eff) == 10 * 7
    one = M.imitation(z, values, MAN, 'Sigma', REFS[1:])
    cols = ['base', 'axis', 'level', 'n_readouts', 'rms', 'D2', 'rho2', 'U', 'new', 'at_floor']
    assert list(one.columns) == cols + ['t_gbarA', 't_delta_gA', 't_tauA'] and kinds(one) == 'ssii' + 'ffff' + 'bbfff'
    assert len(one) == 50 and len(imit) == 7 * 50 and list(imit.columns) == cols + ['t_%s' % r for r in REFS]
    for r in REFS[1:]:
        lo, w = box(r)
        assert one['t_%s' % r].between(lo - 1e-9 * w, lo + w * (1 + 1e-9)).all()     # inside the box, to roundoff
    assert list(sc.columns) == ['axis', 'role', 'E', 'n_E', 'N', 'n_N', 'N_no_floor', 'freed']
    assert kinds(sc) == 'ssfififb'
    assert sc['axis'].tolist() == CAND + REFS and not sc.loc[sc['role'] == 'reference', 'freed'].any()
    assert M.SweepRule() == M.SweepRule(0.05, 1.2, 0.05, 10, 6, 1.0, 0.5, 0.5, 0.25)
    # the rule's numbers come from the object
    lax = M.scores(eff, imit, CAND, REFS, M.SweepRule(e_min=0.0, n_min=0.0))
    assert lax['freed'].tolist() == [True] * 3 + [False] * 4


def test_determinism():
    # N5: the starts are fixed, so two calls are bit-identical
    runs, values = small(2)
    rule = M.SweepRule(min_blocks=2)
    a = M.analyse(M.z_table(runs), values, MAN, CAND, REFS, rule)
    b = M.analyse(M.z_table(runs), values, MAN, CAND, REFS, rule)
    assert a[0]['q'].notna().all() and a[2]['U'].notna().all()
    for x, y in zip(a, b):
        pd.testing.assert_frame_equal(x, y, check_exact=True)


def test_edge_cases():
    runs, values = small(12)
    # every value tied: p = 1, no effect, and the largest size is 0
    tied = runs.copy()
    m = tied['axis'] == 'VA'
    tied.loc[m, M.READOUTS] = 0.5
    z = M.z_table(tied)
    t = M.axis_tests(z)
    assert (t.loc[t['axis'] == 'VA', 'p'] == 1.0).all() and t.loc[t['axis'] == 'VA', 'statistic'].isna().all()
    e = M.network_effects(z, t)
    assert not e.loc[e['axis'] == 'VA', 'effect'].any() and (e.loc[e['axis'] == 'VA', 'largest_size'] == 0).all()
    # negative values are clipped, infinities are missing
    odd = runs.head(2).copy()
    odd[M.READOUTS] = [[-1.0] * 12, [np.inf] * 12]
    oz = M.z_table(odd)
    assert (oz['mean_FR_Hz'].dropna() == -3.0).all() and oz['mean_FR_Hz'].isna().sum() == 1
    # two runs of one set_id: their mean on the z scale, and the count
    twice = pd.concat([runs, runs[runs['set_id'] == 'w1_J__Cm_l0'].assign(mean_FR_Hz=99.999, frac_active=0.9)])
    z1, z2 = (M.z_table(r).set_index(['base', 'axis', 'level']).loc[('w1_J', 'Cm', 0)] for r in (runs, twice))
    assert z2['n_runs'] == 2
    # mean of two float64 numbers: roundoff
    check_close('mean_of_runs', [z2['mean_FR_Hz'], z2['frac_active']],
                [(z1['mean_FR_Hz'] + 2.0) / 2, (z1['frac_active'] + 0.9) / 2], rtol=1e-14)
    # the base coordinate on a level: the base point is left out of the curve
    s = np.linspace(0, 1, 5)
    y = np.arange(5.0)[:, None] ** 2
    for sb, knots in ((0.25, 5), (0.25 + 0.5e-9, 5), (0.25 + 2e-9, 6), (-0.5, 6)):
        g, lo, hi = M._curve(s, y, sb)
        assert g.x.size == knots and (lo, hi) == (min(sb, 0.0), 1.0), (sb, g.x)
    # a displacement of exactly 0: U = 0, not new
    values_on = values.copy()
    still = runs.copy()
    still.loc[still['base'] == 'w1_J', M.READOUTS] = still.loc[
        (still['base'] == 'w1_J') & (still['axis'] == 'base'), M.READOUTS].to_numpy()
    d = M.imitation(M.z_table(still[still['base'] == 'w1_J']), values_on, MAN, 'Cm', REFS)
    assert (d['D2'] == 0).all() and (d['U'] == 0).all() and not d['new'].any()


def run_cli(argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            code = M.main(argv)
        except SystemExit as exc:      # argparse
            code = exc.code
    return code, out.getvalue()


def write_inputs(folder, runs, values):
    """runs.csv, two sets files and the manifest, as Blocks 21's amendment 2 writes them."""
    rows = []
    for b, v in values.iterrows():
        for a in list(AXES) + [M.BASE]:
            for lv in range(1 if a == M.BASE else 5):
                x = np.nan if a == M.BASE else MAN['axes'][a]['levels'][lv]
                r = {'set_id': '%s__%s_l%d' % (b, a, lv), 'sweep_base': b, 'sweep_axis': a, 'sweep_level': lv,
                     'sweep_value': x}
                for k, (idx, _s, _lo, _hi) in AXES.items():
                    r['params37_%d' % idx] = x if k == a else v[k]
                rows.append(r)
    d = pd.DataFrame(rows)
    first = d['sweep_base'].isin(list(values.index[::2]))
    for c, part in enumerate((d[first], d[~first])):
        part.to_csv(os.path.join(folder, 'neursweep_c%d.csv' % c), index=False, float_format='%.17g')
    with open(os.path.join(folder, 'neursweep_manifest.json'), 'w') as fh:
        json.dump(MAN, fh)
    runs.to_csv(os.path.join(folder, 'table.csv'), index=False)


def test_cli():
    # N6
    runs, values = small_analysed()[:2]
    with tempfile.TemporaryDirectory() as tmp:
        write_inputs(tmp, runs, values)
        out = os.path.join(tmp, 'res')
        man = os.path.join(tmp, 'neursweep_manifest.json')
        base = ['--sets', os.path.join(tmp, 'neursweep_c*.csv'), '--out', out]
        table = ['--runs_csv', os.path.join(tmp, 'table.csv')]
        code, text = run_cli(base + table + ['--manifest', man])
        assert code == 0, text
        assert sorted(os.listdir(out)) == ['axis_tests.csv', 'imitation.csv', 'network_effects.csv', 'report.txt',
                                           'runs.csv', 'scores.csv', 'scores.png', 'z.csv']
        last = text.strip().splitlines()[-1]
        assert last == ('[neursweep-analysis] 360 runs, 10 base vectors; freed: VR; summary in %s' % out), last
        want = small_analysed()[3:]
        for name, d in zip(('axis_tests', 'network_effects', 'imitation', 'scores'), want):
            got = pd.read_csv(os.path.join(out, name + '.csv'), float_precision='round_trip')
            # exact: every number is written with its shortest round-trip form
            pd.testing.assert_frame_equal(got, d, check_exact=True, check_dtype=False)
        with open(os.path.join(out, 'report.txt')) as fh:
            rep = fh.read()
        for phrase in ('biased upward', 'N_no_floor: N without', 'is shared by the networks', 'Holm-adjusted', 'twelve read-outs', 'weigh more than once', 'yardstick'):
            assert phrase in rep, phrase
        # --campaigns: every folder of the glob, through Block 21's function
        # (replaced here: no simulated campaign in this test)
        for c in ('camp_c0', 'camp_c1'):
            os.mkdir(os.path.join(tmp, c))
        half = {'camp_c0': runs.iloc[:180], 'camp_c1': runs.iloc[180:]}
        original = SA.runs_of_campaign
        SA.runs_of_campaign = lambda camp, fn: half[os.path.basename(camp)].to_dict('records')
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                pooled = M.load_runs(os.path.join(tmp, 'camp_c*'))
        finally:
            SA.runs_of_campaign = original
        pd.testing.assert_frame_equal(pooled, runs, check_exact=True)
        # exit status 2
        nobase = os.path.join(tmp, 'nobase.csv')
        runs[runs['axis'] != 'base'].to_csv(nobase, index=False)
        gone = os.path.join(tmp, 'none')
        for argv, word in (
                (base + table + ['--manifest', gone], 'none'),
                (base + ['--runs_csv', gone, '--manifest', man], 'none'),
                (base + ['--campaigns', gone + '*', '--manifest', man], 'no campaign'),
                (base + ['--manifest', man], '--runs_csv'),
                (['--sets', gone, '--out', out] + table + ['--manifest', man], 'no sets file'),
                (base + table + ['--manifest', man, '--candidates', 'Cm,DeltaA'], 'DeltaA'),
                (base + table + ['--manifest', man, '--candidates', 'Cm,Sigma'], 'once'),
                (base + ['--runs_csv', nobase, '--manifest', man], 'no base run'),
                (base + table, '--manifest')):
            code, text = run_cli(argv)
            assert code == 2 and word in text, (argv, code, text)


def test_ascii():
    # N7
    for name in ('neuron_sweep_analysis.py', 'smoke_test_neuron_sweep.py'):
        with open(os.path.join(HERE, name), 'rb') as fh:
            raw = fh.read()
        assert max(raw) < 128 and b'\r' not in raw and b'\t' not in raw, name


def test_holm():
    # N8. 1e-15: products and maxima of a few float64 numbers below 0.1
    check_close('holm', M.holm((0.01, 0.04, 0.03, 0.005)), (0.03, 0.06, 0.06, 0.02), rtol=0.0, atol=1e-15)
    check_close('holm_nan', M.holm((np.nan, 0.01, 0.04, np.nan, 0.03, 0.005)),
                (np.nan, 0.03, 0.06, np.nan, 0.06, 0.02), rtol=0.0, atol=1e-15)
    assert np.isnan(M.holm([np.nan, np.nan])).all() and M.holm([]).size == 0
    rng = make_rng()
    for _ in range(200):
        p = rng.uniform(size=int(rng.integers(1, 90))) ** 3
        q = M.holm(p)
        assert ((q >= p) & (q <= 1)).all() and (np.diff(q[np.argsort(p)]) >= 0).all()
        # the definition, written as a loop
        s, m = np.sort(p), p.size
        want = [max(min(1.0, (m - k) * s[k]) for k in range(i + 1)) for i in range(m)]
        check_close('holm_loop', np.sort(q), want, rtol=1e-14)      # roundoff
    # one tested pair: q = p
    runs, _ = small(10)
    runs = runs[runs['axis'].isin(['VA', 'base'])].copy()
    runs.loc[runs['base'] == 'w1_J', M.READOUTS[1:]] = np.nan        # 9 blocks for the others
    t = M.axis_tests(M.z_table(runs))
    one = t[t['p'].notna()]
    assert len(t) == 12 and len(one) == 1 and one['q'].iloc[0] == one['p'].iloc[0] < 1


def test_holm_reference():
    try:
        from statsmodels.stats.multitest import multipletests
    except ImportError:
        raise unittest.SkipTest('statsmodels is not installed')
    rng = make_rng()
    for _ in range(200):
        p = rng.uniform(size=int(rng.integers(1, 90))) ** 3
        check_close('holm_statsmodels', M.holm(p), multipletests(p, method='holm')[1], rtol=1e-12)   # roundoff


def test_floor():
    # N9. Three networks, a candidate that does nothing but noise; in w1_J its
    # last level has no burst (burst rate 0), no reference run is at the floor.
    runs, values = planted(3, make_rng(), 0.2, cand=lambda ub: {'Cm': np.zeros((5, 12))})
    rate = 'pr_burst_rate_per_min'

    def scored(r):
        z = M.z_table(r)
        d = M.imitation(z, values, MAN, 'Cm', REFS)
        return d.set_index(['base', 'level']), M.scores(M.network_effects(z, M.axis_tests(z)), d, ['Cm'], []).loc[0]

    def with_value(base, axis, level, readout, value, r=runs):
        r = r.copy()
        r.loc[(r['base'] == base) & (r['axis'] == axis) & (r['level'] == level), readout] = value
        return r

    d, s = scored(runs)
    assert not d['at_floor'].any() and s['N'] == s['N_no_floor'] == 0
    silent = with_value('w1_J', 'Cm', 4, rate, 0.0)
    d, s = scored(silent)
    assert d.index[d['at_floor']].tolist() == [('w1_J', 4)] == d.index[d['new']].tolist()
    assert s['N'] == 1 / 3 and s['N_no_floor'] == 0 and s['n_N'] == 3
    # the base run at the floor marks every level of its vector
    d, _ = scored(with_value('w2_J', 'base', 0, rate, 0.0))
    assert d['at_floor'].groupby('base').sum().to_dict() == {'w1_J': 0, 'w2_J': 5, 'w3_J': 0}
    # a read-out that is not used for the level does not count, nor does a linear one at 0
    d, _ = scored(with_value('w1_J', 'tauA', 0, rate, np.nan, silent))
    assert not d['at_floor'].any() and (d.loc['w1_J', 'n_readouts'] == 11).all()
    d, _ = scored(with_value('w1_J', 'Cm', 4, 'frac_active', 0.0))
    assert not d['at_floor'].any() and d.loc[('w1_J', 4), 'new']
    # a level that is not assessed: False, and no vector left gives NaN
    gone = silent[silent['axis'] != 'base']
    d, s = scored(gone)
    assert not d['at_floor'].any() and s['n_N'] == 0 and np.isnan(s['N_no_floor'])
    # nothing at the floor and new levels present: N_no_floor = N
    sc, imit = small_analysed()[6], small_analysed()[5]
    assert not imit['at_floor'].any() and (sc['N_no_floor'] == sc['N']).all() and (sc['N'] == 1).any()


# ---------------------------------------------------------------- runner ---

def _environment():
    parts = [f"python {platform.python_version()}"]
    for package in REPORT_PACKAGES:
        try:
            parts.append(f"{package} {importlib.metadata.version(package)}")
        except importlib.metadata.PackageNotFoundError:
            parts.append(f"{package} (not installed)")
    parts.append(platform.platform())
    parts.append(f"seed {SEED}")
    return " | ".join(parts)


def main():
    checks = [(name, obj) for name, obj in globals().items()
              if name.startswith("test_") and callable(obj)]
    print(f"== {Path(__file__).name}")
    print(_environment())

    results = []
    for name, func in checks:
        start = time.perf_counter()
        try:
            func()
            status, detail = "PASS", ""
        except unittest.SkipTest as exc:
            status, detail = "SKIP", str(exc)
        except NotImplementedError as exc:
            status, detail = "TODO", str(exc)
        except AssertionError as exc:
            status, detail = "FAIL", str(exc)
        except Exception:  # unexpected errors are reported, never hidden
            status, detail = "ERROR", traceback.format_exc()
        results.append((name, status, time.perf_counter() - start, detail))

    width = max([len(name) for name, _, _, _ in results] + [4])
    for name, status, seconds, detail in results:
        lines = detail.strip().splitlines()
        headline = lines[0] if lines else ""
        print(f"{status:<5}  {name:<{width}}  {seconds:8.3f}s  {headline}".rstrip())

    for name, status, _seconds, detail in results:
        if status in ("FAIL", "ERROR"):
            print(f"\n---- {status}: {name}\n{detail.strip()}")

    counts = {s: sum(1 for r in results if r[1] == s)
              for s in ("PASS", "FAIL", "ERROR", "TODO", "SKIP")}
    print("\n-- " + ", ".join(f"{n} {s.lower()}" for s, n in counts.items()))
    for path in _SAVED_ARTIFACTS:
        print(f"-- arrays from a failed comparison: {path}")
    failed = counts["FAIL"] + counts["ERROR"] + counts["TODO"]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
