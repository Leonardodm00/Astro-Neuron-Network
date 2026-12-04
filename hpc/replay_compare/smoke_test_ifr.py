"""Smoke test for the instantaneous firing rate and the loaders of the
replay comparison -- Block 16 in specs/SPEC.md (ifr.py, loading.py).

Checks, from the strongest oracle to the weakest
    test_known_answer   one spike at a bin centre gives the normalised
                        Gaussian kernel; c spikes in every bin give R = c / n_e
    test_reference      S against a brute-force convolution (numpy only) of
                        the explicitly reflected count vector
    test_convergence    skipped: not a discretisation
    test_invariants     total conserved (sum R n_e = M), mean(r) = M/(n_e T),
                        R >= 0, doubling n_e halves R
    test_contract       shapes (K,), dtypes, t_centers, K = 18,000 for 180 s
    test_determinism    skipped: no randomness in the code under test
    test_edge_cases     empty window, t = 0, t = T, negative and NaN times,
                        T not whole bins, t_skip, no kept bin, n_e < 1,
                        left-closed bins
    test_loaders        the two file formats, written by the test in a
                        temporary directory: round trip, absent MEA file,
                        duration from topology_meta.json, refusals

Run (from this folder; the test also puts its folder on sys.path)
    cd hpc/replay_compare && python smoke_test_ifr.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    cd hpc/replay_compare && python -m pytest smoke_test_ifr.py -q
        The same checks through pytest.

Debug
    A failed check_close() saves both arrays to
        <system tmp>/smoke_test_ifr_artifacts/<check name>.npz
    (every such path is printed at the end of the run). Inspect it with
        d = np.load(path); diff = d["actual"] - d["expected"]

Every file this test writes is under a temporary directory.
Keep this file pure ASCII, LF line endings (hpc-python-compat).
"""
from __future__ import annotations

import importlib.metadata
import json
import os
import platform
import re
import sys
import tempfile
import time
import traceback
import unittest
import warnings
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal  # noqa: F401

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd                                   # noqa: E402

import ifr as ifr_mod                                 # noqa: E402
import loading                                        # noqa: E402
from config import CompareConfig, IFRConfig           # noqa: E402
from containers import SpikeWindow                    # noqa: E402

SEED = 12345  # SPEC.md fixes no seed; it only draws the test inputs
REPORT_PACKAGES = ("numpy", "scipy", "pandas")
ARTIFACT_DIR = Path(tempfile.gettempdir()) / "smoke_test_ifr_artifacts"
_SAVED_ARTIFACTS = []  # files written by check_close during this run

CFG = IFRConfig()                  # bin_s 0.01 s, sigma 2 bins, 'reflect', truncate 4
# Block 15's INDEX_COLUMNS, in its order (SPEC Block 15): the test index is
# written with every column, loading.INDEX_COLUMNS being a subset.
BLOCK15_INDEX_COLUMNS = (
    'set_id', 'well', 'condition', 'kind', 'batch', 'reliability',
    'source_subregion', 'source_window_idx', 'vector_idx', 'n_sets_sharing',
    'sweep_dir', 'topo_idx', 'iter_idx', 'status', 'seed_run', 'conn_prob',
    'n_neuronal_spikes', 'mean_FR_Hz', 'frac_active', 'activity_class',
    'npz_relpath')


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


def observed_order(h, err):
    """Least-squares slope p of log e(h) = log C + p * log h.

    h: step sizes (any order); err: positive errors e(h) at those steps.
    """
    h = np.asarray(h, dtype=float)
    err = np.asarray(err, dtype=float)
    if np.any(err <= 0.0):
        raise ValueError("observed_order needs strictly positive errors")
    slope, _intercept = np.polyfit(np.log(h), np.log(err), 1)
    return float(slope)


def kernel(sigma_b: float, truncate: float) -> np.ndarray:
    """The normalised discrete Gaussian of SPEC Block 16, from its formula:
    w[j] proportional to exp(-j^2 / (2 sigma_b^2)), |j| <= int(truncate *
    sigma_b + 0.5). Returned for j = -r .. r."""
    r = int(truncate * sigma_b + 0.5)
    j = np.arange(-r, r + 1, dtype=np.float64)
    w = np.exp(-j ** 2 / (2.0 * sigma_b ** 2))
    return w / w.sum()


def window_from_counts(counts, duration_s, bin_s, n_channels=1) -> SpikeWindow:
    """counts[k] spikes at the centre of bin k, on channel 0."""
    counts = np.asarray(counts, dtype=np.int64)
    centres = (np.arange(counts.size, dtype=np.float64) + 0.5) * bin_s
    t = np.repeat(centres, counts)
    return SpikeWindow(t=t, ch=np.zeros(t.size, dtype=np.int64),
                       n_channels=n_channels, duration_s=duration_s)


def expect_value_error(what, func, *args, **kwargs):
    try:
        func(*args, **kwargs)
    except ValueError:
        return
    raise AssertionError('%s: no ValueError' % what)


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    # (a) One spike at the centre of bin k0, 8 < k0 < K - 9, n_e = 1:
    # S[k] = w[k - k0], zero beyond the kernel's half-width 8.
    T, K, k0 = 1.0, 100, 50
    win = window_from_counts(np.eye(1, K, k0, dtype=np.int64)[0], T, CFG.bin_s)
    res = ifr_mod.ifr(win, CFG)
    w = kernel(CFG.sigma_bins, CFG.truncate)
    r = (w.size - 1) // 2
    assert r == 8, r
    expected = np.zeros(K)
    expected[k0 - r:k0 + r + 1] = w
    # rtol 1e-12: the only error is float64 roundoff of a 17-term weighted sum
    # and of the kernel's normalisation (~1e-16 relative).
    check_close('single_spike_S', res.R * res.n_channels, expected, rtol=1e-12)
    check_close('single_spike_rate', res.rate_hz, expected / CFG.bin_s, rtol=1e-12)

    # (b) c spikes in every bin, n_e = 3: R[k] = c / n_e everywhere, also at
    # the two ends ('reflect' extends a constant by the same constant).
    c, n_e = 2, 3
    win = window_from_counts(np.full(K, c), T, CFG.bin_s, n_channels=n_e)
    res = ifr_mod.ifr(win, CFG)
    # rtol 1e-12: float64 roundoff of sum(w) * c, sum(w) = 1 to ~1e-16.
    check_close('constant_R', res.R, np.full(K, c / n_e), rtol=1e-12)


def test_reference():
    # S against the explicit construction of SPEC Block 16 in numpy only:
    # C extended by reflection (d c b a | a b c d | d c b a) on each side,
    # then the symmetric kernel applied as a 'valid' convolution.
    rng = make_rng()
    T, K = 3.0, 300
    C = rng.integers(0, 7, size=K)
    win = window_from_counts(C, T, CFG.bin_s)
    assert_array_equal(ifr_mod.spike_counts(win.t, T, CFG.bin_s), C)
    res = ifr_mod.ifr(win, CFG)
    w = kernel(CFG.sigma_bins, CFG.truncate)
    r = (w.size - 1) // 2
    Cf = C.astype(np.float64)
    ext = np.concatenate([Cf[:r][::-1], Cf, Cf[-r:][::-1]])
    S_ref = np.array([np.dot(w, ext[k:k + 2 * r + 1]) for k in range(K)])
    # rtol 1e-10, atol 1e-12 (SPEC): two summation orders of a 17-term sum of
    # O(1..10) values agree to a few ulp; atol covers entries near 0.
    check_close('reference_S', res.R * res.n_channels, S_ref, rtol=1e-10, atol=1e-12)


def test_convergence():
    raise unittest.SkipTest("not a discretisation: the bins are the definition")


def test_invariants():
    rng = make_rng()
    T, n_e, M = 10.0, 9, 5000
    t = rng.uniform(0.0, T, size=M)
    ch = rng.integers(0, n_e, size=M)
    win = SpikeWindow(t=t, ch=ch, n_channels=n_e, duration_s=T)
    res = ifr_mod.ifr(win, CFG)
    # rtol 1e-12: 'reflect' conserves the total exactly in real arithmetic;
    # float64 roundoff of a sum of 1,000 terms is ~1e-13 relative at most.
    check_close('total_conserved', np.sum(res.R) * n_e, M, rtol=1e-12)
    check_close('mean_rate', np.mean(res.rate_hz), M / (n_e * T), rtol=1e-12)
    assert np.all(res.R >= 0.0), 'R has negative values'
    win2 = SpikeWindow(t=t, ch=ch, n_channels=2 * n_e, duration_s=T)
    res2 = ifr_mod.ifr(win2, CFG)
    # rtol 1e-12: S / (2 n) and (S / n) / 2 differ by one rounding at most.
    check_close('double_n_e_halves_R', res2.R, res.R / 2.0, rtol=1e-12)
    st = ifr_mod.ifr_stats(res.rate_hz, res.bin_s)
    check_close('stats_mean', st['mean_hz'], M / (n_e * T), rtol=1e-12)
    assert st['q05_hz'] <= st['q50_hz'] <= st['q95_hz'] <= st['max_hz'], st


def test_contract():
    T = CompareConfig().duration_s                     # 180 s
    C = ifr_mod.spike_counts(np.zeros(0, dtype=np.float32), T, CFG.bin_s)
    assert C.shape == (18000,) and C.dtype == np.int64, (C.shape, C.dtype)
    rng = make_rng()
    t = np.sort(rng.uniform(0.0, T, size=2000)).astype(np.float32)
    t = t[t < T]                                       # float32 rounding may reach T
    win = SpikeWindow(t=t, ch=np.zeros(t.size, dtype=np.int64), n_channels=9,
                      duration_s=T)
    res = ifr_mod.ifr(win, CFG)
    for name in ('t_centers', 'R', 'rate_hz'):
        a = getattr(res, name)
        assert a.shape == (18000,), (name, a.shape)
        assert a.dtype == np.float64, (name, a.dtype)
        assert np.all(np.isfinite(a)), name
    assert res.n_channels == 9 and res.bin_s == CFG.bin_s
    k = np.arange(18000)
    # rtol 1e-12: one product of float64 numbers.
    check_close('t_centers', res.t_centers, (k + 0.5) * CFG.bin_s, rtol=1e-12)
    check_close('rate_is_R_over_bin', res.rate_hz, res.R / CFG.bin_s, rtol=1e-12)
    st = ifr_mod.ifr_stats(res.rate_hz, res.bin_s, 0.0, (0.05, 0.5, 0.95))
    assert sorted(st) == sorted(['mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz']), st
    assert all(type(v) is float for v in st.values()), st
    q = np.quantile(res.rate_hz, [0.05, 0.5, 0.95], method='linear')
    # rtol 1e-12: the same library call on the same array.
    check_close('stats_quantiles', [st['q05_hz'], st['q50_hz'], st['q95_hz']], q, rtol=1e-12)


def test_determinism():
    raise unittest.SkipTest("no randomness in the code under test")


def test_edge_cases():
    T, K = 1.0, 100
    # empty window -> zeros and every statistic 0
    empty = SpikeWindow(t=np.zeros(0), ch=np.zeros(0, dtype=np.int64), n_channels=9,
                        duration_s=T)
    res = ifr_mod.ifr(empty, CFG)
    assert res.R.shape == (K,) and np.all(res.R == 0.0) and np.all(res.rate_hz == 0.0)
    st = ifr_mod.ifr_stats(res.rate_hz, res.bin_s)
    assert all(v == 0.0 for v in st.values()), st
    # a spike at t = 0 is in bin 0; the last representable time before T is
    # in bin K - 1 (numpy.histogram's closed last bin is never reached)
    C = ifr_mod.spike_counts(np.array([0.0, np.nextafter(T, 0.0)]), T, CFG.bin_s)
    assert C[0] == 1 and C[K - 1] == 1 and C.sum() == 2, (C[0], C[K - 1])
    # left-closed bins on exactly representable edges (Delta = 0.125 s):
    # t = 0.25 is in bin 2, not 1
    C = ifr_mod.spike_counts(np.array([0.25, 0.375 - 1e-12]), 1.0, 0.125)
    assert_array_equal(C, [0, 0, 2, 0, 0, 0, 0, 0])
    # t = T, negative, NaN, inf -> ValueError
    for bad in ([T], [-1e-9], [np.nan], [np.inf], [0.5, np.nan]):
        expect_value_error('t = %r' % (bad,), ifr_mod.spike_counts, np.array(bad), T, CFG.bin_s)
        win = SpikeWindow(t=np.array(bad), ch=np.zeros(len(bad), dtype=np.int64),
                          n_channels=1, duration_s=T)
        expect_value_error('ifr t = %r' % (bad,), ifr_mod.ifr, win, CFG)
    # T not a whole number of bins -> ValueError; within 1e-9 T it is accepted
    expect_value_error('T = 1.005', ifr_mod.spike_counts, np.zeros(0), 1.005, CFG.bin_s)
    expect_value_error('T = 0', ifr_mod.spike_counts, np.zeros(0), 0.0, CFG.bin_s)
    assert ifr_mod.spike_counts(np.zeros(0), 1.0 + 1e-12, CFG.bin_s).size == K
    # n_e < 1 -> ValueError
    expect_value_error('n_e = 0', ifr_mod.ifr,
                       SpikeWindow(t=np.zeros(0), ch=np.zeros(0, dtype=np.int64),
                                   n_channels=0, duration_s=T), CFG)
    # t_skip removes exactly the bins that end at or before it
    rate = np.arange(K, dtype=np.float64)              # rate[k] = k
    # 0.35 and 0.7: (k + 1) * 0.01 is one ulp above the literal in float64
    # (35 * 0.01 = 0.35000000000000003), the case a bare <= would get wrong
    for t_skip, first_kept in ((0.0, 0), (0.005, 0), (0.01, 1), (0.03, 3),
                               (0.035, 3), (0.35, 35), (0.7, 70), (0.99, 99)):
        st = ifr_mod.ifr_stats(rate, CFG.bin_s, t_skip)
        kept = rate[first_kept:]
        # exact: the kept values are integers and their mean is exact here
        assert st['mean_hz'] == float(np.mean(kept)), (t_skip, st, first_kept)
        assert st['max_hz'] == K - 1.0
        assert st['q50_hz'] == float(np.quantile(kept, 0.5)), (t_skip, st)
    # no kept bin -> ValueError (t_skip at and beyond the last bin end)
    expect_value_error('t_skip = T', ifr_mod.ifr_stats, rate, CFG.bin_s, 1.0)
    expect_value_error('t_skip > T', ifr_mod.ifr_stats, rate, CFG.bin_s, 2.0)
    expect_value_error('t_skip NaN', ifr_mod.ifr_stats, rate, CFG.bin_s, float('nan'))
    expect_value_error('rate NaN', ifr_mod.ifr_stats, np.array([1.0, np.nan]), CFG.bin_s)


# ----------------------------------------------------------- loader files ---

def _index_row(**kw):
    row = {'set_id': 'w3_J', 'well': 3, 'condition': 'WT', 'kind': 'J', 'batch': 1,
           'reliability': 'reliable', 'source_subregion': 2, 'source_window_idx': 5,
           'vector_idx': 0, 'n_sets_sharing': 1, 'sweep_dir': 'sweep_replay_task0000',
           'topo_idx': 0, 'iter_idx': 0, 'status': 'ok', 'seed_run': 225673943,
           'conn_prob': 0.2345, 'n_neuronal_spikes': 5, 'mean_FR_Hz': 1.25,
           'frac_active': 0.5, 'activity_class': 'active',
           'npz_relpath': 'sweep_replay_task0000/topo_00000/iter_00000.npz'}
    row.update(kw)
    return row


def _write_campaign(root, rows, spikes, nn=19, simtime_s=2.0):
    """A campaign folder in Block 15's format (keys and dtypes of a real run
    of the sweep, 2026-12-04): iter npz (spk_N_t float32, spk_N_i int32) and
    topology_meta.json (Nn, simtime_s) beside it."""
    camp = os.path.join(root, 'campaign')
    for row, (t, i) in zip(rows, spikes):
        if not row['npz_relpath']:
            continue
        p = os.path.join(camp, row['npz_relpath'])
        os.makedirs(os.path.dirname(p), exist_ok=True)
        np.savez(p, spk_N_t=np.asarray(t, dtype=np.float32),
                 spk_N_i=np.asarray(i, dtype=np.int32),
                 seed_run=np.int64(row['seed_run'] if row['seed_run'] != '' else -1),
                 conn_prob=np.float64(row['conn_prob']),
                 spk_A_t=np.zeros(0, np.float32), spk_A_i=np.zeros(0, np.int32))
        with open(os.path.join(os.path.dirname(p), 'topology_meta.json'), 'w') as fh:
            json.dump({'Nn': nn, 'simtime_s': simtime_s, 'other': 1}, fh)
    pd.DataFrame(rows, columns=list(BLOCK15_INDEX_COLUMNS)).to_csv(
        os.path.join(camp, 'replay_index.csv'), index=False)
    return camp


def _write_mea(mea_dir, row, det_t, det_ch, seed_run, simtime):
    """A virtual-MEA file in the format of process_campaign.py (keys and
    dtypes of a real run, 2026-12-04)."""
    p = loading.mea_path(mea_dir, row['sweep_dir'], row['topo_idx'], row['iter_idx'])
    os.makedirs(os.path.dirname(p), exist_ok=True)
    xy = np.array([[60.0 * (k % 3), 60.0 * (k // 3)] for k in range(9)], dtype=np.float32)
    np.savez(p, det_t=np.asarray(det_t, np.float32), det_ch=np.asarray(det_ch, np.int32),
             det_amp=np.zeros(len(det_t), np.float32), electrode_centers=xy,
             seed_run=np.int64(seed_run), simtime=np.float64(simtime),
             iter_idx=np.int32(row['iter_idx']), topo_idx=np.int32(row['topo_idx']))
    return p


def _write_recorded(rec_dir, entries):
    """Recorded windows in the contract format of SPEC Block 16."""
    os.makedirs(rec_dir, exist_ok=True)
    rows = []
    for (well, cond, sub, win, det_t, det_ch, dur, n_e) in entries:
        fname = 'w%d_s%d_win%d.npz' % (well, sub, win)
        np.savez(os.path.join(rec_dir, fname), det_t=np.asarray(det_t, np.float64),
                 det_ch=np.asarray(det_ch, np.int64), duration_s=np.float64(dur),
                 n_electrodes=np.int64(n_e))
        rows.append({'well': well, 'condition': cond, 'subregion': sub,
                     'window_idx': win, 'file': fname})
    pd.DataFrame(rows, columns=list(loading.RECORDED_COLUMNS)).to_csv(
        os.path.join(rec_dir, 'recorded_windows_index.csv'), index=False)


def test_loaders():
    with tempfile.TemporaryDirectory() as root:
        # --- simulated side: two ok runs and one row of each other status,
        # their cells empty as SPEC Block 15 says [amendment 1] -------------
        t0 = np.array([0.0084, 0.3184, 0.47265, 1.5, 1.999], dtype=np.float32)
        i0 = np.array([4, 14, 6, 18, 0], dtype=np.int32)
        t1 = np.array([0.25, 1.0, 2.0], dtype=np.float32)       # 2.0 = T: dropped
        i1 = np.array([1, 2, 3], dtype=np.int32)
        rows = [_index_row(),
                _index_row(iter_idx=1, seed_run=99,
                           npz_relpath='sweep_replay_task0000/topo_00000/iter_00001.npz'),
                _index_row(set_id='w4_S', well=4, kind='S', iter_idx=0, status='missing',
                           seed_run='', n_neuronal_spikes='', mean_FR_Hz='',
                           frac_active='', activity_class='', npz_relpath='',
                           sweep_dir='sweep_replay_task0001', vector_idx=1),
                _index_row(set_id='w4_S', well=4, kind='S', iter_idx=1, status='failed',
                           seed_run=4242, n_neuronal_spikes='', mean_FR_Hz='',
                           frac_active='', activity_class='', npz_relpath='',
                           sweep_dir='sweep_replay_task0001', vector_idx=1),
                _index_row(set_id='w5_J', well=5, iter_idx=0, status='mismatch',
                           seed_run=31, n_neuronal_spikes=12, mean_FR_Hz=3.5,
                           frac_active=0.75, activity_class='', npz_relpath='',
                           sweep_dir='sweep_replay_task0002', vector_idx=2)]
        camp = _write_campaign(root, rows, [(t0, i0), (t1, i1)] + [(None, None)] * 3)
        mea = os.path.join(root, 'mea')
        mt = np.array([0.4727, 0.66, 1.2], dtype=np.float32)
        mc = np.array([0, 8, 4], dtype=np.int32)
        # the MEA file's 'simtime' (last spike rounded up) differs from 2.0 s
        _write_mea(mea, rows[0], mt, mc, rows[0]['seed_run'], simtime=3.0)

        idx = loading.read_replay_index(camp)
        assert list(idx['status']) == ['ok', 'ok', 'missing', 'failed', 'mismatch'], \
            list(idx['status'])
        for c in ('well', 'source_subregion', 'source_window_idx', 'vector_idx',
                  'topo_idx', 'iter_idx'):
            assert idx[c].dtype == np.int64, (c, idx[c].dtype)
        assert idx['seed_run'].dtype == pd.Int64Dtype(), idx['seed_run'].dtype
        assert idx['seed_run'].iloc[2] is pd.NA, repr(idx['seed_run'].iloc[2])
        assert [int(v) for v in idx['seed_run'].iloc[[0, 1, 3, 4]]] == \
            [225673943, 99, 4242, 31]
        for c in ('conn_prob', 'mean_FR_Hz', 'frac_active'):
            assert idx[c].dtype == np.float64, (c, idx[c].dtype)
        assert np.isnan(idx['mean_FR_Hz'].iloc[2]) and np.isnan(idx['frac_active'].iloc[3])
        assert idx['mean_FR_Hz'].iloc[4] == 3.5 and idx['conn_prob'].iloc[2] == 0.2345
        assert list(idx['npz_relpath'].iloc[2:]) == ['', '', ''], list(idx['npz_relpath'])
        assert isinstance(idx['set_id'].iloc[0], str)

        # round trip of the spikes; float32 -> float64 is exact
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            runs = loading.load_sim_runs(idx, camp, mea)
        assert len(runs) == 2, len(runs)
        s0, s1 = runs
        assert_array_equal(s0.neurons.t, t0.astype(np.float64))
        assert_array_equal(s0.neurons.ch, i0.astype(np.int64))
        assert s0.neurons.t.dtype == np.float64 and s0.neurons.ch.dtype == np.int64
        assert s0.neurons.n_channels == 19 and s0.neurons.duration_s == 2.0
        assert s0.electrodes is not None
        assert_array_equal(s0.electrodes.t, mt.astype(np.float64))
        assert_array_equal(s0.electrodes.ch, mc.astype(np.int64))
        assert s0.electrodes.n_channels == 9
        # duration from topology_meta.json, not the MEA file's simtime (3.0)
        assert s0.electrodes.duration_s == 2.0, s0.electrodes.duration_s
        assert (s0.set_id, s0.well, s0.kind, s0.seed_run, s0.iter_idx) == \
            ('w3_J', 3, 'J', 225673943, 0)
        assert s0.conn_prob == 0.2345 and s0.source_subregion == 2
        # the MEA file of run 1 is absent -> electrodes None
        assert s1.electrodes is None
        # spikes at t >= T are dropped and counted in a warning
        assert_array_equal(s1.neurons.t, t1[:2].astype(np.float64))
        msgs = [str(w.message) for w in caught]
        assert any('1 spike(s)' in m and 'dropped' in m for m in msgs), msgs
        # no MEA folder -> electrodes None
        assert loading.load_sim_run(idx.iloc[0].to_dict(), camp, None).electrodes is None
        # the IFR of a loaded window runs (T = 2 s = 200 bins)
        assert ifr_mod.ifr(s0.electrodes, CFG).R.shape == (200,)

        # a non-ok row of any status -> ValueError
        for k in (2, 3, 4):
            expect_value_error('%s row' % idx['status'].iloc[k], loading.load_sim_run,
                               idx.iloc[k].to_dict(), camp, mea)
        # an ok row with an empty seed_run, mean_FR_Hz, frac_active or
        # npz_relpath -> ValueError naming the row
        for k, (col, val) in enumerate((('seed_run', ''), ('mean_FR_Hz', ''),
                                        ('frac_active', ''), ('npz_relpath', ''))):
            rows_e = [_index_row(), _index_row(iter_idx=1, **{col: val})]
            camp_e = _write_campaign(os.path.join(root, 'e%d' % k), rows_e,
                                     [(t0, i0), (t0, i0)])
            try:
                loading.read_replay_index(camp_e)
            except ValueError as exc:
                assert 'rows' in str(exc) and '[1]' in str(exc), str(exc)
            else:
                raise AssertionError('ok row with empty %s: no ValueError' % col)
        # a seed_run mismatch -> ValueError
        bad = idx.iloc[0].to_dict()
        bad['seed_run'] = 1
        expect_value_error('seed_run mismatch', loading.load_sim_run, bad, camp, mea)
        # an out-of-range neuron index -> ValueError
        rows_bad = [_index_row()]
        camp_bad = _write_campaign(os.path.join(root, 'b1'), rows_bad,
                                   [(t0, np.array([0, 1, 2, 3, 19], np.int32))])
        expect_value_error('neuron index 19 of 19', loading.load_sim_runs,
                           loading.read_replay_index(camp_bad), camp_bad, None)
        # a missing index column -> ValueError naming it
        p = os.path.join(camp, 'replay_index.csv')
        pd.read_csv(p).drop(columns=['seed_run']).to_csv(p, index=False)
        try:
            loading.read_replay_index(camp)
        except ValueError as exc:
            assert 'seed_run' in str(exc), str(exc)
        else:
            raise AssertionError('missing column: no ValueError')

        # mea_path
        assert loading.mea_path('/m', 'sweep_replay_task0003', 0, 1) == \
            os.path.join('/m', 'sweep_replay_task0003', 'topo_00000', 'mea_iter_00001.npz')

        # --- recorded side ---------------------------------------------------
        rec = os.path.join(root, 'rec')
        rt = np.array([0.0, 12.5, 179.99])
        rc = np.array([0, 8, 3])
        _write_recorded(rec, [(3, 'WT', 2, 5, rt, rc, 180.0, 9),
                              (3, 'WT', 2, 6, [], [], 180.0, 9)])
        ridx = loading.read_recorded_index(rec)
        assert len(ridx) == 2 and ridx['well'].dtype == np.int64
        rw = loading.load_recorded_window(ridx.iloc[0].to_dict(), rec)
        assert (rw.well, rw.condition, rw.subregion, rw.window_idx) == (3, 'WT', 2, 5)
        assert_array_equal(rw.spikes.t, rt)
        assert_array_equal(rw.spikes.ch, rc)
        assert rw.spikes.t.dtype == np.float64 and rw.spikes.ch.dtype == np.int64
        assert rw.spikes.n_channels == 9 and rw.spikes.duration_s == 180.0
        r_iter = next(ridx.itertuples(index=False))._asdict()
        assert_array_equal(loading.load_recorded_window(r_iter, rec).spikes.t, rt)
        assert loading.load_recorded_window(ridx.iloc[1].to_dict(), rec).spikes.t.size == 0
        # a duplicated recorded window -> ValueError
        rec2 = os.path.join(root, 'rec2')
        _write_recorded(rec2, [(3, 'WT', 2, 5, rt, rc, 180.0, 9),
                               (3, 'WT', 2, 5, rt, rc, 180.0, 9)])
        expect_value_error('duplicated window', loading.read_recorded_index, rec2)
        # a missing recorded column -> ValueError
        rec3 = os.path.join(root, 'rec3')
        _write_recorded(rec3, [(3, 'WT', 2, 5, rt, rc, 180.0, 9)])
        p = os.path.join(rec3, 'recorded_windows_index.csv')
        pd.read_csv(p).drop(columns=['subregion']).to_csv(p, index=False)
        expect_value_error('missing recorded column', loading.read_recorded_index, rec3)
        # an out-of-range slot, an out-of-range time, unequal lengths -> ValueError
        rec4 = os.path.join(root, 'rec4')
        _write_recorded(rec4, [(1, 'KO', 0, 0, rt, [0, 9, 3], 180.0, 9),
                               (1, 'KO', 0, 1, [0.0, 180.0], [0, 1], 180.0, 9),
                               (1, 'KO', 0, 2, [-0.1, 1.0], [0, 1], 180.0, 9),
                               (1, 'KO', 0, 3, [0.0, 1.0], [0], 180.0, 9),
                               (1, 'KO', 0, 4, [0.0, np.nan], [0, 1], 180.0, 9),
                               (1, 'KO', 0, 5, [0.0, 1.0], [-1, 1], 180.0, 9)])
        ridx4 = loading.read_recorded_index(rec4)
        for k, what in enumerate(('slot 9 of 9', 't = duration_s', 't < 0',
                                  'unequal lengths', 't NaN', 'slot -1')):
            expect_value_error(what, loading.load_recorded_window,
                               ridx4.iloc[k].to_dict(), rec4)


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
