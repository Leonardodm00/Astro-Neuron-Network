"""Spec-derived tests of SPEC Block 16 (the IFR and the loaders).

Oracles (SPEC Block 16 "Mathematics", "Inputs", "Test oracles"): C by the
half-open bin rule; S as an explicit reflected convolution with the kernel
w[j] ~ exp(-j^2 / (2 sigma_b^2)), |j| <= int(truncate sigma_b + 0.5) = 8,
built here with numpy only; R = max(S, 0) / n_e; r = R / Delta;
t_k = (k + 1/2) Delta; statistics with numpy.quantile (linear) over bins
with (k + 1) Delta > t_skip.
"""
import json
import os
import sys
import tempfile
import warnings

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _spec_helpers import RC  # noqa: E402

sys.path.insert(0, RC)
import ifr as IFR  # noqa: E402
import loading as LD  # noqa: E402
from config import IFRConfig  # noqa: E402
from containers import SpikeWindow  # noqa: E402

CFG = IFRConfig()


def kernel(sigma=2.0, truncate=4.0):
    r = int(truncate * sigma + 0.5)
    j = np.arange(-r, r + 1)
    w = np.exp(-j ** 2 / (2.0 * sigma ** 2))
    return w / w.sum(), r


def reflect_conv(C, sigma=2.0, truncate=4.0):
    """S[k] = sum_j w[j] C~[k - j] with 'reflect' (d c b a | a b c d | d c b a)."""
    w, r = kernel(sigma, truncate)
    C = np.asarray(C, dtype=np.float64)
    K = C.size
    out = np.zeros(K)
    for k in range(K):
        acc = 0.0
        for jj, wj in zip(range(-r, r + 1), w):
            i = k - jj
            # reflect: index -1 -> 0, -2 -> 1, K -> K-1, K+1 -> K-2 (repeat if needed)
            while i < 0 or i >= K:
                i = -i - 1 if i < 0 else 2 * K - i - 1
            acc += wj * C[i]
        out[k] = acc
    return out


def counts_oracle(t, T, d):
    K = int(round(T / d))
    C = np.zeros(K, dtype=np.int64)
    for x in t:
        C[int(np.floor(x / d))] += 1
    return C


# ------------------------------------------------------------- the IFR ---

def test_counts_random_away_from_edges():
    rng = np.random.default_rng(1)
    T, d = 5.0, 0.01
    k = rng.integers(0, 500, 400)
    t = (k + rng.uniform(0.05, 0.95, k.size)) * d       # away from edges: floor is unambiguous
    C = IFR.spike_counts(t, T, d)
    assert C.dtype == np.int64 and C.shape == (500,)
    np.testing.assert_array_equal(C, counts_oracle(t, T, d))


def test_K_for_180s():
    assert IFR.spike_counts(np.array([]), 180.0, 0.01).shape == (18000,)


def test_single_spike_kernel():
    T, d, k0 = 1.0, 0.01, 40
    win = SpikeWindow(t=np.array([(k0 + 0.5) * d]), ch=np.array([0]), n_channels=1, duration_s=T)
    res = IFR.ifr(win, CFG)
    w, r = kernel()
    S = np.zeros(100)
    S[k0 - r:k0 + r + 1] = w
    np.testing.assert_allclose(res.R, S, rtol=1e-12, atol=1e-15)   # float64 roundoff
    np.testing.assert_allclose(res.rate_hz, S / d, rtol=1e-12, atol=1e-13)
    np.testing.assert_allclose(res.t_centers, (np.arange(100) + 0.5) * d, rtol=0, atol=1e-15)
    assert res.R.dtype == np.float64 and res.rate_hz.dtype == np.float64


def test_reference_reflected_convolution_and_invariants():
    rng = np.random.default_rng(7)
    T, d, n_e = 2.0, 0.01, 9
    t = rng.uniform(0, T, 700)
    t = t[t < T]
    ch = rng.integers(0, n_e, t.size)
    res = IFR.ifr(SpikeWindow(t=t, ch=ch, n_channels=n_e, duration_s=T), CFG)
    S = reflect_conv(counts_oracle(t, T, d))
    np.testing.assert_allclose(res.R * n_e, np.maximum(S, 0), rtol=1e-10, atol=1e-12)
    # 'reflect' conserves the total: sum R n_e = M; mean r = M / (n_e T)
    np.testing.assert_allclose(res.R.sum() * n_e, t.size, rtol=1e-12)
    np.testing.assert_allclose(res.rate_hz.mean(), t.size / (n_e * T), rtol=1e-12)
    assert np.all(res.R >= 0)
    res2 = IFR.ifr(SpikeWindow(t=t, ch=ch, n_channels=2 * n_e, duration_s=T), CFG)
    np.testing.assert_allclose(res2.R, res.R / 2, rtol=1e-15)


def test_constant_counts_preserved_at_ends():
    T, d, c = 0.5, 0.01, 3
    t = np.repeat((np.arange(50) + 0.5) * d, c)
    res = IFR.ifr(SpikeWindow(t=t, ch=np.zeros(t.size, int), n_channels=9, duration_s=T), CFG)
    np.testing.assert_allclose(res.R, c / 9, rtol=1e-12)


@pytest.mark.parametrize('t,T', [([1.0], 1.0), ([-1e-6], 1.0), ([np.nan], 1.0),
                                 ([0.1], 1.005), ([np.inf], 1.0)])
def test_refusals(t, T):
    with pytest.raises(ValueError):
        IFR.spike_counts(np.array(t), T, 0.01)


def test_whole_bin_tolerance():
    # |K Delta - T| <= 1e-9 T is accepted: T = 180 + 1e-8 (difference 1e-8 < 1.8e-7)
    assert IFR.spike_counts(np.array([0.0]), 180.0 + 1e-8, 0.01).shape == (18000,)
    with pytest.raises(ValueError):
        IFR.spike_counts(np.array([0.0]), 180.0 + 1e-6, 0.01)   # 1e-6 > 1.8e-7


def test_spike_at_zero_and_empty():
    assert IFR.spike_counts(np.array([0.0]), 1.0, 0.01)[0] == 1
    res = IFR.ifr(SpikeWindow(t=np.array([]), ch=np.array([], int), n_channels=9, duration_s=1.0), CFG)
    np.testing.assert_array_equal(res.R, 0.0)
    st = IFR.ifr_stats(res.rate_hz, 0.01)
    assert st == {'mean_hz': 0.0, 'q05_hz': 0.0, 'q50_hz': 0.0, 'q95_hz': 0.0, 'max_hz': 0.0}


def test_stats_and_t_skip():
    rng = np.random.default_rng(3)
    r = rng.gamma(2.0, 3.0, 300)
    d = 0.01
    for t_skip, n_drop in [(0.0, 0), (0.35, 35), (0.355, 35), (0.999, 99)]:
        # bins with (k + 1) d <= t_skip are left out: k + 1 <= t_skip / d
        kept = r[n_drop:]
        st = IFR.ifr_stats(r, d, t_skip_s=t_skip)
        assert st['mean_hz'] == pytest.approx(np.mean(kept), rel=1e-12)
        q = np.quantile(kept, [0.05, 0.5, 0.95], method='linear')
        np.testing.assert_allclose([st['q05_hz'], st['q50_hz'], st['q95_hz']], q, rtol=1e-12)
        assert st['max_hz'] == np.max(kept)
    with pytest.raises(ValueError):
        IFR.ifr_stats(r, d, t_skip_s=3.0)


# ------------------------------------------------------------- loaders ---

INDEX_COLUMNS = ('set_id', 'well', 'condition', 'kind', 'batch', 'reliability',
                 'source_subregion', 'source_window_idx', 'vector_idx', 'n_sets_sharing',
                 'sweep_dir', 'topo_idx', 'iter_idx', 'status', 'seed_run', 'conn_prob',
                 'n_neuronal_spikes', 'mean_FR_Hz', 'frac_active', 'activity_class', 'npz_relpath')


def _row(status, s, **kw):
    r = dict(set_id='w3_J', well=3, condition='CTRL', kind='J', batch='b1', reliability='good',
             source_subregion=2, source_window_idx=5, vector_idx=0, n_sets_sharing=1,
             sweep_dir='sweep_replay_task0000', topo_idx=0, iter_idx=s, status=status,
             seed_run='', conn_prob=0.2, n_neuronal_spikes='', mean_FR_Hz='', frac_active='',
             activity_class='', npz_relpath='')
    if status == 'ok':
        r.update(seed_run=123456789012 + s, n_neuronal_spikes=10, mean_FR_Hz=1.5, frac_active=0.5,
                 activity_class='active',
                 npz_relpath='sweep_replay_task0000/topo_00000/iter_%05d.npz' % s)
    r.update(kw)
    return r


@pytest.fixture
def campaign(tmp_path):
    c = tmp_path / 'camp'
    topo = c / 'sweep_replay_task0000' / 'topo_00000'
    topo.mkdir(parents=True)
    rows = [_row('ok', 0), _row('failed', 1, seed_run=77), _row('missing', 2)]
    pd.DataFrame(rows, columns=INDEX_COLUMNS).to_csv(c / 'replay_index.csv', index=False)
    t = np.array([0.0, 0.5, 1.999, 2.0], dtype=np.float32)
    i = np.array([0, 3, 4, 1], dtype=np.int32)
    np.savez(topo / 'iter_00000.npz', spk_N_t=t, spk_N_i=i)
    json.dump({'Nn': 5, 'simtime_s': 2.0}, open(topo / 'topology_meta.json', 'w'))
    mea = tmp_path / 'mea' / 'sweep_replay_task0000' / 'topo_00000'
    mea.mkdir(parents=True)
    np.savez(mea / 'mea_iter_00000.npz', det_t=np.array([0.1, 1.2], np.float32),
             det_ch=np.array([0, 8], np.int32), electrode_centers=np.zeros((9, 2)),
             seed_run=np.int64(123456789012), simtime=np.float64(1.3))
    return c, tmp_path / 'mea'


def test_read_replay_index_types(campaign):
    c, _ = campaign
    df = LD.read_replay_index(str(c))
    for col in ('well', 'source_subregion', 'source_window_idx', 'vector_idx', 'topo_idx', 'iter_idx'):
        assert df[col].dtype == np.int64, col
    assert str(df['seed_run'].dtype) == 'Int64'
    assert df['seed_run'].iloc[0] == 123456789012 and df['seed_run'].iloc[1] == 77
    assert pd.isna(df['seed_run'].iloc[2])
    for col in ('conn_prob', 'mean_FR_Hz', 'frac_active'):
        assert df[col].dtype == np.float64
    assert np.isnan(df['mean_FR_Hz'].iloc[1])


def test_ok_row_with_empty_cell_refused(campaign):
    c, _ = campaign
    df = pd.read_csv(c / 'replay_index.csv', dtype=str, keep_default_na=False)
    df.loc[0, 'mean_FR_Hz'] = ''
    df.to_csv(c / 'replay_index.csv', index=False)
    with pytest.raises(ValueError):
        LD.read_replay_index(str(c))


def test_missing_column_refused(campaign):
    c, _ = campaign
    df = pd.read_csv(c / 'replay_index.csv').drop(columns=['npz_relpath'])
    df.to_csv(c / 'replay_index.csv', index=False)
    with pytest.raises(ValueError):
        LD.read_replay_index(str(c))


def test_load_sim_run(campaign):
    c, mea = campaign
    df = LD.read_replay_index(str(c))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        run = LD.load_sim_run(df.iloc[0].to_dict(), str(c), str(mea))
    # duration from topology_meta.json (2.0), not the MEA file's 'simtime' (1.3)
    assert run.neurons.duration_s == 2.0 and run.electrodes.duration_s == 2.0
    assert run.neurons.n_channels == 5 and run.electrodes.n_channels == 9
    # t = 2.0 >= T is dropped (with a warning); the others round-trip exactly
    np.testing.assert_array_equal(run.neurons.t, np.array([0.0, 0.5, 1.999], np.float32).astype(np.float64))
    np.testing.assert_array_equal(run.neurons.ch, [0, 3, 4])
    assert run.neurons.t.dtype == np.float64 and run.neurons.ch.dtype == np.int64
    assert any('dropped' in str(x.message) for x in w)
    assert run.seed_run == 123456789012
    run2 = LD.load_sim_run(df.iloc[0].to_dict(), str(c), str(mea) + '_absent')
    assert run2.electrodes is None
    with pytest.raises(ValueError):
        LD.load_sim_run(df.iloc[1].to_dict(), str(c), str(mea))     # not ok
    runs = LD.load_sim_runs(df, str(c), str(mea))
    assert len(runs) == 1


def test_mea_seed_mismatch(campaign):
    c, mea = campaign
    p = mea / 'sweep_replay_task0000' / 'topo_00000' / 'mea_iter_00000.npz'
    d = dict(np.load(p))
    d['seed_run'] = np.int64(5)
    np.savez(p, **d)
    df = LD.read_replay_index(str(c))
    with pytest.raises(ValueError):
        LD.load_sim_run(df.iloc[0].to_dict(), str(c), str(mea))


def test_mea_path_format():
    assert LD.mea_path('/m', 'sweep_replay_task0003', 0, 1) == \
        os.path.join('/m', 'sweep_replay_task0003', 'topo_00000', 'mea_iter_00001.npz')


def _rec(tmp_path, rows, files):
    d = tmp_path / 'rec'
    d.mkdir(exist_ok=True)
    pd.DataFrame(rows, columns=['well', 'condition', 'subregion', 'window_idx', 'file']).to_csv(
        d / 'recorded_windows_index.csv', index=False)
    for name, (t, ch, T, n) in files.items():
        np.savez(d / name, det_t=np.array(t), det_ch=np.array(ch, dtype=np.int64),
                 duration_s=np.float64(T), n_electrodes=np.int64(n))
    return d


def test_recorded_windows(tmp_path):
    d = _rec(tmp_path, [(3, 'CTRL', 1, 0, 'a.npz')], {'a.npz': ([0.0, 179.5], [0, 8], 180.0, 9)})
    idx = LD.read_recorded_index(str(d))
    w = LD.load_recorded_window(idx.iloc[0].to_dict(), str(d))
    np.testing.assert_array_equal(w.spikes.t, [0.0, 179.5])
    assert w.spikes.n_channels == 9 and w.spikes.duration_s == 180.0


@pytest.mark.parametrize('bad', ['dup', 'slot', 'time'])
def test_recorded_refusals(tmp_path, bad):
    rows = [(3, 'CTRL', 1, 0, 'a.npz')]
    files = {'a.npz': ([0.0], [0], 180.0, 9)}
    if bad == 'dup':
        rows.append((3, 'CTRL', 1, 0, 'a.npz'))
    elif bad == 'slot':
        files = {'a.npz': ([0.0], [9], 180.0, 9)}
    else:
        files = {'a.npz': ([180.0], [0], 180.0, 9)}
    d = _rec(tmp_path, rows, files)
    with pytest.raises(ValueError):
        idx = LD.read_recorded_index(str(d))
        LD.load_recorded_window(idx.iloc[0].to_dict(), str(d))


def test_swappable_config():
    """Directive audit, swappability: another sigma, mode and bin width through
    IFRConfig; the result follows the spec's formula for them."""
    import dataclasses
    rng = np.random.default_rng(12)
    t = rng.uniform(0, 1.0, 200)
    cfg = dataclasses.replace(IFRConfig(), sigma_bins=1.0, bin_s=0.02)
    res = IFR.ifr(SpikeWindow(t=t, ch=np.zeros(t.size, int), n_channels=1, duration_s=1.0), cfg)
    C = counts_oracle(t, 1.0, 0.02)
    np.testing.assert_allclose(res.R, reflect_conv(C, sigma=1.0), rtol=1e-10, atol=1e-12)
    cfg2 = dataclasses.replace(IFRConfig(), mode='constant')
    res2 = IFR.ifr(SpikeWindow(t=t, ch=np.zeros(t.size, int), n_channels=1, duration_s=1.0), cfg2)
    assert res2.R.shape == (100,) and np.all(res2.R >= 0)
