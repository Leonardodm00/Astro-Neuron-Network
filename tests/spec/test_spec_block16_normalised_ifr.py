"""SPEC Block 16, amendment 2: the normalised pooled rate. Expected values from
an explicit numpy computation, by hand, and from Sbi-extractor."""
import subprocess
import sys

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

import spec_world as SW
from config import IFRConfig
from containers import SpikeWindow
from ifr import ifr, normalised_ifr

CFG = IFRConfig()


def window(n_e=9, T=5.0, seed=0, rate=4.0, silent=()):
    rng = np.random.default_rng(seed)
    t, ch = [], []
    for e in range(n_e):
        m = 0 if e in silent else rng.poisson(rate * (e + 1) / n_e * T)
        t.append(rng.uniform(0.0, T, m))
        ch.append(np.full(m, e))
    t, ch = np.concatenate(t), np.concatenate(ch).astype(np.int64)
    o = rng.permutation(t.size)                      # the spikes need not be sorted
    return SpikeWindow(t[o], ch[o], n_e, T)


def by_hand(w):
    K = int(round(w.duration_s / SW.W_S))
    c = np.zeros((w.n_channels, K))
    # numpy.histogram's uniform edges k T / K (Block 16, clarified)
    for e in range(w.n_channels):
        c[e] = np.histogram(w.t[w.ch == e], bins=K, range=(0.0, w.duration_s))[0]
    m = c.mean(axis=1)
    parts = [np.maximum(SW.smooth_by_hand(c[e]), 0.0) / m[e] for e in range(w.n_channels) if m[e] > 0]
    return np.sum(parts, axis=0) / len(parts), len(parts)


@pytest.mark.parametrize('seed,silent', [(0, ()), (1, (3,)), (2, (0, 1, 2, 3, 4, 5, 6, 8))])
def test_against_explicit_convolution(seed, silent):
    w = window(seed=seed, silent=silent)
    x, n_f = by_hand(w)
    r = normalised_ifr(w, CFG)
    # two float64 sums of 17 terms and a mean of at most 9: 1e-10 leaves three orders above roundoff
    assert_allclose(r.x, x, rtol=1e-10, atol=1e-12)
    assert r.n_fired == n_f == 9 - len(silent)


def test_contract():
    w = window(T=180.0, rate=0.5)
    before = (w.t.copy(), w.ch.copy())
    r = normalised_ifr(w, CFG)
    assert r.x.shape == r.t_centers.shape == (18000,)
    assert r.x.dtype == r.t_centers.dtype == np.float64
    assert_allclose(r.t_centers, (np.arange(18000) + 0.5) * 0.01, rtol=1e-12)
    assert r.bin_s == 0.01 and isinstance(r.n_fired, int)
    assert_array_equal(w.t, before[0])               # the input is not modified
    assert_array_equal(w.ch, before[1])


def test_single_spike_by_hand():
    """One spike at the centre of bin k0 on one of nine channels: x[k] = K w[k - k0]."""
    K, k0 = 200, 57
    w = SpikeWindow(np.array([(k0 + 0.5) * 0.01]), np.array([4]), 9, 2.0)
    r = normalised_ifr(w, CFG)
    want = np.zeros(K)
    want[k0 - 8:k0 + 9] = K * SW.kernel()
    assert_allclose(r.x, want, rtol=1e-12, atol=1e-12)
    assert r.n_fired == 1


@pytest.mark.parametrize('seed', range(5))
def test_mean_is_one_and_never_negative(seed):
    r = normalised_ifr(window(seed=seed, T=3.0, rate=1.0 + 3 * seed, silent=(seed,)), CFG)
    assert_allclose(r.x.mean(), 1.0, rtol=1e-12)     # 'reflect' conserves each channel's sum
    assert r.x.min() >= 0.0


def test_invariances():
    w = window(seed=11)
    x = normalised_ifr(w, CFG).x
    more = SpikeWindow(w.t, w.ch, 14, w.duration_s)               # five more silent channels
    assert_allclose(normalised_ifr(more, CFG).x, x, rtol=1e-12)
    perm = np.random.default_rng(1).permutation(9)
    assert_allclose(normalised_ifr(SpikeWindow(w.t, perm[w.ch], 9, w.duration_s), CFG).x, x, rtol=1e-12)
    k = w.ch == 2                                                 # channel 2 fires every spike three times
    t3 = np.concatenate([w.t, w.t[k], w.t[k]])
    c3 = np.concatenate([w.ch, w.ch[k], w.ch[k]])
    assert_allclose(normalised_ifr(SpikeWindow(t3, c3, 9, w.duration_s), CFG).x, x, rtol=1e-12)
    # the plain pooled rate has none of these: the check can tell the two apart
    assert np.max(np.abs(ifr(more, CFG).R - ifr(w, CFG).R)) > 1e-3


def test_edges_belong_to_the_right_bin():
    """t = 0 in bin 0, and the last float below T in the last bin."""
    w = SpikeWindow(np.array([0.0, np.nextafter(2.0, 0.0)]), np.array([0, 0]), 1, 2.0)
    x = normalised_ifr(w, CFG).x
    c = np.zeros(200)
    c[[0, 199]] = 1
    assert_allclose(x, SW.smooth_by_hand(c) / c.mean(), rtol=1e-12, atol=1e-13)


@pytest.mark.parametrize('t,ch,n_e,T', [
    ([], [], 9, 2.0),                                # nothing fired: undefined
    ([0.5], [9], 9, 2.0), ([0.5], [-1], 9, 2.0),     # a channel outside
    ([2.0], [0], 9, 2.0), ([-1e-9], [0], 9, 2.0), ([np.nan], [0], 9, 2.0),
    ([0.5], [0], 9, 2.005),                          # not a whole number of bins
    ([0.5], [0], 0, 2.0)])
def test_refusals(t, ch, n_e, T):
    with pytest.raises(ValueError):
        normalised_ifr(SpikeWindow(np.array(t, dtype=float), np.array(ch, dtype=np.int64), n_e, T), CFG)


def test_plain_rate_is_unchanged_by_the_amendment(tmp_path):
    """ifr() of the commit before the amendment, bit for bit (needs the history)."""
    base = '5ce907168d6953d524bb86049f4790901d01505e'
    for f in ('ifr.py', 'config.py', 'containers.py'):
        r = subprocess.run(['git', '-C', str(SW.ROOT), 'show', '%s:hpc/replay_compare/%s' % (base, f)],
                           capture_output=True)
        if r.returncode:
            pytest.skip('commit %s is not in this clone' % base[:7])
        (tmp_path / f).write_bytes(r.stdout)
    code = ('import sys, numpy as np; sys.path.insert(0, sys.argv[1]); from ifr import ifr; from config import IFRConfig; '
            'from containers import SpikeWindow; d = np.load(sys.argv[2]); '
            'r = ifr(SpikeWindow(d["t"], d["ch"], 9, 5.0), IFRConfig()); '
            'np.savez(sys.argv[3], R=r.R, rate=r.rate_hz, t=r.t_centers)')
    out = []
    w = window(seed=3)
    np.savez(tmp_path / 'w.npz', t=w.t, ch=w.ch)
    for k, folder in enumerate((tmp_path, SW.COMPARE)):
        r = SW.run([sys.executable, '-c', code, folder, tmp_path / 'w.npz', tmp_path / ('o%d.npz' % k)])
        assert r.returncode == 0, r.stderr
        out.append(np.load(tmp_path / ('o%d.npz' % k)))
    for key in ('R', 'rate', 't'):
        assert_array_equal(out[0][key], out[1][key])


def test_reference_sbi_extractor(sbi, monkeypatch):
    """sim_observable.build_normalised_ifr on the same spikes."""
    pipe, sbix = sbi
    monkeypatch.setenv('SBI_HPC_DIR', str(pipe.parent))
    code = ('import sys, numpy as np; sys.path.insert(0, sys.argv[1]); import sim_observable as SO; '
            'd = np.load(sys.argv[2]); g = [d["t"][d["ch"] == e] for e in range(9)]; '
            'np.save(sys.argv[3], SO.build_normalised_ifr(g, 9, 5.0, 0.01, 0.02))')
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        for seed in range(4):
            w = window(seed=20 + seed, silent=(seed,))
            np.savez(tmp + '/w.npz', t=w.t, ch=w.ch)
            r = SW.run([sys.executable, '-c', code, sbix, tmp + '/w.npz', tmp + '/x.npy'])
            assert r.returncode == 0, r.stderr[-800:]
            ref = np.load(tmp + '/x.npy').astype(np.float64)
            x = normalised_ifr(w, CFG).x
            # the reference smooths in float32 and returns float32: 1e-6 of the maximum
            assert np.max(np.abs(x - ref)) <= 1e-6 * ref.max()
