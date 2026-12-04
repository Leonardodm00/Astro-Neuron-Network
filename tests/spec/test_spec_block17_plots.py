"""Spec-derived tests of SPEC Block 17 (Figures A and B), on synthetic
containers. Oracles: Block 17 "Figure A", "Figure B", "Test oracles"."""
import os
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pytest  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from _spec_helpers import RC  # noqa: E402

sys.path.insert(0, RC)
import plotting as PL  # noqa: E402
from config import FigureConfig  # noqa: E402
from containers import IFRResult, RecordedWindow, SimRun, SpikeWindow  # noqa: E402

FC = FigureConfig()


def _win(rng, n, T, M):
    t = rng.uniform(0, T, M)
    return SpikeWindow(t=t, ch=rng.integers(0, n, M).astype(np.int64), n_channels=n, duration_s=T)


def _ifr(rng, T, scale):
    K = int(round(T / 0.01))
    R = rng.uniform(0, scale, K)
    return IFRResult(t_centers=(np.arange(K) + 0.5) * 0.01, R=R, rate_hz=R / 0.01, bin_s=0.01,
                     n_channels=9)


def _sim(rng, T, electrodes=True):
    return SimRun(set_id='w3_J', well=3, condition='C', kind='J', reliability='r',
                  source_subregion=1, source_window_idx=2, vector_idx=0,
                  sweep_dir='sweep_replay_task0000', topo_idx=0, iter_idx=0, seed_run=11,
                  conn_prob=0.1, mean_FR_Hz=1.0, frac_active=0.5,
                  neurons=_win(rng, 40, T, 500), electrodes=_win(rng, 9, T, 200) if electrodes else None)


def _texts(ax):
    return [t.get_text() for t in ax.texts]


def test_figure_a_contract():
    rng = np.random.default_rng(0)
    T = 10.0
    rec = RecordedWindow(well=3, condition='C', subregion=1, window_idx=2, spikes=_win(rng, 9, T, 300))
    rec_ifr, sim_ifr = _ifr(rng, T, 1.0), _ifr(rng, T, 2.0)
    others = [_ifr(rng, T, 3.0), _ifr(rng, T, 0.5)]
    sim = _sim(rng, T)
    t_lo, t_hi = 2.0, 6.0
    fig = PL.figure_a(rec, rec_ifr, sim, sim_ifr, others, FC, t_lo, t_hi, 'x')
    axes = fig.axes
    data_axes = [a for a in axes if a.get_label() != '<colorbar>']
    assert len(data_axes) == 5
    for a in data_axes:
        assert a.get_xlim() == (t_lo, t_hi)
        assert a.get_shared_x_axes().joined(a, data_axes[0])
    r1, r2, r3, r4, r5 = data_axes
    assert r2.get_ylim() == r5.get_ylim()
    drawn = []
    for res in [rec_ifr, sim_ifr] + others:
        keep = (res.t_centers >= t_lo) & (res.t_centers <= t_hi)
        drawn.append(res.rate_hz[keep].max())
    assert r2.get_ylim()[1] >= max(drawn)
    assert len(r5.lines) == 1 + len(others)
    # rows 1/4 cover [0, n_e), row 3 [0, Nn)
    for a, n in ((r1, 9), (r4, 9), (r3, 40)):
        lo, hi = a.get_ylim()
        assert lo <= 0 and hi >= n - 1
    # raster offsets = the (t, ch) pairs passed in, within [t_lo, t_hi]
    for a, w in ((r1, rec.spikes), (r3, sim.neurons), (r4, sim.electrodes)):
        offs = np.vstack([c.get_offsets() for c in a.collections])
        keep = (w.t >= t_lo) & (w.t <= t_hi)
        want = np.column_stack([w.t[keep], w.ch[keep].astype(np.float64)])
        np.testing.assert_array_equal(np.asarray(offs, dtype=np.float64), want)
    plt.close(fig)


def test_figure_a_missing_sides():
    rng = np.random.default_rng(1)
    sim = _sim(rng, 5.0, electrodes=False)
    fig = PL.figure_a(None, None, sim, None, [], FC, 0.0, 5.0, 'x')
    r1, r2, r3, r4, r5 = fig.axes[:5]
    assert 'recording not provided' in _texts(r1) and 'recording not provided' in _texts(r2)
    assert not r1.collections and not r2.lines
    assert 'virtual MEA output not found' in _texts(r4)
    assert 'virtual MEA output not found' in _texts(r5)
    plt.close(fig)
    empty = SpikeWindow(t=np.array([]), ch=np.array([], np.int64), n_channels=9, duration_s=5.0)
    sim2 = SimRun(**{**sim.__dict__, 'electrodes': empty})
    fig = PL.figure_a(None, None, sim2, _ifr(rng, 5.0, 0.0), [], FC, 0.0, 5.0, 'x')   # empty raster draws
    plt.close(fig)


def _stats(rng):
    rows = []
    for w in (7, 2, 5):
        for k in range(1 + w % 3):
            rows.append(dict(condition='C', well=w, source='recording', unit='u', reliability='r',
                             **{c: rng.uniform(0, 5) for c in ('mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz')}))
        for s in ('J', 'S'):
            for k in range(2):
                rows.append(dict(condition='C', well=w, source=s, unit='u', reliability='r',
                                 **{c: rng.uniform(0, 5) for c in ('mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz')}))
    rows.append(dict(condition='D', well=1, source='J', unit='u', reliability='r',
                     mean_hz=1, q05_hz=1, q50_hz=1, q95_hz=1, max_hz=1))
    return pd.DataFrame(rows, columns=list(PL.STATS_COLUMNS))


def test_figure_b():
    rng = np.random.default_rng(2)
    st = _stats(rng)
    fig = PL.figure_b(st, 'C', FC)
    axes = fig.axes[:5]
    assert [t.get_text() for t in axes[-1].get_xticklabels()] == ['2', '5', '7']
    np.testing.assert_array_equal(axes[-1].get_xticks(), [0, 1, 2])
    sub = st[st.condition == 'C']
    for ax, col in zip(axes, ('mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz')):
        rec = [c for c in ax.collections if c.get_gid() == 'recording']
        assert sum(len(c.get_offsets()) for c in rec) == int((sub.source == 'recording').sum())
        bars = [c for c in ax.collections if c.get_gid() == 'median_bar']
        segs = bars[0].get_segments()
        for w, seg in zip(sorted(sub.well.unique()), segs):
            want = np.median(sub[(sub.well == w) & (sub.source == 'recording')][col].to_numpy())
            np.testing.assert_allclose(seg[0][1], want, rtol=1e-12)
    plt.close(fig)
    with pytest.raises(ValueError):
        PL.figure_b(st, 'nope', FC)
    fig = PL.figure_b(st[st.source != 'recording'], 'C', FC)     # J and S only
    plt.close(fig)


def test_save_and_close(tmp_path):
    rng = np.random.default_rng(3)
    fig = PL.figure_b(_stats(rng), 'C', FC)
    p = tmp_path / 'sub' / 'b.png'
    PL.save_figure(fig, str(p), FC)
    assert p.stat().st_size > 0 and plt.get_fignums() == []


def test_determinism():
    def data():
        rng = np.random.default_rng(4)
        fig = PL.figure_b(_stats(rng), 'C', FC)
        out = [np.asarray(c.get_offsets()).copy() for ax in fig.axes for c in ax.collections
               if hasattr(c, 'get_offsets')]
        plt.close(fig)
        return out
    a, b = data(), data()
    assert len(a) == len(b) and all(np.array_equal(x, y) for x, y in zip(a, b))


def test_no_computation_rule():
    src = open(os.path.join(RC, 'plotting.py')).read()
    code = '\n'.join(ln.split('#')[0] for ln in src.splitlines())
    assert not re.search(r'^\s*(import|from)\s+scipy', code, re.M)
    for f in ('histogram', 'quantile', 'percentile', 'gaussian_filter'):
        assert not re.search(r'np\.%s\s*\(' % f, code), f


def test_swappable_style(tmp_path):
    import dataclasses
    rng = np.random.default_rng(5)
    fc = dataclasses.replace(FC, yscale_b='symlog', image_format='pdf', dpi=50)
    fig = PL.figure_b(_stats(rng), 'C', fc)
    assert fig.axes[0].get_yscale() == 'symlog'
    PL.save_figure(fig, str(tmp_path / 'b.pdf'), fc)
    assert (tmp_path / 'b.pdf').stat().st_size > 0


# ---------------------------------------------- amendment 3 (final check F7)
# Block 17 "Parameters" [amendment 3]: every appearance constant of
# plotting.py is a FigureConfig field; "Custom code": the common y limit of
# rows 2 and 5 is ylim_headroom (= 1.05) times the largest value shown in the
# span, 1 when nothing is shown. Expected values below come from the spec's
# formula applied to the synthetic arrays (numpy), never from plotting.py.

import dataclasses  # noqa: E402
from matplotlib.colors import to_rgba  # noqa: E402
from matplotlib.markers import MarkerStyle  # noqa: E402


def _ifr_from(rate, d=0.01):
    K = rate.size
    return IFRResult(t_centers=(np.arange(K) + 0.5) * d, R=rate * d, rate_hz=rate, bin_s=d,
                     n_channels=9)


def _two_ifrs():
    T, d = 10.0, 0.01
    K = int(round(T / d))
    a = np.full(K, 1.0); b = np.full(K, 2.0)
    a[100] = 50.0           # t = 1.005 s: outside the span [2, 6]
    b[400] = 7.25           # t = 4.005 s: the largest value inside the span
    a[700] = 99.0           # t = 7.005 s: outside the span
    return _ifr_from(a), _ifr_from(b)


@pytest.mark.parametrize('headroom', [None, 1.5])
def test_common_ylim_is_headroom_times_max_in_span(headroom):
    rng = np.random.default_rng(10)
    fc = FC if headroom is None else dataclasses.replace(FC, ylim_headroom=headroom)
    h = 1.05 if headroom is None else headroom          # spec default 1.05
    rec_ifr, sim_ifr = _two_ifrs()
    rec = RecordedWindow(well=3, condition='C', subregion=1, window_idx=2, spikes=_win(rng, 9, 10.0, 50))
    fig = PL.figure_a(rec, rec_ifr, _sim(rng, 10.0), sim_ifr, [], fc, 2.0, 6.0, 'x')
    r2, r5 = fig.axes[1], fig.axes[4]
    # tolerance: one float64 multiplication, rtol 1e-15 would do; 1e-12 for safety
    np.testing.assert_allclose(r2.get_ylim(), (0.0, h * 7.25), rtol=1e-12)
    np.testing.assert_allclose(r5.get_ylim(), (0.0, h * 7.25), rtol=1e-12)
    plt.close(fig)


def test_common_ylim_is_one_when_nothing_shown():
    rng = np.random.default_rng(11)
    zero = _ifr_from(np.zeros(1000))
    fig = PL.figure_a(None, None, _sim(rng, 10.0, electrodes=False), None, [], FC, 2.0, 6.0, 'x')
    assert fig.axes[1].get_ylim() == (0.0, 1.0) and fig.axes[4].get_ylim() == (0.0, 1.0)
    plt.close(fig)
    fig = PL.figure_a(None, zero, _sim(rng, 10.0), zero, [zero], FC, 2.0, 6.0, 'x')
    assert fig.axes[1].get_ylim() == (0.0, 1.0) and fig.axes[4].get_ylim() == (0.0, 1.0)
    plt.close(fig)


def _marker_vertices(m):
    ms = MarkerStyle(m)
    return ms.get_path().transformed(ms.get_transform()).vertices


def test_figure_b_markers_offsets_width_and_dot_colour():
    rng = np.random.default_rng(12)
    st = _stats(rng)
    fc = dataclasses.replace(FC, marker_j='v', marker_s='D', marker_recording='P',
                             b_group_offset=0.31, b_group_width=0.12, color_recording_dot='#123456')
    fig = PL.figure_b(st, 'C', fc)
    ax = fig.axes[0]
    by_gid = {c.get_gid(): c for c in ax.collections}
    for gid, m in (('J', 'v'), ('S', 'D'), ('recording', 'P')):
        np.testing.assert_allclose(by_gid[gid].get_paths()[0].vertices, _marker_vertices(m))
    np.testing.assert_allclose(by_gid['recording'].get_facecolor()[0][:3], to_rgba('#123456')[:3])
    # x positions: well w at index i; recording at i - offset, S at i + offset,
    # J at i; n points spread evenly over the width (one point: the centre).
    sub = st[st.condition == 'C']
    wells = sorted(sub.well.unique())
    for gid, off in (('recording', -0.31), ('J', 0.0), ('S', 0.31)):
        want = []
        for i, w in enumerate(wells):
            n = int(((sub.well == w) & (sub.source == gid)).sum())
            c = i + off
            want.append(np.full(n, c) if n <= 1 else c + np.linspace(-0.06, 0.06, n))
        np.testing.assert_allclose(by_gid[gid].get_offsets()[:, 0], np.concatenate(want), rtol=0,
                                   atol=1e-12)
    plt.close(fig)


def test_figure_a_row_ratios_linewidths_and_label_size():
    rng = np.random.default_rng(13)
    T = 10.0
    ratios = (2.0, 1.0, 1.0, 3.0, 1.0)
    fc = dataclasses.replace(FC, row_ratios_a=ratios, raster_linewidth=1.7, rate_linewidth=2.3,
                             rate_other_linewidth=0.3, row_label_fontsize=11.0)
    rec = RecordedWindow(well=3, condition='C', subregion=1, window_idx=2, spikes=_win(rng, 9, T, 100))
    others = [_ifr(rng, T, 1.0)]
    fig = PL.figure_a(rec, _ifr(rng, T, 1.0), _sim(rng, T), _ifr(rng, T, 1.0), others, fc, 0.0, T, 'x')
    r1, r2, r3, r4, r5 = fig.axes[:5]
    assert tuple(r1.get_subplotspec().get_gridspec().get_height_ratios()) == ratios
    fig.canvas.draw()
    h = np.array([a.get_position().height for a in (r1, r2, r3, r4, r5)])
    # the drawn heights follow the ratios up to the layout's decorations: the
    # order of the rows by height must be that of the ratios (r4 tallest)
    assert np.argmax(h) == 3
    for a in (r1, r3, r4):
        np.testing.assert_allclose(a.collections[0].get_linewidths(), [1.7])
    lws = sorted(ln.get_linewidth() for ln in r5.lines)
    assert lws == [0.3, 2.3]
    assert r2.lines[0].get_linewidth() == 2.3
    for a in (r1, r2, r3, r4, r5):
        assert a.title.get_fontsize() == 11.0 or a._left_title.get_fontsize() == 11.0
    plt.close(fig)


def test_raster_tick_fraction_changes_tick_size():
    rng = np.random.default_rng(14)
    T = 10.0
    sim = _sim(rng, T)
    sizes = []
    for f in (0.8, 0.4):
        fc = dataclasses.replace(FC, raster_tick_frac=f, raster_marker_size=0.0)
        fig = PL.figure_a(None, None, sim, None, [], fc, 0.0, T, 'x')
        sizes.append(float(fig.axes[3].collections[0].get_sizes()[0]))
        plt.close(fig)
    # marker size is in points^2: halving the fraction divides the size by 4
    np.testing.assert_allclose(sizes[0] / sizes[1], 4.0, rtol=1e-12)


def test_no_module_level_appearance_constant():
    """Amendment 3 source rule: outside comments and docstrings, the module
    assigns at module level only the two missing-side texts, Figure B's rows
    (and non-appearance names: STATS_COLUMNS, the sources)."""
    import ast
    tree = ast.parse(open(os.path.join(RC, 'plotting.py')).read())
    names = []
    for node in tree.body:
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            tg = node.targets if isinstance(node, ast.Assign) else [node.target]
            names += [t.id for t in tg if isinstance(t, ast.Name)]
    assert set(names) <= {'STATS_COLUMNS', 'TEXT_NO_RECORDING', 'TEXT_NO_MEA', '_B_ROWS',
                          '_B_SOURCES', '__all__'}, names


def test_no_inline_appearance_literal():
    """Strict reading of amendment 3, 'Every appearance constant of
    plotting.py is a field of FigureConfig ... the module keeps no appearance
    constant of its own': no numeric or colour literal passed as a style
    keyword (s, alpha, linewidth(s), lw, fontsize, markersize, colour) in a
    drawing call."""
    import ast
    src = open(os.path.join(RC, 'plotting.py')).read()
    style = {'s', 'alpha', 'linewidths', 'linewidth', 'lw', 'fontsize', 'markersize',
             'markeredgewidth', 'color', 'colors'}
    hits = []
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.Call):
            for kw in node.keywords:
                if kw.arg in style and isinstance(kw.value, ast.Constant) \
                        and isinstance(kw.value.value, (int, float, str)) \
                        and not isinstance(kw.value.value, bool):
                    hits.append('line %d: %s=%r' % (node.lineno, kw.arg, kw.value.value))
    assert not hits, hits
