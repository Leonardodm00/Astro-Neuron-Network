"""SPEC Block 24: the two zooms (a second implementation from the four formulas)
and the page (its axes read back from the figure)."""
import dataclasses

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pytest
from numpy.testing import assert_allclose

import spec_world as SW
from config import IFRConfig, PageConfig, ZoomConfig
from containers import PageData, PageRow, SpikeWindow, Zooms
from ifr import ifr, normalised_ifr
from page_plotting import window_page
from zoom import choose_zooms

CFG = ZoomConfig()


# ------------------------------------------------------------------- zooms ---

def by_the_formulas(r, T, w=0.01):
    """SPEC Block 24, "The two zooms", written out with loops."""
    K = len(r)
    t = [(k + 0.5) * w for k in range(K)]
    top = max(r)
    t_star = t[list(r).index(top)]
    L1 = min(20.0, T)
    L2 = min(2.0, L1)
    a0 = min(60.0, T - L1)
    if max(r[k] for k in range(K) if a0 <= t[k] < a0 + L1) >= top / 2.0:
        a, moved = a0, False
    else:
        a, moved = min(max(float(np.rint(t_star - L1 / 2.0)), 0.0), T - L1), True
    best, t2 = -1.0, None
    for k in range(K):
        if a <= t[k] < a + L1 and r[k] > best:
            best, t2 = r[k], t[k]
    b = min(max(np.rint((t2 - L2 / 2.0) * 10.0) / 10.0, a), a + L1 - L2)
    return a, a + L1, b, b + L2, moved


@pytest.mark.parametrize('T', [180.0, 100.0, 60.0, 25.0, 20.0, 12.0, 2.0, 1.5, 81.0])
def test_against_a_second_implementation(T):
    rng = np.random.default_rng(int(T * 10))
    K = int(round(T / 0.01))
    moved = 0
    for n in range(60 if T > 90 else 150):
        r = rng.gamma(0.3, 1.0, K) * rng.random() + 0.0
        for _ in range(rng.integers(0, 5)):                    # bursts of any height, any place
            r[rng.integers(0, K)] += rng.gamma(1.0, 20.0)
        if n % 7 == 0:
            r = np.round(r)                                    # ties
        z = choose_zooms(r, 0.01, T, CFG)
        a, a1, b, b1, m = by_the_formulas(r, T)
        # grid values and sums of two of them: a few float64 spacings at 180 (3e-14)
        assert_allclose([*z.long, *z.short], [a, a1, b, b1], rtol=0, atol=1e-10)
        assert z.moved is m
        moved += m
        assert 0.0 <= z.long[0] and z.long[1] <= T + 1e-9
        assert z.short[0] >= z.long[0] - 1e-9 and z.short[1] <= z.long[1] + 1e-9
        tc = (np.arange(K) + 0.5) * 0.01
        inside = (tc >= z.long[0]) & (tc < z.long[1])
        short = (tc >= z.short[0]) & (tc < z.short[1])
        assert r[short].max() == r[inside].max()               # zoom 2 holds zoom 1's highest bin
    if T > 90:
        assert 5 < moved < 60                                  # both branches were taken


def trace(T, *peaks):
    r = np.full(int(round(T / 0.01)), 0.1)
    for t, h in peaks:
        r[int(round(t / 0.01 - 0.5))] = h
    return r


@pytest.mark.parametrize('T,peaks,want', [
    (180.0, [(100.005, 10.0)], (90.0, 110.0, 99.0, 101.0, True)),
    (180.0, [(100.005, 10.0), (70.005, 5.0)], (60.0, 80.0, 69.0, 71.0, False)),         # half: stays
    (180.0, [(100.005, 10.0), (70.005, 4.999)], (90.0, 110.0, 99.0, 101.0, True)),      # just below
    (180.0, [(0.305, 10.0)], (0.0, 20.0, 0.0, 2.0, True)),
    (180.0, [(179.905, 10.0)], (160.0, 180.0, 178.0, 180.0, True)),
    (180.0, [(30.005, 9.0), (150.005, 9.0)], (20.0, 40.0, 29.0, 31.0, True)),            # a tie: the first
    (180.0, [(60.005, 9.0)], (60.0, 80.0, 60.0, 62.0, False)),
    (180.0, [(80.005, 9.0)], (70.0, 90.0, 79.0, 81.0, True)),                            # zoom 1 is half-open
    (10.0, [(9.905, 9.0)], (0.0, 10.0, 8.0, 10.0, False)),
])
def test_hand_cases(T, peaks, want):
    z = choose_zooms(trace(T, *peaks), 0.01, T, CFG)
    assert_allclose([*z.long, *z.short], want[:4], atol=1e-9)
    assert z.moved is want[4]


def test_all_zero_stays():
    z = choose_zooms(np.zeros(18000), 0.01, 180.0, CFG)
    assert z.long == (60.0, 80.0) and z.short == (60.0, 62.0) and not z.moved


# -------------------------------------------------------------------- page ---

def spikes(seed, T=180.0, bursts=(70.0, 71.1, 120.0), quiet=False):
    rng = np.random.default_rng(seed)
    t = [] if quiet else [rng.uniform(0, T, 60 * 9)]
    for b in bursts:
        t.append(b + rng.exponential(0.15, 250))
    t = np.concatenate(t)
    t = t[t < T]
    return SpikeWindow(t, rng.integers(0, 9, t.size), 9, T)


def page_of(rec, win, well, zooms=Zooms((60.0, 80.0), (69.0, 71.0), False)):
    def row(s, missing=''):
        if s is None:
            return PageRow(None, None, '', missing)
        return PageRow(s, normalised_ifr(s, IFRConfig()) if s.t.size else None, 'note %d' % s.t.size)
    return PageData('a title', row(rec), row(win, 'no simulation: failed'), row(well, 'no simulation: no file'), zooms, 180.0)


@pytest.fixture()
def drawn():
    p = page_of(spikes(1), spikes(2, bursts=(66.0, 90.0)), spikes(3, bursts=(10.0,)))
    fig = window_page(p, PageConfig())
    fig.canvas.draw()
    yield p, fig
    plt.close(fig)


def texts(ax):
    return [t.get_text() for t in ax.texts]


def test_three_blocks_of_four_rows(drawn):
    p, fig = drawn
    ax = fig.axes
    assert len(ax) == 12
    spans = [(0.0, 180.0), (60.0, 80.0), (69.0, 71.0)]
    steps = (20.0, 2.0, 0.2)
    for b in range(3):
        block = ax[4 * b:4 * b + 4]
        for a in block:
            assert_allclose(a.get_xlim(), spans[b])
            x0 = a.get_position()
            assert_allclose([x0.x0, x0.x1], [block[0].get_position().x0, block[0].get_position().x1])
        y = [a.get_position().y0 for a in block]
        assert y == sorted(y, reverse=True)
        major = [t for t in block[3].get_xticks() if spans[b][0] - 1e-9 <= t <= spans[b][1] + 1e-9]
        assert_allclose(np.diff(major), steps[b], rtol=1e-9)
        assert len(major) == round((spans[b][1] - spans[b][0]) / steps[b]) + 1
    # the blocks fill the same width, one above the other
    tops = [ax[4 * b].get_position().y1 for b in range(3)]
    assert tops == sorted(tops, reverse=True)


def test_the_ticks_are_the_spikes(drawn):
    p, fig = drawn
    for b, (lo, hi) in enumerate(((0.0, 180.0), (60.0, 80.0), (69.0, 71.0))):
        for k, name in enumerate(('recording', 'window', 'well')):
            s = getattr(p, name).spikes
            want = sorted((float(t), int(c)) for t, c in zip(s.t, s.ch) if lo <= t < hi)
            a = fig.axes[4 * b + k]
            got = []
            for line in a.lines:
                got += [(float(x), int(y)) for x, y in zip(line.get_xdata(), line.get_ydata())]
            assert sorted(got) == want, (b, name)
            assert ('no spikes in this span' in texts(a)) == (not want)
            y = sorted(a.get_ylim())
            assert y[0] <= -0.4 and y[1] >= 8.4                # the nine electrodes


def limit(p):
    x = [getattr(p, r).trace.x for r in ('recording', 'window', 'well') if getattr(p, r).trace is not None]
    top = max(v.max() for v in x)
    q = max(np.quantile(v, 0.999) for v in x)
    return top, min(top, 1.5 * q)


def test_the_rate_rows(drawn):
    p, fig = drawn
    top, y = limit(p)
    assert y > 2.0
    for b in range(3):
        a = fig.axes[4 * b + 3]
        assert_allclose(a.get_ylim(), (0.0, 1.05 * y), rtol=1e-9)        # one limit for the three blocks
    # every trace is drawn with its own values
    a = fig.axes[3]
    for name in ('recording', 'window', 'well'):
        x = getattr(p, name).trace.x
        assert any(len(ln.get_ydata()) == 18000 and np.array_equal(ln.get_ydata(), x) for ln in a.lines), name
    dashed = [ln for ln in a.lines if np.array_equal(ln.get_ydata(), p.well.trace.x)][0]
    solid = [ln for ln in a.lines if np.array_equal(ln.get_ydata(), p.window.trace.x)][0]
    assert dashed.is_dashed() and not solid.is_dashed()
    assert len(a.collections) >= 1                                       # the recording's filled area
    # the traces' colours are the rasters'
    for k, ln in ((1, solid), (2, dashed)):
        assert matplotlib.colors.to_hex(fig.axes[k].lines[0].get_color()) == matplotlib.colors.to_hex(ln.get_color())


def test_a_cut_trace_is_said_with_its_largest_value():
    # one narrow burst: its peak is far above 1.5 times the 0.999 quantile
    s = spikes(4, bursts=())
    t = np.concatenate([s.t, 100.0 + np.random.default_rng(0).uniform(0, 0.01, 90)])
    tall = SpikeWindow(t, np.concatenate([s.ch, np.arange(90) % 9]), 9, 180.0)
    p = page_of(tall, s, s)
    top, y = limit(p)
    assert top > 1.2 * y
    fig = window_page(p, PageConfig())
    said = ' '.join(texts(fig.axes[3]))
    assert '%.0f' % top in said
    assert_allclose(fig.axes[3].get_ylim()[1], 1.05 * y, rtol=1e-9)
    plt.close(fig)
    # a page whose highest value fits says nothing of the kind
    flat = page_of(s, s, s)
    top, y = limit(flat)
    assert top <= y
    fig = window_page(flat, PageConfig())
    assert texts(fig.axes[3])[2:] == [] and not any('%.0f' % top in x for x in texts(fig.axes[3]))
    plt.close(fig)


def test_y_is_at_least_two():
    """y = min(...), at least 2: a flat window gives y = 2, so the limit is 1.05 y = 2.1."""
    t = (np.arange(180 * 90) + 0.5) / 90.0                                # ten spikes per electrode and second, even
    s = SpikeWindow(t, np.arange(t.size) % 9, 9, 180.0)
    p = page_of(s, s, s)
    top, y = limit(p)
    assert y < 2.0
    fig = window_page(p, PageConfig())
    got = fig.axes[3].get_ylim()[1]
    plt.close(fig)
    if got != pytest.approx(2.1, rel=1e-9):
        pytest.xfail('finding F6: the limit is %.4g, 1.05 x 2 = 2.1 by the entry' % got)


def test_missing_and_silent_rows():
    empty = SpikeWindow(np.zeros(0), np.zeros(0, dtype=np.int64), 9, 180.0)
    p = page_of(spikes(1), None, empty)
    fig = window_page(p, PageConfig())
    for b in range(3):
        assert any('no simulation: failed' in t for t in texts(fig.axes[4 * b + 1]))
        assert 'no spikes in this span' in texts(fig.axes[4 * b + 2])
        assert not any(len(ln.get_xdata()) for ln in fig.axes[4 * b + 1].lines)
    traces = [ln for ln in fig.axes[3].lines if len(ln.get_ydata()) == 18000]
    assert all(np.array_equal(ln.get_ydata(), p.recording.trace.x) for ln in traces) and traces
    plt.close(fig)


def test_each_zoom_is_joined_to_the_block_below(drawn):
    """What joins a span to the next block starts at the span's two ends and ends at
    the block's two corners (drawn as a shaded wedge; the entry says thin lines: F9)."""
    _, fig = drawn
    joins = [a for a in fig.artists if isinstance(a, matplotlib.patches.Polygon)]
    assert len(joins) == 2
    for b, (j, (lo, hi), (a, a1)) in enumerate(zip(joins, ((0.0, 180.0), (60.0, 80.0)), ((60.0, 80.0), (69.0, 71.0)))):
        up, low = fig.axes[4 * b + 3].get_position(), fig.axes[4 * b + 4].get_position()
        x = [up.x0 + (v - lo) / (hi - lo) * up.width for v in (a, a1)]
        want = {(x[0], up.y0), (x[1], up.y0), (low.x0, low.y1), (low.x1, low.y1)}
        got = {tuple(v) for v in j.get_xy()}
        assert all(any(np.allclose(w, g, atol=1e-9) for g in got) for w in want)


def test_the_notes_stand_in_the_first_block(drawn):
    p, fig = drawn
    for k, name in enumerate(('recording', 'window', 'well')):
        note = getattr(p, name).note
        assert note in texts(fig.axes[k])
        assert note not in texts(fig.axes[4 + k]) and note not in texts(fig.axes[8 + k])


def test_changing_the_style_changes_the_page_only(drawn):
    """Swappability: an appearance field changes the figure and no number."""
    p, _ = drawn
    a = window_page(p, dataclasses.replace(PageConfig(), color_window='#00AA00', width_in=9.0, dpi=60))
    assert matplotlib.colors.to_hex(a.axes[1].lines[0].get_color()) == '#00aa00' and a.get_size_inches()[0] == 9.0
    assert_allclose(a.axes[3].get_ylim()[1], 1.05 * limit(p)[1], rtol=1e-9)
    plt.close(a)


def test_another_bin_width_is_said_on_the_page():
    """Swappability: the rate with other settings is drawn; the note under the page
    describes the rate, so it must describe these settings."""
    cfg = IFRConfig(bin_s=0.02, sigma_bins=3.0)                          # 20 ms bins, 60 ms Gaussian
    s = spikes(1)
    row = PageRow(s, normalised_ifr(s, cfg), '')
    fig = window_page(PageData('t', row, row, row, Zooms((60.0, 80.0), (69.0, 71.0), False), 180.0), PageConfig())
    foot = [t.get_text() for t in fig.texts if 'bins' in t.get_text()]
    plt.close(fig)
    if foot and '10 ms bins, 20 ms Gaussian' in foot[0]:
        pytest.xfail('finding F7: 20 ms bins and a 60 ms Gaussian are described as "10 ms bins, 20 ms Gaussian"')
    assert not foot or '20 ms bins' in foot[0]


def test_the_zooms_use_the_plain_rate():
    """One spike of a nearly silent electrode is the largest x but not the largest r."""
    rng = np.random.default_rng(5)
    t = np.concatenate([rng.uniform(0, 180, 3000), 150.0 + rng.uniform(0, 0.05, 150), [20.0]])
    ch = np.concatenate([rng.integers(0, 8, 3000), rng.integers(0, 8, 150), [8]])
    s = SpikeWindow(t, ch, 9, 180.0)
    x, r = normalised_ifr(s, IFRConfig()).x, ifr(s, IFRConfig()).rate_hz
    assert abs(np.argmax(x) * 0.01 - 20.0) < 0.1 and abs(np.argmax(r) * 0.01 - 150.0) < 0.2
    z = choose_zooms(r, 0.01, 180.0, CFG)
    assert z.long[0] <= 150.0 < z.long[1]


def test_drawing_modules_do_no_file_access():
    """Directive 2: analysis without I/O or plotting, the page without computing."""
    for name in ('zoom.py', 'ifr.py'):
        src = (SW.COMPARE / name).read_text()
        assert not any(x in src for x in ('open(', 'np.load', 'matplotlib', 'read_csv', 'savefig')), name
    src = (SW.COMPARE / 'page_plotting.py').read_text()
    assert not any(x in src for x in ('np.load', 'read_csv', 'open(', 'gaussian_filter', 'np.histogram', 'savefig'))
