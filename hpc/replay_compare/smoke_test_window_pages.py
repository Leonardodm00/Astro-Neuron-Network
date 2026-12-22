#!/usr/bin/env python3
"""Smoke test for the pages of the recorded windows (SPEC Block 24; Block 16,
amendment 2): ifr.normalised_ifr, zoom.py, page_plotting.py,
make_window_figures.py, submit_window_figures.sh, launch_window_figures.sh.

Checks
    test_normalised_known      three channels, four spikes, by hand from the
                               definition; the silent channel left out; mean 1
    test_normalised_reference  Sbi-extractor's build_normalised_ifr on random
                               windows (float32: 1e-6 relative); skipped without
                               the two clones (as smoke_test_region_export.py)
    test_zoom                  planted bursts: zoom 1 kept at 60 s; kept at half
                               the largest burst, moved just below it; moved and
                               limited at both ends; a tie; short windows; zoom 2
                               always inside zoom 1 and holding its highest bin
    test_page                  three blocks of four rows; one time span per
                               block; the ticks drawn are the spikes of the span;
                               the traces' values; the texts of an empty span, a
                               missing run and cut peaks; the y limit's rule
    test_layout                no text overlaps another or leaves the page, with
                               the longest texts, a missing run, silent runs
    test_entry                 a synthetic campaign, 3 wells, 7 windows of 180 s,
                               every run planted with its own number of spikes: a
                               page per window, the right runs beside each (their
                               rates in the table); a failed run, a missing MEA
                               file, an absent set, a cut MEA file and a run of
                               another length are said so (exit 1; final check F2);
                               a cut recorded file: no page, the others drawn; a
                               flagged window's note (S8);
                               --only; 1 and 2 workers alike
    test_refusals              a well on another plate; two runs of one window;
                               a recorded index of another exporter; no set of
                               kind window or well; no replay index: exit 2
    test_job                   from raw rasters to pages through
                               submit_window_figures.sh; its second run skips the
                               export, and says again what it refused (F1); no
                               page at all: exit 3; a refused start; the launcher with stub
                               qsub and qstat (what it waits for)
    test_bytes                 bash -n; pure ASCII, no CR

Run
    cd hpc/replay_compare && python3 smoke_test_window_pages.py      # about 1 min
Pure ASCII, LF line endings.
"""
import contextlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import ifr as ifr_mod                      # noqa: E402
import make_window_figures as M            # noqa: E402
import page_plotting as PP                 # noqa: E402
import smoke_runner                        # noqa: E402
import smoke_test_region_export as RX      # noqa: E402  (its raw wells, for test_job)
import zoom as zoom_mod                    # noqa: E402
from config import Config                  # noqa: E402
from containers import PageData, PageRow, SpikeWindow, Zooms   # noqa: E402

CFG = Config()
SEED = 20261222
_TMP = tempfile.mkdtemp(prefix='window_pages_')


def window(t, ch, T=180.0, n=9):
    t, ch = np.asarray(t, dtype=float), np.asarray(ch, dtype=np.int64)
    o = np.argsort(t, kind='stable')
    return SpikeWindow(t=t[o], ch=ch[o], n_channels=n, duration_s=T)


def raises(fn, text):
    try:
        fn()
    except ValueError as exc:
        assert text in str(exc), (text, str(exc))
        return
    raise AssertionError('no ValueError (%s)' % text)


# --------------------------------------------------------- the firing rate ---

def test_normalised_known():
    T, K = 1.0, 100
    w = window([0.505, 0.205, 0.805, 0.2051], [0, 1, 1, 1], T=T, n=3)      # channel 2 silent
    g = np.exp(-0.5 * (np.arange(-8, 9) / 2.0) ** 2)
    g /= g.sum()
    s0, s1 = np.zeros(K), np.zeros(K)
    s0[42:59] = g
    s1[12:29] += 2 * g
    s1[72:89] += g
    want = 0.5 * (s0 / (1 / K) + s1 / (3 / K))
    got = ifr_mod.normalised_ifr(w, CFG.ifr)
    assert got.n_fired == 2 and got.x.shape == (K,) and got.bin_s == 0.01
    assert np.allclose(got.x, want, rtol=1e-12, atol=1e-12)                # float64 roundoff
    assert np.allclose(got.t_centers, (np.arange(K) + 0.5) * 0.01, rtol=1e-12)
    rng = np.random.default_rng(SEED)
    r = ifr_mod.normalised_ifr(window(rng.uniform(0, 180, 5000), rng.integers(0, 9, 5000)), CFG.ifr)
    assert abs(r.x.mean() - 1.0) < 1e-12 and r.n_fired == 9                # 'reflect' keeps the sum
    raises(lambda: ifr_mod.normalised_ifr(window([], []), CFG.ifr), 'no channel fired')
    raises(lambda: ifr_mod.normalised_ifr(window([1.0], [9]), CFG.ifr), 'outside')


REF = r'''
import os, sys, numpy as np
sys.path.insert(0, sys.argv[1])
import sim_observable as SO
z = np.load(sys.argv[2]); out = {}
for k in range(int(z["n"])):
    t, ch = z["t%d" % k], z["ch%d" % k]
    out["x%d" % k] = SO.build_normalised_ifr([t[ch == e] for e in range(9)], 9, float(z["T"]), 0.01, 0.02)
np.savez(sys.argv[3], **out)
'''


def test_normalised_reference():
    hpc = os.path.dirname(os.path.abspath(RX.PIPE))
    if not (os.path.isfile(os.path.join(RX.SBIX, 'sim_observable.py'))
            and os.path.isfile(os.path.join(hpc, 'dsn', 'generate_burst_data.py'))):
        raise unittest.SkipTest('needs SBI_PIPELINE_DIR=%s and SBIX_DIR=%s' % (RX.PIPE, RX.SBIX))
    rng = np.random.default_rng(SEED)
    wins, arr = [], {'T': 180.0}
    for k, n in enumerate((3, 400, 20000, 60000)):
        t = np.round(rng.uniform(0, 180, n) * 10110.09) / 10110.09
        ch = rng.integers(0, 9 if k else 2, n)
        t = np.minimum(t, np.nextafter(180.0, 0))
        wins.append(window(t, ch))
        arr.update({'t%d' % k: wins[-1].t, 'ch%d' % k: wins[-1].ch})
    np.savez(os.path.join(_TMP, 'ref_in.npz'), n=len(wins), **arr)
    with open(os.path.join(_TMP, 'ref.py'), 'w') as fh:
        fh.write(REF)
    env = dict({k: v for k, v in os.environ.items() if k != 'PYTHONPATH'}, SBI_HPC_DIR=hpc, MPLBACKEND='Agg')
    r = subprocess.run([sys.executable, os.path.join(_TMP, 'ref.py'), RX.SBIX, os.path.join(_TMP, 'ref_in.npz'),
                        os.path.join(_TMP, 'ref_out.npz')], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr
    worst = 0.0
    with np.load(os.path.join(_TMP, 'ref_out.npz')) as z:
        for k, w in enumerate(wins):
            a, b = ifr_mod.normalised_ifr(w, CFG.ifr).x, z['x%d' % k].astype(float)
            worst = max(worst, np.abs(a - b).max() / b.max())
    assert worst < 1e-6, worst
    return 'largest difference %.1e of the maximum, 4 windows' % worst


# --------------------------------------------------------------- the zooms ---

def test_zoom():
    def rate(T=180.0, **bumps):
        r = np.full(int(round(T / 0.01)), 0.1)
        for at, h in bumps.values():
            r[int(round(at / 0.01))] = h
        return r

    def z(r, T=180.0):
        out = zoom_mod.choose_zooms(r, 0.01, T, CFG.zoom)
        (a, b), (c, d) = out.long, out.short
        tc = (np.arange(r.size) + 0.5) * 0.01
        inside = (tc >= a) & (tc < b)
        assert 0 <= a <= c < d <= b + 1e-9 and b <= T + 1e-9 and abs(d - c - min(2.0, T)) < 1e-9
        top = tc[inside][np.argmax(r[inside])]
        assert c <= top <= d, out                                          # zoom 2 holds zoom 1's highest bin
        return out
    k = z(rate(a=(70.0, 30.0), b=(150.0, 59.0)))
    assert k.long == (60.0, 80.0) and not k.moved and np.allclose(k.short, (69.0, 71.0))
    assert not z(rate(a=(70.0, 30.0), b=(150.0, 60.0))).moved               # exactly half: kept
    k = z(rate(a=(70.0, 30.0), b=(150.0, 60.1)))
    assert k.moved and k.long == (140.0, 160.0) and np.allclose(k.short, (149.0, 151.0))
    assert z(rate(a=(3.0, 50.0))).long == (0.0, 20.0) and np.allclose(z(rate(a=(0.4, 50.0))).short, (0.0, 2.0))
    assert z(rate(a=(178.9, 50.0))).long == (160.0, 180.0)
    assert np.allclose(z(rate(a=(179.9, 50.0))).short, (178.0, 180.0))
    k = z(rate(a=(20.0, 50.0), b=(130.0, 50.0)))                            # a tie: the first
    assert k.long == (10.0, 30.0)
    k = z(rate(a=(79.9, 50.0)))                                             # at zoom 1's edge
    assert k.long == (60.0, 80.0) and np.allclose(k.short, (78.0, 80.0))
    assert z(rate(T=2.0, a=(1.0, 5.0)), T=2.0).long == (0.0, 2.0)
    assert z(rate(T=30.0, a=(20.0, 5.0)), T=30.0).long == (10.0, 30.0)
    raises(lambda: zoom_mod.choose_zooms(rate(), 0.01, 90.0, CFG.zoom), 'do not make')
    raises(lambda: zoom_mod.choose_zooms(np.array([np.nan]), 0.01, 0.01, CFG.zoom), 'finite')


# ---------------------------------------------------------------- the page ---

def bursty(seed, n_bursts, silent=(), T=180.0):
    rng = np.random.default_rng(seed)
    on = rng.uniform(1, T - 2, n_bursts)
    t, ch = [], []
    for e in range(9):
        if e in silent:
            continue
        a = np.concatenate([rng.uniform(0, T, 90), (on[:, None] + rng.exponential(0.15, (n_bursts, 12))).ravel()])
        a = a[a < T]
        t.append(a)
        ch.append(np.full(a.size, e))
    return window(np.concatenate(t), np.concatenate(ch), T=T)


def page_of(rec, own, well, zooms=None, title='A page', foot='Files: none', missing='no simulation: test'):
    rows = [M.page_row(w, missing, CFG)[0] for w in (rec, own, well)]
    z = zooms or zoom_mod.choose_zooms(ifr_mod.ifr(rec, CFG.ifr).rate_hz, 0.01, rec.duration_s, CFG.zoom)
    return PageData(title=title, recording=rows[0], window=rows[1], well=rows[2], zooms=z,
                    duration_s=rec.duration_s, foot=foot)


def test_page():
    wins = [bursty(1, 20), bursty(2, 30), bursty(3, 9, silent=(4, 5))]
    page = page_of(*wins)
    fig = PP.window_page(page, CFG.page)
    ax = fig.axes
    assert len(ax) == 12 and np.allclose(fig.get_size_inches(), (11.69, 8.27))
    spans = [(0.0, 180.0), page.zooms.long, page.zooms.short]
    n = 0
    for b, (lo, hi) in enumerate(spans):
        for r in range(4):
            assert np.allclose(ax[4 * b + r].get_xlim(), (lo, hi))
        for r, w in enumerate(wins):
            line = ax[4 * b + r].lines[0]
            keep = (w.t >= lo) & (w.t < hi)
            assert np.array_equal(line.get_xdata(), w.t[keep]) and np.array_equal(line.get_ydata(), w.ch[keep])
            assert ax[4 * b + r].get_ylim() == (8.5, -0.5)
            n += int(keep.sum())
        for line, w in zip(ax[4 * b + 3].lines, wins):
            tr = ifr_mod.normalised_ifr(w, CFG.ifr)
            keep = (tr.t_centers >= lo) & (tr.t_centers < hi)
            assert np.array_equal(line.get_ydata(), tr.x[keep])
        assert ax[4 * b + 3].get_ylim() == ax[3].get_ylim()
    texts = [t.get_text() for t in fig.findobj(matplotlib_text)]
    assert '%s Hz, 7 of 9 fired' % M.rate_text(wins[2].t.size / 1620.0) in texts and PP.TEXT_EMPTY not in texts
    assert [t for t in texts if t in PP.NAMES.values()] == list(PP.NAMES.values()) * 3
    PP.plt.close(fig)
    # an empty span and a missing run
    quiet = window([5.0, 170.0], [0, 3])
    page = page_of(wins[0], None, quiet, zooms=Zooms((60.0, 80.0), (69.0, 71.0), False))
    fig = PP.window_page(page, CFG.page)
    texts = [t.get_text() for t in fig.findobj(matplotlib_text)]
    assert texts.count('no simulation: test') == 3 and texts.count(PP.TEXT_EMPTY) == 2
    # the y limit: two spikes on two electrodes give a peak of 0.1995 * 18000 / 2
    x = page.well.trace.x
    top, largest = PP.rate_limit(page, CFG.page)
    q = max(np.quantile(page.recording.trace.x, 0.999), np.quantile(x, 0.999))
    assert largest == x.max() and abs(top - 1.05 * min(1.5 * q, largest)) < 1e-12 and fig.axes[3].get_ylim() == (0, top)
    assert ('peaks cut, the highest is %.0f' % largest in texts) == (largest > top)
    PP.plt.close(fig)
    silent = page_of(wins[0], window([], []), window([], []))
    assert silent.window.note == '0 Hz, 0 of 9 fired' and silent.window.trace is None
    assert PP.rate_limit(PageData('', PageRow(None, None), PageRow(None, None), PageRow(None, None), page.zooms, 180.0),
                         CFG.page) == (2.0, 0.0)
    a, b = PP.foot_text(9, 0.01, 0.02), PP.foot_text(16, 0.02, 0.06)       # the settings in use (final check F7)
    assert 'the nine electrodes' in a and '(10 ms bins, 20 ms Gaussian)' in a
    assert 'the 16 electrodes' in b and '(20 ms bins, 60 ms Gaussian)' in b
    assert [M.rate_text(r) for r in (0.0, 0.0123, 0.5, 1.0, 12.34, 130.0)] == ['0', '0.012', '0.5', '1.0', '12.3', '130.0']
    return '%d spikes drawn over the three spans' % n


from matplotlib.text import Text as matplotlib_text   # noqa: E402


def _boxes(fig):
    """The texts that are drawn, with their boxes in pixels."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    out = [(t.get_text(), t.get_window_extent(r)) for t in fig.texts if t.get_text()]
    out += [(t.get_text(), t.get_window_extent(r)) for leg in fig.legends for t in leg.get_texts()]
    for ax in fig.axes:
        out += [(t.get_text(), t.get_window_extent(r)) for t in ax.texts if t.get_text()]
        out += [(ax.get_xlabel(), ax.xaxis.label.get_window_extent(r))] if ax.get_xlabel() else []
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, sorted(ax.get_ylim()))):
            for tick in axis.get_major_ticks():
                eps = 1e-9 * max(map(abs, lim))
                if tick.label1.get_visible() and tick.label1.get_text() and lim[0] - eps <= tick.get_loc() <= lim[1] + eps:
                    out.append((tick.label1.get_text(), tick.label1.get_window_extent(r)))
    return out


def test_layout():
    long_title = 'DUP15 DIV 35, plate 2816, well B3, region 2, window 5 (900 to 1080 s of the recording)'
    foot = PP.foot_text(9, 0.01, 0.02) + (
        "\nFiles: well 16, subregion 2, window_idx 5; window's set window:row=275 (sweep_replay_task0291), "
        "well's set well:well=16 (sweep_replay_task0015). Hierarchy: window not used (flagged or contaminated).")
    busy = window(np.random.default_rng(5).uniform(0, 180, 210000), np.random.default_rng(6).integers(0, 9, 210000))
    cases = {'busy': page_of(bursty(1, 25), busy, bursty(3, 60), title=long_title, foot=foot),
             'missing': page_of(bursty(1, 25), None, None, title=long_title, foot=foot,
                                missing='no simulation to compare: 16 electrodes over 90.25 s, the recording 9 over 180 s'),
             'sparse': page_of(bursty(4, 3), window([100.0], [2]), window([], []), title=long_title, foot=foot,
                               zooms=Zooms((160.0, 180.0), (178.0, 180.0), True))}
    n = 0
    for name, page in cases.items():
        fig = PP.window_page(page, CFG.page)
        boxes = _boxes(fig)
        for i, (a, p) in enumerate(boxes):
            assert p.x0 >= 0 and p.y0 >= 0 and p.x1 <= fig.bbox.x1 and p.y1 <= fig.bbox.y1, (name, a, 'leaves the page')
            for b, q in boxes[i + 1:]:
                over = min(p.x1, q.x1) - max(p.x0, q.x0) > 0.5 and min(p.y1, q.y1) - max(p.y0, q.y0) > 0.5
                assert not over, (name, a, b, 'overlap')
        n += len(boxes)
        PP.plt.close(fig)
    return '%d texts in 3 pages' % n


# --------------------------------------------------------- the entry point ---

INDEX = ('set_id well condition kind batch reliability source_subregion source_window_idx vector_idx n_sets_sharing '
         'sweep_dir topo_idx iter_idx status seed_run conn_prob n_neuronal_spikes mean_FR_Hz frac_active activity_class '
         'npz_relpath').split()


def campaign(root, wins, plate_of, T, status=None, no_mea=()):
    """A campaign in the formats of Blocks 15 and 16: the wells' runs first,
    then the windows'. Run k holds 90 + 9 k detections. Returns
    (folder, {set_id: detections})."""
    rng = np.random.default_rng(SEED)
    camp = os.path.join(root, 'campaign')
    sets = [('well:well=%d' % w, w, 'well', -1, -1) for w in sorted({x[0] for x in wins})]
    sets += [('window:row=%d' % i, w, 'window', s, j) for i, (w, s, j) in enumerate(wins)]
    rows, count = [], {}
    for k, (sid, w, kind, s, j) in enumerate(sets):
        st = (status or {}).get(sid, 'ok')
        sweep = 'sweep_replay_task%04d' % k
        topo = os.path.join(camp, sweep, 'topo_00000')
        os.makedirs(topo)
        with open(os.path.join(topo, 'topology_meta.json'), 'w') as fh:
            json.dump({'Nn': 20, 'simtime_s': T}, fh)
        n = 90 + 9 * k
        count[sid] = n
        t = np.sort(rng.uniform(0, T * 0.999, n)).astype(np.float32)
        if st == 'ok':
            np.savez(os.path.join(topo, 'iter_00000.npz'), spk_N_t=t, spk_N_i=np.zeros(n, np.int32))
            if sid not in no_mea:
                mea = os.path.join(camp, 'mea', sweep, 'topo_00000')
                os.makedirs(mea)
                np.savez(os.path.join(mea, 'mea_iter_00000.npz'), det_t=t, det_ch=(np.arange(n) % 9).astype(np.int32),
                         electrode_centers=np.zeros((9, 2)), seed_run=np.int64(500 + k), simtime=np.float64(1.0))
        ok = st == 'ok'
        rows.append([sid, w, plate_of[w], kind, '', '', s, j, k, 1, sweep, 0, 0, st, 500 + k if ok else '', 0.2,
                     n if ok else '', 1.0 if ok else '', 1.0 if ok else '', 'active' if ok else '',
                     '%s/topo_00000/iter_00000.npz' % sweep if ok else ''])
    pd.DataFrame(rows, columns=INDEX).to_csv(os.path.join(camp, 'replay_index.csv'), index=False)
    return camp, count


def recordings(root, wins, plate_of, T):
    """Windows in export_region_windows.py's format, 200 + 9 i spikes each."""
    out, rows = os.path.join(root, 'rec'), []
    for i, (w, s, j) in enumerate(wins):
        os.makedirs(os.path.join(out, 'w%d' % w), exist_ok=True)
        f, b = 'w%d/s%d_win%d.npz' % (w, s, j), bursty(100 + i, 4, T=T)
        n = 200 + 9 * i
        np.savez(os.path.join(out, f), det_t=b.t[:n] * T / b.t[:n].max() * 0.999, det_ch=b.ch[:n].astype(np.int16),
                 duration_s=T, n_electrodes=9)
        rows.append([w, plate_of[w], s, j, f, i, plate_of[w], 'A%d' % w, '/raw', j * T, '0', n, 9, n / (9 * T), 0.0])
    pd.DataFrame(rows, columns=RX.E.INDEX_COLUMNS).to_csv(os.path.join(out, 'recorded_windows_index.csv'), index=False)
    return out


WINS = [(1, 0, 0), (1, 0, 1), (2, 0, 0), (2, 0, 3), (2, 1, 0), (3, 2, 5), (3, 2, 0)]
PLATE = {1: 'plate1481', 2: 'plate1481', 3: 'plate2013'}
DATASET = os.path.join(HERE, 'datasets', 'dup15div35.json')


def entry(root, *more):
    return M.main(['--campaign', os.path.join(root, 'campaign'), '--recordings', os.path.join(root, 'rec'),
                   '--dataset', DATASET, '--out', os.path.join(root, 'out')] + list(more))


def test_entry():
    root = os.path.join(_TMP, 'entry')
    camp, count = campaign(root, WINS, PLATE, 180.0)
    recordings(root, WINS, PLATE, 180.0)
    assert entry(root) == 0
    d = pd.read_csv(os.path.join(root, 'out', M.TABLE_NAME))
    assert [(r.well, r.subregion, r.window_idx) for r in d.itertuples()] == WINS
    for i, r in enumerate(d.itertuples()):
        assert r.window_set == 'window:row=%d' % i and r.well_set == 'well:well=%d' % r.well
        for v, n in ((r.window_rate_hz, count[r.window_set]), (r.well_rate_hz, count[r.well_set]),
                     (r.recording_rate_hz, 200 + 9 * i)):
            assert abs(v - n / 1620.0) < 1e-5 * v                          # each run by its number of spikes (6 digits)
        assert r.file == '%s/w%02d_A%d_region%d_window%d.png' % (PLATE[r.well], r.well, r.well, r.subregion, r.window_idx)
        with open(os.path.join(root, 'out', r.file), 'rb') as fh:
            head = fh.read(24)
        assert head[:8] == b'\x89PNG\r\n\x1a\n' and (int.from_bytes(head[16:20], 'big'), int.from_bytes(head[20:24], 'big')) \
            == (2338, 1654)
        assert r.window_status == r.well_status == 'ok' and 0 <= r.zoom1_from_s <= r.zoom2_from_s
    first = open(os.path.join(root, 'out', M.TABLE_NAME)).read()
    png = open(os.path.join(root, 'out', d['file'][3]), 'rb').read()
    assert entry(root, '--workers', '2') == 0
    assert open(os.path.join(root, 'out', M.TABLE_NAME)).read() == first
    assert open(os.path.join(root, 'out', d['file'][3]), 'rb').read() == png
    assert entry(root, '--only', 'plate2013') == 0
    assert len(pd.read_csv(os.path.join(root, 'out', M.TABLE_ONLY))) == 2
    assert open(os.path.join(root, 'out', M.TABLE_NAME)).read() == first
    # a failed run, a missing MEA file, an absent set: said so, every page drawn
    root = os.path.join(_TMP, 'partial')
    camp, count = campaign(root, WINS, PLATE, 180.0, status={'well:well=3': 'failed'}, no_mea=('window:row=2',))
    recordings(root, WINS, PLATE, 180.0)
    idx = pd.read_csv(os.path.join(camp, 'replay_index.csv'))
    idx['reliability'] = ['window not used (flagged or contaminated)' if x == 'window:row=1' else '' for x in idx['set_id']]
    idx[idx['set_id'] != 'window:row=0'].to_csv(os.path.join(camp, 'replay_index.csv'), index=False)
    sweep = dict(zip(idx['set_id'], idx['sweep_dir']))
    mea = os.path.join(camp, 'mea', sweep['window:row=3'], 'topo_00000', 'mea_iter_00000.npz')
    whole = open(mea, 'rb').read()
    open(mea, 'wb').write(whole[:700])                                      # a cut file
    with open(os.path.join(camp, sweep['window:row=4'], 'topo_00000', 'topology_meta.json'), 'w') as fh:
        json.dump({'Nn': 20, 'simtime_s': 200.0}, fh)                      # a run of another length
    cut = os.path.join(root, 'rec', 'w3', 's2_win5.npz')
    whole = open(cut, 'rb').read()
    open(cut, 'wb').write(whole[:200])                                      # a cut recorded window: no page
    mea = os.path.join(camp, 'mea', sweep['window:row=6'], 'topo_00000', 'mea_iter_00000.npz')
    with np.load(mea) as z:
        arr = dict(z, seed_run=np.int64(424242))
    np.savez(mea, **arr)                                                    # the file of another run (final check F15)
    old = os.path.join(root, 'out', 'plate2013', 'w03_A3_region2_window5.png')
    os.makedirs(os.path.dirname(old))
    open(old, 'w').close()                                                  # an earlier page of the cut window (F18)
    said = io.StringIO()
    with contextlib.redirect_stdout(said):
        assert entry(root) == 1
    assert not os.path.exists(old) and '[pages] no page for plate2013/w03_A3_region2_window5.png: ' in said.getvalue()
    line = [x for x in said.getvalue().splitlines() if 'region2_window0' in x][0]
    assert "its window's simulation is unusable: ValueError: " in line and '424242' in line and mea in line, line
    d = pd.read_csv(os.path.join(root, 'out', M.TABLE_NAME), keep_default_na=False)
    assert d['window_status'].tolist() == ['absent', 'ok', 'no mea', 'unusable', 'other window', '', 'unusable']
    assert d['well_status'].tolist() == ['ok'] * 5 + ['', 'failed'] and not {'why', 'said'} & set(d.columns)
    assert [bool(f) for f in d['file']] == [True] * 5 + [False, True]
    assert all(os.path.isfile(os.path.join(root, 'out', f)) for f in d['file'] if f)
    assert d['reliability'].tolist() == [''] + ['window not used (flagged or contaminated)'] + [''] * 5
    # no page: exit 3; a start that can draw none: exit 2 (final check F12)
    assert entry(root, '--only', 'plate2031') == 2
    assert entry(root, '--only', 'w03_A3_region2_window5') == 3
    taken = os.path.join(root, 'taken')
    open(taken, 'w').close()
    assert entry(root, '--only', 'w01', '--out', taken) == 3 and os.path.isfile(taken)
    open(os.path.join(root, 'rec', 'recorded_windows_index.csv'), 'w').write(','.join(RX.E.INDEX_COLUMNS) + '\n')
    assert entry(root) == 2                                                 # no recorded window at all


def test_refusals():
    base = os.path.join(_TMP, 'refuse')
    camp, _ = campaign(base, WINS, PLATE, 180.0)
    rec = recordings(base, WINS, PLATE, 180.0)
    ci, ri = os.path.join(camp, 'replay_index.csv'), os.path.join(rec, 'recorded_windows_index.csv')
    a, b = pd.read_csv(ci), pd.read_csv(ri)

    def with_(i=None, r=None):
        (a if i is None else i).to_csv(ci, index=False)
        (b if r is None else r).to_csv(ri, index=False)
        return entry(base)
    assert with_(i=a.assign(condition=a['condition'].replace('plate2013', 'plate1481'))) == 2
    assert with_(i=pd.concat([a, a[a['set_id'] == 'window:row=4']])) == 2
    assert with_(r=b.drop(columns=['plate'])) == 2
    assert with_(i=a.assign(kind='J')) == 2
    os.unlink(ci)
    assert entry(base) == 2
    assert not os.path.exists(os.path.join(base, 'out'))


# ------------------------------------------------------------------ the job ---

def _run(script, env, **over):
    e = {k: v for k, v in env.items() if not k.startswith('PBS_')}
    e.update({k: str(v) for k, v in over.items()})
    return subprocess.run(['bash', os.path.join(HERE, script)], env=e, capture_output=True, text=True)


def test_job():
    f = RX.fixture()                                     # raw wells and SBI-like tables, windows of 2 s
    rows = pd.read_csv(os.path.join(f['reg'], 'hier_windows.csv'))
    wins = [(int(r.well), int(r.subregion), int(r.window_idx)) for r in rows.itertuples()]
    plate_of = {w: RX.WELLS[w][0].split('/')[0] for w, _s, _j in wins}
    root = os.path.join(_TMP, 'job')
    camp, count = campaign(root, wins, plate_of, RX.T_WIN)
    env = dict(os.environ, REPO_DIR=HERE, CAMPAIGN=camp, DATASET=f['ds'], WORKERS='2', SKIP_CONDA='1')
    r = _run('submit_window_figures.sh', env, DRYRUN=1)
    assert r.returncode == 0 and r.stdout.count('[dry run]') == 2 and not os.path.exists(os.path.join(camp, 'window_pages'))
    r = _run('submit_window_figures.sh', env)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-2000:]
    last = '[pages-job] export exit 0, pages exit 0, pages in %s/window_pages' % camp
    assert r.stdout.splitlines()[-1] == last and '[regions] wrote 19 window(s) of 3 well(s); 0 well(s) refused' in r.stdout
    d = pd.read_csv(os.path.join(camp, 'window_pages', M.TABLE_NAME))
    rec = pd.read_csv(os.path.join(camp, 'recorded_windows', 'recorded_windows_index.csv'))
    assert [(x.well, x.subregion, x.window_idx) for x in d.itertuples()] == wins and len(d) == 19
    assert np.allclose(d['recording_rate_hz'], rec['rate_hz'], rtol=1e-5)
    assert np.allclose(d['window_rate_hz'], [count[s] / (9 * RX.T_WIN) for s in d['window_set']], rtol=1e-5)
    assert all(os.path.isfile(os.path.join(camp, 'window_pages', x)) for x in d['file'])
    r = _run('submit_window_figures.sh', env, ONLY='plateB', OUT=os.path.join(root, 'some'))
    assert r.returncode == 0 and 'export skipped' in r.stdout and 'wrote 11 page(s) of 19' in r.stdout, r.stdout
    r = _run('submit_window_figures.sh', env, ONLY='plateZ', OUT=os.path.join(root, 'none'))
    assert r.returncode == 3 and r.stdout.splitlines()[-1].startswith('[pages-job] export exit 0, pages exit 2'), r.stdout
    r = _run('submit_window_figures.sh', env, DATASET=RX.dataset_json(f['root'], f['reg'], raw_root='/nonexistent'),
             RECORDINGS=os.path.join(root, 'rec2'))
    assert r.returncode == 2 and 'start refused' in r.stdout and r.stdout.splitlines()[-1].startswith('[pages-job] export exit 2')
    assert _run('submit_window_figures.sh', env, CAMPAIGN=root).returncode == 2
    # a refused well is said again by a second run (final check F1); none left: no page, exit 3
    pat = pd.read_csv(os.path.join(f['reg'], 'patches.csv'), dtype=str)
    for tag, wells, first, second in (('one', {'3'}, 1, 1), ('all', {'1', '2', '3'}, 3, 3)):
        p = pat.copy()
        sel = p['well'].isin(wells)
        p.loc[sel, 'member_mfrs'] = ['9;' * 8 + '9'] * int(sel.sum())
        path = os.path.join(root, 'patches_%s.csv' % tag)
        p.to_csv(path, index=False)
        kw = dict(DATASET=RX.dataset_json(f['root'], f['reg'], patches_csv=path), RECORDINGS=os.path.join(root, 'rec_' + tag),
                  OUT=os.path.join(root, 'pages_' + tag))
        r = _run('submit_window_figures.sh', env, **kw)
        assert r.returncode == first and '[pages-job] export exit 1' in r.stdout, r.stdout
        r = _run('submit_window_figures.sh', env, **kw)
        assert r.returncode == second and '[pages-job] export exit 1' in r.stdout and 'export skipped' in r.stdout, r.stdout
        assert r.stdout.count('REFUSED: x2') == len(wells) and 'rm -r' in r.stdout
    # the launcher: what it waits for
    binn, log = os.path.join(root, 'bin'), os.path.join(root, 'qsub.log')
    os.makedirs(binn)
    for name, text in (('qsub', 'echo "$*" >> "%s"\necho 77.stub\n' % log),
                       ('qstat', '[ "$1" = "${ALIVE:-}" ] || exit 35\n')):
        with open(os.path.join(binn, name), 'w') as fh:
            fh.write('#!/bin/bash\n' + text)
        os.chmod(os.path.join(binn, name), 0o755)
    env = dict(os.environ, PATH=binn + os.pathsep + os.environ['PATH'], CAMPAIGN=camp, DATASET=f['ds'])
    with open(os.path.join(camp, 'PROVENANCE_x.txt'), 'w') as fh:
        fh.write('tag            : t\njobs           : 11.s 12[].s 13.s\nwells range    : 0:3; the rest\n')

    def launch(**kw):
        open(log, 'w').close()
        r = _run('launch_window_figures.sh', env, **kw)
        return r, open(log).read()
    r, q = launch()
    assert r.returncode == 0 and 'depend' not in q and '-N window_pages' in q and 'WORKERS=24' in q, (r.stderr, q)
    assert 'CAMPAIGN=%s,' % camp in q and q.strip().endswith('submit_window_figures.sh') and '77.stub' in r.stdout
    r, q = launch(ALIVE='13.s')
    assert '-W depend=afterany:13.s ' in q and 'waits for  : 13.s' in r.stdout
    r, q = launch(AFTER='99.s')
    assert '-W depend=afterany:99.s ' in q
    r, q = launch(DRYRUN=1, ONLY='w01')
    assert r.returncode == 0 and not q and ',ONLY=w01"' in r.stdout
    os.rename(os.path.join(camp, 'replay_index.csv'), os.path.join(camp, 'x.csv'))
    r, q = launch()
    assert r.returncode == 4 and not q and 'not read back' in r.stderr
    r, q = launch(ALIVE='13.s')
    assert r.returncode == 0 and 'afterany:13.s' in q
    with open(os.path.join(camp, 'PROVENANCE_x.txt'), 'w') as fh:           # wr_post was refused by qsub
        fh.write('jobs           : 11.s 12[].s none\n')
    r, q = launch(ALIVE='13.s')
    assert r.returncode == 4 and not q and '(none)' in r.stderr
    with open(os.path.join(camp, 'PROVENANCE_x.txt'), 'w') as fh:
        fh.write('jobs           : 11.s 12[].s 13.s\n')
    for bad in ({'NCPUS': '0'}, {'OUT': '/a b'}):
        r, q = launch(ALIVE='13.s', **bad)
        assert r.returncode == 4 and not q, bad
    r, q = launch(CAMPAIGN='/nonexistent')
    assert r.returncode == 2 and not q
    # the PROVENANCE line is the one launch_window_replays.sh writes
    src = open(os.path.join(HERE, '..', 'Phenomenological_finalv1', 'LindaColloDUP', 'launch_window_replays.sh')).read()
    assert re.search(r'echo "jobs           : \$\{JF\} \$\{JR\} \$\{JP\}"', src)


def test_bytes():
    for f in ('submit_window_figures.sh', 'launch_window_figures.sh'):
        r = subprocess.run(['bash', '-n', os.path.join(HERE, f)], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
    for f in ('submit_window_figures.sh', 'launch_window_figures.sh', 'zoom.py', 'page_plotting.py', 'ifr.py', 'config.py',
              'containers.py', 'make_window_figures.py', 'smoke_test_window_pages.py'):
        b = open(os.path.join(HERE, f), 'rb').read()
        assert b.count(b'\r') == 0 and all(c < 128 for c in b), f


if __name__ == '__main__':
    try:
        status = smoke_runner.run(globals())
    finally:
        shutil.rmtree(_TMP, ignore_errors=True)
        shutil.rmtree(RX._TMP, ignore_errors=True)
    sys.exit(status)
