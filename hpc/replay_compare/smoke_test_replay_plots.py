"""Smoke test for the replay-comparison figures (plotting.py) -- Block 17
in specs/SPEC.md.

Every input is a synthetic container built here (containers.py); ifr.py and
loading.py are not imported. A check that does not apply raises
unittest.SkipTest("<reason>") so the summary shows why it was skipped.

Checks, from the strongest oracle to the weakest
    test_known_answer   analytic or tabulated solution
    test_reference      independent implementation (library function, or
                        brute force on a tiny input)
    test_convergence    discretisations only: observed order p in
                        e(h) ~ C * h**p, where e(h) is the error at step h
    test_invariants     conservation laws, symmetries, bounds, normalisation
    test_contract       output shapes, dtypes and finiteness
    test_determinism    identical output for an identical seed
    test_edge_cases     degenerate or boundary inputs named in the spec

Run
    cd hpc/replay_compare && python3 smoke_test_replay_plots.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    cd hpc/replay_compare && python3 -m pytest smoke_test_replay_plots.py -q
        The same checks through pytest (TODO checks show up as failures).

Debug
    A failed check_close() saves both arrays to
        hpc/replay_compare/artifacts/<check name>.npz
    Inspect it with
        d = np.load("hpc/replay_compare/artifacts/<check name>.npz")
        diff = d["actual"] - d["expected"]
        np.unravel_index(np.argmax(np.abs(diff)), diff.shape)

Add a check
    Define a function test_<something>() with no arguments that raises
    AssertionError on failure; the runner below and pytest both pick it up.

Keep this file pure ASCII (no Greek letters, dashes or arrows outside ASCII)
so it survives transfer to the cluster.
"""
from __future__ import annotations

import importlib.metadata
import platform
import re
import sys
import time
import traceback
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal  # noqa: F401

import ast
import os
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import plotting  # noqa: E402
from config import FigureConfig  # noqa: E402
from containers import IFRResult, RecordedWindow, SimRun, SpikeWindow  # noqa: E402

SEED = 12345  # SPEC.md fixes no seed; synthetic inputs only
REPORT_PACKAGES = ("numpy", "pandas", "matplotlib")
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


def observed_order(h, err):
    """Least-squares slope p of log e(h) = log C + p * log h (unused here:
    the figures are not a discretisation)."""
    h = np.asarray(h, dtype=float)
    err = np.asarray(err, dtype=float)
    if np.any(err <= 0.0):
        raise ValueError("observed_order needs strictly positive errors")
    slope, _intercept = np.polyfit(np.log(h), np.log(err), 1)
    return float(slope)


# --------------------------------------------------- synthetic inputs ---

T_S = 20.0        # s, window length of the small cases
BIN_S = 0.01      # s, bin width of the synthetic rate traces
N_E = 9           # electrodes
N_N = 37          # neurons of the small cases


def spike_window(rng, n_channels, n_spikes, duration_s=T_S, label=""):
    t = rng.uniform(0.0, duration_s, n_spikes).astype(np.float64)
    ch = rng.integers(0, n_channels, n_spikes).astype(np.int64)
    return SpikeWindow(t=t, ch=ch, n_channels=n_channels, duration_s=duration_s, label=label)


def rate_trace(rng, n_channels, duration_s=T_S, scale=20.0):
    """An IFRResult with an arbitrary non-negative trace: plotting draws what
    it is given, so the trace need not come from ifr.py."""
    k = int(round(duration_s / BIN_S))
    tc = (np.arange(k, dtype=np.float64) + 0.5) * BIN_S
    rate = scale * rng.gamma(2.0, 1.0, k)
    return IFRResult(t_centers=tc, R=rate * BIN_S, rate_hz=rate, bin_s=BIN_S,
                     n_channels=n_channels)


def sim_run(neurons, electrodes, iter_idx=0):
    return SimRun(set_id="W03_J_v0", well=3, condition="ctrl", kind="J",
                  reliability="reliable", source_subregion=2, source_window_idx=5,
                  vector_idx=0, sweep_dir="sweep_replay_task0001", topo_idx=0,
                  iter_idx=iter_idx, seed_run=123, conn_prob=0.2, mean_FR_Hz=5.0,
                  frac_active=0.9, neurons=neurons, electrodes=electrodes)


def full_case(seed=SEED, n_other=3):
    rng = make_rng(seed)
    rec = RecordedWindow(well=3, condition="ctrl", subregion=2, window_idx=5,
                         spikes=spike_window(rng, N_E, 400))
    rec_ifr = rate_trace(rng, N_E, scale=15.0)
    sim = sim_run(spike_window(rng, N_N, 3000), spike_window(rng, N_E, 500))
    sim_ifr = rate_trace(rng, N_E, scale=25.0)
    others = [rate_trace(rng, N_E, scale=10.0) for _ in range(n_other)]
    return rec, rec_ifr, sim, sim_ifr, others


def stats_table(seed=SEED, with_recording=True):
    """One condition 'ctrl' with wells 12, 1, 7 (unsorted on purpose) and a
    second condition 'ko' that figure_b('ctrl') must ignore."""
    rng = make_rng(seed)
    rows = []
    n_rec = {12: 5, 1: 4, 7: 6}
    for w in (12, 1, 7):
        if with_recording:
            for i in range(n_rec[w]):
                rows.append(_stat_row(rng, "ctrl", w, "recording", "sub0_win%d" % i))
        for kind in ("J", "S"):
            for i in range(3):
                rows.append(_stat_row(rng, "ctrl", w, kind, "sweep/iter_%05d" % i))
    for i in range(4):
        rows.append(_stat_row(rng, "ko", 99, "recording", "sub0_win%d" % i))
    return pd.DataFrame(rows, columns=list(plotting.STATS_COLUMNS))


def _stat_row(rng, cond, well, source, unit):
    v = np.sort(rng.gamma(2.0, 3.0, 5))
    return {"condition": cond, "well": well, "source": source, "unit": unit,
            "reliability": "reliable", "mean_hz": v[2] * 1.1, "q05_hz": v[0],
            "q50_hz": v[1], "q95_hz": v[3], "max_hz": v[4]}


def data_artists(ax):
    return list(ax.lines) + list(ax.collections) + list(ax.images) + list(ax.patches)


def texts(ax):
    return [t.get_text() for t in ax.texts]


def by_gid(ax, gid):
    return [c for c in ax.collections if c.get_gid() == gid]


def close_all():
    plt.close("all")


B_COLS = ("mean_hz", "q05_hz", "q50_hz", "q95_hz", "max_hz")


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    close_all()  # a figure left open by an earlier failed check must not fail this one
    # (1) Figure A: the offsets of each raster artist are exactly the (t, ch)
    # pairs passed in with t in [t_lo, t_hi] (closed), float64, compared
    # exactly. Spikes are placed on both ends of the span.
    rec, rec_ifr, sim, sim_ifr, others = full_case()
    t_lo, t_hi = 5.0, 9.0
    t_n = np.concatenate([sim.neurons.t, [t_lo, t_hi, np.nextafter(t_lo, 0.0)]])
    c_n = np.concatenate([sim.neurons.ch, [0, N_N - 1, 3]]).astype(np.int64)
    neurons = SpikeWindow(t_n, c_n, N_N, T_S)
    sim = sim_run(neurons, sim.electrodes)
    fig = plotting.figure_a(rec, rec_ifr, sim, sim_ifr, others, FigureConfig(),
                            t_lo, t_hi, "known answer")
    axes = fig.axes
    for row, win in ((0, rec.spikes), (2, sim.neurons), (3, sim.electrodes)):
        cols = axes[row].collections
        assert len(cols) == 1, "row %d: %d collections" % (row + 1, len(cols))
        got = np.asarray(cols[0].get_offsets(), dtype=np.float64)
        keep = (win.t >= t_lo) & (win.t <= t_hi)
        exp = np.column_stack([win.t[keep], win.ch[keep].astype(np.float64)])
        assert got.shape == exp.shape, "row %d: %s vs %s" % (row + 1, got.shape, exp.shape)
        og = np.lexsort((got[:, 1], got[:, 0]))
        oe = np.lexsort((exp[:, 1], exp[:, 0]))
        assert_array_equal(got[og], exp[oe], err_msg="row %d offsets" % (row + 1))
    got_n = np.asarray(axes[2].collections[0].get_offsets())
    assert np.any(got_n[:, 0] == t_lo) and np.any(got_n[:, 0] == t_hi), "closed span ends"
    assert not np.any(got_n[:, 0] < t_lo), "spike before t_lo drawn"
    close_all()

    # (2) Figure B: the median bar of a well is numpy.median of its recorded
    # values (computed here), rtol 1e-12 (float64 roundoff of a copy); the
    # recording dots, and the J and S markers, carry exactly the values of
    # their rows, at the x position of their well.
    stats = stats_table()
    fig = plotting.figure_b(stats, "ctrl", FigureConfig())
    sub = stats[stats["condition"] == "ctrl"]
    wells = sorted(sub["well"].unique())
    for ax, col in zip(fig.axes, B_COLS):
        bars = by_gid(ax, "median_bar")
        assert len(bars) == 1, "%s: %d median-bar artists" % (col, len(bars))
        segs = bars[0].get_segments()
        assert len(segs) == len(wells), "%s: %d bars for %d wells" % (col, len(segs), len(wells))
        for seg in segs:
            xm = 0.5 * (seg[0][0] + seg[1][0])
            w = wells[int(round(xm))]
            exp = np.median(sub[(sub["source"] == "recording") & (sub["well"] == w)][col]
                            .to_numpy(dtype=np.float64))
            assert seg[0][1] == seg[1][1], "bar not horizontal"
            check_close("median_bar_%s_well%d" % (col, w), seg[0][1], exp, rtol=1e-12)
        for src in ("recording", "J", "S"):
            arts = by_gid(ax, src)
            assert len(arts) == 1, "%s/%s: %d artists" % (col, src, len(arts))
            off = np.asarray(arts[0].get_offsets(), dtype=np.float64)
            for i, w in enumerate(wells):
                exp = np.sort(sub[(sub["source"] == src) & (sub["well"] == w)][col]
                              .to_numpy(dtype=np.float64))
                got = np.sort(off[np.abs(off[:, 0] - i) < 0.5, 1])
                assert_array_equal(got, exp, err_msg="%s/%s well %d values" % (col, src, w))
    close_all()


def test_reference():
    # The rate traces drawn in rows 2 and 5 are the input traces on the bins
    # whose centre lies in [t_lo, t_hi], unchanged (the reference is the
    # input itself; exact comparison, nothing is recomputed).
    rec, rec_ifr, sim, sim_ifr, others = full_case()
    t_lo, t_hi = 2.5, 7.5
    fig = plotting.figure_a(rec, rec_ifr, sim, sim_ifr, others, FigureConfig(),
                            t_lo, t_hi, "reference")
    ax2, ax5 = fig.axes[1], fig.axes[4]

    def expect(res):
        keep = (res.t_centers >= t_lo) & (res.t_centers <= t_hi)
        return res.t_centers[keep], res.rate_hz[keep]

    (line2,) = ax2.get_lines()
    x, y = expect(rec_ifr)
    assert_array_equal(line2.get_xdata(), x)
    assert_array_equal(line2.get_ydata(), y)
    want = [expect(r) for r in others] + [expect(sim_ifr)]
    got = [(np.asarray(l.get_xdata()), np.asarray(l.get_ydata())) for l in ax5.get_lines()]
    assert len(got) == len(want), (len(got), len(want))
    for (gx, gy), (wx, wy) in zip(got, want):
        assert_array_equal(gx, wx)
        assert_array_equal(gy, wy)
    # The plotted run is drawn in cfg.color_sim, the others in cfg.color_sim_other.
    cfg = FigureConfig()
    cols = [matplotlib.colors.to_hex(l.get_color()) for l in ax5.get_lines()]
    assert cols[-1] == cfg.color_sim and set(cols[:-1]) == {cfg.color_sim_other}, cols
    close_all()


def test_convergence():
    raise unittest.SkipTest("not a discretisation: the module draws given numbers")


def test_invariants():
    # Figure B: one x position per well of the condition, increasing well
    # order, the wells as tick labels; one row per statistic, labelled with
    # its name and unit; the number of recording dots equals the number of
    # recording rows of the condition.
    stats = stats_table()
    fig = plotting.figure_b(stats, "ctrl", FigureConfig())
    sub = stats[stats["condition"] == "ctrl"]
    wells = sorted(sub["well"].unique())
    assert len(fig.axes) == 5, len(fig.axes)
    ax = fig.axes[-1]
    assert_array_equal(ax.get_xticks(), np.arange(len(wells), dtype=float))
    labels = [t.get_text() for t in ax.get_xticklabels()]
    assert labels == [str(w) for w in wells], labels
    assert "well" in ax.get_xlabel(), ax.get_xlabel()
    names = ("mean", "5 %", "median", "95 %", "maximum")
    n_rec = int((sub["source"] == "recording").sum())
    for a, name in zip(fig.axes, names):
        lab = a.get_ylabel()
        assert name in lab and "Hz per electrode" in lab, lab
        (dots,) = by_gid(a, "recording")
        assert len(dots.get_offsets()) == n_rec, (len(dots.get_offsets()), n_rec)
    for a in fig.axes[1:]:
        assert fig.axes[0].get_shared_x_axes().joined(fig.axes[0], a), "Figure B x not shared"
    # J and S differ by marker, not only by colour; a legend names all three.
    p_j = by_gid(fig.axes[0], "J")[0].get_paths()[0]
    p_s = by_gid(fig.axes[0], "S")[0].get_paths()[0]
    assert not np.array_equal(p_j.vertices, p_s.vertices), "J and S share a marker"
    leg = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    for key in ("recording", "J", "S"):
        assert any(key in t for t in leg), leg
    close_all()

    # No-computation rule (SPEC Block 17): no scipy import; no call of
    # numpy.histogram, quantile, percentile (nor mean, convolve, bincount,
    # average, std, nan-variants); numpy.median only inside figure_b.
    src = (HERE / "plotting.py").read_text()
    tree = ast.parse(src)
    forbidden = {"histogram", "histogram2d", "histogramdd", "quantile", "nanquantile",
                 "percentile", "nanpercentile", "mean", "nanmean", "average", "convolve",
                 "bincount", "std", "nanstd", "var", "nanmedian", "digitize"}
    median_in = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            mods = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module or ""]
            assert not any(m.split(".")[0] == "scipy" for m in mods), "scipy imported"
        if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) \
                and node.value.id in ("np", "numpy"):
            assert node.attr not in forbidden, "plotting calls numpy.%s" % node.attr
    for fn in [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)]:
        for node in ast.walk(fn):
            if isinstance(node, ast.Attribute) and node.attr == "median":
                median_in.append(fn.name)
    assert set(median_in) == {"figure_b"}, median_in
    # Section 9 of the coding rules: pure ASCII, LF line endings.
    for name in ("plotting.py", "smoke_test_replay_plots.py"):
        raw = (HERE / name).read_bytes()
        assert all(b < 128 for b in raw), "%s: non-ASCII byte" % name
        assert b"\r" not in raw, "%s: CR byte" % name


def test_contract():
    close_all()  # a figure left open by an earlier failed check must not fail this one
    # Figure A: exactly 5 axes sharing x; x limits (t_lo, t_hi); rows 2 and
    # 5 with equal y limits, >= the largest rate drawn; row 5 holds
    # 1 + len(other_ifrs) lines; row 3 covers [0, Nn), rows 1 and 4 [0, n_e);
    # raster artists rasterised; axes labelled with quantity and unit.
    rec, rec_ifr, sim, sim_ifr, others = full_case()
    cfg = FigureConfig()
    for t_lo, t_hi in ((0.0, T_S), (6.0, 11.0)):
        fig = plotting.figure_a(rec, rec_ifr, sim, sim_ifr, others, cfg, t_lo, t_hi, "contract")
        axes = fig.axes
        assert len(axes) == 5, len(axes)
        for a in axes[1:]:
            assert axes[0].get_shared_x_axes().joined(axes[0], a), "x not shared"
        for a in axes:
            assert a.get_xlim() == (t_lo, t_hi), a.get_xlim()
        y2, y5 = axes[1].get_ylim(), axes[4].get_ylim()
        assert y2 == y5, (y2, y5)
        top = max(float(np.max(l.get_ydata())) for a in (axes[1], axes[4]) for l in a.get_lines())
        assert y2[1] >= top and y2[0] <= 0.0, (y2, top)
        assert len(axes[4].get_lines()) == 1 + len(others), len(axes[4].get_lines())
        lo, hi = axes[2].get_ylim()
        assert lo <= 0.0 and hi >= N_N - 1 and hi < N_N, (lo, hi)
        for r in (0, 3):
            lo, hi = axes[r].get_ylim()
            assert lo <= 0.0 and hi >= N_E - 1 and hi < N_E, (r, lo, hi)
        for r in (0, 2, 3):
            assert all(c.get_rasterized() for c in axes[r].collections), r
        ylab = [a.get_ylabel() for a in axes]
        assert ylab[0] == "electrode" and ylab[2] == "neuron" and ylab[3] == "electrode", ylab
        assert "Hz per electrode" in ylab[1] and "Hz per electrode" in ylab[4], ylab
        assert axes[4].get_xlabel() == "time (s)", axes[4].get_xlabel()
        assert fig.get_suptitle() == "contract", fig.get_suptitle()
        rows = [a.get_title(loc="left") for a in axes]
        for r, side in enumerate(("recording", "recording", "simulation", "simulation",
                                  "simulation")):
            assert rows[r].startswith(side), rows[r]
        assert axes[4].get_legend() is not None, "row 5 legend"
        close_all()

    # save_figure writes a non-empty file (its folder created) and leaves
    # no open figure.
    with tempfile.TemporaryDirectory() as tmp:
        fig = plotting.figure_a(rec, rec_ifr, sim, sim_ifr, others, cfg, 0.0, T_S, "save")
        path = os.path.join(tmp, "sub", "dir", "figA.png")
        plotting.save_figure(fig, path, cfg)
        assert os.path.getsize(path) > 0
        assert plt.get_fignums() == [], plt.get_fignums()
        fig = plotting.figure_b(stats_table(), "ctrl", cfg)
        path = os.path.join(tmp, "figB.png")
        plotting.save_figure(fig, path, cfg)
        assert os.path.getsize(path) > 0
        assert plt.get_fignums() == [], plt.get_fignums()


def test_realistic_size():
    close_all()  # a figure left open by an earlier failed check must not fail this one
    # Realistic sizes (the orchestrator's): T = 180 s, 9 electrodes, 159
    # neurons with about 2.5 million spikes, K = 18,000 rate bins, 4 other
    # runs. Both spans must draw and save; the bound (30 s per figure) is
    # loose against machine load: the aim is to catch a non-rasterised or
    # per-spike artist, which takes minutes.
    rng = make_rng(7)
    T = 180.0
    n_sp = 2_500_000
    neurons = SpikeWindow(rng.uniform(0, T, n_sp), rng.integers(0, 159, n_sp).astype(np.int64),
                          159, T)
    el = SpikeWindow(rng.uniform(0, T, 40_000), rng.integers(0, 9, 40_000).astype(np.int64), 9, T)
    rec = RecordedWindow(3, "ctrl", 2, 5, SpikeWindow(rng.uniform(0, T, 30_000),
                                                      rng.integers(0, 9, 30_000).astype(np.int64),
                                                      9, T))
    sim = sim_run(neurons, el)
    tr = [rate_trace(rng, 9, duration_s=T) for _ in range(6)]
    assert tr[0].rate_hz.shape == (18000,)
    cfg = FigureConfig()
    with tempfile.TemporaryDirectory() as tmp:
        for t_lo, t_hi in ((0.0, T), (60.0, 80.0)):
            t0 = time.perf_counter()
            fig = plotting.figure_a(rec, tr[0], sim, tr[1], tr[2:], cfg, t_lo, t_hi, "size")
            path = os.path.join(tmp, "a.png")
            plotting.save_figure(fig, path, cfg)
            dt = time.perf_counter() - t0
            print("    realistic size, span [%g, %g] s: %.2f s, %d bytes"
                  % (t_lo, t_hi, dt, os.path.getsize(path)))
            assert dt < 30.0, "figure took %.1f s" % dt
    assert plt.get_fignums() == []


def test_config_fields():
    # [amendment 3] Changing a FigureConfig field changes the figure, and
    # plotting.py keeps no module-level appearance constant.
    import dataclasses
    close_all()
    base = FigureConfig()
    rec, rec_ifr, sim, sim_ifr, others = full_case()
    # ylim_headroom 1.5 -> the common limit is 1.5 x the largest rate shown
    # (rtol 1e-12: one float64 product).
    cfg = dataclasses.replace(base, ylim_headroom=1.5)
    fig = plotting.figure_a(rec, rec_ifr, sim, sim_ifr, others, cfg, 2.0, 12.0, "headroom")
    top = max(float(np.max(l.get_ydata())) for r in (1, 4) for l in fig.axes[r].get_lines())
    for r in (1, 4):
        lo, hi = fig.axes[r].get_ylim()
        assert lo == 0.0, lo
        check_close("headroom_row%d" % (r + 1), hi, 1.5 * top, rtol=1e-12)
    close_all()
    # marker_j 'v' -> the J markers are 'v' (path compared with matplotlib's).
    from matplotlib.markers import MarkerStyle
    cfg = dataclasses.replace(base, marker_j="v")
    fig = plotting.figure_b(stats_table(), "ctrl", cfg)
    want = MarkerStyle("v").get_path().transformed(MarkerStyle("v").get_transform())
    for ax in fig.axes:
        got = by_gid(ax, "J")[0].get_paths()[0]
        assert_array_equal(got.vertices, want.vertices)
    fig_d = plotting.figure_b(stats_table(), "ctrl", base)
    got_d = by_gid(fig_d.axes[0], "J")[0].get_paths()[0]
    assert not np.array_equal(got_d.vertices, want.vertices), "default J marker is already 'v'"
    close_all()
    # row_ratios_a -> the row heights (after layout) follow the new ratios;
    # tolerance 2 % for the pixel rounding of the layout.
    ratios = (1.0, 1.0, 3.0, 1.0, 1.0)
    for rr in (ratios, base.row_ratios_a):
        cfg = dataclasses.replace(base, row_ratios_a=rr)
        fig = plotting.figure_a(rec, rec_ifr, sim, sim_ifr, others, cfg, 0.0, T_S, "ratios")
        fig.canvas.draw()
        h = np.array([a.get_position().height for a in fig.axes])
        check_close("row_ratios_%s" % (rr,), h / h[0], np.asarray(rr) / rr[0], rtol=0.02)
        close_all()
    # Source check: the only module-level assignments of plotting.py are
    # STATS_COLUMNS, the two texts and Figure B's row and source lists; no
    # other module-level name is bound to a number, a tuple of numbers, a
    # colour or a marker (any other assignment fails, whatever its value).
    tree = ast.parse((HERE / "plotting.py").read_text())
    allowed = {"STATS_COLUMNS", "TEXT_NO_RECORDING", "TEXT_NO_MEA", "_B_ROWS", "_B_SOURCES"}
    names = []
    for node in tree.body:
        if isinstance(node, ast.Assign):
            names += [t.id for t in node.targets if isinstance(t, ast.Name)]
            assert all(isinstance(t, ast.Name) for t in node.targets), ast.dump(node)
        elif isinstance(node, (ast.AnnAssign, ast.AugAssign)):
            names.append(getattr(node.target, "id", ast.dump(node.target)))
    extra = sorted(set(names) - allowed)
    assert not extra, "module-level names outside the allowed set: %s" % extra


def test_determinism():
    close_all()  # a figure left open by an earlier failed check must not fail this one
    # The same inputs give the same artist data (no randomness in plotting;
    # the inputs are rebuilt from the same seed).
    def snapshot(fig):
        out = []
        for a in fig.axes:
            for c in a.collections:
                if hasattr(c, "get_offsets"):
                    out.append(np.asarray(c.get_offsets(), dtype=np.float64).copy())
                if hasattr(c, "get_segments"):
                    out.extend(np.asarray(s, dtype=np.float64) for s in c.get_segments())
            for l in a.get_lines():
                out.append(np.asarray(l.get_xydata(), dtype=np.float64).copy())
            out.append(np.asarray(a.get_ylim()))
        return out

    snaps = []
    for _ in range(2):
        fig_a = plotting.figure_a(*full_case(), FigureConfig(), 3.0, 13.0, "det")
        fig_b = plotting.figure_b(stats_table(), "ctrl", FigureConfig())
        snaps.append(snapshot(fig_a) + snapshot(fig_b))
        close_all()
    assert len(snaps[0]) == len(snaps[1])
    for x, y in zip(*snaps):
        assert_array_equal(x, y)


def test_edge_cases():
    close_all()  # a figure left open by an earlier failed check must not fail this one
    cfg = FigureConfig()
    rec, rec_ifr, sim, sim_ifr, others = full_case()

    # rec None -> rows 1 and 2 have no data artist and carry the text.
    fig = plotting.figure_a(None, None, sim, sim_ifr, others, cfg, 0.0, T_S, "no rec")
    for r in (0, 1):
        ax = fig.axes[r]
        assert data_artists(ax) == [], (r, data_artists(ax))
        assert "recording not provided" in texts(ax), texts(ax)
    assert fig.axes[1].get_ylim() == fig.axes[4].get_ylim()
    close_all()

    # sim.electrodes None (and sim_ifr None) -> rows 4 and 5 carry the text
    # and row 4 has no data artist; with no other run, row 5 neither.
    sim_noe = sim_run(sim.neurons, None)
    fig = plotting.figure_a(rec, rec_ifr, sim_noe, None, [], cfg, 0.0, T_S, "no mea")
    for r in (3, 4):
        ax = fig.axes[r]
        assert data_artists(ax) == [], (r, data_artists(ax))
        assert "virtual MEA output not found" in texts(ax), texts(ax)
    assert fig.axes[1].get_ylim() == fig.axes[4].get_ylim()
    close_all()

    # Both sides missing: the figure still draws; rates rows share (0, 1).
    fig = plotting.figure_a(None, None, sim_noe, None, [], cfg, 0.0, T_S, "neither")
    assert fig.axes[1].get_ylim() == fig.axes[4].get_ylim() == (0.0, 1.0)
    close_all()

    # Empty rasters (no spike anywhere) and an all-zero rate draw.
    empty_n = SpikeWindow(np.zeros(0), np.zeros(0, dtype=np.int64), N_N, T_S)
    empty_e = SpikeWindow(np.zeros(0), np.zeros(0, dtype=np.int64), N_E, T_S)
    zero = IFRResult(rec_ifr.t_centers, np.zeros_like(rec_ifr.R), np.zeros_like(rec_ifr.R),
                     BIN_S, N_E)
    rec_e = RecordedWindow(3, "ctrl", 2, 5, empty_e)
    fig = plotting.figure_a(rec_e, zero, sim_run(empty_n, empty_e), zero, [], cfg,
                            0.0, T_S, "empty")
    for r in (0, 2, 3):
        assert len(fig.axes[r].collections[0].get_offsets()) == 0
    assert fig.axes[1].get_ylim() == (0.0, 1.0)
    with tempfile.TemporaryDirectory() as tmp:
        plotting.save_figure(fig, os.path.join(tmp, "e.png"), cfg)
    assert plt.get_fignums() == []

    # A span with t_hi <= t_lo -> ValueError.
    try:
        plotting.figure_a(rec, rec_ifr, sim, sim_ifr, others, cfg, 5.0, 5.0, "bad span")
    except ValueError:
        pass
    else:
        raise AssertionError("t_hi == t_lo did not raise")
    close_all()

    # Figure B with no row of the condition -> ValueError.
    try:
        plotting.figure_b(stats_table(), "absent", cfg)
    except ValueError:
        pass
    else:
        raise AssertionError("figure_b on an absent condition did not raise")
    assert plt.get_fignums() == [], "figure left open after ValueError"

    # Figure B without recording rows draws J and S only.
    fig = plotting.figure_b(stats_table(with_recording=False), "ctrl", cfg)
    for ax in fig.axes:
        assert by_gid(ax, "recording") == [] and by_gid(ax, "median_bar") == []
        assert len(by_gid(ax, "J")) == 1 and len(by_gid(ax, "S")) == 1
    close_all()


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
