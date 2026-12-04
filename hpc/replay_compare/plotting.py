"""Figures of the replay comparison (SPEC Block 17). Figures only: every
number drawn arrives already computed; nothing scientific is computed here.

What this module does with the numbers it is given, and nothing more:
selecting the spikes and rate bins that fall inside the time span drawn,
grouping spikes by channel for the raster, axis limits from the values
drawn, and numpy.median of the recorded values of a well (the median bar of
Figure B, SPEC Block 17).

Pure ASCII, LF line endings (hpc-python-compat).
"""
from __future__ import annotations

import os
from typing import List, Optional, Sequence

import matplotlib
matplotlib.use('Agg')
import matplotlib.figure
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from config import FigureConfig
from containers import IFRResult, RecordedWindow, SimRun, SpikeWindow

# Columns of the statistics table drawn by figure_b.
STATS_COLUMNS = ('condition', 'well', 'source', 'unit', 'reliability',
                 'mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz')

# Texts of a missing side (SPEC Block 17).
TEXT_NO_RECORDING = 'recording not provided'
TEXT_NO_MEA = 'virtual MEA output not found'

# Figure B: the statistic of each row and its label (name and unit).
_B_ROWS = (('mean_hz', 'mean'),
           ('q05_hz', '5 % quantile'),
           ('q50_hz', 'median (50 %)'),
           ('q95_hz', '95 % quantile'),
           ('max_hz', 'maximum'))
_B_SOURCES = ('recording', 'J', 'S')

# Appearance constants (layout only; nothing here changes a number drawn).
_RASTER_TICK = 0.8          # raster tick height, in channel units
_RASTER_LW = 0.6            # raster tick line width, points
_RATE_LW = 0.8              # line width of the plotted rate traces, points
_RATE_OTHER_LW = 0.5        # line width of the other runs, points
_YPAD = 1.05                # headroom above the largest rate drawn
_ROW_FONT = 8               # font size of the row labels
_A_RATIOS = (1.0, 0.9, 1.6, 1.0, 1.1)   # Figure A, relative row heights
_A_AXES_FRAC = 0.7          # Figure A, approximate share of the height taken by the axes
_B_OFFSET = {'recording': -0.27, 'J': 0.0, 'S': 0.27}   # x offset of a group within a well
_B_GROUP_W = 0.18           # width over which the points of one group are spread
_B_MARKER = {'recording': 'o', 'J': '^', 'S': 's'}


# ------------------------------------------------------------- helpers ---

def _in_span(t: np.ndarray, t_lo: float, t_hi: float) -> np.ndarray:
    """Boolean mask of t inside the closed span [t_lo, t_hi]."""
    return (t >= t_lo) & (t <= t_hi)


def _raster(ax, win: SpikeWindow, t_lo: float, t_hi: float, color: str,
            cfg: FigureConfig, row_height_in: float) -> None:
    """A vertical tick at (t, ch) for every spike of win with t in
    [t_lo, t_hi], channel on y. The offsets of the artist are the (t, ch)
    values passed in, unchanged (float64)."""
    t = np.asarray(win.t, dtype=np.float64)
    ch = np.asarray(win.ch).astype(np.float64)
    keep = _in_span(t, t_lo, t_hi)
    n = int(win.n_channels)
    # Tick height: a fraction of the channel pitch, in points (marker size
    # is in points^2); never smaller than the configured dot.
    pitch_pt = row_height_in * 72.0 / max(n, 1)
    size = max((_RASTER_TICK * pitch_pt) ** 2, float(cfg.raster_marker_size))
    ax.scatter(t[keep], ch[keep], s=size, marker='|', linewidths=_RASTER_LW,
               c=color, rasterized=cfg.rasterized)
    ax.set_ylim(-0.5, n - 0.5)


def _channel_axis(ax, n: int, label: str) -> None:
    ax.set_ylim(-0.5, n - 0.5)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=min(n, 6), integer=True))
    ax.set_ylabel(label)


def _rate(ax, res: IFRResult, t_lo: float, t_hi: float, color: str,
          lw: float, label: Optional[str], zorder: float) -> np.ndarray:
    """Draw res.rate_hz against res.t_centers on the bins whose centre is in
    [t_lo, t_hi]; returns the values drawn."""
    tc = np.asarray(res.t_centers, dtype=np.float64)
    r = np.asarray(res.rate_hz, dtype=np.float64)
    keep = _in_span(tc, t_lo, t_hi)
    ax.plot(tc[keep], r[keep], color=color, lw=lw, label=label, zorder=zorder)
    return r[keep]


def _missing(ax, text: str) -> None:
    ax.text(0.5, 0.5, text, transform=ax.transAxes, ha='center', va='center',
            fontsize=10, color='0.35', style='italic')


def _row_label(ax, text: str) -> None:
    ax.set_title(text, loc='left', fontsize=_ROW_FONT, pad=3)


# ------------------------------------------------------------ figure A ---

def figure_a(rec: Optional[RecordedWindow], rec_ifr: Optional[IFRResult],
             sim: SimRun, sim_ifr: Optional[IFRResult],
             other_ifrs: Sequence[IFRResult], cfg: FigureConfig,
             t_lo: float, t_hi: float, title: str) -> matplotlib.figure.Figure:
    """Figure A of the handoff: five rows on one shared time axis
    [t_lo, t_hi] (s).

    Row 1  recording, raster over the electrodes of rec (channel vs time).
    Row 2  recording, rec_ifr.rate_hz vs rec_ifr.t_centers (Hz per electrode).
    Row 3  simulation, raster over the neurons of sim.neurons.
    Row 4  simulation, raster over the virtual electrodes of sim.electrodes.
    Row 5  simulation, sim_ifr.rate_hz (the plotted run) with every trace of
           other_ifrs as a thin line behind it.
    Rows 2 and 5 share one y axis (same limits). rec None (and rec_ifr
    None): rows 1 and 2 carry the text 'recording not provided' and no
    data. sim.electrodes None (and sim_ifr None): rows 4 and 5 carry
    'virtual MEA output not found'. The figure is returned open; the
    caller saves and closes it.
    """
    t_lo, t_hi = float(t_lo), float(t_hi)
    if not (np.isfinite(t_lo) and np.isfinite(t_hi) and t_hi > t_lo):
        raise ValueError('figure_a: need finite t_lo < t_hi, got (%r, %r)' % (t_lo, t_hi))

    fig, axes = plt.subplots(5, 1, sharex=True, figsize=(cfg.width_in, cfg.height_a_in),
                             layout='constrained',
                             gridspec_kw={'height_ratios': _A_RATIOS})
    ax_rr, ax_ri, ax_sn, ax_se, ax_si = axes
    row_h = [cfg.height_a_in * _A_AXES_FRAC * r / sum(_A_RATIOS) for r in _A_RATIOS]
    fig.suptitle(title, fontsize=9)

    n_e_rec = int(rec.spikes.n_channels) if rec is not None else None
    n_e_sim = int(sim.electrodes.n_channels) if sim.electrodes is not None else None
    n_e_fallback = n_e_rec if n_e_rec is not None else (n_e_sim if n_e_sim is not None else 1)
    drawn: List[np.ndarray] = []

    # Row 1: recording raster.
    if rec is not None:
        _raster(ax_rr, rec.spikes, t_lo, t_hi, cfg.color_recording, cfg, row_h[0])
        _row_label(ax_rr, 'recording: raster, %d electrodes (well %d, subregion %d, window %d)'
                   % (n_e_rec, rec.well, rec.subregion, rec.window_idx))
        _channel_axis(ax_rr, n_e_rec, 'electrode')
    else:
        _missing(ax_rr, TEXT_NO_RECORDING)
        _row_label(ax_rr, 'recording: raster over the electrodes')
        _channel_axis(ax_rr, n_e_fallback, 'electrode')
        ax_rr.set_yticks([])

    # Row 2: recording rate.
    if rec_ifr is not None:
        drawn.append(_rate(ax_ri, rec_ifr, t_lo, t_hi, cfg.color_recording, _RATE_LW,
                           None, 3))
        _row_label(ax_ri, 'recording: instantaneous firing rate r(t), %d electrodes pooled'
                   % int(rec_ifr.n_channels))
    else:
        _missing(ax_ri, TEXT_NO_RECORDING)
        _row_label(ax_ri, 'recording: instantaneous firing rate r(t)')
    ax_ri.set_ylabel('rate\n(Hz per electrode)')

    # Row 3: simulated neurons.
    nn = int(sim.neurons.n_channels)
    _raster(ax_sn, sim.neurons, t_lo, t_hi, cfg.color_sim, cfg, row_h[2])
    _row_label(ax_sn, 'simulation: raster, %d neurons (plotted run: %s, iter %05d)'
               % (nn, sim.sweep_dir, sim.iter_idx))
    ax_sn.set_ylim(-0.5, nn - 0.5)
    ax_sn.yaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
    ax_sn.set_ylabel('neuron')

    # Row 4: simulated virtual electrodes.
    if sim.electrodes is not None:
        _raster(ax_se, sim.electrodes, t_lo, t_hi, cfg.color_sim, cfg, row_h[3])
        _row_label(ax_se, 'simulation: raster, %d virtual electrodes (plotted run)' % n_e_sim)
        _channel_axis(ax_se, n_e_sim, 'electrode')
    else:
        _missing(ax_se, TEXT_NO_MEA)
        _row_label(ax_se, 'simulation: raster over the virtual electrodes')
        _channel_axis(ax_se, n_e_fallback, 'electrode')
        ax_se.set_yticks([])

    # Row 5: simulated rate, the other runs behind the plotted one.
    handles = []
    for res in other_ifrs:
        drawn.append(_rate(ax_si, res, t_lo, t_hi, cfg.color_sim_other, _RATE_OTHER_LW,
                           None, 1))
    if len(other_ifrs):
        handles.append(Line2D([], [], color=cfg.color_sim_other, lw=_RATE_OTHER_LW * 2,
                              label='other runs of this vector (%d)' % len(other_ifrs)))
    if sim_ifr is not None:
        drawn.append(_rate(ax_si, sim_ifr, t_lo, t_hi, cfg.color_sim, _RATE_LW, None, 3))
        handles.insert(0, Line2D([], [], color=cfg.color_sim, lw=_RATE_LW * 2,
                                 label='plotted run (iter %05d)' % sim.iter_idx))
        _row_label(ax_si, 'simulation: instantaneous firing rate r(t), %d virtual electrodes '
                   'pooled' % int(sim_ifr.n_channels))
    else:
        _missing(ax_si, TEXT_NO_MEA)
        _row_label(ax_si, 'simulation: instantaneous firing rate r(t)')
    if handles:
        ax_si.legend(handles=handles, loc='lower right', bbox_to_anchor=(1.0, 1.0),
                     ncol=len(handles), fontsize=_ROW_FONT, frameon=False,
                     borderaxespad=0.1, handlelength=1.5)
    ax_si.set_ylabel('rate\n(Hz per electrode)')

    # Rows 2 and 5: one y limit, from the largest rate drawn.
    vals = [v[np.isfinite(v)] for v in drawn]
    vals = [v for v in vals if v.size]
    top = max(float(np.max(v)) for v in vals) if vals else 0.0
    ylim = (0.0, top * _YPAD if top > 0.0 else 1.0)
    ax_ri.set_ylim(*ylim)
    ax_si.set_ylim(*ylim)

    ax_si.set_xlim(t_lo, t_hi)
    ax_si.set_xlabel('time (s)')
    fig.align_ylabels(axes)
    return fig


# ------------------------------------------------------------ figure B ---

def _spread(n: int, centre: float) -> np.ndarray:
    """x positions of n points of one group, evenly spread around centre."""
    if n <= 1:
        return np.full(n, centre, dtype=np.float64)
    return centre + np.linspace(-_B_GROUP_W / 2.0, _B_GROUP_W / 2.0, n)


def figure_b(stats: pd.DataFrame, condition: str,
             cfg: FigureConfig) -> matplotlib.figure.Figure:
    """Figure B of the handoff, for one condition: five rows (mean_hz,
    q05_hz, q50_hz, q95_hz, max_hz), x = the wells of that condition in
    increasing order. For each well: every row of stats with source
    'recording' as one light dot and their median as a bar; every row with
    source 'J' and 'S' as a marker in cfg.color_j / cfg.color_s. stats has
    the columns STATS_COLUMNS, one row per recorded window or simulated
    run; rows of other conditions are ignored; no row of this condition:
    ValueError."""
    missing = [c for c in STATS_COLUMNS if c not in stats.columns]
    if missing:
        raise ValueError('figure_b: stats lacks the columns %s' % missing)
    sub = stats[stats['condition'].astype(str) == str(condition)]
    if len(sub) == 0:
        raise ValueError('figure_b: no row of condition %r in stats' % (condition,))
    bad = sorted(set(sub['source'].astype(str)) - set(_B_SOURCES))
    if bad:
        raise ValueError('figure_b: unknown source %s (expected one of %s)'
                         % (bad, list(_B_SOURCES)))

    wells = sorted(int(w) for w in sub['well'].unique())
    xpos = {w: float(i) for i, w in enumerate(wells)}
    color = {'recording': '0.6', 'J': cfg.color_j, 'S': cfg.color_s}
    present = [s for s in _B_SOURCES if (sub['source'].astype(str) == s).any()]

    fig, axes = plt.subplots(len(_B_ROWS), 1, sharex=True,
                             figsize=(cfg.width_in, cfg.height_b_in), layout='constrained')
    fig.suptitle('Condition %s: statistics over time of the rate r(t), per well\n'
                 'recorded windows vs the replayed runs of the well\'s J and S vectors'
                 % condition, fontsize=10)

    src = sub['source'].astype(str).to_numpy()
    wcol = sub['well'].astype(int).to_numpy()
    for ax, (col, name) in zip(axes, _B_ROWS):
        y_all = sub[col].to_numpy(dtype=np.float64)
        med_x0, med_x1, med_y = [], [], []
        for s in _B_SOURCES:
            xs, ys = [], []
            for w in wells:
                sel = (src == s) & (wcol == w)
                y = y_all[sel]
                if y.size == 0:
                    continue
                c = xpos[w] + _B_OFFSET[s]
                xs.append(_spread(y.size, c))
                ys.append(y)
                if s == 'recording':
                    med_x0.append(c - _B_GROUP_W / 2.0 - 0.04)
                    med_x1.append(c + _B_GROUP_W / 2.0 + 0.04)
                    med_y.append(float(np.median(y)))
            if not xs:
                continue
            x = np.concatenate(xs)
            y = np.concatenate(ys)
            if s == 'recording':
                ax.scatter(x, y, s=14, marker=_B_MARKER[s], facecolors=color[s],
                           edgecolors='none', alpha=0.7, zorder=2, gid='recording')
            else:
                ax.scatter(x, y, s=26, marker=_B_MARKER[s], facecolors=color[s],
                           edgecolors='k', linewidths=0.4, zorder=3, gid=s)
        if med_y:
            ax.hlines(med_y, med_x0, med_x1, colors=cfg.color_recording, linewidths=2.0,
                      zorder=4, gid='median_bar')
        for i in range(len(wells) - 1):
            ax.axvline(i + 0.5, color='0.85', lw=0.6, zorder=0)
        ax.set_yscale(cfg.yscale_b)
        ax.set_ylabel('%s\n(Hz per electrode)' % name, fontsize=9)
        ax.grid(axis='y', color='0.9', lw=0.6, zorder=0)
        ax.set_axisbelow(True)

    ax = axes[-1]
    ax.set_xticks([xpos[w] for w in wells])
    ax.set_xticklabels([str(w) for w in wells])
    ax.set_xlim(-0.6, len(wells) - 0.4)
    ax.set_xlabel('well')

    handles = []
    if 'recording' in present:
        handles.append(Line2D([], [], ls='none', marker='o', markerfacecolor=color['recording'],
                              markeredgecolor='none', markersize=5,
                              label='recording: one recorded window'))
        handles.append(Line2D([], [], color=cfg.color_recording, lw=2.0,
                              label='recording: median over the windows'))
    for s, lab in (('J', 'simulation: runs of the J vector'),
                   ('S', 'simulation: runs of the S vector')):
        if s in present:
            handles.append(Line2D([], [], ls='none', marker=_B_MARKER[s],
                                  markerfacecolor=color[s], markeredgecolor='k',
                                  markeredgewidth=0.4, markersize=6, label=lab))
    axes[0].legend(handles=handles, loc='lower right', bbox_to_anchor=(1.0, 1.0),
                   ncol=len(handles), fontsize=8, frameon=False, borderaxespad=0.2,
                   handlelength=1.5, columnspacing=1.2)
    fig.align_ylabels(axes)
    return fig


# ---------------------------------------------------------------- save ---

def save_figure(fig: matplotlib.figure.Figure, path: str, cfg: FigureConfig) -> None:
    """Save fig at cfg.dpi to path (its folder is created) and close it."""
    folder = os.path.dirname(os.path.abspath(path))
    try:
        os.makedirs(folder, exist_ok=True)
        fig.savefig(path, dpi=cfg.dpi)
    finally:
        plt.close(fig)
