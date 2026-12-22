"""The page of a recorded window beside its two simulations (SPEC Block 24).
Drawing only: every number arrives computed. What this module derives from
them is the y limit of the pooled rate (the rule of SPEC Block 24) and the
selection of what falls inside a span. Appearance: config.PageConfig.
Pure ASCII, LF line endings.
"""
from __future__ import annotations

from typing import List, Tuple

import matplotlib
matplotlib.use('Agg')
import matplotlib.figure                      # noqa: E402
import matplotlib.pyplot as plt               # noqa: E402
import numpy as np                            # noqa: E402
from matplotlib.lines import Line2D           # noqa: E402
from matplotlib.patches import Patch, Polygon   # noqa: E402
from matplotlib.ticker import MaxNLocator, MultipleLocator   # noqa: E402

from config import PageConfig                 # noqa: E402
from containers import PageData, PageRow      # noqa: E402

ROWS = ('recording', 'window', 'well')        # PageData's fields, top to bottom
NAMES = {'recording': 'Recording', 'window': "Window's set", 'well': "Well's set"}
KEY = {'recording': 'recording', 'window': "simulation with the window's own parameter set",
       'well': "simulation with its well's parameter set"}
RATE_NAME = 'Pooled rate'
RATE_NOTE = 'mean = 1'
TEXT_EMPTY = 'no spikes in this span'
TIME_LABEL = 'Time in the window (s)'
FOOT = ("Rows of a raster: the %s electrodes, recorded or virtual; under its name, the mean rate per electrode and "
        "the electrodes that fired, over the whole window.\n"
        "Pooled rate: each electrode's rate (%g ms bins, %g ms Gaussian) divided by its own mean, then averaged over "
        "the electrodes that fired.\n"
        "A simulation's bursts are not expected at the recording's times: compare how often they come, how long they "
        "last and what lies between them.")


def foot_text(n_electrodes: int, bin_s: float, sigma_s: float) -> str:
    """The notes under a page, for the electrodes, the bin and the Gaussian
    width (standard deviation, s) in use."""
    return FOOT % ('nine' if n_electrodes == 9 else n_electrodes, 1000.0 * bin_s, 1000.0 * sigma_s)


def rate_limit(page: PageData, cfg: PageConfig) -> Tuple[float, float]:
    """(upper y limit of the rate rows, the largest value of the traces): the
    limit is 1.05 min(largest, f q), q = the largest of the traces'
    cfg.rate_quantile quantiles, f = cfg.rate_quantile_factor, at least
    cfg.rate_ymin."""
    x = [getattr(page, r).trace.x for r in ROWS if getattr(page, r).trace is not None]
    if not x:
        return cfg.rate_ymin, 0.0
    top = max(float(v.max()) for v in x)
    q = max(float(np.quantile(v, cfg.rate_quantile)) for v in x)
    return max(1.05 * min(top, cfg.rate_quantile_factor * q), cfg.rate_ymin), top


def _raster(ax, row: PageRow, lo: float, hi: float, color: str, height_in: float, cfg: PageConfig) -> None:
    """A vertical tick per spike with lo <= t < hi, electrode 0 at the top."""
    n = row.spikes.n_channels if row.spikes is not None else 9
    ax.set_ylim(n - 0.5, -0.5)
    if row.spikes is None:
        text = row.missing
    else:
        t, ch = row.spikes.t, row.spikes.ch
        keep = (t >= lo) & (t < hi)
        size = cfg.raster_tick_frac * height_in * 72.0 / n
        ax.plot(t[keep], ch[keep], linestyle='none', marker='|', markersize=size,
                markeredgewidth=cfg.raster_linewidth, color=color, rasterized=True)
        text = '' if np.any(keep) else TEXT_EMPTY
    if text:
        ax.text(0.5, 0.5, text, transform=ax.transAxes, ha='center', va='center',
                fontsize=cfg.font_note, color=cfg.color_note)


def _rates(ax, page: PageData, lo: float, hi: float, cfg: PageConfig) -> None:
    """The three normalised traces on the bins whose centre is in [lo, hi)."""
    def part(row):
        keep = (row.trace.t_centers >= lo) & (row.trace.t_centers < hi)
        return row.trace.t_centers[keep], row.trace.x[keep]
    if page.recording.trace is not None:
        t, x = part(page.recording)
        ax.fill_between(t, 0.0, x, color=cfg.color_recording_fill, linewidth=0.0, zorder=2)
        ax.plot(t, x, color=cfg.color_recording, linewidth=0.6 * cfg.rate_linewidth, zorder=3)
    if page.window.trace is not None:
        ax.plot(*part(page.window), color=cfg.color_window, linewidth=cfg.rate_linewidth, zorder=4)
    if page.well.trace is not None:
        ax.plot(*part(page.well), color=cfg.color_well, linewidth=cfg.rate_linewidth,
                linestyle=(0, cfg.dash_well), zorder=5)


def window_page(page: PageData, cfg: PageConfig) -> matplotlib.figure.Figure:
    """The page: three blocks (the whole window, zoom 1, zoom 2) of four rows
    (three rasters, the pooled rates). The figure is returned open; its axes are
    in reading order, four per block. The caller saves and closes it."""
    with matplotlib.rc_context({'font.family': cfg.font_family, 'axes.unicode_minus': False}):
        return _draw(page, cfg)


def _draw(page: PageData, cfg: PageConfig) -> matplotlib.figure.Figure:
    W, H = cfg.width_in, cfg.height_in
    fig = plt.figure(figsize=(W, H), dpi=cfg.dpi)
    colors = {'recording': cfg.color_recording, 'window': cfg.color_window, 'well': cfg.color_well}
    spans = ((0.0, page.duration_s), page.zooms.long, page.zooms.short)
    block_h = (H - cfg.top_in - cfg.bottom_in - 2.0 * cfg.block_gap_in) / 3.0
    row_h = (block_h - 3.0 * cfg.row_gap_in) / (3.0 + cfg.rate_row_ratio)
    width = W - cfg.left_in - cfg.right_in
    y_top, largest = rate_limit(page, cfg)

    def axes(y_in, h_in):
        return fig.add_axes([cfg.left_in / W, y_in / H, width / W, h_in / H])

    def name(ax, text, note, color):
        x, y = -0.10 / width, 0.5
        up = dict(transform=ax.transAxes, ha='right')
        ax.text(x, y, text, va='bottom' if note else 'center', fontsize=cfg.font_base, color=color, **up)
        if note:
            ax.text(x, y - 0.03, note, va='top', fontsize=cfg.font_tick, color=cfg.color_note, **up)

    blocks: List[list] = []
    for b, ((lo, hi), step) in enumerate(zip(spans, cfg.time_ticks_s)):
        y = H - cfg.top_in - b * (block_h + cfg.block_gap_in)
        row_axes = []
        for r in ROWS:
            y -= row_h
            ax = axes(y, row_h)
            row = getattr(page, r)
            _raster(ax, row, lo, hi, colors[r], row_h, cfg)
            ax.set_yticks([])
            ax.tick_params(axis='x', bottom=False, labelbottom=False)
            for side in ax.spines.values():
                side.set(color='0.75', linewidth=cfg.spine_linewidth)
            name(ax, NAMES[r], row.note if b == 0 else '', colors[r])
            row_axes.append(ax)
            y -= cfg.row_gap_in
        y -= cfg.rate_row_ratio * row_h
        ax = axes(y, cfg.rate_row_ratio * row_h)
        _rates(ax, page, lo, hi, cfg)
        ax.set_ylim(0.0, y_top)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        for side in ('left', 'bottom'):
            ax.spines[side].set_linewidth(cfg.spine_linewidth)
        ax.tick_params(labelsize=cfg.font_tick, width=cfg.spine_linewidth, length=2.5, pad=2)
        ax.text(-0.42 / width, 0.5, RATE_NAME, transform=ax.transAxes, ha='right', va='bottom', fontsize=cfg.font_base)
        ax.text(-0.42 / width, 0.47, RATE_NOTE, transform=ax.transAxes, ha='right', va='top',
                fontsize=cfg.font_tick, color=cfg.color_note)
        if b == 0 and largest > y_top:
            ax.text(1.0, 1.0, 'peaks cut, the highest is %.0f' % largest, transform=ax.transAxes, ha='right',
                    va='top', fontsize=cfg.font_tick, color=cfg.color_note, zorder=6,
                    bbox=dict(facecolor='white', edgecolor='none', pad=1.0))
        row_axes.append(ax)
        for ax in row_axes:
            ax.set_xlim(lo, hi)
            ax.xaxis.set_major_locator(MultipleLocator(step))
            if b < 2:                                      # what the next block magnifies
                ax.axvspan(*spans[b + 1], color=cfg.color_zoom, linewidth=0.0, zorder=0)
        blocks.append(row_axes)

    for b in (0, 1):                                       # from a span to the block below
        lo, hi = spans[b]
        upper, lower = blocks[b][3].get_position(), blocks[b + 1][0].get_position()
        x = [upper.x0 + (v - lo) / (hi - lo) * upper.width for v in spans[b + 1]]
        fig.add_artist(Polygon([(x[0], upper.y0), (x[1], upper.y0), (lower.x1, lower.y1), (lower.x0, lower.y1)],
                               closed=True, facecolor=cfg.color_zoom, edgecolor='none', alpha=0.55, zorder=-1))
    blocks[2][3].set_xlabel(TIME_LABEL, fontsize=cfg.font_base, labelpad=2)

    fig.text(0.20 / W, 1.0 - 0.12 / H, page.title, ha='left', va='top', fontsize=cfg.font_base + 1.0)
    handles = [Patch(facecolor=cfg.color_recording_fill, edgecolor=cfg.color_recording, linewidth=0.6),
               Line2D([], [], color=cfg.color_window, linewidth=1.4),
               Line2D([], [], color=cfg.color_well, linewidth=1.4, linestyle=(0, cfg.dash_well))]
    fig.legend(handles, [KEY[r] for r in ROWS], loc='upper left', ncol=3, frameon=False, fontsize=cfg.font_note,
               bbox_to_anchor=(cfg.left_in / W, 1.0 - 0.33 / H), borderaxespad=0.0, borderpad=0.0,
               handlelength=2.2, columnspacing=2.0)
    fig.text(0.20 / W, 0.10 / H, page.foot, ha='left', va='bottom',
             fontsize=cfg.font_tick, color=cfg.color_note, linespacing=1.25)
    return fig
