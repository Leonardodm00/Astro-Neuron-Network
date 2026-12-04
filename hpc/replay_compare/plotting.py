"""Figures of the replay comparison (SPEC Block 17). Figures only: every
number drawn arrives already computed; nothing scientific is computed here."""
from __future__ import annotations

from typing import Optional, Sequence

import matplotlib
matplotlib.use('Agg')
import matplotlib.figure
import pandas as pd

from config import FigureConfig
from containers import IFRResult, RecordedWindow, SimRun

# Columns of the statistics table drawn by figure_b.
STATS_COLUMNS = ('condition', 'well', 'source', 'unit', 'reliability',
                 'mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz')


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
    raise NotImplementedError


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
    raise NotImplementedError


def save_figure(fig: matplotlib.figure.Figure, path: str, cfg: FigureConfig) -> None:
    """Save fig at cfg.dpi to path (its folder is created) and close it."""
    raise NotImplementedError
