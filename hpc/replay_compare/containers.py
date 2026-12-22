"""Data containers shared by the replay comparison (SPEC Blocks 16, 17 and 24).

No logic. Loading fills them, analysis and plotting read them.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np


@dataclass(frozen=True)
class SpikeWindow:
    """The spikes of one window on a set of channels.

    t          (M,) float64, seconds from the window start; every t satisfies
               0 <= t < duration_s; not necessarily sorted.
    ch         (M,) int64, channel index in [0, n_channels): an electrode slot
               (recordings, virtual MEA) or a neuron index (full raster).
    n_channels number of channels the window was observed on (also those
               with no spike): 9 electrodes, or Nn neurons.
    duration_s T, the window length in seconds.
    label      free text for titles.
    """
    t: np.ndarray
    ch: np.ndarray
    n_channels: int
    duration_s: float
    label: str = ''


@dataclass(frozen=True)
class IFRResult:
    """Output of ifr.ifr() for one SpikeWindow (SPEC Block 16).

    t_centers  (K,) float64, s, centre of bin k: (k + 1/2) * bin_s.
    R          (K,) float64, smoothed spike count per bin per channel
               (dimensionless), R[k] >= 0.
    rate_hz    (K,) float64, R / bin_s, in Hz per channel.
    bin_s      the bin width used, s.
    n_channels the divisor used.
    """
    t_centers: np.ndarray
    R: np.ndarray
    rate_hz: np.ndarray
    bin_s: float
    n_channels: int


@dataclass(frozen=True)
class NormalisedIFR:
    """Output of ifr.normalised_ifr() for one SpikeWindow (SPEC Block 16,
    amendment 2).

    t_centers  (K,) float64, s, centre of bin k.
    x          (K,) float64, no unit: each firing channel's smoothed count
               divided by its own mean count per bin, averaged over the
               channels that fired. Mean over the bins: 1.
    n_fired    number of channels with at least one spike.
    bin_s      the bin width used, s.
    """
    t_centers: np.ndarray
    x: np.ndarray
    n_fired: int
    bin_s: float


@dataclass(frozen=True)
class Zooms:
    """The two spans of a page (SPEC Block 24), s from the window start.

    long   (a, a + L1), zoom 1.
    short  (b, b + L2), zoom 2, inside zoom 1.
    moved  True when zoom 1 left its default start.
    """
    long: Tuple[float, float]
    short: Tuple[float, float]
    moved: bool


@dataclass(frozen=True)
class PageRow:
    """One of the three rasters of a page (SPEC Block 24) and its pooled trace.

    spikes   the nine electrodes' spikes; None when there is no such run.
    trace    their normalised pooled rate; None when nothing fired or spikes is None.
    note     the line under the row's name (rate, electrodes that fired).
    missing  what the row says when spikes is None.
    """
    spikes: Optional[SpikeWindow]
    trace: Optional[NormalisedIFR]
    note: str = ''
    missing: str = ''


@dataclass(frozen=True)
class PageData:
    """Everything a page shows (SPEC Block 24)."""
    title: str
    recording: PageRow
    window: PageRow                          # the simulation with the window's own set
    well: PageRow                            # the simulation with its well's set
    zooms: Zooms
    duration_s: float
    foot: str = ''                           # the notes under the page, then its files


@dataclass(frozen=True)
class SimRun:
    """One replayed simulation, as one row of replay_index.csv describes it."""
    set_id: str
    well: int
    condition: str
    kind: str                      # 'J' or 'S'
    reliability: str
    source_subregion: int
    source_window_idx: int
    vector_idx: int
    sweep_dir: str
    topo_idx: int
    iter_idx: int
    seed_run: int
    conn_prob: float
    mean_FR_Hz: float
    frac_active: float
    neurons: SpikeWindow                     # full raster: channels = neurons
    electrodes: Optional[SpikeWindow]        # virtual MEA detections; None when its file is absent


@dataclass(frozen=True)
class RecordedWindow:
    """One recorded 180-s window of one 9-electrode subregion."""
    well: int
    condition: str
    subregion: int
    window_idx: int
    spikes: SpikeWindow
