"""Configuration of the replay comparison (SPEC Blocks 16 and 17).

Parameters only: no logic. Every default is stated with its unit and its
source. Tags: [HANDOFF] the SBI handoff of 2026-12-04 (section 1.4);
[ASSUMED] not confirmed against the SBI bank's sidecar; [PICK] the
orchestrator's choice (decision log D-007), the author's to change.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Tuple


@dataclass(frozen=True)
class IFRConfig:
    """The instantaneous firing rate of SPEC Block 16."""
    bin_s: float = 0.01          # s, bin width Delta [HANDOFF]
    sigma_bins: float = 2.0      # bins, Gaussian standard deviation (0.02 s) [HANDOFF]
    mode: str = 'reflect'        # boundary mode of scipy.ndimage.gaussian_filter1d [ASSUMED: scipy default]
    truncate: float = 4.0        # kernel half-width in standard deviations [ASSUMED: scipy default]


@dataclass(frozen=True)
class CompareConfig:
    """What is compared, and over which time span."""
    duration_s: float = 180.0    # s, length of a recorded window and of a simulation [HANDOFF]
    n_electrodes: int = 9        # electrodes of a recorded subregion and of the virtual MEA [HANDOFF]
    t_skip_s: float = 0.0        # s, bins ending at or before t_skip_s are left out of the statistics [PICK]
    quantiles: Tuple[float, float, float] = (0.05, 0.50, 0.95)   # of the rate over time [HANDOFF]
    zoom_start_s: float = 60.0   # s, start of the zoomed copy of Figure A [PICK]
    zoom_len_s: float = 20.0     # s, length of the zoomed copy [HANDOFF]


@dataclass(frozen=True)
class FigureConfig:
    """Appearance only; nothing here changes a number."""
    dpi: int = 150
    width_in: float = 11.0               # inches
    height_a_in: float = 9.0             # inches, Figure A (5 rows)
    height_b_in: float = 11.0            # inches, Figure B (5 rows)
    raster_marker_size: float = 1.0      # points^2, raster dots
    rasterized: bool = True              # rasterise raster artists (bounded file size)
    color_recording: str = '#222222'
    color_sim: str = '#1f77b4'           # the plotted run
    color_sim_other: str = '#9ecae1'     # the other runs of the same vector (thin lines)
    color_j: str = '#1f77b4'             # Figure B, kind J
    color_s: str = '#d95f02'             # Figure B, kind S
    yscale_b: str = 'linear'             # Figure B y scale: 'linear' or 'symlog'
    image_format: str = 'png'
    # Layout and marks (SPEC Block 17, amendment 3): plotting.py reads these
    # and keeps no appearance constant of its own.
    raster_tick_frac: float = 0.8        # raster tick height, fraction of the channel pitch
    raster_linewidth: float = 0.6        # points, raster ticks
    rate_linewidth: float = 0.8          # points, the plotted rate traces
    rate_other_linewidth: float = 0.5    # points, the other runs of the vector
    ylim_headroom: float = 1.05          # rows 2 and 5: y limit = headroom x the largest rate shown; must be >= 1
    row_label_fontsize: float = 8.0      # points, the label above each row
    row_ratios_a: Tuple[float, float, float, float, float] = (1.0, 0.9, 1.6, 1.0, 1.1)   # Figure A row heights
    axes_height_frac_a: float = 0.7      # Figure A: share of the figure height taken by the axes (tick sizing)
    b_group_offset: float = 0.27         # Figure B: x offset of the recording (-) and S (+) groups in a well
    b_group_width: float = 0.18          # Figure B: width over which one group's points are spread
    marker_recording: str = 'o'          # Figure B markers
    marker_j: str = '^'
    marker_s: str = 's'
    color_recording_dot: str = '0.6'     # Figure B, one recorded window


@dataclass(frozen=True)
class Config:
    ifr: IFRConfig = field(default_factory=IFRConfig)
    compare: CompareConfig = field(default_factory=CompareConfig)
    figure: FigureConfig = field(default_factory=FigureConfig)
