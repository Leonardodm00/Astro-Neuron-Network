"""Configuration of the replay comparison (SPEC Blocks 16, 17 and 24).

Parameters only: no logic. Every default is stated with its unit and its
source. Tags: [HANDOFF] the SBI handoff of 2026-12-04 (section 1.4);
[SBI CODE] read in SBI's hpc/dsn/generate_burst_data.py, compute_ifr_trace
(2026-12-22); [PICK] the orchestrator's choice (decision log D-007 and
D-024), the author's to change.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Tuple


@dataclass(frozen=True)
class IFRConfig:
    """The instantaneous firing rate of SPEC Block 16."""
    bin_s: float = 0.01          # s, bin width Delta [HANDOFF]
    sigma_bins: float = 2.0      # bins, Gaussian standard deviation (0.02 s) [HANDOFF]
    mode: str = 'reflect'        # boundary mode of scipy.ndimage.gaussian_filter1d [SBI CODE: scipy's default]
    truncate: float = 4.0        # kernel half-width in standard deviations [SBI CODE: scipy's default]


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
class ZoomConfig:
    """The two zooms of a page (SPEC Block 24) [PICK, D-024]."""
    long_s: float = 20.0         # s, length of zoom 1 (LindDUP's Figure A)
    long_start_s: float = 60.0   # s, start of zoom 1 (LindDUP's Figure A) unless it holds no large burst
    min_peak_frac: float = 0.5   # zoom 1 stays there when its highest rate is at least this share of the window's
    round_long_s: float = 1.0    # s, grid of a moved zoom 1's start
    short_s: float = 2.0         # s, length of zoom 2
    round_short_s: float = 0.1   # s, grid of zoom 2's start


@dataclass(frozen=True)
class PageConfig:
    """Appearance of a page (SPEC Block 24); nothing here changes a number."""
    dpi: int = 200
    width_in: float = 11.69              # inches, A4 landscape
    height_in: float = 8.27
    left_in: float = 1.45                # inches, room for the row names
    right_in: float = 0.20
    top_in: float = 0.60                 # title and key
    bottom_in: float = 1.08              # tick labels, time label and the notes
    block_gap_in: float = 0.38           # between two blocks (tick labels, the zoom's wedge)
    row_gap_in: float = 0.05             # between two rows of a block
    rate_row_ratio: float = 1.55         # height of the rate row, in raster rows
    font_family: str = 'DejaVu Sans'     # ships with matplotlib: the same page on every machine
    font_base: float = 9.0               # points: title, row names
    font_note: float = 8.0               # points: key, texts in the panels
    font_tick: float = 7.0               # points: tick labels, notes at the foot
    raster_tick_frac: float = 0.80       # raster tick height, fraction of the electrode pitch
    raster_linewidth: float = 0.6        # points
    rate_linewidth: float = 0.9          # points
    spine_linewidth: float = 0.6         # points
    color_recording: str = '#333333'
    color_recording_fill: str = '#BDBDBD'
    color_window: str = '#0072B2'        # the simulation with the window's own set
    color_well: str = '#C44E00'          # the simulation with its well's set
    color_zoom: str = '#EBE6D6'          # the zoom's span
    color_note: str = '#595959'
    dash_well: Tuple[float, float] = (3.0, 1.2)     # on, off, in line widths
    rate_quantile: float = 0.999         # y axis of the rate row: see SPEC Block 24
    rate_quantile_factor: float = 1.5
    rate_ymin: float = 2.0
    time_ticks_s: Tuple[float, float, float] = (20.0, 2.0, 0.2)   # s, one per block
    image_format: str = 'png'


@dataclass(frozen=True)
class Config:
    ifr: IFRConfig = field(default_factory=IFRConfig)
    compare: CompareConfig = field(default_factory=CompareConfig)
    figure: FigureConfig = field(default_factory=FigureConfig)
    zoom: ZoomConfig = field(default_factory=ZoomConfig)
    page: PageConfig = field(default_factory=PageConfig)
