"""The two zooms of a page (SPEC Block 24, D-024). Analysis only.

Chosen on the recorded window's plain pooled rate (ifr.ifr's rate_hz), then
used on the three rasters. Pure ASCII, LF line endings.
"""
from __future__ import annotations

import numpy as np

from config import ZoomConfig
from containers import Zooms


def _snap(x: float, step: float, lo: float, hi: float) -> float:
    """x rounded to the grid of `step`, then limited to [lo, hi]."""
    return float(min(max(round(x / step) * step, lo), hi))


def choose_zooms(rate_hz: np.ndarray, bin_s: float, duration_s: float, cfg: ZoomConfig) -> Zooms:
    """Zoom 1: [a0, a0 + L1) with a0 = cfg.long_start_s when the highest rate in
    it is at least cfg.min_peak_frac of the window's; otherwise L1 seconds
    centred on the window's highest bin (the first, on a tie). Zoom 2: L2
    seconds centred on the highest bin of zoom 1. Starts on the grids
    cfg.round_long_s and cfg.round_short_s, limited to the window and to zoom 1.

    rate_hz (K,) >= 0, bin_s and duration_s in s with K bin_s = duration_s;
    L1 = min(cfg.long_s, duration_s), L2 = min(cfg.short_s, L1).
    """
    r = np.asarray(rate_hz, dtype=np.float64)
    T = float(duration_s)
    if r.ndim != 1 or r.size == 0 or not np.all(np.isfinite(r)):
        raise ValueError('rate_hz must be a finite, non-empty 1-D array')
    if abs(r.size * bin_s - T) > 1e-6 * T:
        raise ValueError('%d bins of %r s do not make %r s' % (r.size, bin_s, T))
    tc = (np.arange(r.size) + 0.5) * bin_s
    L1 = min(cfg.long_s, T)
    L2 = min(cfg.short_s, L1)
    a = min(cfg.long_start_s, T - L1)
    inside = (tc >= a) & (tc < a + L1)
    moved = bool(r[inside].max() < cfg.min_peak_frac * r.max())
    if moved:
        a = _snap(tc[int(np.argmax(r))] - L1 / 2.0, cfg.round_long_s, 0.0, T - L1)
        inside = (tc >= a) & (tc < a + L1)
    t2 = tc[inside][int(np.argmax(r[inside]))]
    b = _snap(t2 - L2 / 2.0, cfg.round_short_s, a, a + L1 - L2)
    return Zooms(long=(a, a + L1), short=(b, b + L2), moved=moved)
