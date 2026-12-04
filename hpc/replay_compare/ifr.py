"""Instantaneous firing rate of a spike window (SPEC Block 16). Analysis only:
no file access, no plotting, no global state."""
from __future__ import annotations

from typing import Dict, Sequence

import numpy as np

from config import IFRConfig
from containers import IFRResult, SpikeWindow


def spike_counts(t: np.ndarray, duration_s: float, bin_s: float) -> np.ndarray:
    """Pooled spike count per bin.

    t           (M,) spike times in s from the window start (any float dtype).
    duration_s  T > 0, s.
    bin_s       Delta > 0, s; K = round(T / Delta) must satisfy
                |K * Delta - T| <= 1e-9 * T, else ValueError.
    Returns C, shape (K,), int64: C[k] = number of spikes with
    k * Delta <= t < (k + 1) * Delta, for k = 0 .. K-1. Spikes with t < 0 or
    t >= T, and non-finite t, raise ValueError (a window file must not
    contain them).
    """
    raise NotImplementedError


def ifr(window: SpikeWindow, cfg: IFRConfig) -> IFRResult:
    """R[k] = max(S[k], 0) / n_channels and rate_hz[k] = R[k] / bin_s, with
    S = scipy.ndimage.gaussian_filter1d(C as float64, sigma=cfg.sigma_bins,
    mode=cfg.mode, truncate=cfg.truncate) and C = spike_counts(window.t,
    window.duration_s, cfg.bin_s). All channels of the window are pooled.
    window.n_channels must be >= 1, else ValueError."""
    raise NotImplementedError


def ifr_stats(rate_hz: np.ndarray, bin_s: float, t_skip_s: float = 0.0,
              quantiles: Sequence[float] = (0.05, 0.50, 0.95)) -> Dict[str, float]:
    """Summaries of a rate trace over time.

    Bins k with (k + 1) * bin_s <= t_skip_s are left out (none for
    t_skip_s = 0). Returns {'mean_hz', 'q05_hz', 'q50_hz', 'q95_hz',
    'max_hz'}: the mean, the three quantiles (numpy.quantile, method
    'linear', keys named from the quantile as q%02d) and the maximum of
    rate_hz over the kept bins. No kept bin: ValueError.
    """
    raise NotImplementedError
