"""Instantaneous firing rate of a spike window (SPEC Block 16). Analysis only:
no file access, no plotting, no global state.

Definition (SPEC Block 16, the handoff of 2026-12-04, section 1.4): pooled
spike counts in bins of width Delta, smoothed with a discrete Gaussian
(scipy.ndimage.gaussian_filter1d), clipped at 0 and divided by the number
of channels n_e; rate_hz = R / Delta in Hz per channel.
normalised_ifr (amendment 2, SPEC Block 24) divides each channel's smoothed
count by its own mean before the channels are averaged.

Pure ASCII, LF line endings (hpc-python-compat).
"""
from __future__ import annotations

from typing import Dict, Sequence

import numpy as np
from scipy.ndimage import gaussian_filter1d

from config import IFRConfig
from containers import IFRResult, NormalisedIFR, SpikeWindow

# |K * Delta - T| <= WHOLE_BIN_RTOL * T: T is a whole number of bins (SPEC
# Block 16). The same relative tolerance identifies a bin end with t_skip_s
# in ifr_stats (see there).
WHOLE_BIN_RTOL = 1e-9


def _positive_finite(x: float, name: str) -> float:
    x = float(x)
    if not np.isfinite(x) or x <= 0.0:
        raise ValueError('%s must be finite and > 0, got %r' % (name, x))
    return x


def _n_bins(duration_s: float, bin_s: float) -> int:
    """K = round(T / Delta), with |K * Delta - T| <= 1e-9 * T, else ValueError."""
    T = _positive_finite(duration_s, 'duration_s')
    d = _positive_finite(bin_s, 'bin_s')
    K = int(round(T / d))
    if K < 1 or abs(K * d - T) > WHOLE_BIN_RTOL * T:
        raise ValueError('duration_s = %r s is not a whole number of bins of %r s '
                         '(T / Delta = %r)' % (T, d, T / d))
    return K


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

    Bins: numpy.histogram with K uniform bins on [0, T] (edges k * T / K,
    equal to k * Delta within the 1e-9 tolerance above). Its bins are
    left-closed and its last bin is closed at T; t = T is refused here, so
    every counted bin is [k Delta, (k + 1) Delta).
    """
    K = _n_bins(duration_s, bin_s)
    T = float(duration_s)
    t = np.asarray(t, dtype=np.float64)          # float32 -> float64 is exact
    if t.ndim != 1:
        raise ValueError('t must be 1-D, got shape %r' % (t.shape,))
    if t.size:
        if not np.all(np.isfinite(t)):
            raise ValueError('spike times contain %d non-finite values'
                             % int(np.count_nonzero(~np.isfinite(t))))
        if np.any(t < 0.0) or np.any(t >= T):
            raise ValueError('spike times outside [0, %r): min %r, max %r'
                             % (T, float(t.min()), float(t.max())))
    counts, _edges = np.histogram(t, bins=K, range=(0.0, T))
    counts = counts.astype(np.int64)
    if int(counts.sum()) != t.size:              # every spike lies in [0, T)
        raise ValueError('internal: %d spikes binned out of %d'
                         % (int(counts.sum()), t.size))
    return counts


def ifr(window: SpikeWindow, cfg: IFRConfig) -> IFRResult:
    """R[k] = max(S[k], 0) / n_channels and rate_hz[k] = R[k] / bin_s, with
    S = scipy.ndimage.gaussian_filter1d(C as float64, sigma=cfg.sigma_bins,
    mode=cfg.mode, truncate=cfg.truncate) and C = spike_counts(window.t,
    window.duration_s, cfg.bin_s). All channels of the window are pooled.
    window.n_channels must be >= 1, else ValueError."""
    n_e = int(window.n_channels)
    if n_e != window.n_channels or n_e < 1:
        raise ValueError('window.n_channels must be an integer >= 1, got %r'
                         % (window.n_channels,))
    if np.shape(window.ch) != np.shape(window.t):
        raise ValueError('window.t and window.ch differ in shape: %r vs %r'
                         % (np.shape(window.t), np.shape(window.ch)))
    _positive_finite(cfg.sigma_bins, 'cfg.sigma_bins')
    bin_s = float(cfg.bin_s)
    C = spike_counts(window.t, window.duration_s, bin_s)
    K = C.size
    R = smooth_counts(C, cfg) / float(n_e)
    rate_hz = R / bin_s
    t_centers = (np.arange(K, dtype=np.float64) + 0.5) * bin_s
    return IFRResult(t_centers=t_centers, R=R, rate_hz=rate_hz, bin_s=bin_s,
                     n_channels=n_e)


def smooth_counts(counts: np.ndarray, cfg: IFRConfig) -> np.ndarray:
    """max(gaussian_filter1d(counts), 0) along the last axis: the smoothing of
    ifr(), one row per channel. counts (..., K); returns float64, same shape."""
    sigma = _positive_finite(cfg.sigma_bins, 'cfg.sigma_bins')
    S = gaussian_filter1d(np.asarray(counts, dtype=np.float64), sigma=sigma, axis=-1,
                          mode=cfg.mode, truncate=float(cfg.truncate))
    return np.maximum(S, 0.0)


def pool_normalised(counts: np.ndarray, smoothed: np.ndarray):
    """(x (K,), n_fired): x[k] = (1 / n_F) sum over the channels e with
    m_e > 0 of smoothed[e, k] / m_e, m_e = mean over k of counts[e, k]
    (SPEC Block 16, amendment 2). counts, smoothed: (n_e, K). ValueError when
    no channel fired."""
    # Custom: four lines; no library has this pooling. Checked: Sbi-extractor's
    # sim_observable.build_normalised_ifr (its reference, compared in the tests).
    counts = np.asarray(counts, dtype=np.float64)
    m = counts.mean(axis=1)
    fired = m > 0.0
    if not np.any(fired):
        raise ValueError('no channel fired: the normalised rate is undefined')
    x = np.mean(np.asarray(smoothed, dtype=np.float64)[fired] / m[fired, None], axis=0)
    return x, int(np.count_nonzero(fired))


def normalised_ifr(window: SpikeWindow, cfg: IFRConfig) -> NormalisedIFR:
    """The normalised pooled rate of a window (SPEC Block 16, amendment 2):
    counts per bin and channel, smoothed as in ifr(), pooled by
    pool_normalised(). ValueError when no channel fired."""
    n_e = int(window.n_channels)
    if n_e != window.n_channels or n_e < 1:
        raise ValueError('window.n_channels must be an integer >= 1, got %r'
                         % (window.n_channels,))
    t, ch = np.asarray(window.t), np.asarray(window.ch)
    if t.shape != ch.shape:
        raise ValueError('window.t and window.ch differ in shape: %r vs %r' % (t.shape, ch.shape))
    if ch.size and (ch.min() < 0 or ch.max() >= n_e):
        raise ValueError('window.ch outside [0, %d)' % n_e)
    bin_s = float(cfg.bin_s)
    counts = np.stack([spike_counts(t[ch == e], window.duration_s, bin_s) for e in range(n_e)])
    x, n_fired = pool_normalised(counts, smooth_counts(counts, cfg))
    t_centers = (np.arange(x.size, dtype=np.float64) + 0.5) * bin_s
    return NormalisedIFR(t_centers=t_centers, x=x, n_fired=n_fired, bin_s=bin_s)


def ifr_stats(rate_hz: np.ndarray, bin_s: float, t_skip_s: float = 0.0,
              quantiles: Sequence[float] = (0.05, 0.50, 0.95)) -> Dict[str, float]:
    """Summaries of a rate trace over time.

    Bins k with (k + 1) * bin_s <= t_skip_s are left out (none for
    t_skip_s = 0). Returns {'mean_hz', 'q05_hz', 'q50_hz', 'q95_hz',
    'max_hz'}: the mean, the three quantiles (numpy.quantile, method
    'linear', keys named from the quantile as q%02d) and the maximum of
    rate_hz over the kept bins. No kept bin: ValueError.

    A bin end (k + 1) * bin_s within 1e-9 * t_skip_s of t_skip_s counts as
    "at" t_skip_s (left out), so that a t_skip_s on a bin edge, e.g. 0.35 s
    with bin_s 0.01 s where 35 * 0.01 = 0.35000000000000003 in float64,
    removes exactly the bins that end at or before it.
    """
    r = np.asarray(rate_hz, dtype=np.float64)
    if r.ndim != 1:
        raise ValueError('rate_hz must be 1-D, got shape %r' % (r.shape,))
    if r.size and not np.all(np.isfinite(r)):
        raise ValueError('rate_hz contains %d non-finite values'
                         % int(np.count_nonzero(~np.isfinite(r))))
    d = _positive_finite(bin_s, 'bin_s')
    t_skip = float(t_skip_s)
    if not np.isfinite(t_skip) or t_skip < 0.0:
        raise ValueError('t_skip_s must be finite and >= 0, got %r' % (t_skip_s,))
    ends = (np.arange(r.size, dtype=np.float64) + 1.0) * d
    skipped = (ends <= t_skip) | (np.abs(ends - t_skip) <= WHOLE_BIN_RTOL * t_skip)
    kept = r[~skipped]
    if kept.size == 0:
        raise ValueError('no bin ends after t_skip_s = %r s (%d bins of %r s)'
                         % (t_skip, r.size, d))
    qs = [float(q) for q in quantiles]
    keys = ['q%02d_hz' % int(round(100.0 * q)) for q in qs]
    if len(set(keys)) != len(keys):
        raise ValueError('quantiles %r give duplicate keys %r' % (qs, keys))
    values = np.quantile(kept, qs, method='linear')
    out: Dict[str, float] = {'mean_hz': float(np.mean(kept))}
    for key, v in zip(keys, values):
        out[key] = float(v)
    out['max_hz'] = float(np.max(kept))
    return out
