#!/usr/bin/env python3
"""
astro_inspect_plots.py -- the figure of astro_inspect.py (specs/SPEC.md
Block 25). It draws the counts that astro_inspect.summarize() returns and
computes nothing scientific.

    write_figure(summary, out_dir) -> path of fig_astro_activity.png
        left   runs by the share of their astrocytes with an event, p(n)
        right  runs by their event rate per astrocyte, r(n), over the runs
               with at least one event; both split by class
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

CLASSES = (("astro_silent", "astro-silent", "#a9b1bf"),
           ("astro_active", "astro-active", "#1b6b33"))
RC = {"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 8,
      "ytick.labelsize": 8, "legend.fontsize": 8, "axes.spines.top": False,
      "axes.spines.right": False, "axes.titlelocation": "left"}
RATE_TICKS_PER_MIN = (0.01, 0.1, 1.0, 10.0, 100.0)


def _stacked(ax, edges, hist, n_runs):
    """Stacked bars by class, as a percentage of the analysed runs."""
    edges = np.asarray(edges, dtype=float)
    base = np.zeros(len(edges) - 1)
    for key, label, colour in CLASSES:
        h = 100.0 * np.asarray(hist[key], dtype=float) / n_runs
        ax.bar(edges[:-1], h, width=np.diff(edges), bottom=base, align="edge",
               color=colour, edgecolor="#404040", linewidth=0.4, label=label)
        base += h
    ax.set_ylim(0, 1.08 * max(base.max(), 1e-9))
    return base


def write_figure(summary: Dict, out_dir) -> Path:
    n = max(summary["runs_analysed"], 1)
    th, cls = summary["thresholds"], summary["classes"]
    hp, hr = summary["histograms"]["frac_active"], summary["histograms"]["log10_rate"]
    with plt.rc_context(RC):
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.9))

        _stacked(a1, 100.0 * np.asarray(hp["edges"]), hp, n)
        limit = 100.0 * th["silent_frac_active"]
        a1.axvline(limit, color="k", ls="--", lw=0.9, label="class limit, %g %%" % limit)
        a1.set_xlim(-2, 102)
        a1.set_xlabel("astrocytes with an event [%]")
        a1.set_ylabel("runs [%]")
        a1.set_title("%.1f %% of %d runs are astro-silent" % (100.0 * cls["astro_silent"]["share"], n))
        a1.legend(frameon=False, loc="upper center")

        base = _stacked(a2, hr["edges"], hr, n)
        used = np.flatnonzero(base)
        if used.size:
            a2.set_xlim(hr["edges"][used[0]] - 0.15, hr["edges"][used[-1] + 1] + 0.15)
        else:
            a2.text(0.5, 0.5, "no run with an event", transform=a2.transAxes, ha="center")
        lo, hi = a2.get_xlim()
        ticks = [x for x in RATE_TICKS_PER_MIN if lo <= np.log10(x / 60.0) <= hi]
        a2.set_xticks([np.log10(x / 60.0) for x in ticks])
        a2.set_xticklabels(["%g" % x for x in ticks])
        a2.set_xlabel("events per astrocyte per min")
        a2.set_ylabel("runs [%]")
        a2.set_title("%.1f %% of the runs have no event (not drawn)" % (100.0 * cls["no_event"]["share"]))
        fig.tight_layout(w_pad=2.0)
        path = Path(out_dir) / "fig_astro_activity.png"
        fig.savefig(path, dpi=200)
        plt.close(fig)
    return path
