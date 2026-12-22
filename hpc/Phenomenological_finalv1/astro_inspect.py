#!/usr/bin/env python3
"""
astro_inspect.py -- a brief look at what the astrocytes do in the simulations
of a Full-mode campaign, from the astrocyte events saved with every run
(specs/SPEC.md Block 25; decision D-026, 2026-12-22).

Run (from the folder that holds this file):
    python3 astro_inspect.py <campaign folder> [--workers N] [--out DIR] [--no-plots]
    python3 smoke_test_astro_inspect.py
On davinci, as a job:
    qsub -q intel submit_astro_inspect.sh

An event (t, a) is an upward crossing of C_osc = 0.2 uM by the calcium of
astrocyte a at time t (spk_A_t, spk_A_i of the run's npz). For each run n,
with N_a(n) astrocytes, T(n) simulated seconds and t_0 = 2 s:
    K(n, a) = number of events of astrocyte a at times t >= t_0
    r(n)    = sum_a K(n, a) / (N_a(n) (T(n) - t_0))    event rate per astrocyte
    p(n)    = (1 / N_a(n)) sum_a 1[K(n, a) >= 1]       share with an event
    astro-silent: p(n) < 0.1        astro-active: p(n) >= 0.1
r(n), p(n), t_0 and the 0.1 are the range check's: they are computed by
hpc/range_check/range_analysis.py (astro_window_metrics, CFG), not here.

Runs of partial topologies are left out (campaign_inspect.scan_tree, decision
D-005). Calcium that stays above C_osc for the whole window (a plateau) gives
no event, so an astro-silent run is not necessarily a run at low calcium.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import zipfile
import zlib
from dataclasses import asdict, dataclass
from functools import partial
from multiprocessing import Pool
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "range_check"))
import campaign_inspect as ci  # noqa: E402  topology states (Block 14)
import range_analysis as ra  # noqa: E402  the range check's metrics (Block 6)

COLUMNS = ("task", "topo_idx", "iter_idx", "n_astro", "simtime_s", "n_events",
           "n_events_window", "astro_rate_win_hz", "astro_frac_active")
READ_ERRORS = (OSError, KeyError, TypeError, ValueError, EOFError,
               zipfile.BadZipFile, zlib.error)


@dataclass(frozen=True)
class AstroInspectConfig:
    """Window, class threshold and binning (D-026: the range check's rule)."""
    t_skip_s: float = ra.CFG["t_skip"]                          # window starts here [s]
    silent_frac_active: float = ra.CFG["silent_frac_active"]    # astro-silent below
    c_osc_um: float = 0.2             # event threshold [uM], for the text only
    quantiles: Tuple[float, ...] = (0.05, 0.25, 0.5, 0.75, 0.95)
    log_rate_lo: float = -4.5         # histogram of log10(r / (1/s)): range [decades]
    log_rate_hi: float = 0.5
    log_rate_bin: float = 0.1         # bin width [decades]
    frac_bins: int = 20               # histogram of p: equal bins on [0, 1]


# ===========================================================================
# Loading
# ===========================================================================
def list_jobs(campaign: Path, tree: Dict) -> List[Tuple[str, int, str]]:
    """(task, topo_idx, folder) of every topology whose runs are analysed."""
    return [(task, ti, str(Path(campaign) / task / f"topo_{ti:05d}"))
            for task, rec in tree.items() for ti, topo in rec["topos"].items()
            if topo["state"] in ci.KEPT_STATES and topo["n_json"] > 0]


def read_meta(folder: str) -> Tuple[int, float]:
    """(N_a, T in s) of a topology, from its topology_meta.json."""
    with open(Path(folder) / "topology_meta.json", "r", encoding="utf-8") as fh:
        meta = json.load(fh)
    if meta.get("mode") != "Full" or int(meta["Na"]) < 1:
        raise ValueError(f"mode {meta.get('mode')}, Na {meta.get('Na')}: no astrocytes")
    return int(meta["Na"]), float(meta["simtime_s"])


def read_events(npz: Path, n_astro: int, simtime_s: float) -> Tuple[np.ndarray, np.ndarray]:
    """Event times [s] and astrocyte indices of one run, checked."""
    with np.load(npz) as z:              # reads only the two arrays asked for
        t = np.asarray(z["spk_A_t"], dtype=np.float64)
        i = np.asarray(z["spk_A_i"], dtype=np.int64)
    if t.ndim != 1 or t.shape != i.shape:
        raise ValueError(f"spk_A_t {t.shape} and spk_A_i {i.shape} do not match")
    if t.size and not (i.min() >= 0 and i.max() < n_astro):
        raise ValueError(f"astrocyte index outside [0, {n_astro})")
    if t.size and not (t.min() >= 0.0 and t.max() <= simtime_s):
        raise ValueError(f"event time outside [0, {simtime_s:g}] s")
    return t, i


def read_topology(job: Tuple[str, int, str], t_skip_s: float = AstroInspectConfig.t_skip_s):
    """The runs of one topology: (rows in the order of COLUMNS, problems).

    A problem is (path, reason, number of runs left out because of it).
    """
    task, topo_idx, folder = job
    names = sorted(x[:-len(".json")] for x in os.listdir(folder)
                   if x.startswith("iter_") and x.endswith(".json"))
    try:
        n_astro, simtime_s = read_meta(folder)
        if not simtime_s > t_skip_s:
            raise ValueError(f"simulated time {simtime_s:g} s is not longer than {t_skip_s:g} s")
    except READ_ERRORS as exc:
        return [], [(folder, f"{type(exc).__name__}: {exc}", len(names))]
    rows, problems = [], []
    for name in names:
        npz = Path(folder) / f"{name}.npz"
        try:
            t, i = read_events(npz, n_astro, simtime_s)
        except READ_ERRORS as exc:
            problems.append((str(npz), f"{type(exc).__name__}: {exc}", 1))
            continue
        m = ra.astro_window_metrics(t, i, n_astro, simtime_s, {"t_skip": t_skip_s})
        rows.append((task, topo_idx, int(name[len("iter_"):]), n_astro, simtime_s, int(t.size),
                     m["n_astro_events_window"], m["astro_rate_win_hz"], m["astro_frac_active"]))
    return rows, problems


def build_table(jobs, workers: int = 1, cfg: AstroInspectConfig = AstroInspectConfig()):
    """One row per analysed run (COLUMNS + astro_silent), and the problems.

    The order of the rows does not depend on the number of processes.
    """
    read = partial(read_topology, t_skip_s=cfg.t_skip_s)
    rows, problems, start = [], [], time.time()
    step = max(1, len(jobs) // 10)

    def collect(results):
        for done, (r, p) in enumerate(results, 1):
            rows.extend(r)
            problems.extend(p)
            if done % step == 0 or done == len(jobs):
                print(f"[read] {done} of {len(jobs)} topologies, {len(rows)} runs, "
                      f"{time.time() - start:.0f} s", flush=True)

    if workers > 1:
        with Pool(workers) as pool:
            collect(pool.imap_unordered(read, jobs, chunksize=4))
    else:
        collect(map(read, jobs))
    table = pd.DataFrame(rows, columns=list(COLUMNS))
    table = table.sort_values(["task", "topo_idx", "iter_idx"], ignore_index=True)
    table["astro_silent"] = table["astro_frac_active"] < cfg.silent_frac_active
    return table, sorted(problems)


# ===========================================================================
# Analysis
# ===========================================================================
def _quantiles(x: np.ndarray, ps) -> Dict[str, float]:
    if x.size == 0:
        return {}
    return {f"{p:g}": float(v) for p, v in zip(ps, np.quantile(x, ps))}


def summarize(table: pd.DataFrame, tree: Dict, problems, cfg: AstroInspectConfig) -> Dict:
    """Every number of the report and of the figure (SPEC Block 25, "Statistics")."""
    states = {s: 0 for s in ("complete", "partial", "unstarted", "unknown")}
    runs_partial = 0
    for rec in tree.values():
        for topo in rec["topos"].values():
            states[topo["state"]] += 1
            runs_partial += topo["n_json"] if topo["state"] == "partial" else 0

    r = table["astro_rate_win_hz"].to_numpy(dtype=np.float64)
    p = table["astro_frac_active"].to_numpy(dtype=np.float64)
    silent = table["astro_silent"].to_numpy(dtype=bool)
    n = int(r.size)
    count = {"astro_silent": int(silent.sum()), "no_event": int(np.sum(p == 0)),
             "astro_active": int(np.sum(~silent))}

    n_bins = int(round((cfg.log_rate_hi - cfg.log_rate_lo) / cfg.log_rate_bin))
    edges = np.linspace(cfg.log_rate_lo, cfg.log_rate_hi, n_bins + 1)
    log_r = np.full(n, np.nan)
    log_r[r > 0] = np.log10(r[r > 0])
    p_edges = np.linspace(0.0, 1.0, cfg.frac_bins + 1)
    return {
        "thresholds": asdict(cfg),
        "topologies": states,
        "runs_analysed": n,
        "runs_in_partial_topologies": runs_partial,
        "runs_unreadable": int(sum(x[2] for x in problems)),
        "problems": [list(x) for x in problems[:20]],
        "n_astro": sorted({int(x) for x in table["n_astro"].unique()}),
        "simtime_s": sorted({float(x) for x in table["simtime_s"].unique()}),
        "classes": {k: {"n": v, "share": (v / n) if n else None} for k, v in count.items()},
        "quantiles": {
            name: {"astro_rate_win_hz": _quantiles(r[sel], cfg.quantiles),
                   "astro_frac_active": _quantiles(p[sel], cfg.quantiles)}
            for name, sel in (("all", np.ones(n, dtype=bool)), ("astro_active", ~silent))},
        "histograms": {
            "log10_rate": {
                "edges": edges.tolist(),
                "astro_silent": np.histogram(log_r[silent & (r > 0)], bins=edges)[0].tolist(),
                "astro_active": np.histogram(log_r[~silent & (r > 0)], bins=edges)[0].tolist(),
                "n_zero_rate": int(np.sum(r == 0)),
                "n_outside": int(np.sum((log_r < edges[0]) | (log_r > edges[-1])))},
            "frac_active": {
                "edges": p_edges.tolist(),
                "astro_silent": np.histogram(p[silent], bins=p_edges)[0].tolist(),
                "astro_active": np.histogram(p[~silent], bins=p_edges)[0].tolist()}},
    }


def format_report(s: Dict) -> str:
    """The report as text (the numbers of the JSON; rates per minute)."""
    th = s["thresholds"]
    values = lambda x: ", ".join(f"{v:g}" for v in x)  # noqa: E731
    out = [
        f"Astrocyte events of {s.get('inputs', {}).get('campaign', '?')}",
        f"event      : calcium of one astrocyte crossing {th['c_osc_um']:g} uM upwards",
        f"window     : {th['t_skip_s']:g} s to the end of the run ({values(s['simtime_s'])} s); "
        f"{values(s['n_astro'])} astrocytes per run",
        "topologies : " + ", ".join(f"{k} {v}" for k, v in s["topologies"].items()),
        f"runs       : {s['runs_analysed']} analysed; {s['runs_in_partial_topologies']} of partial "
        f"topologies left out; {s['runs_unreadable']} unreadable",
    ]
    for path, reason, n_runs in s["problems"][:5]:
        out.append(f"  WARNING left out ({n_runs} run(s)): {path}: {reason}")
    note = {"astro_silent": f"fewer than {100 * th['silent_frac_active']:g} % of the astrocytes "
                            f"have an event",
            "no_event": "part of the astro-silent runs",
            "astro_active": ""}
    label = {"astro_silent": "astro-silent", "no_event": "  no event at all",
             "astro_active": "astro-active"}
    out.append("")
    for key in ("astro_silent", "no_event", "astro_active"):
        c = s["classes"][key]
        out.append(f"{label[key]:<18}{c['n']:>9}  {100 * c['share']:6.2f} %   {note[key]}".rstrip())
    ps = [f"{q:g}" for q in th["quantiles"]]
    out += ["", f"{'quantiles over the runs':<46}" + "".join(f"{100 * float(q):>9g}%" for q in ps)]
    for name, title in (("all", "all runs"), ("astro_active", "astro-active runs")):
        q = s["quantiles"][name]
        if not q["astro_rate_win_hz"]:
            out.append(f"{title}: none")
            continue
        out.append(f"{title + ': astrocytes with an event [%]':<46}"
                   + "".join(f"{100 * q['astro_frac_active'][x]:>10.1f}" for x in ps))
        out.append(f"{title + ': events per astrocyte per min':<46}"
                   + "".join(f"{60 * q['astro_rate_win_hz'][x]:>10.3g}" for x in ps))
    out += ["", f"Astro-silent does not mean low calcium: calcium that stays above {th['c_osc_um']:g} uM "
                "for the whole", "window (a plateau) gives no event. The calcium itself and the "
                "gliotransmitter releases", "(upward crossings of C_Theta) are not saved with the runs."]
    return "\n".join(out)


# ===========================================================================
# Entry point: loading -> analysis -> report, table and figure
# ===========================================================================
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("campaign", help="campaign folder (holds sweep_*)")
    ap.add_argument("--workers", type=int, default=1, help="reading processes (default 1)")
    ap.add_argument("--out", default=None,
                    help="output folder (default <campaign>/astro_inspect_<UTC>)")
    ap.add_argument("--no-plots", action="store_true", help="write no figure")
    args = ap.parse_args(argv)

    campaign = Path(args.campaign).resolve()
    if not campaign.is_dir():
        print(f"ERROR: campaign folder not found: {campaign}", file=sys.stderr)
        return 2
    tree = ci.scan_tree(campaign)
    jobs = list_jobs(campaign, tree)
    if not jobs:
        print(f"ERROR: no topology with all its runs finished under {campaign}/sweep_*", file=sys.stderr)
        return 2
    print(f"[scan] {len(tree)} tasks, {len(jobs)} topologies to read, {args.workers} process(es)",
          flush=True)

    cfg = AstroInspectConfig()
    table, problems = build_table(jobs, args.workers, cfg)
    if table.empty:
        print(f"ERROR: no run to analyse; first problem: {problems[0][0]}: {problems[0][1]}",
              file=sys.stderr)
        return 2
    summary = summarize(table, tree, problems, cfg)
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    summary["inputs"] = {"campaign": str(campaign), "generated_utc": stamp}
    report = format_report(summary)

    out = Path(args.out) if args.out else campaign / f"astro_inspect_{stamp}"
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "astro_runs.csv.gz", index=False)
    with open(out / "astro_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1)
    with open(out / "astro_report.txt", "w", encoding="utf-8") as fh:
        fh.write(report + "\n")
    print("\n" + report + "\n")
    if not args.no_plots:
        import astro_inspect_plots as plots
        print(f"[figure] {plots.write_figure(summary, out)}")
    print(f"[astro] wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
