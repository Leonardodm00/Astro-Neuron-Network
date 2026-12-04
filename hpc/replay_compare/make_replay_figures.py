#!/usr/bin/env python3
"""
make_replay_figures.py -- rasters and instantaneous firing rate of the
replayed simulations beside the recordings (SPEC Blocks 16 and 17; the SBI
handoff of 2026-12-04, section 1.4).

Entry point only: it wires config -> loading -> ifr -> plotting and computes
nothing itself.

    python make_replay_figures.py --campaign DIR --out DIR [--mea DIR] [--recordings DIR]

    --campaign    the replay campaign folder (holds replay_index.csv,
                  written by replay_sets.py verify)
    --mea         the virtual-MEA output of that campaign: the folder that
                  holds sweep_replay_task*/topo_*/mea_iter_*.npz
                  (launch_mea_array.sh writes <out-root>/<campaign name>/)
    --recordings  the recorded windows (recorded_windows_index.csv and its
                  npz files, SPEC Block 16); without it the recording rows
                  of the figures are empty and say so
    --out         where the figures and replay_ifr_stats.csv are written

Output:
    figA_<set_id>_full.<fmt>, figA_<set_id>_zoom.<fmt>   one pair per set_id
    figB_<condition>.<fmt>                               one per condition
    replay_ifr_stats.csv                                 the table behind Figure B
The last line printed starts with "[figures] wrote"; a run that does not
print it did not finish.

Pure ASCII, LF line endings (hpc-python-compat).
"""
from __future__ import annotations

import argparse
import dataclasses
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd                                   # noqa: E402

import ifr as ifr_mod                                 # noqa: E402
import loading                                        # noqa: E402
import plotting                                       # noqa: E402
from config import Config                             # noqa: E402
from containers import IFRResult, RecordedWindow, SimRun, SpikeWindow   # noqa: E402

STATS_NAME = 'replay_ifr_stats.csv'


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description='Figures A and B of the replay comparison.')
    p.add_argument('--campaign', required=True, help='replay campaign folder (holds replay_index.csv)')
    p.add_argument('--out', required=True, help='output folder')
    p.add_argument('--mea', default=None, help='virtual-MEA output folder of the campaign')
    p.add_argument('--recordings', default=None, help='recorded-windows folder')
    p.add_argument('--only', nargs='*', default=None, metavar='SET_ID',
                   help='restrict Figure A to these set_ids')
    p.add_argument('--zoom_start', type=float, default=None, help='s, start of the zoomed copy')
    p.add_argument('--zoom_len', type=float, default=None, help='s, length of the zoomed copy')
    p.add_argument('--t_skip', type=float, default=None,
                   help='s, leading span left out of the statistics of Figure B')
    p.add_argument('--no_fig_a', action='store_true')
    p.add_argument('--no_fig_b', action='store_true')
    return p


def make_config(args: argparse.Namespace) -> Config:
    cfg = Config()
    over = {}
    if args.zoom_start is not None:
        over['zoom_start_s'] = float(args.zoom_start)
    if args.zoom_len is not None:
        over['zoom_len_s'] = float(args.zoom_len)
    if args.t_skip is not None:
        over['t_skip_s'] = float(args.t_skip)
    if over:
        cfg = dataclasses.replace(cfg, compare=dataclasses.replace(cfg.compare, **over))
    return cfg


def _maybe_ifr(win: Optional[SpikeWindow], cfg: Config) -> Optional[IFRResult]:
    return None if win is None else ifr_mod.ifr(win, cfg.ifr)


def _stats_row(condition: str, well: int, source: str, unit: str, reliability: str,
               res: IFRResult, cfg: Config) -> Dict:
    st = ifr_mod.ifr_stats(res.rate_hz, res.bin_s, cfg.compare.t_skip_s, cfg.compare.quantiles)
    row = {'condition': condition, 'well': int(well), 'source': source, 'unit': unit,
           'reliability': reliability}
    row.update(st)
    return row


def _warn_window(win: SpikeWindow, what: str, cfg: Config, seen: set) -> None:
    """One line per distinct departure from the configured window."""
    key = (what, win.n_channels, float(win.duration_s))
    if key in seen:
        return
    if win.n_channels != cfg.compare.n_electrodes or abs(win.duration_s - cfg.compare.duration_s) > 1e-9:
        seen.add(key)
        print('[figures] NOTE: %s windows have %d channels and %.6g s (configured: %d and %.6g s)'
              % (what, win.n_channels, win.duration_s, cfg.compare.n_electrodes,
                 cfg.compare.duration_s))


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    cfg = make_config(args)
    fmt = cfg.figure.image_format
    os.makedirs(args.out, exist_ok=True)

    index = loading.read_replay_index(args.campaign)
    ok = index[index['status'] == 'ok']
    n_not_ok = int(len(index) - len(ok))
    print('[figures] replay index: %d rows, %d ok, %d not ok' % (len(index), len(ok), n_not_ok))
    if args.mea is None:
        print('[figures] NOTE: no --mea folder: the electrode rows of Figure A and the '
              'simulated side of Figure B are empty')

    rec_index = None
    rec_lookup: Dict[Tuple[int, int, int], int] = {}
    if args.recordings is not None:
        rec_index = loading.read_recorded_index(args.recordings)
        rec_lookup = {(int(r.well), int(r.subregion), int(r.window_idx)): i
                      for i, r in enumerate(rec_index.itertuples(index=False))}
        print('[figures] recorded windows: %d' % len(rec_index))
    else:
        print('[figures] NOTE: no --recordings folder: the recording rows are empty')

    seen_notes: set = set()
    stats_rows: List[Dict] = []
    n_fig_a = 0
    skipped: List[str] = []
    reliability_of_well: Dict[int, str] = {}
    condition_of_well: Dict[int, str] = {}

    set_ids = list(dict.fromkeys(index['set_id'].tolist()))
    for set_id in set_ids:
        rows = ok[ok['set_id'] == set_id].sort_values('iter_idx')
        all_rows = index[index['set_id'] == set_id]
        well = int(all_rows['well'].iloc[0])
        reliability_of_well.setdefault(well, str(all_rows['reliability'].iloc[0]))
        condition_of_well.setdefault(well, str(all_rows['condition'].iloc[0]))
        if len(rows) == 0:
            skipped.append('%s (no run with status ok)' % set_id)
            continue
        sims: List[SimRun] = [loading.load_sim_run(r._asdict(), args.campaign, args.mea)
                              for r in rows.itertuples(index=False)]
        sim_ifrs: List[Optional[IFRResult]] = [_maybe_ifr(s.electrodes, cfg) for s in sims]
        for s, res in zip(sims, sim_ifrs):
            if res is None:
                continue
            _warn_window(s.electrodes, 'virtual MEA', cfg, seen_notes)
            stats_rows.append(_stats_row(s.condition, s.well, s.kind,
                                         '%s/iter_%05d' % (s.sweep_dir, s.iter_idx),
                                         s.reliability, res, cfg))

        if args.no_fig_a or (args.only is not None and set_id not in args.only):
            continue
        main_run, main_ifr = sims[0], sim_ifrs[0]
        others = [r for r in sim_ifrs[1:] if r is not None]
        rec: Optional[RecordedWindow] = None
        rec_ifr: Optional[IFRResult] = None
        key = (main_run.well, main_run.source_subregion, main_run.source_window_idx)
        if rec_index is not None:
            if key in rec_lookup:
                rec = loading.load_recorded_window(rec_index.iloc[rec_lookup[key]].to_dict(),
                                                   args.recordings)
                rec_ifr = ifr_mod.ifr(rec.spikes, cfg.ifr)
            else:
                print('[figures] NOTE: %s: no recorded window for well %d, subregion %d, '
                      'window %d' % ((set_id,) + key))
        title = ('%s | well %d, %s, kind %s | source subregion %d, window %d | %s, run seed %d'
                 % (set_id, main_run.well, main_run.condition, main_run.kind,
                    main_run.source_subregion, main_run.source_window_idx,
                    main_run.sweep_dir, main_run.seed_run))
        if main_run.reliability and main_run.reliability != 'nan':
            title += '\n' + main_run.reliability
        t_full = float(main_run.neurons.duration_s)
        z0 = min(max(cfg.compare.zoom_start_s, 0.0), max(t_full - cfg.compare.zoom_len_s, 0.0))
        spans = (('full', 0.0, t_full), ('zoom', z0, min(z0 + cfg.compare.zoom_len_s, t_full)))
        for name, t_lo, t_hi in spans:
            fig = plotting.figure_a(rec, rec_ifr, main_run, main_ifr, others, cfg.figure,
                                    t_lo, t_hi, title)
            plotting.save_figure(fig, os.path.join(args.out, 'figA_%s_%s.%s' % (set_id, name, fmt)),
                                 cfg.figure)
            n_fig_a += 1

    # Recorded side of Figure B: every recorded window of the wells in the index.
    if rec_index is not None:
        wells = set(int(w) for w in index['well'].unique())
        for r in rec_index.itertuples(index=False):
            if int(r.well) not in wells:
                continue
            win = loading.load_recorded_window(r._asdict(), args.recordings)
            _warn_window(win.spikes, 'recorded', cfg, seen_notes)
            res = ifr_mod.ifr(win.spikes, cfg.ifr)
            stats_rows.append(_stats_row(str(r.condition), int(r.well), 'recording',
                                         'sub%d_win%d' % (int(r.subregion), int(r.window_idx)),
                                         reliability_of_well.get(int(r.well), ''), res, cfg))
            if str(r.condition) != condition_of_well.get(int(r.well), str(r.condition)):
                raise ValueError('well %d is %r in the recorded index and %r in the replay index'
                                 % (int(r.well), str(r.condition), condition_of_well[int(r.well)]))

    stats = pd.DataFrame(stats_rows, columns=list(plotting.STATS_COLUMNS))
    stats_path = os.path.join(args.out, STATS_NAME)
    stats.to_csv(stats_path, index=False)

    n_fig_b = 0
    if not args.no_fig_b and len(stats):
        for condition in sorted(stats['condition'].unique()):
            fig = plotting.figure_b(stats, condition, cfg.figure)
            plotting.save_figure(fig, os.path.join(args.out, 'figB_%s.%s' % (condition, fmt)),
                                 cfg.figure)
            n_fig_b += 1

    for s in skipped:
        print('[figures] skipped: %s' % s)
    print('[figures] wrote %d Figure A files, %d Figure B files and %s with %d rows in %s'
          % (n_fig_a, n_fig_b, STATS_NAME, len(stats), os.path.abspath(args.out)))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
