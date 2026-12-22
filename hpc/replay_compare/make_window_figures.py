#!/usr/bin/env python3
"""make_window_figures.py -- one page per recorded window, beside its two
simulations (SPEC Block 24, D-023).

Entry point only: it pairs each recorded window with the run of its own
parameter set and the run of its well's, and wires loading -> ifr, zoom ->
page_plotting.

    python3 make_window_figures.py --campaign DIR --recordings DIR --dataset JSON --out DIR
                                   [--mea DIR] [--workers N] [--only TEXT ...]

    --campaign    a campaign of launch_window_replays.sh (replay_index.csv)
    --mea         its virtual-MEA folder (default <campaign>/mea)
    --recordings  the folder export_region_windows.py wrote
    --dataset     datasets/<name>.json (the label of the titles)
    --only        only the pages whose path holds one of these texts, e.g.
                  plate2013/w05; their table is window_pages_only.csv

Output: <out>/<plate>/w<ww>_<name>_region<s>_window<j>.png and window_pages.csv
(the two sets and runs of each page, the rates, the zooms).
A simulation that is absent, failed or unusable is said so in its rows, with
the whole reason in the output; a window whose recorded file cannot be read, or
whose page cannot be written, has no page (an earlier one is removed) and one
line "[pages] no page for <file>: <reason>". The others are drawn all the same.
Last line: "[pages] wrote <n> page(s) of <m> window(s); <q> with a missing
simulation; table <path>". Exit 0; 1 when q > 0, or a page or the table is
missing; 2 for a refused start (--only that names no page among them); 3 when
no page was drawn.
Pure ASCII, LF line endings.
"""
from __future__ import annotations

import argparse
import contextlib
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, Optional, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np                                    # noqa: E402
import pandas as pd                                   # noqa: E402

import ifr as ifr_mod                                 # noqa: E402
import loading                                        # noqa: E402
import page_plotting                                  # noqa: E402
import zoom as zoom_mod                               # noqa: E402
from config import Config                             # noqa: E402
from containers import PageData, PageRow, SpikeWindow   # noqa: E402
from dataset import load_dataset                      # noqa: E402

TABLE_NAME = 'window_pages.csv'
TABLE_ONLY = 'window_pages_only.csv'
REC_EXTRA = ('plate', 'well_name', 't0_s')


def rate_text(r: float) -> str:
    """A rate in Hz with one decimal, two significant figures below 1 Hz."""
    return '0' if r == 0.0 else ('%.1f' % r if r >= 1.0 else '%.2g' % r)


def page_row(win: Optional[SpikeWindow], missing: str, cfg: Config) -> Tuple[PageRow, float, int]:
    """(the row of a page, mean rate in Hz per electrode, electrodes that fired)."""
    if win is None:
        return PageRow(None, None, '', missing), float('nan'), -1
    rate = win.t.size / (win.n_channels * win.duration_s)
    fired = int(np.unique(win.ch).size)
    trace = ifr_mod.normalised_ifr(win, cfg.ifr) if fired else None
    return PageRow(win, trace, '%s Hz, %d of %d fired' % (rate_text(rate), fired, win.n_channels)), rate, fired


def reason(exc: BaseException) -> str:
    return '%s: %s' % (type(exc).__name__, exc)


def simulation(row: Optional[Dict], campaign: str, mea: str, like: SpikeWindow):
    """(the virtual electrodes' spikes or None, the status of the run, why it is
    missing, the whole reason when that is too long for the page). row: the run's
    line of replay_index.csv, None when it has none; like: the recorded window,
    whose electrodes and length the run must have."""
    if row is None:
        return None, 'absent', 'no simulation: its set is not in the replay index', ''
    if row['status'] != 'ok':
        return None, row['status'], 'no simulation: its run is %r' % row['status'], ''
    try:
        win = loading.load_sim_run(row, campaign, mea).electrodes
    except Exception as exc:      # a damaged file, or another run's: that run only (final check F2, F15)
        return None, 'unusable', 'no simulation: its files are unusable (%s)' % type(exc).__name__, reason(exc)
    if win is None:
        return None, 'no mea', 'no simulation: its virtual-MEA file is missing', ''
    if win.n_channels != like.n_channels or abs(win.duration_s - like.duration_s) > 1e-9:
        return None, 'other window', ('no simulation to compare: %d electrodes over %g s, the recording %d over %g s'
                                      % (win.n_channels, win.duration_s, like.n_channels, like.duration_s)), ''
    return win, 'ok', '', ''


def draw_page(task: Dict) -> Dict:
    """One page (in a worker process); returns its line of the table, with an
    empty `file` when there is no page. `why` (the reason) and `said` (what the
    output adds on its simulations) are not columns of the table."""
    rec, own = task['rec'], task['own']
    note = '' if own is None else str(own.get('reliability') or '')
    line = {'plate': rec['plate'], 'well': rec['well'], 'well_name': rec['well_name'], 'subregion': rec['subregion'],
            'window_idx': rec['window_idx'], 't0_s': rec['t0_s'], 'file': task['file'], 'reliability': note,
            'why': '', 'said': []}
    path = os.path.join(task['out'], task['file'])
    try:
        _draw_page(task, line, path)
    except Exception as exc:      # that page only; the reason is printed (final check F2, F12)
        line.update(file='', why=reason(exc))
        with contextlib.suppress(OSError):         # an earlier run's, or cut short (F18)
            os.remove(path)
    return line


def _draw_page(task: Dict, line: Dict, path: str) -> None:
    """Draws the page into `path` and completes its line."""
    cfg, rec, note = task['cfg'], task['rec'], line['reliability']
    w = loading.load_recorded_window(rec, task['recordings']).spikes
    z = zoom_mod.choose_zooms(ifr_mod.ifr(w, cfg.ifr).rate_hz, cfg.ifr.bin_s, w.duration_s, cfg.zoom)
    rows = {}
    rows['recording'], line['recording_rate_hz'], line['recording_fired'] = page_row(w, '', cfg)
    for name, run in (('window', task['own']), ('well', task['well'])):
        win, status, why, whole = simulation(run, task['campaign'], task['mea'], w)
        if whole:
            line['said'].append("its %s's simulation is unusable: %s" % (name, whole))
        rows[name], line[name + '_rate_hz'], line[name + '_fired'] = page_row(win, why, cfg)
        line.update({name + '_set': '' if run is None else run['set_id'],
                     name + '_sweep': '' if run is None else run['sweep_dir'], name + '_status': status})
    line.update(zoom1_from_s=z.long[0], zoom1_to_s=z.long[1], zoom2_from_s=z.short[0], zoom2_to_s=z.short[1],
                zoom_moved=int(z.moved))
    t0 = float(rec['t0_s'])
    page = PageData(
        title='%s, %s, well %s, region %d, window %d (%.0f to %.0f s of the recording)'
              % (task['label'], task['plate_text'], rec['well_name'], rec['subregion'], rec['window_idx'], t0,
                 t0 + w.duration_s),
        recording=rows['recording'], window=rows['window'], well=rows['well'], zooms=z, duration_s=w.duration_s,
        foot=page_plotting.foot_text(w.n_channels, cfg.ifr.bin_s, cfg.ifr.bin_s * cfg.ifr.sigma_bins)
             + '\nFiles: well %d, subregion %d, window_idx %d; window\'s set %s (%s), well\'s set %s (%s).%s'
             % (rec['well'], rec['subregion'], rec['window_idx'], line['window_set'] or 'none',
                line['window_sweep'] or '-', line['well_set'] or 'none', line['well_sweep'] or '-',
                ' Hierarchy: %s.' % note if note else ''))
    fig = page_plotting.window_page(page, cfg.page)
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        fig.savefig(path, dpi=cfg.page.dpi)
    finally:
        page_plotting.plt.close(fig)


def _unique(df: pd.DataFrame, keys, what: str) -> Dict:
    """{key tuple: row dict}; two rows of one key are a ValueError."""
    out: Dict = {}
    for r in df.to_dict('records'):
        k = tuple(int(r[c]) for c in keys)
        if k in out:
            raise ValueError('two %s runs of %s = %s in the replay index' % (what, keys, k))
        out[k] = r
    return out


def build_tasks(index: pd.DataFrame, rec: pd.DataFrame, cfg: Config, **common) -> list:
    """One task per recorded window, in the order of the recorded index. The
    plate of a well must be the same in the two tables (ValueError)."""
    missing = [c for c in REC_EXTRA if c not in rec.columns]
    if missing:
        raise ValueError('the recorded index lacks %s: it is not export_region_windows.py\'s' % missing)
    own = _unique(index[index['kind'] == 'window'], ('well', 'source_subregion', 'source_window_idx'), 'window')
    wells = _unique(index[index['kind'] == 'well'], ('well',), 'well')
    if not own and not wells:
        raise ValueError('the replay index has no set of kind window or well')
    tasks = []
    for r in rec.to_dict('records'):
        a = own.get((int(r['well']), int(r['subregion']), int(r['window_idx'])))
        b = wells.get((int(r['well']),))
        for x in (a, b):
            if x is not None and x['condition'] != r['condition']:
                raise ValueError('well %d is %s in the recorded index and %s in the replay index (%s)'
                                 % (r['well'], r['condition'], x['condition'], x['set_id']))
        name = '%s/w%02d_%s_region%d_window%d.%s' % (r['plate'], r['well'], r['well_name'], r['subregion'],
                                                      r['window_idx'], cfg.page.image_format)
        text = 'plate ' + r['plate'][5:] if str(r['plate']).startswith('plate') else str(r['plate'])
        tasks.append(dict(common, cfg=cfg, rec=r, own=a, well=b, file=name, plate_text=text))
    return tasks


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description='One page per recorded window beside its two simulations.')
    p.add_argument('--campaign', required=True, help='replay campaign folder (holds replay_index.csv)')
    p.add_argument('--recordings', required=True, help='folder of export_region_windows.py')
    p.add_argument('--dataset', required=True, help='datasets/<name>.json')
    p.add_argument('--out', required=True, help='output folder')
    p.add_argument('--mea', default=None, help='virtual-MEA folder (default <campaign>/mea)')
    p.add_argument('--workers', type=int, default=1, help='pages at once')
    p.add_argument('--only', nargs='+', default=None, metavar='TEXT', help='pages whose path holds one of these')
    return p


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    cfg = Config()
    try:
        label = load_dataset(a.dataset).label
        index = loading.read_replay_index(a.campaign)
        rec = loading.read_recorded_index(a.recordings)
        tasks = build_tasks(index, rec, cfg, label=label, campaign=a.campaign, mea=a.mea or os.path.join(a.campaign, 'mea'),
                            recordings=a.recordings, out=a.out)
        if not tasks:
            raise ValueError('%s holds no recorded window' % a.recordings)
        n_all = len(tasks)
        if a.only:
            tasks = [t for t in tasks if any(x in t['file'] for x in a.only)]
            if not tasks:
                raise ValueError('--only %s: no page of the %d has that in its path (plate2013/w05_A1_region0_window0.png '
                                 'is one form)' % (' '.join(a.only), n_all))
    except (ValueError, OSError) as exc:
        print('ERROR: %s' % exc)
        print('[pages] wrote 0 page(s) of 0 window(s); start refused')
        return 2
    print('[pages] %d window(s), %d page(s) to draw; replay index: %d of %d runs ok'
          % (n_all, len(tasks), int((index['status'] == 'ok').sum()), len(index)), flush=True)
    if a.workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=int(a.workers)) as ex:
            lines = list(ex.map(draw_page, tasks, chunksize=2))
    else:
        lines = [draw_page(t) for t in tasks]
    table = os.path.join(a.out, TABLE_ONLY if a.only else TABLE_NAME)
    for t, x in zip(tasks, lines):
        for text in x['said']:
            print('[pages] %s: %s' % (t['file'], text))
        if not x['file']:
            print('[pages] no page for %s: %s' % (t['file'], x['why']))
    drawn = [x for x in lines if x['file']]
    whole = len(drawn) == len(lines)
    try:
        os.makedirs(a.out, exist_ok=True)
        pd.DataFrame(lines).drop(columns=['why', 'said']).to_csv(table, index=False, float_format='%.6g')
    except OSError as exc:
        print('ERROR: the table was not written: %s' % reason(exc))
        whole = False
    n_miss = sum(x['window_status'] != 'ok' or x['well_status'] != 'ok' for x in drawn)
    print('[pages] wrote %d page(s) of %d window(s); %d with a missing simulation; table %s'
          % (len(drawn), n_all, n_miss, os.path.abspath(table)))
    if not drawn:
        return 3
    return 1 if n_miss or not whole else 0


if __name__ == '__main__':
    sys.exit(main())
