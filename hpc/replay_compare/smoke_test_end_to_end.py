"""End-to-end smoke test of make_replay_figures.py (SPEC Blocks 16 and 17).

Builds, under a temporary directory, a synthetic replay campaign (files in
the formats of SPEC Blocks 15 and 16: replay_index.csv, iter npz,
topology_meta.json, virtual-MEA npz, recorded windows), runs the entry point
on it and checks what it wrote.

Run
    python3 smoke_test_end_to_end.py
        Prints a PASS / FAIL table; exit code 1 if any check failed.
    python3 smoke_test_end_to_end.py --keep DIR
        Also leaves the synthetic campaign and the figures in DIR.

Checks
    E1  full run: one pair of Figure A files per set_id with an ok run, one
        Figure B per condition, the statistics table, the closing line
    E2  known answer: mean_hz of every simulated row = M / (n_e T), with M
        the detections the test wrote, n_e = 9 and T = simtime_s of
        topology_meta.json (NOT the MEA file's simtime); rtol 1e-9 (the
        smoothing conserves the total exactly; float64 roundoff)
    E3  known answer: the same for every recorded row
    E4  rows: one per simulated run that has an MEA file (per set_id), one
        per recorded window of the wells in the index; a set_id whose runs
        all failed is reported as skipped and has no figure
    E5  without --mea and --recordings: Figure A files are still written,
        the table is empty and no Figure B is written
    E6  t_skip: with --t_skip equal to the whole window the run stops with
        ValueError (no kept bin)

Pure ASCII (hpc-python-compat).
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_replay_figures as M      # noqa: E402

SEED = 20261204
T = 20.0            # s, window length of the synthetic data
NN = 30             # neurons
NE = 9              # electrodes
INDEX_COLUMNS = ('set_id', 'well', 'condition', 'kind', 'batch', 'reliability',
                 'source_subregion', 'source_window_idx', 'vector_idx',
                 'n_sets_sharing', 'sweep_dir', 'topo_idx', 'iter_idx', 'status',
                 'seed_run', 'conn_prob', 'n_neuronal_spikes', 'mean_FR_Hz',
                 'frac_active', 'activity_class', 'npz_relpath')

_results = []


def check(name, cond, detail=''):
    _results.append((name, bool(cond), detail))
    print('  %-4s %s%s' % ('PASS' if cond else 'FAIL', name, ('  [%s]' % detail) if detail else ''))


def _spikes(rng, n, n_ch):
    t = np.sort(rng.uniform(0.0, T, size=n)).astype(np.float32)
    t = t[t < np.float32(T)]
    ch = rng.integers(0, n_ch, size=t.size).astype(np.int32)
    return t, ch


def build(root, rng):
    """Write the synthetic campaign; return what the checks need."""
    camp = os.path.join(root, 'campaign_replay_test')
    mea = os.path.join(root, 'mea_out', 'campaign_replay_test')
    rec = os.path.join(root, 'recorded')
    for d in (camp, mea, rec):
        os.makedirs(d)
    # set_id -> (well, condition, kind, vector_idx, subregion, window)
    sets = [('w3_J', 3, 'control', 'J', 0, 2, 1),
            ('w3_S', 3, 'control', 'S', 1, 4, 0),
            ('w17_J', 17, 'DUP', 'J', 2, 1, 3),      # J = S: one vector, two set_ids
            ('w17_S', 17, 'DUP', 'S', 2, 1, 3),
            ('w20_J', 20, 'DUP', 'J', 3, 0, 0)]      # both runs failed
    n_sharing = {0: 1, 1: 1, 2: 2, 3: 1}
    reliab = {3: 'unreliable: control wells bad (D-171)', 17: 'ok', 20: 'ok'}
    det_count = {}          # (vector_idx, iter) -> detections written
    rows = []
    for v in (0, 1, 2, 3):
        sweep = 'sweep_replay_task%04d' % v
        topo = os.path.join(camp, sweep, 'topo_00000')
        os.makedirs(topo)
        with open(os.path.join(topo, 'topology_meta.json'), 'w') as fh:
            json.dump({'Nn': NN, 'simtime_s': T, 'c_max': 120.0, 'mode': 'Neuronal'}, fh)
        for it in (0, 1):
            if v == 3:
                continue
            seed_run = 1000 + 10 * v + it
            t, i = _spikes(rng, 400 + 100 * v, NN)
            np.savez_compressed(os.path.join(topo, 'iter_%05d.npz' % it),
                                spk_N_t=t, spk_N_i=i, seed_run=np.int64(seed_run),
                                params=np.zeros(38), theta=np.zeros(38))
            if not (v == 1 and it == 1):                      # one run without an MEA file
                dt, dc = _spikes(rng, 150 + 40 * v + 7 * it, NE)
                mt = os.path.join(mea, sweep, 'topo_00000')
                os.makedirs(mt, exist_ok=True)
                np.savez_compressed(
                    os.path.join(mt, 'mea_iter_%05d.npz' % it),
                    det_t=dt, det_ch=dc,
                    electrode_centers=np.zeros((NE, 2), dtype=np.float32),
                    seed_run=np.int64(seed_run),
                    simtime=np.float64(np.ceil(float(dt.max())) - 3.0))   # deliberately not T
                det_count[(v, it)] = int(dt.size)
    for set_id, well, cond, kind, v, sub, win in sets:
        for it in (0, 1):
            ok = v != 3
            sweep = 'sweep_replay_task%04d' % v
            rows.append({
                'set_id': set_id, 'well': well, 'condition': cond, 'kind': kind, 'batch': 1,
                'reliability': reliab[well], 'source_subregion': sub, 'source_window_idx': win,
                'vector_idx': v, 'n_sets_sharing': n_sharing[v], 'sweep_dir': sweep,
                'topo_idx': 0, 'iter_idx': it, 'status': 'ok' if ok else 'failed',
                'seed_run': (1000 + 10 * v + it) if ok else '',
                'conn_prob': 0.2, 'n_neuronal_spikes': 400 if ok else '',
                'mean_FR_Hz': 0.5 if ok else '', 'frac_active': 0.9 if ok else '',
                'activity_class': 'active' if ok else '',
                'npz_relpath': ('%s/topo_00000/iter_%05d.npz' % (sweep, it)) if ok else ''})
    pd.DataFrame(rows, columns=list(INDEX_COLUMNS)).to_csv(
        os.path.join(camp, 'replay_index.csv'), index=False)
    # recorded windows: wells 3 and 17 (in the index) and 99 (not in it)
    rec_rows, rec_count = [], {}
    for well, cond in ((3, 'control'), (17, 'DUP'), (99, 'DUP')):
        for sub, win in ((2, 1), (4, 0), (1, 3), (0, 5)):
            name = 'w%02d_s%d_w%d.npz' % (well, sub, win)
            dt, dc = _spikes(rng, 90 + 3 * well + 5 * sub, NE)
            np.savez_compressed(os.path.join(rec, name), det_t=dt.astype(np.float64),
                                det_ch=dc.astype(np.int64), duration_s=np.float64(T),
                                n_electrodes=np.int64(NE))
            rec_rows.append({'well': well, 'condition': cond, 'subregion': sub,
                             'window_idx': win, 'file': name})
            rec_count[(well, sub, win)] = int(dt.size)
    pd.DataFrame(rec_rows).to_csv(os.path.join(rec, 'recorded_windows_index.csv'), index=False)
    return camp, mea, rec, det_count, rec_count


def run_main(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = M.main(argv)
    return rc, buf.getvalue()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--keep', default=None, help='leave the synthetic campaign and figures here')
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix='replay_e2e_')
    os.makedirs(root, exist_ok=True)
    rng = np.random.default_rng(SEED)
    try:
        camp, mea, rec, det_count, rec_count = build(root, rng)
        out = os.path.join(root, 'figures')
        print('[E1] full run')
        rc, text = run_main(['--campaign', camp, '--mea', mea, '--recordings', rec, '--out', out,
                             '--zoom_start', '5', '--zoom_len', '5'])
        check('exit status 0', rc == 0)
        last = [ln for ln in text.splitlines() if ln.strip()][-1] if text.strip() else ''
        check('closing line starts with "[figures] wrote"', last.startswith('[figures] wrote'), last)
        for sid in ('w3_J', 'w3_S', 'w17_J', 'w17_S'):
            for span in ('full', 'zoom'):
                f = os.path.join(out, 'figA_%s_%s.png' % (sid, span))
                check('figA_%s_%s.png written' % (sid, span), os.path.isfile(f) and os.path.getsize(f) > 0)
        for cond in ('control', 'DUP'):
            f = os.path.join(out, 'figB_%s.png' % cond)
            check('figB_%s.png written' % cond, os.path.isfile(f) and os.path.getsize(f) > 0)
        check('no figure for w20_J (no ok run)',
              not any(n.startswith('figA_w20_J') for n in os.listdir(out)))
        check('w20_J reported as skipped', 'skipped: w20_J' in text)
        stats = pd.read_csv(os.path.join(out, 'replay_ifr_stats.csv'))

        print('[E2] simulated rows: mean_hz = M / (n_e T)')
        sim = stats[stats['source'].isin(['J', 'S'])]
        kind_well = {(3, 'J'): 0, (3, 'S'): 1, (17, 'J'): 2, (17, 'S'): 2}
        worst = 0.0
        for r in sim.itertuples(index=False):
            v = kind_well[(int(r.well), r.source)]
            it = int(str(r.unit).rsplit('_', 1)[1])
            expect = det_count[(v, it)] / (NE * T)
            worst = max(worst, abs(r.mean_hz - expect) / expect)
        check('largest relative error <= 1e-9', worst <= 1e-9, '%.3g' % worst)

        print('[E3] recorded rows: mean_hz = M / (n_e T)')
        recs = stats[stats['source'] == 'recording']
        worst = 0.0
        for r in recs.itertuples(index=False):
            sub, win = [int(x[3:]) for x in str(r.unit).split('_')]
            expect = rec_count[(int(r.well), sub, win)] / (NE * T)
            worst = max(worst, abs(r.mean_hz - expect) / expect)
        check('largest relative error <= 1e-9', worst <= 1e-9, '%.3g' % worst)

        print('[E4] row counts')
        # runs with an MEA file, counted per set_id: w3_J 2, w3_S 1, w17_J 2, w17_S 2
        check('7 simulated rows', len(sim) == 7, str(len(sim)))
        check('8 recorded rows (wells 3 and 17 only)', len(recs) == 8 and set(recs['well']) == {3, 17},
              str(len(recs)))
        check('columns of the table', list(stats.columns) == ['condition', 'well', 'source', 'unit',
                                                              'reliability', 'mean_hz', 'q05_hz',
                                                              'q50_hz', 'q95_hz', 'max_hz'])
        check('quantiles ordered in every row',
              bool(((stats['q05_hz'] <= stats['q50_hz']) & (stats['q50_hz'] <= stats['q95_hz'])
                    & (stats['q95_hz'] <= stats['max_hz'])).all()))

        print('[E5] without --mea and --recordings')
        out2 = os.path.join(root, 'figures_sim_only')
        rc, text = run_main(['--campaign', camp, '--out', out2, '--zoom_start', '5', '--zoom_len', '5'])
        check('exit status 0', rc == 0)
        check('8 Figure A files', len([n for n in os.listdir(out2) if n.startswith('figA_')]) == 8)
        check('no Figure B', not any(n.startswith('figB_') for n in os.listdir(out2)))
        check('empty table with its header',
              len(pd.read_csv(os.path.join(out2, 'replay_ifr_stats.csv'))) == 0)

        print('[E6] t_skip covering the whole window')
        try:
            run_main(['--campaign', camp, '--mea', mea, '--out', os.path.join(root, 'figures_skip'),
                      '--t_skip', str(T), '--no_fig_a'])
            check('ValueError raised', False)
        except ValueError:
            check('ValueError raised', True)
    finally:
        if a.keep is None:
            shutil.rmtree(root, ignore_errors=True)
    n_fail = sum(1 for _, ok, _ in _results if not ok)
    print('\nRESULT: %d passed, %d failed' % (len(_results) - n_fail, n_fail))
    return 1 if n_fail else 0


if __name__ == '__main__':
    sys.exit(main())
