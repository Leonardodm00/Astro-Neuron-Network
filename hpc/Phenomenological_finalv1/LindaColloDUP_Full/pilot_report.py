#!/usr/bin/env python3
"""pilot_report.py -- the prior-predictive pilot of LindaColloDUP_Full (SPEC Block 22, D-017).

Reads every run of a campaign folder (sweep_*/topo_*/iter_*.json, the worker's
sidecars; failures from _failures.jsonl) and reports the share of runs per
activity class, with the replay's thresholds (D-004): silent (frac_active <
0.1), saturated (mean rate >= 300 Hz), high (> 20 Hz), active (the rest);
the same shares by conn_prob third; the mean-rate quantiles; and the wall
time per topology estimated from the files' modification times (a sizing
check of the campaign's 48 topologies per task, launch_LCF.sh).

    python3 pilot_report.py campaign_lcdup15_rho1700_full_fm01_pilot [--csv runs.csv]

Last line: "[pilot] <n> runs: silent <a> %, active <b> %, high <c> %, saturated <d> %; <f> failed".
Pure ASCII, LF line endings; standard library and numpy.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

SILENT_FRAC_ACTIVE = 0.1   # D-004 (LindaColloDUP/replay_sets.py ReplayConfig)
HIGH_RATE_HZ = 20.0
SATURATED_RATE_HZ = 300.0
CLASSES = ('silent', 'active', 'high', 'saturated')


def activity_class(frac_active, mean_fr_hz):
    if frac_active < SILENT_FRAC_ACTIVE:
        return 'silent'
    if mean_fr_hz >= SATURATED_RATE_HZ:
        return 'saturated'
    if mean_fr_hz > HIGH_RATE_HZ:
        return 'high'
    return 'active'


def read_runs(camp):
    """(runs, n_failed, topology wall times in s)."""
    runs, n_failed, walls = [], 0, []
    for topo in sorted(glob.glob(os.path.join(camp, 'sweep_*', 'topo_*'))):
        sides = sorted(glob.glob(os.path.join(topo, 'iter_*.json')))
        fail = os.path.join(topo, '_failures.jsonl')
        if os.path.isfile(fail):
            with open(fail) as fh:
                n_failed += sum(1 for ln in fh if ln.strip())
        times = [os.path.getmtime(p) for p in sides]
        meta = [p for p in glob.glob(os.path.join(topo, '*')) if not os.path.basename(p).startswith('iter_')]
        if times and meta:
            walls.append(max(times) - min(os.path.getmtime(p) for p in meta))
        for p in sides:
            try:
                with open(p) as fh:
                    j = json.load(fh)
                fa, fr = float(j['frac_active']), float(j['mean_FR_Hz'])
            except (OSError, ValueError, KeyError, TypeError):
                n_failed += 1
                continue
            if not (np.isfinite(fa) and np.isfinite(fr)):
                n_failed += 1
                continue
            runs.append({'file': os.path.relpath(p, camp), 'conn_prob': float(j.get('conn_prob', np.nan)),
                         'mean_FR_Hz': fr, 'frac_active': fa, 'class': activity_class(fa, fr)})
    return runs, n_failed, walls


def shares(runs):
    n = len(runs)
    return {c: (100.0 * sum(r['class'] == c for r in runs) / n if n else float('nan')) for c in CLASSES}


def main(argv=None):
    ap = argparse.ArgumentParser(description='SPEC Block 22: the prior-predictive pilot report.')
    ap.add_argument('campaign')
    ap.add_argument('--csv', default=None, help='write one row per run')
    a = ap.parse_args(argv)
    if not os.path.isdir(a.campaign):
        print('ERROR: no folder %s' % a.campaign)
        return 2
    runs, n_failed, walls = read_runs(a.campaign)
    if not runs:
        print('ERROR: no readable run in %s (%d failed)' % (a.campaign, n_failed))
        return 2
    sh = shares(runs)
    fr = np.array([r['mean_FR_Hz'] for r in runs])
    print('[pilot] campaign %s: %d runs read, %d failed' % (a.campaign, len(runs), n_failed))
    print('[pilot] classes (D-004): ' + ', '.join('%s %.1f %%' % (c, sh[c]) for c in CLASSES))
    print('[pilot] mean rate per neuron [Hz]: q05 %.3g, q25 %.3g, median %.3g, q75 %.3g, q95 %.3g, max %.3g'
          % tuple(np.quantile(fr, [0.05, 0.25, 0.5, 0.75, 0.95]).tolist() + [float(fr.max())]))
    cp = np.array([r['conn_prob'] for r in runs])
    if np.all(np.isfinite(cp)):
        edges = np.quantile(cp, [0, 1 / 3.0, 2 / 3.0, 1])
        for k in range(3):
            sel = [r for r, c in zip(runs, cp) if (edges[k] <= c <= edges[k + 1] if k == 2 else edges[k] <= c < edges[k + 1])]
            s = shares(sel)
            print('[pilot] conn_prob [%.3f, %.3f]: %d runs; ' % (edges[k], edges[k + 1], len(sel))
                  + ', '.join('%s %.1f %%' % (c, s[c]) for c in CLASSES))
    if walls:
        w = np.array(walls) / 60.0
        print('[pilot] wall time per topology [min] (file times): median %.1f, max %.1f over %d topologies; '
              '48 topologies would take about %.1f h of the 24 h walltime'
              % (np.median(w), w.max(), w.size, 48 * np.median(w) / 60.0))
    if a.csv:
        with open(a.csv, 'w') as fh:
            fh.write('file,conn_prob,mean_FR_Hz,frac_active,class\n')
            for r in runs:
                fh.write('%s,%.10g,%.10g,%.10g,%s\n' % (r['file'], r['conn_prob'], r['mean_FR_Hz'],
                                                       r['frac_active'], r['class']))
    print('[pilot] %d runs: silent %.1f %%, active %.1f %%, high %.1f %%, saturated %.1f %%; %d failed'
          % (len(runs), sh['silent'], sh['active'], sh['high'], sh['saturated'], n_failed))
    return 0


if __name__ == '__main__':
    sys.exit(main())
