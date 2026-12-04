#!/usr/bin/env python3
"""synaptic_sweep_analysis.py -- does an axis of the synapse change the activity? (SPEC Block 21, D-014, D-015)

Reads the chunk campaigns of the synaptic sweep (replay_index.csv, the
figures' replay_ifr_stats.csv, the neuron rasters), computes per run
    neuron raster  mean_FR_Hz, frac_active, and burst_metrics.compute_all's
                   population-rate detector: pr_burst_rate_per_min,
                   pr_burst_dur_mean_s, pr_nibi_mean_s, pr_nibi_cv,
                   pr_frac_spikes_outside_burst
    9 electrodes   the IFR statistics of the figures (Block 16): mean, q05,
                   q50, q95, max [Hz per electrode]
and, for every base vector x axis x read-out, a one-way ANOVA across the 5
levels (scipy.stats.f_oneway; rates and durations as log10(x + 1e-3),
fractions and the CV as they are), Benjamini-Hochberg over the tests of each
read-out (scipy.stats.false_discovery_control), and the effect size: the
fold change 10^(max - min) of the level means (log read-outs) or their
difference (linear read-outs). Effect: q < 0.05 and fold >= 1.2 (log) or
|difference| >= 0.05 (linear).

    python3 synaptic_sweep_analysis.py --campaigns 'campaign_replay_synsweep_c*' --out synsweep_results

Writes runs.csv, effects.csv, summary.csv, effects_heatmap.png, report.txt.
Last line: "[synsweep-analysis] <n> runs, <t> tests, <e> effects; summary in <out>".
Pure ASCII, LF line endings.
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
for p in (HERE, os.path.join(HERE, '..'), os.path.join(HERE, '..', '..', 'replay_compare')):
    if os.path.realpath(p) not in [os.path.realpath(x) for x in sys.path]:
        sys.path.insert(0, p)

LOG_EPS = 1e-3
Q_MAX, FOLD_MIN, DIFF_MIN = 0.05, 1.2, 0.05
RASTER = ['mean_FR_Hz', 'frac_active', 'pr_burst_rate_per_min', 'pr_burst_dur_mean_s',
          'pr_nibi_mean_s', 'pr_nibi_cv', 'pr_frac_spikes_outside_burst']
ELECTRODES = ['mean_hz', 'q05_hz', 'q50_hz', 'q95_hz', 'max_hz']
LINEAR = {'frac_active', 'pr_nibi_cv', 'pr_frac_spikes_outside_burst'}
AXES = ['U_0_ar', 'U_max', 'Omega_f_ar', 'x0', 'Omega_d', 'U_0_sr', 'Omega_f_sr']


def parse_set_id(s):
    """(base, axis, level) of 'w<well>_<kind>__<axis>_l<level>'."""
    base, rest = s.split('__', 1)
    axis, lev = rest.rsplit('_l', 1)
    return base, axis, int(lev)


def runs_of_campaign(camp, burst_fn):
    """One row per run (status ok) of a chunk campaign, read-outs included."""
    import loading
    idx = loading.read_replay_index(camp)
    idx = idx[idx['status'] == 'ok'].drop_duplicates(['sweep_dir', 'iter_idx'])
    figs = sorted(glob.glob(os.path.join(camp, 'replay_figures_*', 'replay_ifr_stats.csv')))
    st = pd.read_csv(figs[-1]).drop_duplicates('unit').set_index('unit') if figs else None
    out = []
    for r in idx.to_dict('records'):
        base, axis, lev = parse_set_id(str(r['set_id']))
        row = {'campaign': os.path.basename(camp), 'set_id': r['set_id'], 'base': base, 'axis': axis,
               'level': lev, 'condition': r['condition'], 'seed_run': r['seed_run'],
               'mean_FR_Hz': r['mean_FR_Hz'], 'frac_active': r['frac_active']}
        run = loading.load_sim_run(r, camp, None)
        n = run.neurons
        row.update(burst_fn(np.asarray(n.t, float), np.asarray(n.ch, int), int(n.n_channels), float(n.duration_s)))
        unit = '%s/iter_%05d' % (r['sweep_dir'], int(r['iter_idx']))
        for k in ELECTRODES:
            row[k] = float(st.loc[unit, k]) if st is not None and unit in st.index else np.nan
        out.append(row)
    return out


def burst_readouts(spk_t, spk_i, n_neurons, t_rec):
    import burst_metrics as BM
    m = BM.compute_all(spk_t, spk_i, n_neurons, t_rec)
    return {k: float(m.get(k, np.nan)) for k in RASTER if k.startswith('pr_')}


def effects(runs):
    """One row per base x axis x read-out: F, p, q, effect size, flag."""
    rows = []
    for (base, axis), g in runs.groupby(['base', 'axis']):
        for k in RASTER + ELECTRODES:
            y = g[k].astype(float).to_numpy()
            if k not in LINEAR:
                y = np.log10(np.clip(y, 0, None) + LOG_EPS)
            groups = [y[(g['level'] == lv).to_numpy() & np.isfinite(y)] for lv in sorted(set(g['level']))]
            groups = [x for x in groups if x.size >= 1]
            means = [float(np.mean(x)) for x in groups]
            ok = len(groups) >= 2 and sum(x.size for x in groups) > len(groups)
            if ok and np.ptp(np.concatenate(groups)) == 0.0:
                F, p = 0.0, 1.0
            elif ok:
                F, p = stats.f_oneway(*groups)
            else:
                F, p = np.nan, np.nan
            span = (max(means) - min(means)) if means else np.nan
            rows.append({'base': base, 'axis': axis, 'readout': k, 'n_levels': len(groups),
                         'F': F, 'p': p, 'size': (10 ** span) if k not in LINEAR else span,
                         'size_kind': 'difference' if k in LINEAR else 'fold'})
    e = pd.DataFrame(rows)
    e['q'] = np.nan
    for k, g in e.groupby('readout'):
        m = g['p'].notna()
        if m.any():
            e.loc[g.index[m], 'q'] = stats.false_discovery_control(g.loc[m, 'p'].to_numpy())
    big = np.where(e['size_kind'] == 'fold', e['size'] >= FOLD_MIN, e['size'].abs() >= DIFF_MIN)
    e['effect'] = (e['q'] < Q_MAX) & big
    return e


def summarise(e):
    s = (e.groupby(['axis', 'readout'])
          .agg(n_vectors=('base', 'nunique'), n_effect=('effect', 'sum'),
               median_size=('size', 'median'), max_size=('size', 'max')).reset_index())
    s['frac_effect'] = s['n_effect'] / s['n_vectors']
    return s


def heatmap(s, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    reads = RASTER + ELECTRODES
    M = np.full((len(AXES), len(reads)), np.nan)
    for r in s.itertuples():
        if r.axis in AXES and r.readout in reads:
            M[AXES.index(r.axis), reads.index(r.readout)] = r.frac_effect
    fig, ax = plt.subplots(figsize=(10, 4.2))
    im = ax.imshow(M, vmin=0, vmax=1, cmap='viridis', aspect='auto')
    ax.set_xticks(range(len(reads)), reads, rotation=45, ha='right', fontsize=8)
    ax.set_yticks(range(len(AXES)), AXES, fontsize=9)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                ax.text(j, i, '%.2f' % M[i, j], ha='center', va='center', fontsize=7,
                        color='white' if M[i, j] < 0.5 else 'black')
    fig.colorbar(im, ax=ax, label='fraction of base vectors with an effect')
    ax.set_title('Synaptic axes: effect on activity (q < %.2f and fold >= %.1f / |diff| >= %.2f)'
                 % (Q_MAX, FOLD_MIN, DIFF_MIN), fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description='SPEC Block 21: the synaptic sweep analysis.')
    p.add_argument('--campaigns', required=True, help="glob of the chunk campaign folders (quoted)")
    p.add_argument('--out', required=True)
    a = p.parse_args(argv)
    camps = sorted(glob.glob(a.campaigns))
    if not camps:
        print('ERROR: no campaign matches %s' % a.campaigns)
        return 2
    rows = []
    for c in camps:
        r = runs_of_campaign(c, burst_readouts)
        print('[synsweep-analysis] %s: %d runs' % (os.path.basename(c), len(r)))
        rows.extend(r)
    runs = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    runs.to_csv(os.path.join(a.out, 'runs.csv'), index=False)
    e = effects(runs)
    e.to_csv(os.path.join(a.out, 'effects.csv'), index=False)
    s = summarise(e)
    s.to_csv(os.path.join(a.out, 'summary.csv'), index=False)
    heatmap(s, os.path.join(a.out, 'effects_heatmap.png'))
    top = s.sort_values('frac_effect', ascending=False).head(15)
    lines = ['runs %d, base vectors %d, tests %d, effects %d' % (len(runs), runs['base'].nunique(), len(e),
                                                                int(e['effect'].sum())),
             'largest shares of vectors with an effect (axis, read-out, share, median size):']
    lines += ['  %-11s %-30s %.2f  %.3g' % (r.axis, r.readout, r.frac_effect, r.median_size) for r in top.itertuples()]
    with open(os.path.join(a.out, 'report.txt'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print('[synsweep-analysis] %d runs, %d tests, %d effects; summary in %s'
          % (len(runs), len(e), int(e['effect'].sum()), a.out))
    return 0


if __name__ == '__main__':
    sys.exit(main())
