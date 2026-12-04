"""Spec-derived tests of SPEC Block 14 (campaign_inspect).

Oracles: Block 14 "Classes" (boundaries and precedence), "Topology states"
(sidecars >= k_t, D-005), kept runs = complete + unknown, "Statistics"
(numpy.quantile linear; log10 histogram of 0.05 decade on [-4.5, 2.7] with
zero-rate and out-of-range runs apart; 50 bins of a on [0, 1], a = 1 in
the last), "Index consistency", "Job" (REINDEX, DRYRUN, exit codes).
The synthetic index is written here directly in the summary.csv format
(columns used: task, topo_idx, iter_idx, mean_FR_Hz, frac_active,
n_neuronal_spikes); expected values are computed here with numpy.
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _spec_helpers import ROOT, run  # noqa: E402

sys.path.insert(0, ROOT)
import campaign_inspect as CI  # noqa: E402

CFG = CI.InspectConfig()


def oracle_class(r, a):
    if a < 0.1:
        return 0
    if r >= 300.0:
        return 3
    if r > 20.0:
        return 2
    return 1


def test_config_defaults_frozen():
    assert (CFG.a_min, CFG.r_high_hz, CFG.r_sat_hz, CFG.t_ref_s) == (0.1, 20.0, 300.0, 0.003)
    assert tuple(CFG.quantiles) == (0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)
    with pytest.raises(Exception):
        CFG.a_min = 0.2


def test_classify_boundaries_and_random():
    r = np.array([20.0, 20.0000001, 300.0, 299.999, 1000.0, 0.0, 50.0, 5.0])
    a = np.array([0.1, 0.5, 0.5, 0.5, 0.0999999, 0.1, 0.05, 1.0])
    rng = np.random.default_rng(5)
    r = np.concatenate([r, 10 ** rng.uniform(-3, 3, 500)])
    a = np.concatenate([a, rng.uniform(0, 1, 500)])
    got = CI.classify(r, a, CFG)
    assert got.dtype == np.int8
    np.testing.assert_array_equal(got, [oracle_class(x, y) for x, y in zip(r, a)])
    assert list(got[:8]) == [1, 2, 3, 2, 0, 1, 0, 1]


def _task(c, name, k_keys, topos):
    """topos: {topo_idx: (meta?, n_sidecars, n_fail)}"""
    td = c / name
    td.mkdir(parents=True)
    ja = {'n_params_per_worker': 1}
    if k_keys:
        ja['_resolved_n_workers'] = 4
    json.dump(ja, open(td / 'job_args.json', 'w'))
    for ti, (meta, n_json, n_fail) in topos.items():
        tp = td / ('topo_%05d' % ti)
        tp.mkdir()
        if meta:
            (tp / 'topology_meta.json').write_text('{}')
        for s in range(n_json):
            (tp / ('iter_%05d.json' % s)).write_text('{}')
        if n_fail:
            (tp / '_failures.jsonl').write_text('{"x": 1}\n\n' * n_fail)


@pytest.fixture
def camp(tmp_path):
    c = tmp_path / 'campaign_x'
    # k = 4: complete (4 sidecars), partial (2 sidecars + 2 failure records: D-005),
    # unstarted (no meta); task 2 without k (unknown)
    _task(c, 'sweep_cpu_task0000', True, {0: (True, 4, 0), 1: (True, 2, 2), 2: (False, 0, 0),
                                          3: (True, 4, 1)})
    _task(c, 'sweep_cpu_task0001', False, {0: (True, 3, 0)})
    rng = np.random.default_rng(9)
    rows = []

    def add(task, ti, n):
        for s in range(n):
            r = float(10 ** rng.uniform(-5, 3))
            rows.append(dict(task=task, topo_idx=ti, iter_idx=s, mean_FR_Hz=r,
                             frac_active=float(rng.uniform(0, 1)), n_neuronal_spikes=int(r * 100)))
    add('sweep_cpu_task0000', 0, 4)
    add('sweep_cpu_task0000', 1, 2)
    add('sweep_cpu_task0000', 3, 4)
    add('sweep_cpu_task0001', 0, 3)
    # planted values: zero rate, a = 1 exactly, a row with a missing value, a rate on the top edge
    rows[0].update(mean_FR_Hz=0.0, n_neuronal_spikes=0, frac_active=0.0)
    rows[1].update(frac_active=1.0)
    rows[6].update(mean_FR_Hz=10 ** 2.7)
    rows[7].update(mean_FR_Hz=np.nan)
    rows[8].update(mean_FR_Hz=1e-6)                   # below the histogram range
    (c / 'campaign_index').mkdir()
    pd.DataFrame(rows).to_csv(c / 'campaign_index' / 'summary.csv', index=False)
    return c, pd.DataFrame(rows)


def test_scan_tree_states(camp):
    c, _ = camp
    t = CI.scan_tree(c)
    s0 = {ti: v['state'] for ti, v in t['sweep_cpu_task0000']['topos'].items()}
    assert s0 == {0: 'complete', 1: 'partial', 2: 'unstarted', 3: 'complete'}
    assert t['sweep_cpu_task0000']['k'] == 4
    assert t['sweep_cpu_task0001']['k'] is None
    assert t['sweep_cpu_task0001']['topos'][0]['state'] == 'unknown'
    assert t['sweep_cpu_task0000']['topos'][1]['n_fail'] == 2      # non-empty lines only


def test_summary_statistics(camp):
    c, df = camp
    s = CI.summarize(CI.load_index(c), CI.scan_tree(c), CFG)
    kept = df[~((df.task == 'sweep_cpu_task0000') & (df.topo_idx == 1))]   # partial excluded
    assert s['runs_kept'] == len(kept) == 11
    fin = kept[np.isfinite(kept.mean_FR_Hz) & np.isfinite(kept.frac_active)]
    assert s['runs_missing_values'] == 1 and s['runs_classified'] == len(fin)
    r, a = fin.mean_FR_Hz.to_numpy(), fin.frac_active.to_numpy()
    codes = np.array([oracle_class(x, y) for x, y in zip(r, a)])
    for code, name in enumerate(('silent', 'active', 'high', 'saturated')):
        assert s['classes'][name]['n'] == int((codes == code).sum())
        assert s['classes'][name]['share'] == pytest.approx((codes == code).sum() / len(codes), rel=0, abs=0)
    ps = [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]
    # rtol 1e-12: the values reach the code through pandas' default CSV float
    # parser, which may differ from the written float64 by 1 ulp
    np.testing.assert_allclose(list(s['quantiles']['mean_FR_Hz'].values()), np.quantile(r, ps), rtol=1e-12)
    np.testing.assert_allclose(list(s['quantiles']['frac_active'].values()), np.quantile(a, ps), rtol=1e-12)
    edges = np.linspace(-4.5, 2.7, 145)                        # 144 bins of 0.05 decade
    h = s['histograms']['log10_rate']
    assert len(h['counts']) == 144
    lr = np.log10(r[r > 0])
    np.testing.assert_array_equal(h['counts'], np.histogram(lr, bins=edges)[0])
    assert h['n_zero_rate'] == int((r == 0).sum()) == 1
    assert h['n_below_range'] == 1                           # 1e-6 Hz
    assert h['counts'][-1] >= 1                              # 10**2.7 in the closed last bin
    fa = s['histograms']['frac_active']
    np.testing.assert_array_equal(fa['counts'], np.histogram(a, bins=np.linspace(0, 1, 51))[0])
    assert fa['counts'][-1] >= 1                             # a = 1 in the last bin
    assert s['max_rate_hz'] == pytest.approx(r.max(), rel=1e-12)   # same CSV-parse ulp
    assert s['runs_above_ceiling'] == int((r > 1 / 0.003).sum())
    assert s['no_spike'] == int((fin.n_neuronal_spikes.to_numpy() == 0).sum())
    assert s['silent_above_r_high'] == int(((codes == 0) & (r > 20)).sum())
    assert s['index_stale'] is False


def test_stale_index(camp):
    c, _ = camp
    (c / 'sweep_cpu_task0000' / 'topo_00003' / 'iter_00004.json').write_text('{}')
    s = CI.summarize(CI.load_index(c), CI.scan_tree(c), CFG)
    assert s['index_stale'] is True and s['index_mismatched_topologies'] == 1


def test_main_outputs(camp, tmp_path):
    c, _ = camp
    out = tmp_path / 'o'
    assert CI.main([str(c), '--out', str(out)]) == 0
    for f in ('inspect_report.txt', 'inspect_summary.json', 'fig_rate_hist.png',
              'fig_frac_active_hist.png', 'fig_class_shares.png'):
        assert (out / f).stat().st_size > 0, f
    j = json.load(open(out / 'inspect_summary.json'))
    assert j['thresholds']['r_sat_hz'] == 300.0


# --------------------------------------------------------------- the job

def _job(c, **env):
    e = {'CAMPAIGN': str(c), 'SKIP_CONDA': '1', 'REPO_DIR': ROOT}
    e.update(env)
    return run(['bash', os.path.join(ROOT, 'submit_campaign_inspect.sh')], cwd=ROOT, env=e)


def test_job_dryrun_and_reindex_rules(camp, tmp_path):
    c, _ = camp
    r = _job(c, DRYRUN='1')
    assert r.returncode == 0 and 'rebuild  : 1 (no manifest.json' in r.stdout
    (c / 'sweep_cpu_task0000' / 'manifest.json').write_text('{}')
    os.utime(c / 'campaign_index' / 'summary.csv')
    r = _job(c, DRYRUN='1')
    assert 'rebuild  : 0' in r.stdout, r.stdout
    r = _job(c, DRYRUN='1', REINDEX='x')
    assert r.returncode == 2


def test_job_reindex0_missing_index_exit_code(camp, tmp_path):
    """SPEC Block 14 'Job' [clarified 2026-12-04, final check F1]: REINDEX=0
    with no summary.csv is refused before the environment is activated,
    exit 2 (exit 3 is reserved for a rebuild that left no summary.csv).
    (Updated 2026-12-04 15:00 run: the earlier version expected 3.)"""
    c, _ = camp
    os.remove(c / 'campaign_index' / 'summary.csv')
    r = _job(c, REINDEX='0', OUT=str(tmp_path / 'o2'))
    assert r.returncode == 2, (r.returncode, r.stderr)
    assert 'summary.csv' in r.stderr


def test_job_bash_n():
    assert run(['bash', '-n', os.path.join(ROOT, 'submit_campaign_inspect.sh')]).returncode == 0


def test_swappable_thresholds(camp):
    """Directive audit, swappability: another r_high through InspectConfig."""
    import dataclasses
    c, df = camp
    cfg = dataclasses.replace(CFG, r_high_hz=1.0)
    s = CI.summarize(CI.load_index(c), CI.scan_tree(c), cfg)
    assert s['thresholds']['r_high_hz'] == 1.0 and s['runs_classified'] == 10
