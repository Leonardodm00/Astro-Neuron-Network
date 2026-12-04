#!/usr/bin/env python3
"""Smoke test for export_recorded_windows.py and submit_recorded_windows.sh
(SPEC Block 20, D-012).

The fixture is built with the SBI side's own code: 2 raw wells (one control,
one pathological; index_base 1, 48-wide grid, 100 electrodes with planted
Poisson spikes at distinct rates, one silent) written as ptrain_<k>.mat
rasters; their subregion archives written by the REAL
run_channel_subset_extraction.py (mode per_region_single); a cohort manifest
with its .sha256; a cohort map; a replay index naming 3 source windows.
Recordings of 6.1 s cut into windows of 2 s (3 per subregion).

Checks
    test_known_answer   every exported spike is a planted spike of its slot's
                        electrode, and every planted spike of a member inside
                        the window is exported
    test_reference      the window IFR recomputed here (numpy histogram +
                        scipy gaussian_filter1d) matches the archive's stored
                        samples away from the window edges
    test_convergence    skipped: not a discretisation
    test_contract       Block 16 reads every row; 54 rows; the 3 source
                        windows flagged; the index columns
    test_determinism    two runs give byte-identical index files
    test_refusals       permuted centres (r2), a rolled trace (r3), a wrong
                        batch (m2), a wrong condition (m1), a well left out by
                        the cohort map (m3), a source window past the archive
                        (m4): that well refused, the other written, exit 1; a
                        non-empty --out: exit 2
    test_job            submit_recorded_windows.sh: bash -n, DRYRUN, and a run
                        with SKIP_CONDA=1 (export ok; the figure step fails on
                        the fixture campaign, which has no replay: exit 3 and
                        the last line's form)
    test_parts          amendment 1 (D-013): --part for each well, then
                        --merge, gives a byte-identical index; a missing part
                        is refused as "no part"; a second part run on an
                        existing well folder is a refused start
    test_launcher       launch_recorded_windows.sh: DRYRUN, then a launch
                        with a stub qsub (an array -J 0-1 with MODE=part,
                        then MODE=merge with depend=afterany:<array id>); the
                        job script's MODE=part and MODE=merge runs
    test_bytes          pure ASCII, no CR, in the four files

Needs the Sbi-extractor clone (env SBIX_DIR, default
/davinci-1/home/ldellamea/repos/Sbi-extractor) and the SBI clone's hpc folder
(env SBI_HPC_DIR, default /davinci-1/home/ldellamea/SBI/hpc) to build the
fixture; without them every check is skipped with the reason.

Run
    cd hpc/replay_compare && python smoke_test_recorded_export.py
Last line: "-- <p> pass, <f> fail, <e> error, <t> todo, <s> skip".
Pure ASCII, LF line endings.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

SBIX = os.environ.get('SBIX_DIR', '/davinci-1/home/ldellamea/repos/Sbi-extractor')
SBI_HPC = os.environ.get('SBI_HPC_DIR', '/davinci-1/home/ldellamea/SBI/hpc')
EXPORT = os.path.join(HERE, 'export_recorded_windows.py')
JOB = os.path.join(HERE, 'submit_recorded_windows.sh')
LAUNCH = os.path.join(HERE, 'launch_recorded_windows.sh')
FS = 10110.09
T_SEC = 6.1
T_WIN = 2.0
W_SIZE, GAUSS = 0.01, 0.02          # the DUP15HD cohort's IFR (EXTRACTOR_USAGE v8.5)
SEED = 20261204
WELLS = (  # (raw subfolder, out_dir, culture)
    ('DATA_C/Batch3/ptrain_A1', 'control/DATA_C_Batch3/ptrain_A1', 'DATA_C_Batch3__ptrain_A1'),
    ('DATA_P/Batch3/SubBatch1/ptrain_A1', 'pathological/Batch3_SubBatch1/ptrain_A1',
     'Batch3_SubBatch1__ptrain_A1'),
)
# plate folders sorted: Batch3_SubBatch1 (0), DATA_C_Batch3 (1)
SOURCES = [('w0_J', 0, 'control', 1, 2, 1), ('w0_S', 0, 'control', 1, 0, 0),
           ('w1_J', 1, 'DUP', 0, 4, 2)]

_FIX = {}


def _have_tools():
    ok = (os.path.isfile(os.path.join(SBIX, 'extractor', 'run_channel_subset_extraction.py'))
          and os.path.isfile(os.path.join(SBI_HPC, 'dsn', 'generate_burst_data.py')))
    return ok, 'needs SBIX_DIR=%s and SBI_HPC_DIR=%s' % (SBIX, SBI_HPC)


def _sha256_text(text):
    os.environ.setdefault('SBI_HPC_DIR', SBI_HPC)
    sys.path.insert(0, SBIX)
    import cohort_manifest as cm   # the extractor's own digest
    return cm._sha256_text(text)


def _write_inputs(root, extract_root, planted, include=(True, True), sources=SOURCES):
    """Manifest (+ .sha256), cohort map and replay index for a fixture copy."""
    wells = [{'out_dir': o, 'culture': c, 'T_rec': planted['T_rec']} for (_r, o, c) in WELLS]
    doc = {'manifest_version': 1, 'extract_root': extract_root,
           'classes': ['control', 'pathological'], 'n_subsets_per_well': 9, 'wells': wells}
    blob = json.dumps(doc, indent=2, sort_keys=True)
    man = os.path.join(root, 'cohort_manifest.json')
    with open(man, 'w') as fh:
        fh.write(blob)
    with open(man + '.sha256', 'w') as fh:
        fh.write(_sha256_text(blob) + '  cohort_manifest.json\n')
    cmap = os.path.join(root, 'cohort_map.csv')
    pd.DataFrame({'out_dir': [o for (_r, o, _c) in WELLS], 'donor': ['control', 'pathological'],
                  'rep_group': ['g0', 'g1'], 'include': ['yes' if x else 'no' for x in include],
                  'note': ['', '']}).to_csv(cmap, index=False)
    ridx = os.path.join(root, 'campaign', 'replay_index.csv')
    os.makedirs(os.path.join(root, 'campaign', 'mea'), exist_ok=True)
    pd.DataFrame([{'set_id': s, 'well': w, 'condition': c, 'batch': b,
                   'source_subregion': sr, 'source_window_idx': sw}
                  for (s, w, c, b, sr, sw) in sources]).to_csv(ridx, index=False)
    return man, cmap, ridx


def _fixture():
    """Build once: raw wells, the real extractor's archives, the inputs."""
    if _FIX:
        return _FIX
    import scipy.io as sio
    root = tempfile.mkdtemp(prefix='recorded_export_smoke_')
    n_samples = int(round(T_SEC * FS))
    T_rec = n_samples / FS
    rng = np.random.default_rng(SEED)
    planted = {'T_rec': T_rec, 'spikes': {}}
    extract_root = os.path.join(root, 'extracted')
    env = dict(os.environ, SBI_HPC_DIR=SBI_HPC)
    for wi, (raw_sub, out_dir, _c) in enumerate(WELLS):
        folder = os.path.join(root, 'raw', raw_sub)
        os.makedirs(folder)
        k = 0
        for r in range(5, 15):
            for c in range(5, 15):
                idx = r * 48 + c + 1                       # index_base 1
                rate = 0.0 if k == 57 else 2.0 + 0.37 * k + 3.0 * wi
                n = rng.poisson(rate * T_rec) if rate > 0 else 0
                pos = np.sort(rng.choice(n_samples, size=n, replace=False)) if n else np.zeros(0, int)
                raster = np.zeros((n_samples, 1), dtype=np.uint8)
                raster[pos, 0] = 1
                sio.savemat(os.path.join(folder, 'ptrain_%d.mat' % idx), {'ptrain': raster})
                planted['spikes'][(wi, idx)] = pos.astype(np.int64)
                k += 1
        out = os.path.join(extract_root, out_dir)
        cmd = [sys.executable, os.path.join(SBIX, 'extractor', 'run_channel_subset_extraction.py'),
               folder, '--out-dir', out, '--mode', 'per_region_single', '--base', '1',
               '--fs-raw', repr(FS), '--w-size', repr(W_SIZE), '--gaussian-window', repr(GAUSS),
               '--no-plots']
        p = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError('extractor failed:\n%s\n%s' % (p.stdout, p.stderr))
    man, cmap, ridx = _write_inputs(root, extract_root, planted)
    _FIX.update(root=root, extract_root=extract_root, planted=planted, man=man, cmap=cmap, ridx=ridx)
    return _FIX


def _run_export(out, man, cmap, ridx, *extra):
    cmd = [sys.executable, EXPORT, '--replay_index', ridx, '--out', out, '--manifest', man,
           '--cohort_map', cmap, '--sbix_dir', SBIX, '--sbi_hpc_dir', SBI_HPC,
           '--t_win_s', repr(T_WIN)] + list(extra)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    env.pop('SBI_HPC_DIR', None)     # the exporter must set it from --sbi_hpc_dir
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def _ok_run():
    f = _fixture()
    if 'ok_out' not in f:
        out = os.path.join(f['root'], 'out_ok')
        rc, text = _run_export(out, f['man'], f['cmap'], f['ridx'], '--workers', '2')
        f.update(ok_out=out, ok_rc=rc, ok_text=text)
    return f


def _copy_fixture(tag):
    """A copy of the extract tree and inputs, for a mutation."""
    f = _fixture()
    root = os.path.join(f['root'], 'mut_' + tag)
    ext = os.path.join(root, 'extracted')
    shutil.copytree(f['extract_root'], ext)
    return root, ext


# ---------------------------------------------------------------------------
def test_known_answer():
    f = _ok_run()
    assert f['ok_rc'] == 0, f['ok_text']
    idx = pd.read_csv(os.path.join(f['ok_out'], 'recorded_windows_index.csv'))
    n_checked = 0
    for r in idx.itertuples():
        with np.load(os.path.join(f['ok_out'], r.file)) as z:
            t, ch, el, t0 = z['det_t'], z['det_ch'], z['electrodes'], float(z['t0_s'])
        for c, e in enumerate(el):
            planted = f['planted']['spikes'][(int(r.well), int(e))] / FS
            want = planted[(planted >= t0) & (planted < t0 + T_WIN)] - t0
            got = np.sort(t[ch == c])
            assert got.size == want.size, (r.file, c, got.size, want.size)
            assert np.allclose(got, want, rtol=0, atol=1e-9), (r.file, c)
            n_checked += 1
    assert n_checked == 54 * 9, n_checked


def test_reference():
    from scipy.ndimage import gaussian_filter1d
    f = _ok_run()
    idx = pd.read_csv(os.path.join(f['ok_out'], 'recorded_windows_index.csv'))
    K = int(round(T_WIN / W_SIZE))
    reach = 8                               # ceil(4 sigma), sigma = 2 bins
    worst = 0.0
    for r in idx.itertuples():
        with np.load(os.path.join(f['ok_out'], r.file)) as z:
            t = z['det_t']
        C, _ = np.histogram(t, bins=np.arange(K + 1) * W_SIZE)
        R = np.clip(gaussian_filter1d(C.astype(np.float64), sigma=GAUSS / W_SIZE), 0, None) / 9.0
        with np.load(os.path.join(f['extract_root'], r.out_dir,
                                  'trace_subregion_%02d.npz' % r.subregion)) as z:
            stored = np.asarray(z['ifr_trace'], dtype=np.float64)
        s0 = int(round(r.t0_s / W_SIZE))
        d = np.max(np.abs(R[reach:K - reach] - stored[s0 + reach:s0 + K - reach]))
        worst = max(worst, d)
        assert d <= 1e-4 * max(stored.max(), 1e-12) + 1e-6, (r.file, d)
    print('    reference: worst |R - stored| %.3g' % worst)


def test_convergence():
    raise unittest.SkipTest('not a discretisation: windows are slices, the IFR is Block 16\'s')


def test_contract():
    import loading
    f = _ok_run()
    df = loading.read_recorded_index(f['ok_out'])
    assert len(df) == 2 * 9 * 3, len(df)
    for row in df.to_dict('records'):
        w = loading.load_recorded_window(row, f['ok_out'])
        assert w.spikes.n_channels == 9 and abs(w.spikes.duration_s - T_WIN) < 1e-12
    for c in ('well', 'condition', 'subregion', 'window_idx', 'file', 'batch', 'out_dir', 't0_s',
              'electrodes', 'n_spikes', 'check_r4_maxdev', 'is_source'):
        assert c in df.columns, c
    src = set((int(r.well), int(r.subregion), int(r.window_idx))
              for r in df.itertuples() if int(r.is_source) == 1)
    assert src == {(0, 2, 1), (0, 0, 0), (1, 4, 2)}, src
    assert sorted(set(df['condition'])) == ['DUP', 'control']
    assert set(zip(df['well'], df['batch'])) == {(0, 1), (1, 0)}
    assert f['ok_text'].strip().splitlines()[-1] == \
        '[recorded] wrote 54 window(s) of 2 well(s); 0 well(s) refused', f['ok_text'][-300:]


def test_determinism():
    f = _ok_run()
    out2 = os.path.join(f['root'], 'out_again')
    rc, text = _run_export(out2, f['man'], f['cmap'], f['ridx'])
    assert rc == 0, text
    a = open(os.path.join(f['ok_out'], 'recorded_windows_index.csv'), 'rb').read()
    b = open(os.path.join(out2, 'recorded_windows_index.csv'), 'rb').read()
    assert a == b


def _refusal_case(tag, mutate_tree=None, include=(True, True), sources=SOURCES):
    f = _fixture()
    root, ext = _copy_fixture(tag)
    if mutate_tree:
        mutate_tree(ext)
    man, cmap, ridx = _write_inputs(root, ext, f['planted'], include=include, sources=sources)
    return _run_export(os.path.join(root, 'out'), man, cmap, ridx)


def test_refusals():
    def permute_centres(ext):
        p = os.path.join(ext, WELLS[0][1], 'traces_meta.json')
        rec = json.load(open(p))
        rec['centers'][0], rec['centers'][1] = rec['centers'][1], rec['centers'][0]
        json.dump(rec, open(p, 'w'))

    def roll_trace(ext):
        p = os.path.join(ext, WELLS[1][1], 'trace_subregion_03.npz')
        with np.load(p) as z:
            d = {k: z[k] for k in z.files}
        d['ifr_trace'] = np.roll(d['ifr_trace'], 1)
        d['X'] = d['ifr_trace']
        np.savez_compressed(p, **d)

    bad_batch = [(s, w, c, (5 if w == 1 else b), sr, sw) for (s, w, c, b, sr, sw) in SOURCES]
    bad_cond = [(s, w, ('DUP' if w == 0 else c), b, sr, sw) for (s, w, c, b, sr, sw) in SOURCES]
    past = SOURCES + [('w1_S', 1, 'DUP', 0, 3, 7)]
    cases = [('r2', dict(mutate_tree=permute_centres), 0),
             ('r3', dict(mutate_tree=roll_trace), 1),
             ('m2', dict(sources=bad_batch), 1),
             ('m1', dict(sources=bad_cond), 0),
             ('m3', dict(include=(True, False)), 1),
             ('m4', dict(sources=past), 1)]
    for code, kw, bad_well in cases:
        rc, text = _refusal_case(code, **kw)
        assert rc == 1, (code, rc, text[-400:])
        assert ('well %d' % bad_well) in text and ('REFUSED: %s' % code) in text, (code, text[-600:])
        assert text.strip().splitlines()[-1] == \
            '[recorded] wrote 27 window(s) of 1 well(s); 1 well(s) refused', (code, text[-300:])
    f = _ok_run()
    rc, text = _run_export(f['ok_out'], f['man'], f['cmap'], f['ridx'])
    assert rc == 2 and 'not empty' in text, (rc, text[-300:])


def test_job():
    f = _ok_run()
    p = subprocess.run(['bash', '-n', JOB], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    camp = os.path.join(f['root'], 'campaign')
    env = dict(os.environ, CAMPAIGN=camp, REPO_DIR=HERE, SKIP_CONDA='1', WORKERS='2',
               EXPORT_ARGS='--manifest %s --cohort_map %s --sbix_dir %s --sbi_hpc_dir %s --t_win_s %r'
               % (f['man'], f['cmap'], SBIX, SBI_HPC, T_WIN), PYTHONDONTWRITEBYTECODE='1')
    env.pop('SBI_HPC_DIR', None)
    p = subprocess.run(['bash', JOB], env=dict(env, DRYRUN='1'), capture_output=True, text=True)
    assert p.returncode == 0 and p.stdout.count('[dry run]') == 2, p.stdout + p.stderr
    assert not os.path.exists(os.path.join(camp, 'recorded_windows'))
    p = subprocess.run(['bash', JOB], env=env, capture_output=True, text=True)
    last = p.stdout.strip().splitlines()[-1]
    assert os.path.isfile(os.path.join(camp, 'recorded_windows', 'recorded_windows_index.csv')), p.stdout
    assert p.returncode == 3, (p.returncode, p.stdout[-500:], p.stderr[-500:])
    assert last.startswith('[recorded-job] export exit 0, figures exit ') and '_rec' in last, last
    shutil.rmtree(os.path.join(camp, 'recorded_windows'))


def test_parts():
    f = _ok_run()
    out = os.path.join(f['root'], 'out_parts')
    for k in (0, 1):
        rc, text = _run_export(out, f['man'], f['cmap'], f['ridx'], '--part', '--well_rank', str(k))
        assert rc == 0, text[-500:]
        assert text.strip().splitlines()[-1].startswith('[recorded] part: well %d ok' % k), text[-300:]
    rc, text = _run_export(out, f['man'], f['cmap'], f['ridx'], '--part', '--well_rank', '0')
    assert rc == 2 and 'exists' in text, (rc, text[-300:])
    rc, text = _run_export(out, f['man'], f['cmap'], f['ridx'], '--merge')
    assert rc == 0, text[-500:]
    a = open(os.path.join(f['ok_out'], 'recorded_windows_index.csv'), 'rb').read()
    b = open(os.path.join(out, 'recorded_windows_index.csv'), 'rb').read()
    assert a == b, 'merged index differs from the single run'
    assert text.strip().splitlines()[-1] == '[recorded] wrote 54 window(s) of 2 well(s); 0 well(s) refused'
    out2 = os.path.join(f['root'], 'out_parts_missing')
    rc, text = _run_export(out2, f['man'], f['cmap'], f['ridx'], '--part', '--well_rank', '0')
    assert rc == 0, text[-300:]
    rc, text = _run_export(out2, f['man'], f['cmap'], f['ridx'], '--merge')
    assert rc == 1 and 'well 1 REFUSED: no part' in text, (rc, text[-400:])
    assert text.strip().splitlines()[-1] == '[recorded] wrote 27 window(s) of 1 well(s); 1 well(s) refused'


def _stub_qsub(bindir, log):
    os.makedirs(bindir, exist_ok=True)
    q = os.path.join(bindir, 'qsub')
    with open(q, 'w') as fh:
        fh.write('#!/bin/bash\nn=$(( $(cat "%s" 2>/dev/null | wc -l) + 1000 ))\n'
                 'printf "%%s\\n" "$*" >> "%s"\n'
                 'if [[ " $* " == *" -J "* ]]; then echo "${n}[].stub"; else echo "${n}.stub"; fi\n'
                 % (log, log))
    os.chmod(q, 0o755)


def test_launcher():
    f = _ok_run()
    for path in (LAUNCH, JOB):
        p = subprocess.run(['bash', '-n', path], capture_output=True, text=True)
        assert p.returncode == 0, (path, p.stderr)
    camp = os.path.join(f['root'], 'campaign')
    bindir, log = os.path.join(f['root'], 'bin'), os.path.join(f['root'], 'qsub.log')
    _stub_qsub(bindir, log)
    env = dict(os.environ, CAMPAIGN=camp, OUT=os.path.join(f['root'], 'out_launch'),
               PATH=bindir + os.pathsep + os.environ['PATH'])
    p = subprocess.run(['bash', LAUNCH], env=dict(env, DRYRUN='1'), capture_output=True, text=True)
    assert p.returncode == 0 and '-J 0-1' in p.stdout and 'depend=afterany:<array id>' in p.stdout, \
        p.stdout + p.stderr
    assert not os.path.exists(log)
    p = subprocess.run(['bash', LAUNCH], env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    calls = open(log).read().strip().splitlines()
    assert len(calls) == 2, calls
    assert '-J 0-1' in calls[0] and 'MODE=part' in calls[0] and 'WORKERS=1' in calls[0], calls[0]
    assert 'depend=afterany:1000[].stub' in calls[1] and 'MODE=merge' in calls[1], calls[1]
    assert 'stop all : qdel 1000[].stub 1001.stub' in p.stdout, p.stdout
    # the job script's two modes, run here as the array task 1 and the merge would be
    out = os.path.join(f['root'], 'out_job_modes')
    jenv = dict(os.environ, CAMPAIGN=camp, REPO_DIR=HERE, SKIP_CONDA='1', OUT=out,
                EXPORT_ARGS='--manifest %s --cohort_map %s --sbix_dir %s --sbi_hpc_dir %s --t_win_s %r'
                % (f['man'], f['cmap'], SBIX, SBI_HPC, T_WIN), PYTHONDONTWRITEBYTECODE='1')
    jenv.pop('SBI_HPC_DIR', None)
    for k in ('0', '1'):
        p = subprocess.run(['bash', JOB], env=dict(jenv, MODE='part', PBS_ARRAY_INDEX=k),
                           capture_output=True, text=True)
        assert p.returncode == 0, (p.stdout[-500:], p.stderr[-500:])
        assert p.stdout.strip().splitlines()[-1] == '[recorded-job] part %s: export exit 0' % k
    p = subprocess.run(['bash', JOB], env=dict(jenv, MODE='merge'), capture_output=True, text=True)
    last = p.stdout.strip().splitlines()[-1]
    assert p.returncode == 3 and last.startswith('[recorded-job] export exit 0, figures exit '), \
        (p.returncode, last, p.stderr[-300:])
    a = open(os.path.join(f['ok_out'], 'recorded_windows_index.csv'), 'rb').read()
    assert a == open(os.path.join(out, 'recorded_windows_index.csv'), 'rb').read()


def test_bytes():
    for path in (EXPORT, JOB, LAUNCH, os.path.abspath(__file__)):
        b = open(path, 'rb').read()
        assert b.count(b'\r') == 0 and max(b) < 128, path


TESTS = [test_known_answer, test_reference, test_convergence, test_contract, test_determinism,
         test_refusals, test_job, test_parts, test_launcher, test_bytes]


def main():
    ok, why = _have_tools()
    import numpy, pandas, scipy   # noqa: F401
    print('python %s | numpy %s | pandas %s | scipy %s' % (sys.version.split()[0], numpy.__version__,
                                                          pandas.__version__, scipy.__version__))
    res = {'pass': 0, 'fail': 0, 'error': 0, 'todo': 0, 'skip': 0}
    msgs = []
    for t in TESTS:
        name = t.__name__
        try:
            if not ok and name != 'test_bytes':
                raise unittest.SkipTest(why)
            t()
            res['pass'] += 1
            print('PASS  %s' % name)
        except unittest.SkipTest as exc:
            res['skip'] += 1
            print('SKIP  %s (%s)' % (name, exc))
        except NotImplementedError:
            res['todo'] += 1
            print('TODO  %s' % name)
        except AssertionError as exc:
            res['fail'] += 1
            print('FAIL  %s' % name)
            msgs.append('%s: %s' % (name, exc))
        except Exception as exc:
            res['error'] += 1
            print('ERROR %s' % name)
            msgs.append('%s: %s: %s' % (name, type(exc).__name__, exc))
    for m in msgs:
        print('\n' + m[:3000])
    if _FIX.get('root'):
        shutil.rmtree(_FIX['root'], ignore_errors=True)
    print('-- %(pass)d pass, %(fail)d fail, %(error)d error, %(todo)d todo, %(skip)d skip' % res)
    return 1 if (res['fail'] or res['error'] or res['todo']) else 0


if __name__ == '__main__':
    sys.exit(main())
