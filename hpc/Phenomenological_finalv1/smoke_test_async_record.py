#!/usr/bin/env python3
"""
smoke_test_async_record.py -- checks of SPEC Block 24 (specs/SPEC.md), part (a):
the record key async_receptor_scheme, which names the receptor rule of the
library that produced a run (Block 23), in both modes.

  R1  async_receptor_record_keys: 'x' -> {'async_receptor_scheme': 'x'};
      None and '' raise ValueError
  R2  the source of each driver: ASYNC_RECEPTOR_SCHEME is imported from the
      library in the statement that brings SIC_SCHEME, and every record (a
      dict or a savez call) that unpacks sic_record_keys or
      astro_ic_record_keys unpacks async_receptor_record_keys too; the results
      dictionary of build_and_run holds it as well
  R3  cpp_standalone: HPC_single_run.main() with its figures switched off (the
      3-D figure fails at random, SPEC section 8), 2 s, Full and Neuronal: the
      npz holds the library's scheme and run_summary.txt names it
  R4  cpp_standalone: HPC_main_sweep.py, one topology, 2 workers, 1 s, Full
      (synapse axes swept): every iter_*.json and iter_*.npz holds the library's scheme
  R5  no CR in the two drivers and this file; this file is pure ASCII; every
      line of a driver with a non-ASCII byte is in the driver of
      CONTRACT_COMMIT (needs git)

Run (from this folder; needs brian2, and a C++ compiler for R3 and R4):
    python3 smoke_test_async_record.py            (about 2 min)
    python3 smoke_test_async_record.py --no-sim   (R1, R2, R5; seconds)
Last line: RESULT: <n> passed, <m> failed[, <k> skipped]
"""
import ast
import glob
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVERS = ('HPC_single_run.py', 'HPC_main_sweep.py')
CONTRACT_COMMIT = '320087d'                # the drivers before Block 24
KEY = 'async_receptor_scheme'
NEW = 'async_receptor_record_keys'
OLD = {'sic_record_keys', 'astro_ic_record_keys'}
RESULTS = {'passed': 0, 'failed': 0, 'skipped': 0}
NETWORK = ['--density', '1200', '--density_astro', '1200', '--c_max', '150', '--conn_rule', 'flat',
           '--topology_mode', 'wallach', '--dpi', '50']


def check(cond, label):
    RESULTS['passed' if cond else 'failed'] += 1
    print('  %s %s' % ('ok  ' if cond else 'FAIL', label))
    return cond


def skip(label):
    RESULTS['skipped'] += 1
    print('  SKIP %s' % label)


def r1(R):
    print('\n[R1] async_receptor_record_keys')
    check(R.async_receptor_record_keys('x') == {KEY: 'x'}, "'x' -> {%r: 'x'}" % KEY)
    for bad in (None, ''):
        try:
            R.async_receptor_record_keys(bad)
            raised = False
        except ValueError:
            raised = True
        check(raised, '%r raises ValueError' % (bad,))


def unpacked_helpers(node):
    """Names of the functions called in the ** entries of a dict or a call."""
    if isinstance(node, ast.Dict):
        values = [v for k, v in zip(node.keys, node.values) if k is None]
    elif isinstance(node, ast.Call):
        values = [k.value for k in node.keywords if k.arg is None]
    else:
        return set()
    return {c.func.id for v in values for c in ast.walk(v)
            if isinstance(c, ast.Call) and isinstance(c.func, ast.Name)}


def r2():
    print('\n[R2] the source of the drivers')
    for name, n_records, n_new in ((DRIVERS[0], 1, 2), (DRIVERS[1], 2, 2)):
        with open(os.path.join(HERE, name), encoding='utf-8') as fh:
            tree = ast.parse(fh.read())
        imports = [{a.name for a in n.names} for n in ast.walk(tree)
                   if isinstance(n, ast.ImportFrom) and n.module == 'ASD_fun_BD_cpp']
        imports = [names for names in imports if 'SIC_SCHEME' in names]
        check(len(imports) == 1 and 'ASYNC_RECEPTOR_SCHEME' in imports[0],
              '%s: ASYNC_RECEPTOR_SCHEME imported with SIC_SCHEME from the library' % name)
        helpers = [unpacked_helpers(n) for n in ast.walk(tree)]
        old = [h for h in helpers if h & OLD]
        new = [h for h in helpers if NEW in h]
        check(len(old) == n_records and all(NEW in h for h in old),
              '%s: %d of %d records with the older helpers unpack %s (want %d)'
              % (name, sum(NEW in h for h in old), len(old), NEW, n_records))
        check(len(new) == n_new, '%s: %d records unpack it in all (want %d%s)'
              % (name, len(new), n_new, ': the npz and the results dictionary' if name == DRIVERS[0] else ''))


DRIVE_SINGLE = r'''
import sys
sys.path.insert(0, %(here)r)
import HPC_single_run as R
for _f in ('plot_spatial_layout', 'plot_3d_layered_topology', 'plot_neuronal_raster',
           'plot_astrocyte_raster'):
    setattr(R, _f, lambda *a, **k: None)
sys.argv = ['HPC_single_run.py'] + %(argv)r
R.main()
'''


def run(cmd, cwd, timeout=900):
    """(exit status, output); past the timeout the process and its workers are
    killed (a sweep whose worker died waits for ever) and the status is not 0."""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
                         cwd=cwd, start_new_session=True)
    try:
        log = p.communicate(timeout=timeout)[0]
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        log = p.communicate()[0] + '\nTIMEOUT after %d s' % timeout
    return p.returncode, log


def npz_scheme(path):
    with np.load(path) as z:
        return str(z[KEY]) if KEY in z.files else None


def r3(tmp, scheme):
    print('\n[R3] HPC_single_run.main(), 2 s, compiled')
    for mode in ('Full', 'Neuronal'):
        out = os.path.join(tmp, 'single_' + mode)
        argv = ['--out_dir', out, '--lib_dir', HERE, '--mode', mode, '--simtime', '2',
                '--conn_prob', '0.2', '--seed_run', '7'] + NETWORK
        code, log = run([sys.executable, '-c', DRIVE_SINGLE % dict(here=HERE, argv=argv)], tmp)
        files = glob.glob(os.path.join(out, 'iter_*.npz'))
        if not check(code == 0 and len(files) == 1, '%s: exit %d, %d npz' % (mode, code, len(files))):
            print(log[-3000:])
            continue
        got = npz_scheme(files[0])
        check(got == scheme, '%s: the npz holds %s = %r (library: %r)' % (mode, KEY, got, scheme))
        with open(os.path.join(out, 'run_summary.txt')) as fh:
            lines = [ln.strip() for ln in fh if scheme in ln]
        check(len(lines) == 1, '%s: run_summary.txt names it: %s' % (mode, lines))


def r4(tmp, scheme):
    print('\n[R4] HPC_main_sweep.py, one topology, 2 workers, 1 s, compiled')
    out = os.path.join(tmp, 'sweep')
    # --sweep_group synapse: the astrocyte axes stay nominal. For some draws of
    # them (group 'all', --seed_master 5) astro_driven_state (SPEC Block 13)
    # never returns, which is not this block's subject.
    code, log = run([sys.executable, os.path.join(HERE, 'HPC_main_sweep.py'), '--out_dir', out,
                     '--lib_dir', HERE, '--mode', 'Full', '--n_topologies', '1', '--n_workers', '2',
                     '--n_params_per_worker', '1', '--sweep_group', 'synapse', '--simtime', '1', '--conn_prob_lo', '0.2',
                     '--conn_prob_hi', '0.2', '--seed_master', '5',
                     '--scratch_root', os.path.join(tmp, 'scratch')] + NETWORK, tmp)
    npz = sorted(glob.glob(os.path.join(out, 'topo_*', 'iter_*.npz')))
    side = sorted(glob.glob(os.path.join(out, 'topo_*', 'iter_*.json')))
    if not check(code == 0 and len(npz) == len(side) == 2,
                 'exit %d, %d npz and %d json (want 2 and 2)' % (code, len(npz), len(side))):
        print(log[-3000:])
        return
    check([npz_scheme(p) for p in npz] == [scheme] * 2, 'every npz holds %s = %r' % (KEY, scheme))
    got = []
    for p in side:
        with open(p) as fh:
            got.append(json.load(fh).get(KEY))
    check(got == [scheme] * 2, 'every json holds it: %s' % got)


def non_ascii_lines(raw):
    return [ln for ln in raw.split(b'\n') if any(b > 127 for b in ln)]


def r5():
    print('\n[R5] bytes')
    for name in DRIVERS + (os.path.basename(__file__),):
        with open(os.path.join(HERE, name), 'rb') as fh:
            raw = fh.read()
        check(b'\r' not in raw, '%s: %d CR (want 0)' % (name, raw.count(b'\r')))
        odd = non_ascii_lines(raw)
        if name not in DRIVERS:
            check(not odd, '%s: %d lines with non-ASCII bytes (want 0)' % (name, len(odd)))
            continue
        try:
            r = subprocess.run(['git', '-C', HERE, 'show', '%s:./%s' % (CONTRACT_COMMIT, name)],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            old = r.stdout if r.returncode == 0 else None
        except OSError:
            old = None
        if old is None:
            skip('%s: non-ASCII lines against %s (git show failed)' % (name, CONTRACT_COMMIT))
            continue
        before = set(non_ascii_lines(old))
        new = [ln for ln in odd if ln not in before]
        check(not new, '%s: %d lines with non-ASCII bytes, %d of them not in the driver of %s (want 0)'
              % (name, len(odd), len(new), CONTRACT_COMMIT))


def main():
    sys.path.insert(0, HERE)
    import ASD_fun_BD_cpp as M
    import HPC_single_run as R
    r1(R)
    r2()
    if '--no-sim' in sys.argv:
        skip('R3, R4 (--no-sim)')
    elif shutil.which('g++') is None and shutil.which('c++') is None:
        skip('R3, R4: no C++ compiler')
    else:
        tmp = tempfile.mkdtemp(prefix='async_record_')
        try:
            r3(tmp, M.ASYNC_RECEPTOR_SCHEME)
            r4(tmp, M.ASYNC_RECEPTOR_SCHEME)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    r5()
    print('\nRESULT: %d passed, %d failed%s' % (RESULTS['passed'], RESULTS['failed'],
          (', %d skipped' % RESULTS['skipped']) if RESULTS['skipped'] else ''))
    return 0 if RESULTS['failed'] == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
