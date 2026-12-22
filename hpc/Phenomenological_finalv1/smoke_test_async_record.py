#!/usr/bin/env python3
"""
smoke_test_async_record.py -- checks of SPEC Block 27 (specs/SPEC.md), part (a):
the record key async_receptor_scheme, which names the receptor rule of the
library that produced a run (Block 26), in both modes.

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
  R6  every tracked driver (HPC_*.py that names ASD_fun_BD_cpp) and sic_demo.py
      name the key; the eight older files compile, and the lines they gained
      since BEFORE_OLDER are pure ASCII (needs git)
  R7  cpp_standalone: two older drivers, 1 s, Full: Giulia/HPC_single_run.py
      with its own library and hpc/Multiple Sweeps/HPC_single_run.py with
      hpc/ASD_fun_BD_cpp.py write that library's scheme in the npz; the second
      with the library of PRE_RULE (no rule A) runs and writes no key

Run (from this folder; needs brian2, and a C++ compiler for R3, R4, R7):
    python3 smoke_test_async_record.py            (about 3 min)
    python3 smoke_test_async_record.py --no-sim   (R1, R2, R5, R6; seconds)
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
CONTRACT_COMMIT = '320087d'                # the drivers before Block 27
BEFORE_OLDER = '5c8c92a'                   # the older drivers before amendment 3
PRE_RULE = '5ce9071'                       # the last commit before rule A
HPC = os.path.dirname(HERE)
OLDER = ('Phenomenological_finalv1/Giulia/HPC_single_run.py', 'Phenomenological_finalv1/Giulia/HPC_main_sweep.py',
         'Phenomenological_finalv1/Burst Tests/HPC_main_sweep.py', 'Multiple Sweeps/HPC_single_run.py',
         'Multiple Sweeps/HPC_main_sweep.py', 'Single Test Run/HPC_single_run.py',
         'Single Test Run/TEST TIME/HPC_single_run_test.py', 'Phenomenological_finalv1/sic_demo.py')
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


def git(*argv):
    """Output (bytes) of one git command in the hpc folder, or None when it fails."""
    try:
        r = subprocess.run(('git', '-C', HPC) + argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except OSError:
        return None
    return r.stdout if r.returncode == 0 else None


def r6():
    print('\n[R6] every tracked driver writes the key')
    top, listed = git('rev-parse', '--show-toplevel'), git('ls-files', '--full-name', '-z', ':/')
    if top is None or listed is None:
        print('  (no git: the nine drivers named in SPEC Block 27)')
        paths = [os.path.join(HERE, n) for n in DRIVERS] + [os.path.join(HPC, p) for p in OLDER[:-1]]
    else:
        paths = [os.path.join(os.fsdecode(top.rstrip(b'\n')), os.fsdecode(p)) for p in listed.split(b'\0') if p]
        paths = [p for p in paths if os.path.basename(p).startswith('HPC_') and p.endswith('.py')]
    drivers, keyless = [], []
    for p in paths + [os.path.join(HERE, 'sic_demo.py')]:
        with open(p, 'rb') as fh:
            raw = fh.read()
        if b'ASD_fun_BD_cpp' in raw or os.path.basename(p) == 'sic_demo.py':
            drivers.append(p)
            if KEY.encode('ascii') not in raw.lower():
                keyless.append(p)
    check(len(drivers) >= 10 and not keyless, '%d files (nine drivers and sic_demo.py, or more), without the key: %s'
          % (len(drivers), keyless))
    for rel in OLDER:
        with open(os.path.join(HPC, rel), 'rb') as fh:
            raw = fh.read()
        try:
            compile(raw, rel, 'exec')
            error = None
        except SyntaxError as e:
            error = e
        check(error is None, '%s compiles%s' % (rel, '' if error is None else ': %s' % error))
        diff = git('diff', '-U0', '--no-color', '--no-ext-diff', BEFORE_OLDER, '--', rel)
        if diff is None:
            skip('%s: the lines gained since %s (git diff failed)' % (rel, BEFORE_OLDER))
            continue
        gained = [ln[1:] for ln in diff.split(b'\n') if ln.startswith(b'+') and not ln.startswith(b'+++ ')]
        check(gained and not non_ascii_lines(b'\n'.join(gained)),
              '%s: %d lines gained since %s, all pure ASCII' % (rel, len(gained), BEFORE_OLDER))


def r7(tmp):
    print('\n[R7] older drivers, 1 s, compiled')
    before = os.path.join(tmp, 'library_' + PRE_RULE)
    os.makedirs(before)
    library = git('show', '%s:hpc/ASD_fun_BD_cpp.py' % PRE_RULE)
    if library is not None:
        with open(os.path.join(before, 'ASD_fun_BD_cpp.py'), 'wb') as fh:
            fh.write(library)
        shutil.copy(os.path.join(HPC, 'synapse_pdist.csv'), before)
    giulia, sweeps = os.path.join(HERE, 'Giulia'), os.path.join(HPC, 'Multiple Sweeps')
    for k, (label, folder, lib) in enumerate((
            ('Giulia, its own library', giulia, giulia), ('Multiple Sweeps, hpc/ASD_fun_BD_cpp.py', sweeps, HPC),
            ('Multiple Sweeps, the library of %s' % PRE_RULE, sweeps, before))):
        if lib == before and library is None:
            skip('%s: git show failed' % label)
            continue
        cwd = os.path.join(tmp, 'older_%d' % k)
        os.makedirs(cwd)
        code, log = run([sys.executable, '-c', 'import sys; sys.path.insert(0, %r); import ASD_fun_BD_cpp as M; '
                         'print("SCHEME", getattr(M, "ASYNC_RECEPTOR_SCHEME", None))' % lib], cwd)
        want = log.split('SCHEME ')[-1].strip() if code == 0 else 'the library cannot be imported'
        want = None if want == 'None' else want
        argv = ['--out_dir', os.path.join(cwd, 'out'), '--lib_dir', lib, '--mode', 'Full', '--simtime', '1',
                '--Nn', '27', '--Na', '27', '--c_max', '150', '--conn_prob', '0.3', '--dpi', '50',
                '--syn_pdist_csv', os.path.join(HPC, 'synapse_pdist.csv')]
        # no --seed_run: the Multiple Sweeps driver passes it to device.run(seed=), which
        # Brian2 2.10.1 does not accept
        # the library's folder is on sys.path from the start: in pass 1 the Multiple
        # Sweeps driver imports the library before it looks at --lib_dir
        code, log = run([sys.executable, '-c', 'import sys; sys.path.insert(0, %r)\n' % lib
                         + DRIVE_SINGLE % dict(here=folder, argv=argv)], cwd)
        files = glob.glob(os.path.join(cwd, 'out', 'iter_*.npz'))
        if not check(code == 0 and len(files) == 1, '%s: exit %d, %d npz' % (label, code, len(files))):
            print(log[-3000:])
            continue
        got = npz_scheme(files[0])
        check(got == want and (want is None) == (lib == before),
              '%s: %s in the npz = %r (library: %r)' % (label, KEY, got, want))


def main():
    sys.path.insert(0, HERE)
    import ASD_fun_BD_cpp as M
    import HPC_single_run as R
    r1(R)
    r2()
    if '--no-sim' in sys.argv:
        skip('R3, R4, R7 (--no-sim)')
    elif shutil.which('g++') is None and shutil.which('c++') is None:
        skip('R3, R4, R7: no C++ compiler')
    else:
        tmp = tempfile.mkdtemp(prefix='async_record_')
        try:
            r3(tmp, M.ASYNC_RECEPTOR_SCHEME)
            r4(tmp, M.ASYNC_RECEPTOR_SCHEME)
            r7(tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    r5()
    r6()
    print('\nRESULT: %d passed, %d failed%s' % (RESULTS['passed'], RESULTS['failed'],
          (', %d skipped' % RESULTS['skipped']) if RESULTS['skipped'] else ''))
    return 0 if RESULTS['failed'] == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
