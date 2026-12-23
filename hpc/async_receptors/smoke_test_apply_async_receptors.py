#!/usr/bin/env python3
"""
smoke_test_apply_async_receptors.py -- checks of SPEC Block 27 (specs/SPEC.md),
part (b): apply_async_receptors.py, always called from its command line.

The files under test are the repository's real ones, in scratch folders. The
reference is synthetic: the root library with test text between the markers, so
no check depends on what Block 26 puts in the blocks (P9b excepted, whose
subject is the root library itself).

  P0  the tool's own --self-test
  P1  each status on a file built for it
  P2  report mode writes nothing and exits 3
  P3  --apply on an EARLIER file: only the blocks and their three empty lines
      are added; RULE A; compiles; permissions kept; one backup; a second
      --apply writes nothing
  P4  --apply on a STALE file replaces only the lines of the blocks
  P5  a file tracked by git: GIT CLONE, untouched; --allow-tracked patches it
  P6  HELD next to fresh campaign output (the folder or a child of it);
      --force-running, or older output, lets the patch through
  P7  a failure after the write restores the original bytes and says FAILED
  P8  exit codes 0, 1, 2, 3; the scan's depth and skipped folders
  P9  (a) the transplant on the three Hill copies of commit PRE_COMMIT; (b) the
      root copy of PRE_COMMIT with the root library of the working tree as
      reference gives the root library of the working tree without its
      identification comments (`# codes:` lines), byte for byte
  P10 pure ASCII, no CR in the tool and in this file
  P11 a keyless driver beside an EARLIER library, report mode: EARLIER, a
      NO KEY line, nothing written, exit 1
  P12 the same with --apply: row NO KEY, untouched; --allow-keyless-driver
      patches it and marks the driver (allowed)
  P13 a keyless driver beside a RULE A library: exit 1, counted in the verdict
      line; exit 0 once the driver names the key
  P14 which drivers belong to which library file
  P15 a misplaced block: REFUSED, never edited, no backup
  P16 a PATH that does not exist: no row, no verdict line, nothing written
  P17 the report on the hpc/ folder of this clone

Run (any Python >= 3.8, standard library only; a clone of the repository):
    python3 smoke_test_apply_async_receptors.py
Last line: RESULT: <n> passed, <m> failed[, <k> skipped]
"""
import difflib
import os
import shutil
import subprocess
import sys
import tempfile
import time
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import apply_async_receptors as T          # noqa: E402  (the contract's constants)

TOOL = os.path.join(HERE, 'apply_async_receptors.py')
REPO = os.path.dirname(os.path.dirname(HERE))
ROOT_LIB = 'hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py'
HILL_COPIES = ('hpc/ASD_fun_BD_cpp.py', ROOT_LIB, 'hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py')
PRE_COMMIT = 'b448e3b'                     # main without rule A (5ce9071 until main's Block 29 was merged, 2026-12-22)
NAME = 'ASD_fun_BD_cpp.py'
RESULTS = {'passed': 0, 'failed': 0, 'skipped': 0}

MODULE = [T.MODULE_BEGIN, "ASYNC_RECEPTOR_SCHEME = 'smoke-test'", '', '', 'def async_hill_function():',
          '    return None', T.MODULE_END]
OPERATION = [T.OPERATION_BEGIN, "    S.namespace['async_hill'] = async_hill_function()", T.OPERATION_END]


def check(cond, label):
    RESULTS['passed' if cond else 'failed'] += 1
    print('  %s %s' % ('ok  ' if cond else 'FAIL', label))
    return cond


def skip(label):
    RESULTS['skipped'] += 1
    print('  SKIP %s' % label)


def read(path):
    with open(path, 'rb') as fh:
        return fh.read()


def write(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'wb') as fh:
        fh.write(data if isinstance(data, bytes) else '\n'.join(data).encode('utf-8'))
    return path


def git_show(path):
    """Bytes of a file of PRE_COMMIT, or None (no git, no such commit)."""
    try:
        r = subprocess.run(['git', '-C', REPO, 'show', '%s:%s' % (PRE_COMMIT, path)],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except OSError:
        return None
    return r.stdout if r.returncode == 0 else None


def tool(*argv):
    """(exit status, {path: status}, output) of one call from the command line."""
    r = subprocess.run([sys.executable, TOOL] + list(argv), stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    rows = {}
    for ln in r.stdout.splitlines():
        if ' | ' in ln:
            head = ln.split(' | ')[0]
            rows[head[head.index('/'):]] = head[:head.index('/')].strip()
    return r.returncode, rows, r.stdout


def backups(path):
    d = os.path.dirname(path)
    return [os.path.join(d, n) for n in sorted(os.listdir(d))
            if n.startswith(os.path.basename(path) + '.bak-async-')]


def snapshot(folder):
    return {p: (read(p), os.stat(p).st_mtime_ns) for d, _, fs in os.walk(folder)
            for p in (os.path.join(d, f) for f in fs)}


def driver_lines(out):
    """[(driver path, the text after it)] of the NO KEY lines under the rows."""
    lines = [ln.strip()[len('NO KEY '):] for ln in out.splitlines() if ln.startswith(' ') and 'NO KEY ' in ln]
    return [tuple(ln.split(': ', 1)) for ln in lines]


def verdict(out):
    return [ln for ln in out.splitlines() if ln.startswith('verdict:')]


def compiles(path):
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            compile(read(path), path, 'exec')
        return True
    except SyntaxError:
        return False


def synthetic(lines, module, operation):
    """The library's lines with other blocks between (and with) its markers."""
    mb, me = lines.index(T.MODULE_BEGIN), lines.index(T.MODULE_END)
    ob, oe = lines.index(T.OPERATION_BEGIN), lines.index(T.OPERATION_END)
    return lines[:mb] + module + lines[me + 1:ob] + operation + lines[oe + 1:]


def p1_p2(tmp, ref, good, early):
    print('\n[P1] statuses; [P2] report mode')
    with open(os.path.join(REPO, 'ASN_fun_PRINCIPAL.py'), 'rb') as fh:
        principal = fh.read()
    e = early.decode('utf-8').split('\n')
    mb = good.index(T.MODULE_BEGIN)
    me = good.index(T.MODULE_END)
    cases = {
        'skip': (principal, 'SKIP'), 'early': (early, 'EARLIER'), 'ruleA': (good, 'RULE A'),
        'stale_text': ([ln.replace('smoke-test', 'older') for ln in good], 'STALE'),
        'misplaced': (good[:me + 1] + good[me + 2:], 'REFUSED'),        # one empty line, not two
        'crlf': (early.replace(b'\n', b'\r\n'), 'REFUSED'),
        'latin1': (early + b'# \xe9\n', 'REFUSED'),
        'no_end': ([ln for ln in good if ln != T.OPERATION_END], 'REFUSED'),
        'twice': (good + [T.MODULE_END], 'REFUSED'),
        'end_first': (good[:mb] + [T.MODULE_END] + good[mb + 1:me] + [T.MODULE_BEGIN] + good[me + 1:], 'REFUSED'),
        'no_anchor': ([ln.replace(T.ANCHOR_SYNAPSES, '    S = Synapses(N, N, eqs_Syn,') for ln in e], 'REFUSED'),
        'no_close': ([ln for ln in e if ln != T.ANCHOR_SYNAPSES_CLOSE], 'REFUSED'),
    }
    root = os.path.join(tmp, 'p1')
    paths = {k: write(os.path.join(root, k, NAME), v[0]) for k, v in cases.items()}
    before = snapshot(root)
    code, rows, out = tool('--reference', ref, root, ref)
    for k in sorted(cases):
        check(rows.get(paths[k]) == cases[k][1], 'P1 %s -> %s (want %s)' % (k, rows.get(paths[k]), cases[k][1]))
    check(rows.get(ref) == 'REFERENCE' and len(rows) == len(cases) + 1,
          'P1 the reference -> %s; %d rows for %d files' % (rows.get(ref), len(rows), len(cases) + 1))
    check(code == 1, 'P1 exit %d with refused files (want 1)' % code)
    code, rows, out = tool('--reference', ref, *[paths[k] for k in ('skip', 'early', 'ruleA', 'stale_text')])
    check(code == 3 and snapshot(root) == before,
          'P2 report mode: exit %d (want 3); every byte and modification time unchanged' % code)


def p3(tmp, ref, early):
    print('\n[P3] --apply on an EARLIER file')
    path = write(os.path.join(tmp, 'p3', NAME), early)
    os.chmod(path, 0o640)
    code, rows, out = tool('--reference', ref, '--apply', path)
    check((code, rows.get(path)) == (0, 'PATCHED'), 'exit %d, %s' % (code, rows.get(path)))
    diff = list(difflib.unified_diff(early.decode('utf-8').split('\n'), read(path).decode('utf-8').split('\n'),
                                     n=0, lineterm=''))[2:]
    removed = [d for d in diff if d.startswith('-')]
    hunks = '\n'.join(d for d in diff if not d.startswith('-')).split('@@ ')
    added = sorted(sorted(ln[1:] for ln in h.split('\n') if ln.startswith('+')) for h in hunks if '\n+' in h)
    want = sorted([sorted(MODULE + ['', '']), sorted([''] + OPERATION)])
    check(not removed and added == want,
          'the diff only adds lines: the module block + 2 empty lines, 1 empty line + the operation block')
    check(compiles(path) and os.stat(path).st_mode & 0o777 == 0o640, 'the result compiles; permissions kept')
    check([read(b) for b in backups(path)] == [early], 'one backup, equal to the original')
    before = snapshot(os.path.dirname(path))
    code, rows, out = tool('--reference', ref, '--apply', path)
    check((code, rows.get(path)) == (0, 'RULE A') and snapshot(os.path.dirname(path)) == before,
          'a second --apply: exit %d, %s, nothing written' % (code, rows.get(path)))


def p4(tmp, ref, good, lib_lines):
    print('\n[P4] --apply on a STALE file')
    older = synthetic(lib_lines, [T.MODULE_BEGIN, "ASYNC_RECEPTOR_SCHEME = 'older'", T.MODULE_END],
                      [T.OPERATION_BEGIN, '    pass', '    pass', T.OPERATION_END])
    mark = ['# a line only this copy has']
    path = write(os.path.join(tmp, 'p4', NAME), mark + older + mark)
    code, rows, out = tool('--reference', ref, '--apply', path)
    check((code, rows.get(path)) == (0, 'PATCHED') and read(path) == '\n'.join(mark + good + mark).encode('utf-8'),
          'exit %d, %s; only the lines of the blocks changed' % (code, rows.get(path)))


def p5(tmp, ref, early):
    print('\n[P5] a file tracked by git')
    clone = os.path.join(tmp, 'p5')
    path = write(os.path.join(clone, 'hpc', NAME), early)
    loose = write(os.path.join(clone, 'untracked', NAME), early)
    try:
        for cmd in (['git', 'init', '-q'], ['git', 'add', 'hpc/' + NAME]):
            subprocess.run(cmd, cwd=clone, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    except (OSError, subprocess.SubprocessError):
        skip('P5: git not usable here')
        return
    code, rows, out = tool('--reference', ref, path)
    check((code, rows.get(path)) == (1, 'GIT CLONE') and 'git pull' in out,
          'report: exit %d, %s, the remedy is printed' % (code, rows.get(path)))
    code, rows, out = tool('--reference', ref, '--apply', clone)
    check(code == 1 and rows == {path: 'GIT CLONE', loose: 'PATCHED'} and read(path) == early and not backups(path),
          '--apply: tracked %s and untouched, untracked in the same clone %s' % (rows.get(path), rows.get(loose)))
    link = os.path.join(tmp, 'p5_link', NAME)
    os.makedirs(os.path.dirname(link))
    os.symlink(path, link)
    code, rows, out = tool('--reference', ref, '--apply', link)
    check((code, rows.get(link)) == (1, 'GIT CLONE') and read(path) == early,
          'a link from outside to the tracked file: %s, untouched' % rows.get(link))
    code, rows, out = tool('--reference', ref, '--apply', '--allow-tracked', path)
    check((code, rows.get(path)) == (0, 'PATCHED'), '--allow-tracked: exit %d, %s' % (code, rows.get(path)))


def p6(tmp, ref, early):
    print('\n[P6] recent campaign output')

    def folder(name, age_h, child_age_h):
        path = write(os.path.join(tmp, 'p6', name, NAME), early)
        child = os.path.join(os.path.dirname(path), 'campaign_x', 'sweep_task0000')
        os.makedirs(child)
        for p, h in ((child, child_age_h), (os.path.dirname(child), age_h)):
            os.utime(p, (time.time() - h * 3600,) * 2)
        return path
    for name, ages in (('fresh', (0, 0)), ('fresh_child', (30, 1))):
        path = folder(name, *ages)
        code, rows, out = tool('--reference', ref, '--apply', path)
        check((code, rows.get(path)) == (1, 'HELD') and read(path) == early and not backups(path),
              '%s: exit %d, %s, untouched' % (name, code, rows.get(path)))
    code, rows, out = tool('--reference', ref, '--apply', '--force-running', path)
    check((code, rows.get(path)) == (0, 'PATCHED'), '--force-running: exit %d, %s' % (code, rows.get(path)))
    path = folder('old', 7, 7)
    code, rows, out = tool('--reference', ref, '--apply', '--recent-hours', '8', path)
    check((code, rows.get(path)) == (1, 'HELD'), 'output 7 h old, H = 8: %s' % rows.get(path))
    code, rows, out = tool('--reference', ref, '--apply', path)
    check((code, rows.get(path)) == (0, 'PATCHED'), 'output 7 h old, H = 6 (default): %s' % rows.get(path))


def p7(tmp, lib_lines, early):
    print('\n[P7] a failure after the write')
    bad = write(os.path.join(tmp, 'p7_ref', NAME), synthetic(lib_lines, MODULE, [
        T.OPERATION_BEGIN, '    this does not compile', T.OPERATION_END]))
    path = write(os.path.join(tmp, 'p7', NAME), early)
    code, rows, out = tool('--reference', bad, '--apply', path)
    check((code, rows.get(path)) == (1, 'FAILED') and read(path) == early and 'does not compile' in out,
          'exit %d, %s, original bytes in place' % (code, rows.get(path)))
    check(sorted(os.listdir(os.path.dirname(path))) == sorted([NAME] + [os.path.basename(b) for b in backups(path)]),
          'no temporary file left')


def p8(tmp, ref, good, early):
    print('\n[P8] exit codes and the scan')
    a = write(os.path.join(tmp, 'p8', 'ok', NAME), good)
    b = write(os.path.join(tmp, 'p8', 'early', NAME), early)
    check(tool('--reference', ref, a, ref)[0] == 0, 'exit 0: RULE A and REFERENCE')
    check(tool('--reference', ref, a, b)[0] == 3, 'exit 3: an EARLIER file in report mode')
    empty = os.path.join(tmp, 'p8', 'empty')
    os.makedirs(empty)
    check(tool('--reference', ref, empty)[0] == 1, 'exit 1: no file found')
    code, rows, out = tool('--reference', ref, '--apply', b, os.path.join(tmp, 'nowhere'))
    check(code == 1 and read(b) == early, 'exit 1: a missing root (nothing done)')
    for label, lines in (('a missing marker', [ln for ln in good if ln != T.MODULE_END]),
                         ('a duplicated marker', good + [T.MODULE_END]),
                         ('non-ASCII text in a block', [ln + ' # \u00b5' if 'smoke-test' in ln else ln for ln in good]),
                         ('CR bytes', [ln + '\r' for ln in good])):
        bad = write(os.path.join(tmp, 'p8', 'bad_ref.py'), lines)
        check(tool('--reference', bad, '--apply', b)[0] == 2 and read(b) == early, 'exit 2: reference with %s' % label)
    check(tool('--reference', os.path.join(tmp, 'nowhere'), b)[0] == 2, 'exit 2: no reference file')
    check(tool('--reference', ref, '--recent-hours', 'nan', b)[0] == 2 and tool('--no-such-option')[0] == 2,
          'exit 2: bad arguments')
    scan = os.path.join(tmp, 'p8_scan')
    want = [write(os.path.join(scan, *(['d'] * n + [NAME])), good) for n in (0, 1, 6)]
    write(os.path.join(scan, *(['d'] * 7 + [NAME])), good)
    for d in ('campaign_a', 'scratch1', 'mea_out_b', '.hidden', '__pycache__'):
        write(os.path.join(scan, d, NAME), good)
    write(os.path.join(scan, 'd', 'other.py'), good)
    check(sorted(tool('--reference', ref, scan)[1]) == sorted(want),
          'the scan finds depth 0 to 6, not 7, and skips campaign_*, scratch*, mea_out*, hidden, __pycache__')
    check(sorted(tool('--reference', ref, '--max-depth', '1', scan)[1]) == sorted(want[:2]), '--max-depth 1')


def p9(tmp, ref):
    print('\n[P9] the three Hill copies of %s' % PRE_COMMIT)
    old = {p: git_show(p) for p in HILL_COPIES}
    if None in old.values():
        skip('P9: git show %s failed' % PRE_COMMIT)
        return
    for k, p in enumerate(HILL_COPIES):
        path = write(os.path.join(tmp, 'p9', str(k), NAME), old[p])
        code, rows, out = tool('--reference', ref, '--apply', path)
        again = tool('--reference', ref, path)[1].get(path)
        check((code, rows.get(path), again) == (0, 'PATCHED', 'RULE A') and compiles(path),
              '%s: %s, then %s; compiles' % (p, rows.get(path), again))
    root = os.path.join(REPO, ROOT_LIB)
    path = write(os.path.join(tmp, 'p9', 'root', NAME), old[ROOT_LIB])
    code, rows, out = tool('--reference', root, '--apply', path)
    # Block 27, amendment 4: identification comments (`# codes:` lines, Block 31)
    # are neither compared nor transplanted, so they are removed from the
    # working tree's library before the byte comparison.
    plain = b'\n'.join(ln for ln in read(root).split(b'\n') if not ln.lstrip(b' ').startswith(b'# codes:'))
    check((code, rows.get(path)) == (0, 'PATCHED') and read(path) == plain,
          'root copy of %s + the blocks of the working tree = the working tree\'s root library '
          'without its identification comments, byte for byte' % PRE_COMMIT)


def p10():
    print('\n[P10] bytes')
    for p in (TOOL, os.path.abspath(__file__)):
        raw = read(p)
        check(b'\r' not in raw and max(raw) < 128, '%s: no CR, pure ASCII' % os.path.basename(p))


KEYLESS = b'from ASD_fun_BD_cpp import Neuronal_Network\n'
NO_KEY = 'does not write async_receptor_scheme'


def p11_p12(tmp, ref, early):
    print('\n[P11] [P12] a keyless driver beside an EARLIER library')
    folder = os.path.join(tmp, 'p11')
    path = write(os.path.join(folder, NAME), early)
    driver = write(os.path.join(folder, 'HPC_single_run.py'), KEYLESS)
    before = snapshot(folder)
    for label, argv, want in (('P11 report', [], 'EARLIER'), ('P12 --apply', ['--apply'], 'NO KEY')):
        code, rows, out = tool('--reference', ref, *argv + [path])
        check((code, rows) == (1, {path: want}) and driver_lines(out) == [(driver, NO_KEY)],
              '%s: exit %d, %s, driver lines %s' % (label, code, rows.get(path), driver_lines(out)))
        check(snapshot(folder) == before, '%s: no byte or modification time changed, no backup' % label)
    os.makedirs(os.path.join(folder, 'campaign_x'))
    check(tool('--reference', ref, '--apply', path)[1] == {path: 'NO KEY'}, 'P12 NO KEY is tested before HELD')
    os.rmdir(os.path.join(folder, 'campaign_x'))
    code, rows, out = tool('--reference', ref, '--allow-keyless-driver', path)
    check((code, rows) == (3, {path: 'EARLIER'}) and snapshot(folder) == before,
          'report with --allow-keyless-driver: exit %d (want 3), %s' % (code, rows.get(path)))
    code, rows, out = tool('--reference', ref, '--apply', '--allow-keyless-driver', path)
    check((code, rows) == (0, {path: 'PATCHED'}) and driver_lines(out) == [(driver, NO_KEY + ' (allowed)')]
          and [read(b) for b in backups(path)] == [early] and read(driver) == KEYLESS,
          'P12 --allow-keyless-driver: exit %d, %s, driver lines %s' % (code, rows.get(path), driver_lines(out)))
    stale = write(os.path.join(tmp, 'p12_stale', NAME), read(path).replace(b'smoke-test', b'older'))
    write(os.path.join(tmp, 'p12_stale', 'HPC_x.py'), KEYLESS)
    before = snapshot(os.path.dirname(stale))
    code, rows, out = tool('--reference', ref, '--apply', stale)
    check((code, rows) == (1, {stale: 'NO KEY'}) and snapshot(os.path.dirname(stale)) == before,
          'P12 a STALE file with a keyless driver: exit %d, %s, untouched' % (code, rows.get(stale)))
    link = os.path.join(tmp, 'p12_link', NAME)
    os.makedirs(os.path.dirname(link))
    os.symlink(stale, link)
    check(tool('--reference', ref, '--apply', link)[1] == {link: 'NO KEY'},
          'P12 a link to it from another folder: NO KEY')


def p13(tmp, ref, good):
    print('\n[P13] a keyless driver beside a RULE A library')
    path = write(os.path.join(tmp, 'p13', NAME), good)
    driver = write(os.path.join(tmp, 'p13', 'HPC_main_sweep.py'), KEYLESS)
    code, rows, out = tool('--reference', ref, path)
    check((code, rows) == (1, {path: 'RULE A'}) and driver_lines(out) == [(driver, NO_KEY)],
          'exit %d, %s, driver lines %s' % (code, rows.get(path), driver_lines(out)))
    check(len(verdict(out)) == 1 and 'keyless drivers 1' in verdict(out)[0]
          and 'NO COPY RUNS' not in verdict(out)[0], verdict(out)[0])
    write(driver, KEYLESS + b'from ASD_fun_BD_cpp import ASYNC_RECEPTOR_SCHEME\n')
    code, rows, out = tool('--reference', ref, path)
    check((code, rows) == (0, {path: 'RULE A'}) and 'NO KEY' not in out and 'keyless' not in out,
          'the driver names the key: exit %d, no such line' % code)


def p14(tmp, ref, good, early):
    print('\n[P14] which drivers belong to which library file')
    root = os.path.join(tmp, 'p14')
    parent, child = write(os.path.join(root, NAME), good), write(os.path.join(root, 'a', 'own', NAME), good)
    deep = write(os.path.join(root, 'a', 'b', 'c', 'HPC_deep.py'), KEYLESS)
    own = [write(os.path.join(root, 'a', 'own', *rel), KEYLESS) for rel in (('HPC_own.py',), ('z', 'HPC_z.py'))]
    for rel in ('campaign_x/HPC_a.py', 'scratch_y/HPC_a.py', 'run_model.py'):
        write(os.path.join(root, *rel.split('/')), KEYLESS)
    write(os.path.join(root, 'HPC_notes.py'), b'# no library here\n')
    under = {}
    code, rows, out = tool('--reference', ref, root)
    for ln in out.splitlines():
        if ' | ' in ln:
            current = under.setdefault(ln[ln.index('/'):].split(' | ')[0], [])
        elif ln.startswith(' '):
            current += [d for d, _ in driver_lines(ln)]
    check(under == {parent: [deep], child: own}, 'parent: %d driver, child: %d drivers, no other'
          % (len(under.get(parent, [])), len(under.get(child, []))))
    check(code == 1 and 'keyless drivers 3' in verdict(out)[0], 'exit %d; %s' % (code, verdict(out)[0]))
    check(not driver_lines(tool('--reference', ref, '--max-depth', '2', parent)[2])
          and len(driver_lines(tool('--reference', ref, '--max-depth', '3', parent)[2])) == 1,
          'the driver three folders down needs --max-depth 3')
    for name, data in (('skip', b'pass\n'), ('refused', early.replace(b'\n', b'\r\n'))):
        path = write(os.path.join(tmp, 'p14_' + name, NAME), data)
        write(os.path.join(tmp, 'p14_' + name, 'HPC_a.py'), KEYLESS)
        code, rows, out = tool('--reference', ref, path)
        check(rows == {path: name.upper()} and not driver_lines(out), 'a %s file: its drivers are not listed'
              % name.upper())


def p15(tmp, ref, good):
    print('\n[P15] a misplaced block')
    mb, me = good.index(T.MODULE_BEGIN), good.index(T.MODULE_END)
    ob, oe = good.index(T.OPERATION_BEGIN), good.index(T.OPERATION_END)
    for name, lines in (('module block at the end', good[:mb] + good[me + 1:] + good[mb:me + 1]),
                        ('the same, with another text', good[:mb] + good[me + 1:]
                         + [ln.replace('smoke-test', 'older') for ln in good[mb:me + 1]]),
                        ('operation block at the end', good[:ob] + good[oe + 1:] + good[ob:oe + 1])):
        path = write(os.path.join(tmp, 'p15', name.replace(' ', '_'), NAME), lines)
        before = snapshot(os.path.dirname(path))
        for argv in ([], ['--apply']):
            code, rows, out = tool('--reference', ref, *argv + [path])
            check((code, rows) == (1, {path: 'REFUSED'}) and 'misplaced block: restore the file by hand' in out
                  and snapshot(os.path.dirname(path)) == before,
                  '%s, %s: exit %d, %s, untouched, no backup' % (name, argv or 'report', code, rows.get(path)))


def p16(tmp, ref, early):
    print('\n[P16] a PATH that does not exist')
    path = write(os.path.join(tmp, 'p16', NAME), early)
    nowhere = os.path.join(tmp, 'p16', 'nowhere')
    before = snapshot(os.path.dirname(path))
    for argv in ([path, nowhere], ['--apply', path, nowhere]):
        code, rows, out = tool('--reference', ref, *argv)
        check(code == 1 and not rows and not verdict(out) and nowhere in out
              and snapshot(os.path.dirname(path)) == before,
              '%s: exit %d, no row, no verdict line, nothing written' % (argv[0] if len(argv) == 3 else 'report', code))


def p17():
    print('\n[P17] the hpc/ folder of this clone')
    if git_show(ROOT_LIB) is None:
        skip('P17: not in a clone')
        return
    code, rows, out = tool(os.path.join(REPO, 'hpc'))
    check(code == 0 and sorted(rows.values()) == ['REFERENCE', 'RULE A', 'RULE A'] and 'NO KEY' not in out,
          'exit %d, %s, %d NO KEY lines' % (code, sorted(rows.values()), len(driver_lines(out))))


def main():
    print('[P0] --self-test')
    code, _, out = tool('--self-test')
    if not check(code == 0 and out.rstrip().endswith('SELF-TEST: PASS'), '--self-test passes (exit %d)' % code):
        print(out)
    early = git_show(HILL_COPIES[0])
    lib_lines = read(os.path.join(REPO, ROOT_LIB)).decode('utf-8').split('\n')
    good = synthetic(lib_lines, MODULE, OPERATION)
    tmp = os.path.realpath(tempfile.mkdtemp(prefix='async_apply_'))
    try:
        ref = write(os.path.join(tmp, 'ref', NAME), good)
        if early is None:
            skip('P1 to P9, P11 to P16: git show %s failed' % PRE_COMMIT)
        else:
            p1_p2(tmp, ref, good, early)
            p3(tmp, ref, early)
            p4(tmp, ref, good, lib_lines)
            p5(tmp, ref, early)
            p6(tmp, ref, early)
            p7(tmp, lib_lines, early)
            p8(tmp, ref, good, early)
            p9(tmp, ref)
            p11_p12(tmp, ref, early)
            p13(tmp, ref, good)
            p14(tmp, ref, good, early)
            p15(tmp, ref, good)
            p16(tmp, ref, early)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    p10()
    p17()
    print('\nRESULT: %d passed, %d failed%s' % (RESULTS['passed'], RESULTS['failed'],
          (', %d skipped' % RESULTS['skipped']) if RESULTS['skipped'] else ''))
    return 0 if RESULTS['failed'] == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
