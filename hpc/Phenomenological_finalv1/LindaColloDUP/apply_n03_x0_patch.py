#!/usr/bin/env python3
"""
apply_n03_x0_patch.py -- the box of x0 of campaign lcdup15 n03 in HPC_main_sweep.py.

Run ONCE, inside the LindaColloDUP folder, on its own copy of the pipeline
(copied from the clone's root folder, APPLY_LCDUP.txt step 0). Never run it
on the root file.

Decided 2026-12-23 (decision log D-047, with D-031; specs/SPEC.md Block 30):
campaign lcdup15_rho1300_neur_n03 draws x0, the fraction of the vesicle pool
released by one asynchronous quantum (dimensionless), from [0.01, 0.5]
instead of the registry's [0.05, 0.5]. The patch changes the lower bound of
that one row of PARAM_BOUNDS and nothing else. Everything derived from
PARAM_BOUNDS follows when the module is imported: LOG_PARAMS (the row spans
0.5 / 0.01 = 50, so it stays log-uniform, as it was with 0.5 / 0.05 = 10),
PARAM_BOUNDS_THETA, and the axis declaration written into job_args.json.

The row is found inside the block "PARAM_BOUNDS = np.array([ ... ])" by its
comment "# 17 x0"; it must appear there exactly once and hold the registry
box. It is verified before anything is written. Then the script writes a
timestamped backup, writes through a temporary file, re-reads the result,
checks the row and compiles it, and restores the backup if anything fails.
Running it again on a patched file changes nothing. It follows
apply_box_patch.py in every respect but the bound it changes.

Usage (login node, any python3; no numpy needed):
    python3 apply_n03_x0_patch.py --check        # row only, writes nothing
    python3 apply_n03_x0_patch.py                # patch ./HPC_main_sweep.py
    python3 apply_n03_x0_patch.py --file PATH    # patch another copy
    python3 apply_n03_x0_patch.py --self-test    # embedded fixture, no file touched
Exit status: 0 = patched or already patched; 1 = refused (nothing written).
"""
import argparse
import os
import py_compile
import re
import shutil
import sys
import tempfile
import time

MARK = '[LindaColloDUP n03 x0 2026-12-23]'
INDEX = 17
NAME = 'x0'
# registry box and n03 box, natural units (dimensionless)
OLD_BOX = (0.05, 0.5)
NEW_BOX = (0.01, 0.5)
NEW_LO_TEXT = '0.01'

BLOCK = re.compile(r"^PARAM_BOUNDS\s*=\s*np\.array\(\[[ \t]*\n(?P<body>.*?)^\][ \t]*,[ \t]*dtype", re.M | re.S)
ROW = re.compile(r"^(?P<indent>[ \t]*)\((?P<lo>[ \t]*[-+0-9.eE]+[ \t]*),(?P<hi>[ \t]*[-+0-9.eE]+[ \t]*)\)"
                 r"(?P<sep>[ \t]*,[ \t]*)(?P<comment>#[ \t]*%d[ \t]+%s(?![A-Za-z0-9_])[^\n]*)$"
                 % (INDEX, re.escape(NAME)), re.M)


def _close(a, b):
    return abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b))


def find_row(text):
    """Return (block_start, match, problems); the match is relative to the block body."""
    blocks = list(BLOCK.finditer(text))
    if len(blocks) != 1:
        return None, None, ['PARAM_BOUNDS = np.array([...]) block found %d times (need exactly 1)'
                            % len(blocks)]
    hits = list(ROW.finditer(blocks[0].group('body')))
    if len(hits) != 1:
        return None, None, ['%s: row "# %d %s" found %d times inside PARAM_BOUNDS (need exactly 1)'
                            % (NAME, INDEX, NAME, len(hits))]
    return blocks[0].start('body'), hits[0], []


def row_box(m):
    return float(m.group('lo')), float(m.group('hi'))


def patch_text(text):
    """Return (new_text, status, problems). status in {'patched', 'already', 'refused'}."""
    n_mark = text.count(MARK)
    start, m, problems = find_row(text)
    if problems:
        return text, 'refused', problems
    got = row_box(m)
    at_new = _close(got[0], NEW_BOX[0]) and _close(got[1], NEW_BOX[1])
    at_old = _close(got[0], OLD_BOX[0]) and _close(got[1], OLD_BOX[1])
    if n_mark:
        if n_mark == 1 and MARK in m.group('comment') and at_new:
            return text, 'already', []
        return text, 'refused', ['%d marker(s) present but the row does not hold the target box with '
                                 'the marker on it; restore the pre-patch copy before re-running' % n_mark]
    if at_new:
        return text, 'refused', ['%s already holds [%g, %g] without this patch\'s marker; refusing to '
                                 'guess (copy the pipeline again, APPLY_LCDUP.txt step 0)'
                                 % (NAME, got[0], got[1])]
    if not at_old:
        return text, 'refused', ['%s holds [%g, %g], expected the registry box [%g, %g]'
                                 % (NAME, got[0], got[1], OLD_BOX[0], OLD_BOX[1])]
    lo_raw = m.group('lo')
    core = lo_raw.strip()
    lead = lo_raw[:len(lo_raw) - len(lo_raw.lstrip())]
    trail = lo_raw[len(lo_raw.rstrip()):]
    lo_new = lead + NEW_LO_TEXT.rjust(len(core)) + trail
    line = (m.group('indent') + '(' + lo_new + ',' + m.group('hi') + ')' + m.group('sep')
            + m.group('comment').rstrip() + '  ' + MARK)
    a, b = start + m.start(), start + m.end()
    return text[:a] + line + text[b:], 'patched', []


def describe(text):
    _, m, problems = find_row(text)
    if problems:
        return 'row not found'
    return '%s [%g, %g]' % ((NAME,) + row_box(m))


def apply_to_file(path, check_only=False):
    raw = open(path, 'rb').read()
    if b'\r' in raw:
        print('REFUSED: %s contains CR bytes (CRLF line endings); fix with  '
              "sed -i 's/\\r$//' %s  and re-run" % (path, path))
        return 1
    try:
        text = raw.decode('utf-8')
    except UnicodeDecodeError as e:
        print('REFUSED: %s is not valid UTF-8 (%s) -- transfer corruption?' % (path, e))
        return 1
    new, status, problems = patch_text(text)
    if status == 'already':
        print('ALREADY PATCHED: %s (%s); nothing written' % (path, describe(text)))
        return 0
    if status == 'refused':
        print('REFUSED: nothing written to %s' % path)
        for p in problems:
            print('  - ' + p)
        return 1
    if check_only:
        print('CHECK OK: the row found once with the registry box in %s (%s); nothing written '
              '(--check)' % (path, describe(text)))
        return 0
    stamp = time.strftime('%Y%m%d_%H%M%S')
    backup = '%s.bak-n03x0-%s' % (path, stamp)
    shutil.copy2(path, backup)
    d = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(prefix='.n03x0_patch_', dir=d)
    with os.fdopen(fd, 'wb') as fh:
        fh.write(new.encode('utf-8'))
    shutil.copymode(path, tmp)          # keep the original permissions (mkstemp gives 0600)
    os.replace(tmp, path)
    back = open(path, 'rb').read().decode('utf-8')
    ok = back == new and patch_text(back)[1] == 'already'
    try:
        py_compile.compile(path, doraise=True)
    except py_compile.PyCompileError as e:
        ok = False
        print('compile failed: %s' % e)
    if not ok:
        shutil.copy2(backup, path)
        print('FAILED: verification failed; original restored from %s' % backup)
        return 1
    print('PATCHED: %s  (%s; backup %s)' % (path, describe(back), backup))
    return 0


_FIXTURE = (
    "import numpy as np\n"
    "# x0 outside the block must never be touched: (0.05, 0.5), # 17 x0\n"
    "PARAM_BOUNDS = np.array([\n"
    "    (3.0,    15.0),     # 0  Sigma      [mV]   noise amplitude\n"
    "    (0.005,   10.0),    # 16 delta_gA   [nS]\n"
    "    (0.05,   0.5),      # 17 x0         [dimensionless]  quantal vesicle size\n"
    "    (0.05,   0.5),      # 18 x0_other   [dimensionless]  a name that starts with x0\n"
    "    (0.1,    10.0),     # 19 O_G        [1/(uM s)]\n"
    "], dtype=np.float64)\n"
    "LOG_PARAMS = {1, 2, 3}\n"
)


def self_test():
    ok = True

    def expect(label, cond):
        nonlocal ok
        print('  %-62s %s' % (label, 'ok' if cond else 'FAIL'))
        ok = ok and bool(cond)

    print('SELF-TEST on an embedded fixture')
    new, st, pr = patch_text(_FIXTURE)
    expect('fixture patches', st == 'patched' and not pr)
    expect('one marker inserted', new.count(MARK) == 1)
    _, m, _ = find_row(new)
    expect('x0 now [0.01, 0.5]', _close(row_box(m)[0], 0.01) and _close(row_box(m)[1], 0.5))
    changed = [(a, b) for a, b in zip(_FIXTURE.splitlines(), new.splitlines()) if a != b]
    expect('exactly one row changed', len(changed) == 1 and '# 17 x0 ' in changed[0][0])
    expect('the changed row keeps its layout',
           len(changed) == 1 and changed[0][1] ==
           '    (0.01,   0.5),      # 17 x0         [dimensionless]  quantal vesicle size  ' + MARK)
    expect('line outside the block untouched', new.splitlines()[1] == _FIXTURE.splitlines()[1])
    expect('x0_other (name starts with "x0") untouched', '(0.05,   0.5),      # 18 x0_other' in new)
    compile(new, '<patched fixture>', 'exec')
    expect('patched fixture compiles', True)
    again, st2, _ = patch_text(new)
    expect('second run is a no-op (already)', st2 == 'already' and again == new)
    _, st3, pr3 = patch_text(_FIXTURE.replace('# 17 x0 ', '# 17 x0X '))
    expect('missing row -> refused', st3 == 'refused' and pr3)
    dup = _FIXTURE.replace('    (0.05,   0.5),      # 18', '    (0.05,   0.5),      # 17 x0  dup\n    (0.05,   0.5),      # 18')
    _, st4, _ = patch_text(dup)
    expect('duplicate row -> refused', st4 == 'refused')
    _, st5, pr5 = patch_text(_FIXTURE.replace('(0.05,   0.5),      # 17', '(0.02,   0.5),      # 17'))
    expect('unexpected registry box -> refused', st5 == 'refused' and 'expected' in pr5[0])
    moved = new.replace('  ' + MARK, '').replace('# 18 x0_other', '# 18 x0_other  ' + MARK)
    _, st6, _ = patch_text(moved)
    expect('marker not on the row -> refused', st6 == 'refused')
    hand = _FIXTURE.replace('(0.05,   0.5),      # 17', '(0.01,   0.5),      # 17')
    _, st7, pr7 = patch_text(hand)
    expect('target box without marker -> refused', st7 == 'refused' and 'marker' in pr7[0])
    _, st8, _ = patch_text(_FIXTURE.replace('PARAM_BOUNDS = np.array([', 'BOUNDS = np.array(['))
    expect('no PARAM_BOUNDS block -> refused', st8 == 'refused')
    stale = new.replace('(0.01,   0.5),      # 17', '(0.05,   0.5),      # 17')
    _, st9, _ = patch_text(stale)
    expect('marker on a row at the registry box -> refused', st9 == 'refused')
    expect('inserted text is pure ASCII', all(ord(c) < 128 for c in new))
    tmpd = tempfile.mkdtemp(prefix='n03x0_selftest_')
    try:
        f = os.path.join(tmpd, 'HPC_main_sweep.py')
        open(f, 'w').write(_FIXTURE)
        os.chmod(f, 0o640)
        expect('file: --check writes nothing', apply_to_file(f, check_only=True) == 0
               and open(f).read() == _FIXTURE)
        expect('file: patch returns 0', apply_to_file(f) == 0 and open(f).read() == new)
        expect('file: permissions kept, one backup',
               (os.stat(f).st_mode & 0o777) == 0o640
               and len([n for n in os.listdir(tmpd) if n.startswith('HPC_main_sweep.py.bak-n03x0-')]) == 1)
        expect('file: second run is a no-op', apply_to_file(f) == 0 and open(f).read() == new)
        open(f, 'wb').write(_FIXTURE.replace('\n', '\r\n').encode())
        expect('file: CR bytes -> refused', apply_to_file(f) == 1)
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
    print('SELF-TEST: %s' % ('PASS' if ok else 'FAIL'))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description='Set the x0 box of campaign n03 in HPC_main_sweep.py '
                                             '(LindaColloDUP).')
    ap.add_argument('--file', default='HPC_main_sweep.py')
    ap.add_argument('--check', action='store_true', help='verify the row only; write nothing')
    ap.add_argument('--self-test', action='store_true', help='run the embedded fixture test')
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not os.path.isfile(a.file):
        print('REFUSED: %s not found (run inside the LindaColloDUP folder)' % a.file)
        return 1
    return apply_to_file(a.file, check_only=a.check)


if __name__ == '__main__':
    sys.exit(main())
