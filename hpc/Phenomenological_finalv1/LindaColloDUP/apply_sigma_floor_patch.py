#!/usr/bin/env python3
"""
apply_sigma_floor_patch.py -- lower the Sigma prior floor in HPC_main_sweep.py
from 3 to 2 mV (campaign lcdup15 n02; SPEC Block 18; decision log D-007).

Run ONCE, inside the LindaColloDUP folder, on its own copy of the pipeline,
after apply_freeze_patch.py and apply_box_patch.py. The patch changes the
lower bound of the row "# 0  Sigma" of PARAM_BOUNDS from 3.0 to 2.0 and
nothing else. [2, 15] mV keeps the axis linear (the registry makes an axis
log when log10(hi/lo) >= 1; log10(15/2) = 0.875).

The row is found inside the block "PARAM_BOUNDS = np.array([ ... ])" by its
comment "# 0  Sigma"; it must appear there exactly once and hold the
registry box. It is verified before anything is written. Then the script
writes a timestamped backup, writes through a temporary file, re-reads the
result, checks the row and compiles it, and restores the backup if anything
fails. Running it again on a patched file changes nothing.

Usage, behaviour and exit status: as apply_box_patch.py
    python3 apply_sigma_floor_patch.py --check        # the row only, writes nothing
    python3 apply_sigma_floor_patch.py                # patch ./HPC_main_sweep.py
    python3 apply_sigma_floor_patch.py --file PATH    # patch another copy
    python3 apply_sigma_floor_patch.py --self-test    # embedded fixture, no file touched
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

MARK = '[LindaColloDUP Sigma floor 2026-12-04]'
AXIS = 'Sigma'
REGISTRY_BOX = (3.0, 15.0)     # mV, the registry's box
TARGET_BOX = (2.0, 15.0)       # mV, campaign n02 (D-007)

BLOCK = re.compile(r"^PARAM_BOUNDS\s*=\s*np\.array\(\[[ \t]*\n(?P<body>.*?)^\][ \t]*,[ \t]*dtype", re.M | re.S)
ROW = re.compile(r"^(?P<indent>[ \t]*)\((?P<lo>[ \t]*[-+0-9.eE]+[ \t]*),(?P<hi>[ \t]*[-+0-9.eE]+[ \t]*)\)"
                 r"(?P<sep>[ \t]*,[ \t]*)(?P<comment>#[ \t]*0[ \t]+%s(?![A-Za-z0-9_])[^\n]*)$"
                 % re.escape(AXIS), re.M)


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
        return None, None, ['%s: row "# 0  %s" found %d times inside PARAM_BOUNDS (need exactly 1)'
                            % (AXIS, AXIS, len(hits))]
    return blocks[0].start('body'), hits[0], []


def row_box(m):
    return float(m.group('lo')), float(m.group('hi'))


def _is_log(box):
    """The registry's LOG_PARAMS rule would flip the axis to log when hi >= 10 lo."""
    return box[1] >= 10.0 * box[0]


def _number(raw, value):
    """Replace the number in raw (keeping its surrounding blanks) by value, same width if possible."""
    if _close(float(raw), value):
        return raw
    core = raw.strip()
    lead = raw[:len(raw) - len(raw.lstrip())]
    trail = raw[len(raw.rstrip()):]
    new = '%.1f' % value if _close(round(value, 1), value) else repr(float(value))
    return lead + new.rjust(len(core)) + trail


def patch_text(text, target=TARGET_BOX):
    """Return (new_text, status, problems); status in {'patched', 'already', 'refused'}."""
    if _is_log(target):
        return text, 'refused', ['target box [%g, %g] spans >= 1 decade (hi >= 10 lo): the registry '
                                 'would make %s a log axis; refusing' % (target[0], target[1], AXIS)]
    n_mark = text.count(MARK)
    start, m, problems = find_row(text)
    if problems:
        return text, 'refused', problems
    box = row_box(m)
    has_mark = MARK in m.group('comment')
    at_target = _close(box[0], target[0]) and _close(box[1], target[1])
    if n_mark == 1 and has_mark:
        if at_target and m.group('comment').count(MARK) == 1:
            return text, 'already', []
        return text, 'refused', ['the %s row carries the marker but holds [%g, %g], not the target '
                                 '[%g, %g] (partial patch); restore the pre-patch copy before '
                                 're-running' % (AXIS, box[0], box[1], target[0], target[1])]
    if n_mark:
        return text, 'refused', ['%d marker(s) present, not exactly one on the %s row (partial or '
                                 'foreign patch); restore the pre-patch copy before re-running'
                                 % (n_mark, AXIS)]
    if at_target:
        return text, 'refused', ['%s already holds [%g, %g] without this patch\'s marker; refusing to '
                                 'guess (copy the file from the clone\'s root folder again)'
                                 % (AXIS, box[0], box[1])]
    if not (_close(box[0], REGISTRY_BOX[0]) and _close(box[1], REGISTRY_BOX[1])):
        return text, 'refused', ['%s holds [%g, %g], expected the registry box [%g, %g]'
                                 % (AXIS, box[0], box[1], REGISTRY_BOX[0], REGISTRY_BOX[1])]
    line = (m.group('indent') + '(' + _number(m.group('lo'), target[0]) + ','
            + _number(m.group('hi'), target[1]) + ')' + m.group('sep')
            + m.group('comment').rstrip() + '  ' + MARK)
    a, b = start + m.start(), start + m.end()
    return text[:a] + line + text[b:], 'patched', []


def describe(text):
    _, m, _ = find_row(text)
    return '%s [%g, %g] mV' % ((AXIS,) + row_box(m)) if m is not None else AXIS + ' row not found'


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
        print('CHECK OK: the %s row found once with the registry box in %s (%s); nothing written '
              '(--check)' % (AXIS, path, describe(text)))
        return 0
    stamp = time.strftime('%Y%m%d_%H%M%S')
    backup = '%s.bak-sigma-%s' % (path, stamp)
    shutil.copy2(path, backup)
    d = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(prefix='.sigma_patch_', dir=d)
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
    "# Sigma outside the block must never be touched: (3.0, 15.0), # 0  Sigma\n"
    "PARAM_BOUNDS = np.array([\n"
    "    (3.0,    15.0),     # 0  Sigma      [mV]   noise amplitude   (LINEAR: log10(15/3)=0.70 < 1;\n"
    "                        #                      restored to the v1-v9 box. Lowering lo to 1.0\n"
    "                        #                      makes the span >= 1 decade and FLIPS this axis\n"
    "                        #                      to log via the LOG_PARAMS rule below.)\n"
    "    (0.01,   10.0),     # 1  gbarA      [nS]\n"
    "    (0.01,   10.0),     # 14 g_ampa     [nS]   restored to the v1-v9 box  [LindaColloDUP box 2026-10-30]\n"
    "    (0.01,   10.0),     # 15 g_nmda     [nS]   restored to the v1-v9 box  [LindaColloDUP box 2026-10-30]\n"
    "    (0.5,    30.0),     # 20 SigmaX     [mV]   a name that starts with Sigma\n"
    "], dtype=np.float64)\n"
    "LOG_PARAMS = {1, 14, 15}\n"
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
    expect('Sigma now [2, 15] mV, marker on its row',
           m is not None and _close(row_box(m)[0], 2.0) and _close(row_box(m)[1], 15.0)
           and MARK in m.group('comment'))
    old_lines, new_lines = _FIXTURE.splitlines(), new.splitlines()
    changed = [(a, b) for a, b in zip(old_lines, new_lines) if a != b]
    expect('exactly one line changed, the Sigma row',
           len(old_lines) == len(new_lines) and len(changed) == 1 and '# 0  Sigma' in changed[0][0])
    expect('changed row reads (2.0,    15.0) + old comment + marker',
           changed[0][1] == changed[0][0].replace('(3.0,', '(2.0,', 1) + '  ' + MARK)
    expect('line outside the block untouched', new_lines[1] == old_lines[1])
    expect('continuation comments and other rows untouched',
           new_lines[4:] == old_lines[4:] and new_lines[:3] == old_lines[:3])
    compile(new, '<patched fixture>', 'exec')
    expect('patched fixture compiles', True)
    again, st2, _ = patch_text(new)
    expect('second run is a no-op (already)', st2 == 'already' and again == new)
    _, st3, pr3 = patch_text(_FIXTURE.replace('# 0  Sigma ', '# 0  Sigmo '))
    expect('missing row -> refused', st3 == 'refused' and 'found 0 times' in pr3[0])
    dup = _FIXTURE.replace('    (0.01,   10.0),     # 1  gbarA',
                           '    (3.0,    15.0),     # 0  Sigma  dup\n    (0.01,   10.0),     # 1  gbarA')
    _, st4, pr4 = patch_text(dup)
    expect('duplicated row -> refused', st4 == 'refused' and 'found 2 times' in pr4[0])
    _, st5, pr5 = patch_text(_FIXTURE.replace('(3.0,    15.0),     # 0', '(1.0,    15.0),     # 0'))
    expect('box other than the registry\'s -> refused', st5 == 'refused' and 'expected' in pr5[0])
    hand = _FIXTURE.replace('(3.0,    15.0),     # 0', '(2.0,    15.0),     # 0')
    _, st6, pr6 = patch_text(hand)
    expect('target box without marker -> refused', st6 == 'refused' and 'marker' in pr6[0])
    half = _FIXTURE.replace('noise amplitude   (LINEAR: log10(15/3)=0.70 < 1;',
                            'noise amplitude   (LINEAR: log10(15/3)=0.70 < 1;  ' + MARK)
    _, st7, pr7 = patch_text(half)
    expect('partial patch (marker, registry box) -> refused', st7 == 'refused' and 'partial' in pr7[0])
    foreign = _FIXTURE.replace('# 1  gbarA      [nS]', '# 1  gbarA      [nS]  ' + MARK)
    _, st8, pr8 = patch_text(foreign)
    expect('marker on another row -> refused', st8 == 'refused' and 'marker' in pr8[0])
    _, st9, _ = patch_text(new.replace(MARK, MARK + ' ' + MARK))
    expect('marker twice -> refused', st9 == 'refused')
    _, st10, _ = patch_text(_FIXTURE.replace('PARAM_BOUNDS = np.array([', 'BOUNDS = np.array(['))
    expect('no PARAM_BOUNDS block -> refused', st10 == 'refused')
    _, st11, pr11 = patch_text(_FIXTURE, target=(1.5, 15.0))
    expect('target with hi >= 10 lo (log axis) -> refused', st11 == 'refused' and 'log' in pr11[0])
    expect('the campaign target is linear (15/2 < 10)', not _is_log(TARGET_BOX))
    expect('inserted text is pure ASCII', all(ord(c) < 128 for c in new))
    tmpd = tempfile.mkdtemp(prefix='sigma_selftest_')
    try:
        f = os.path.join(tmpd, 'HPC_main_sweep.py')

        def backups():
            return [n for n in os.listdir(tmpd) if n.startswith('HPC_main_sweep.py.bak-sigma-')]
        open(f, 'w').write(_FIXTURE)
        os.chmod(f, 0o640)
        expect('file: --check writes nothing', apply_to_file(f, check_only=True) == 0
               and open(f).read() == _FIXTURE and not backups())
        expect('file: patch returns 0', apply_to_file(f) == 0 and open(f).read() == new)
        expect('file: permissions kept, one backup equal to the original',
               (os.stat(f).st_mode & 0o777) == 0o640 and len(backups()) == 1
               and open(os.path.join(tmpd, backups()[0])).read() == _FIXTURE)
        expect('file: no temporary file left',
               not [n for n in os.listdir(tmpd) if n.startswith('.sigma_patch_')])
        expect('file: second run is a no-op', apply_to_file(f) == 0 and open(f).read() == new
               and len(backups()) == 1)
        crlf = _FIXTURE.replace('\n', '\r\n').encode()
        open(f, 'wb').write(crlf)
        expect('file: CR bytes -> refused, nothing written',
               apply_to_file(f) == 1 and open(f, 'rb').read() == crlf)
        bad = _FIXTURE.encode() + b'# \xff\n'
        open(f, 'wb').write(bad)
        expect('file: not UTF-8 -> refused, nothing written',
               apply_to_file(f) == 1 and open(f, 'rb').read() == bad)
        broken = _FIXTURE + 'def broken(:\n'
        open(f, 'w').write(broken)
        expect('file: compile failure -> original restored, exit 1',
               apply_to_file(f) == 1 and open(f).read() == broken)
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
    print('SELF-TEST: %s' % ('PASS' if ok else 'FAIL'))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description='Lower the Sigma floor to 2 mV in HPC_main_sweep.py '
                                             '(LindaColloDUP campaign n02).')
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
