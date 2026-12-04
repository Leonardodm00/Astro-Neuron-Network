#!/usr/bin/env python3
"""
apply_n02_ranges_patch.py -- the ranges of campaign lcdup15 n02 (SPEC Block 18, D-009, D-016).

Run ONCE, inside the LindaColloDUP folder, on its own copy of the pipeline,
AFTER apply_freeze_patch.py and apply_box_patch.py. Campaign
lcdup15_rho1300_neur_n02 draws five axes on extended ranges (the SBI handoff
of 2026-12-04, section 2.2, and the user's revision of 18:21, D-016):

    axis (index)    n01 box            n02 box            scale
    Sigma (0)       [3, 15] mV         [1, 15] mV         linear
    tauA (4)        [10, 2000] ms      [3, 20000] ms      log
    Omega_d (10)    [0.1, 4.5] 1/s     [0.02, 4.5] 1/s    log
    g_nmda (15)     [0.01, 10] nS      [0.01, 30] nS      log
    delta_gA (16)   [0.005, 10] nS     [0.005, 30] nS     log

The registry makes an axis log when both bounds are positive and
log10(hi/lo) >= 1; log10(15/1) = 1.18 would make Sigma log, but the handoff
keeps it linear, so the patch also takes index 0 out of LOG_PARAMS.

Six changes, verified together before anything is written, applied together
or not at all:
  - in the block "PARAM_BOUNDS = np.array([ ... ])" each of the five rows is
    found by its comment "# <index> <name>", exactly once; it must hold its
    box before the patch (the g_nmda row also the g box marker of
    apply_box_patch.py); it gets its n02 box and the marker below appended
    to its comment;
  - after the closing "}" of the statement "LOG_PARAMS = { ... }" (found
    exactly once) the line
        LOG_PARAMS.discard(0)   # <marker> Sigma stays linear on [1, 15] mV (D-009)
    is inserted.
The marker then occurs 6 times. A timestamped backup is written, the file is
written through a temporary file, re-read, re-classified and compiled, and
the backup is restored if anything fails. A second run changes nothing.

Usage (login node, any python3; no numpy needed):
    python3 apply_n02_ranges_patch.py --check        # verify only, writes nothing
    python3 apply_n02_ranges_patch.py                # patch ./HPC_main_sweep.py
    python3 apply_n02_ranges_patch.py --file PATH    # patch another copy
    python3 apply_n02_ranges_patch.py --self-test    # embedded fixture, no file touched
Exit status: 0 = patched or already patched; 1 = refused (nothing written).
Pure ASCII, LF line endings.
"""
import argparse
import os
import py_compile
import re
import shutil
import sys
import tempfile
import time

MARKER = "[LindaColloDUP n02 ranges 2026-12-04]"
BOX_MARKER = "[LindaColloDUP box 2026-10-30]"
# registry index, name, box before the patch, n02 box (natural units: mV, ms, 1/s, nS, nS)
ROWS = (
    (0, "Sigma", (3.0, 15.0), (1.0, 15.0)),
    (4, "tauA", (10.0, 2000.0), (3.0, 20000.0)),      # ceiling 20000 ms: D-016
    (10, "Omega_d", (0.1, 4.5), (0.02, 4.5)),         # D-016
    (15, "g_nmda", (0.01, 10.0), (0.01, 30.0)),
    (16, "delta_gA", (0.005, 10.0), (0.005, 30.0)),
)
DISCARD_LINE = ("LOG_PARAMS.discard(0)   # " + MARKER +
                " Sigma stays linear on [1, 15] mV (D-009)")
N_MARKERS = len(ROWS) + 1          # five rows + the discard line

BLOCK = re.compile(r"^PARAM_BOUNDS\s*=\s*np\.array\(\[[ \t]*\n(?P<body>.*?)^\][ \t]*,[ \t]*dtype",
                   re.M | re.S)
ROW_TMPL = (r"^(?P<indent>[ \t]*)\((?P<lo>[ \t]*[-+0-9.eE]+[ \t]*),(?P<hi>[ \t]*[-+0-9.eE]+[ \t]*)\)"
            r"(?P<sep>[ \t]*,[ \t]*)(?P<comment>#[ \t]*%d[ \t]+%s(?![A-Za-z0-9_])[^\n]*)$")
DISCARD_ANY = re.compile(r"^[ \t]*LOG_PARAMS\.discard\(\s*0\s*\)", re.M)


def _close(a, b):
    return abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b))


def _same(box, ref):
    return _close(box[0], ref[0]) and _close(box[1], ref[1])


def _fmt(box):
    return "[%g, %g]" % box


def find_rows(text):
    """Return (body_start, {name: match}); matches are relative to the block body.
    Raises ValueError when the block or a row is missing or duplicated."""
    blocks = list(BLOCK.finditer(text))
    if len(blocks) != 1:
        raise ValueError("PARAM_BOUNDS = np.array([...]) block found %d times (need exactly 1)"
                         % len(blocks))
    body = blocks[0].group("body")
    rows, problems = {}, []
    for idx, name, _old, _new in ROWS:
        hits = list(re.finditer(ROW_TMPL % (idx, re.escape(name)), body, re.M))
        if len(hits) != 1:
            problems.append('row "# %d %s" found %d times inside PARAM_BOUNDS (need exactly 1)'
                            % (idx, name, len(hits)))
        else:
            rows[name] = hits[0]
    if problems:
        raise ValueError("; ".join(problems))
    return blocks[0].start("body"), rows


def row_box(m):
    return float(m.group("lo")), float(m.group("hi"))


def find_log_params(lines):
    """Return the index of the closing '}' line of 'LOG_PARAMS = { ... }'.
    Raises ValueError when the statement is missing, duplicated or unclosed."""
    starts = [i for i, ln in enumerate(lines) if ln.startswith("LOG_PARAMS = {")]
    if len(starts) != 1:
        raise ValueError('statement "LOG_PARAMS = {" found %d times (need exactly 1)' % len(starts))
    for j in range(starts[0] + 1, len(lines)):
        if lines[j] == "}":
            return j
    raise ValueError('statement "LOG_PARAMS = {" has no closing line "}"')


def _number(raw, value):
    """The literal for value: raw (stripped) when it already holds value, else repr."""
    core = raw.strip()
    return core if _close(float(core), value) else repr(float(value))


def _new_row(m, box):
    """The row line of match m rewritten to box, keeping the column where the
    upper bound ends, with the marker appended to its comment."""
    lo_raw, hi_raw = m.group("lo"), m.group("hi")
    width = len(lo_raw) + 1 + len(hi_raw)           # text between '(' and ')'
    lo_new, hi_new = _number(lo_raw, box[0]), _number(hi_raw, box[1])
    gap = max(1, width - len(lo_new) - 1 - len(hi_new))
    return (m.group("indent") + "(" + lo_new + "," + " " * gap + hi_new + ")" + m.group("sep")
            + m.group("comment").rstrip() + "  " + MARKER)


def _is_patched(text, rows, lines, close):
    """True when every row holds its n02 box with the marker once (and the g_nmda
    row the box marker), and the discard line follows the LOG_PARAMS statement."""
    for _idx, name, _old, new in ROWS:
        c = rows[name].group("comment")
        if not (_same(row_box(rows[name]), new) and c.count(MARKER) == 1):
            return False
        if name == "g_nmda" and BOX_MARKER not in c:
            return False
    return close + 1 < len(lines) and lines[close + 1] == DISCARD_LINE \
        and lines.count(DISCARD_LINE) == 1


def patch_text(text):
    """Return (new_text, status): status is 'patched' or 'already'; raises
    ValueError with the reason when the file is refused (SPEC Block 18)."""
    if "\r" in text:
        raise ValueError("CR bytes (CRLF line endings); fix with  sed -i 's/\\r$//' <file>")
    start, rows = find_rows(text)
    lines = text.split("\n")
    close = find_log_params(lines)
    n_mark = text.count(MARKER)
    if n_mark == N_MARKERS:
        if _is_patched(text, rows, lines, close):
            return text, "already"
        raise ValueError("%d markers present but the rows or the discard line do not match the "
                         "n02 patch; restore the pre-patch copy (.bak-n02ranges-*) before "
                         "re-running" % n_mark)
    if n_mark:
        raise ValueError("partially patched or foreign file (%d of %d markers); restore the "
                         "pre-patch copy (.bak-n02ranges-*) before re-running" % (n_mark, N_MARKERS))
    problems = []
    for idx, name, old, new in ROWS:
        box = row_box(rows[name])
        if _same(box, new) and not _same(box, old):
            problems.append("%s already holds the n02 box %s without this patch's marker; "
                            "refusing to guess (copy the pipeline again, APPLY_LCDUP.txt step 0)"
                            % (name, _fmt(box)))
        elif name == "g_nmda" and _same(box, (0.01, 5.0)):
            problems.append("g_nmda holds the registry box [0.01, 5]: run apply_box_patch.py first")
        elif not _same(box, old):
            problems.append("%s holds %s, expected %s before the patch" % (name, _fmt(box), _fmt(old)))
        elif name == "g_nmda" and BOX_MARKER not in rows[name].group("comment"):
            problems.append("the g_nmda row lacks the marker %s of apply_box_patch.py" % BOX_MARKER)
    if DISCARD_ANY.search(text):
        problems.append("a line LOG_PARAMS.discard(0) is already present without this patch's "
                        "marker; refusing to guess")
    if problems:
        raise ValueError("; ".join(problems))
    # rewrite the rows from the last to the first so that earlier offsets stay valid
    new = text
    for idx, name, _old, box in sorted(ROWS, key=lambda r: rows[r[1]].start(), reverse=True):
        m = rows[name]
        a, b = start + m.start(), start + m.end()
        new = new[:a] + _new_row(m, box) + new[b:]
    lines = new.split("\n")
    close = find_log_params(lines)
    lines.insert(close + 1, DISCARD_LINE)
    return "\n".join(lines), "patched"


def describe(text):
    try:
        _, rows = find_rows(text)
    except ValueError as e:
        return str(e)
    return "; ".join("%s %s" % (name, _fmt(row_box(rows[name]))) for _i, name, _o, _n in ROWS)


def apply_to_file(path, check_only=False):
    raw = open(path, "rb").read()
    if b"\r" in raw:
        print("REFUSED: %s contains CR bytes (CRLF line endings); fix with  "
              "sed -i 's/\\r$//' %s  and re-run" % (path, path))
        return 1
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as e:
        print("REFUSED: %s is not valid UTF-8 (%s) -- transfer corruption?" % (path, e))
        return 1
    try:
        new, status = patch_text(text)
    except ValueError as e:
        print("REFUSED: nothing written to %s" % path)
        for p in str(e).split("; "):
            print("  - " + p)
        return 1
    if status == "already":
        print("ALREADY PATCHED: %s (%s); nothing written" % (path, describe(text)))
        return 0
    if check_only:
        print("CHECK OK: the five rows and LOG_PARAMS found once, n01 boxes, in %s (%s); "
              "nothing written (--check)" % (path, describe(text)))
        return 0
    stamp = time.strftime("%Y%m%d_%H%M%S")
    backup = "%s.bak-n02ranges-%s" % (path, stamp)
    shutil.copy2(path, backup)
    d = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(prefix=".n02ranges_patch_", dir=d)
    with os.fdopen(fd, "wb") as fh:
        fh.write(new.encode("utf-8"))
    shutil.copymode(path, tmp)          # keep the original permissions (mkstemp gives 0600)
    os.replace(tmp, path)
    back = open(path, "rb").read().decode("utf-8")
    try:
        ok = back == new and patch_text(back)[1] == "already"
    except ValueError:
        ok = False
    try:
        py_compile.compile(path, doraise=True)
    except py_compile.PyCompileError as e:
        ok = False
        print("compile failed: %s" % e)
    if not ok:
        shutil.copy2(backup, path)
        print("FAILED: verification failed; original restored from %s" % backup)
        return 1
    print("PATCHED: %s  (%s; Sigma linear; backup %s)" % (path, describe(back), backup))
    return 0


_FIXTURE = (
    "import numpy as np\n"
    "# outside the block, never touched: (3.0, 15.0), # 0  Sigma\n"
    "PARAM_BOUNDS = np.array([\n"
    "    (3.0,    15.0),     # 0  Sigma      [mV]   noise amplitude   (LINEAR: log10(15/3)=0.70 < 1;\n"
    "                        #                      Lowering lo to 1.0 FLIPS this axis to log.)\n"
    "    (0.01,   10.0),     # 1  gbarA      [nS]\n"
    "    (10.0,   2000.0),   # 4  tauA       [ms]   adaptation time constant tau_A          (log)\n"
    "    (0.1,    4.5),      # 10 Omega_d    [1/s]\n"
    "    (0.01,   10.0),     # 14 g_ampa     [nS]   v1-v9 box  " + BOX_MARKER + "\n"
    "    (0.01,   10.0),     # 15 g_nmda     [nS]   v1-v9 box  " + BOX_MARKER + "\n"
    "    (0.005,   10.0),    # 16 delta_gA   [nS]   v1-v9 box  (log)\n"
    "    (0.5,    30.0),     # 20 SigmaX     [mV]   a name that starts with Sigma\n"
    "], dtype=np.float64)\n"
    "N_DIMS = PARAM_BOUNDS.shape[0]\n"
    "LOG_PARAMS = {\n"
    "    int(k) for k in range(N_DIMS)\n"
    "    if PARAM_BOUNDS[k, 0] > 0.0 and PARAM_BOUNDS[k, 1] > 0.0\n"
    "    and np.log10(PARAM_BOUNDS[k, 1] / PARAM_BOUNDS[k, 0]) >= 1.0\n"
    "}\n"
    "\n"
    "KERNEL = {\n"
    "    'a': 1,\n"
    "}\n"
)


def self_test():
    ok = True

    def expect(label, cond):
        nonlocal ok
        print("  %-66s %s" % (label, "ok" if cond else "FAIL"))
        ok = ok and bool(cond)

    def refused(txt, needle=""):
        try:
            patch_text(txt)
        except ValueError as e:
            return needle in str(e)
        return False

    print("SELF-TEST on an embedded fixture")
    new, st = patch_text(_FIXTURE)
    expect("fixture patches", st == "patched")
    expect("the marker occurs %d times" % N_MARKERS, new.count(MARKER) == N_MARKERS)
    old_l, new_l = _FIXTURE.split("\n"), new.split("\n")
    ins = [i for i, ln in enumerate(new_l) if ln == DISCARD_LINE]
    expect("discard line inserted once, right after the LOG_PARAMS '}'",
           len(ins) == 1 and new_l[ins[0] - 1] == "}" and new_l[ins[0] - 5].startswith("LOG_PARAMS = {"))
    rest = new_l[:ins[0]] + new_l[ins[0] + 1:] if ins else new_l
    changed = [(a, b) for a, b in zip(old_l, rest) if a != b]
    expect("exactly six lines differ (five rows changed, one inserted)",
           len(rest) == len(old_l) and len(changed) == 5 and len(new_l) == len(old_l) + 1)
    _, rows = find_rows(new)
    expect("rows hold the n02 boxes, marker once on each",
           all(_same(row_box(rows[n]), b) and rows[n].group("comment").count(MARKER) == 1
               for _i, n, _o, b in ROWS))
    expect("rows read (1.0, 15.0) (3.0, 20000.0) (0.02, 4.5) (0.01, 30.0) (0.005, 30.0)",
           "    (1.0,    15.0),     # 0  Sigma" in new and "    (3.0,   20000.0),   # 4  tauA" in new
           and "    (0.02,   4.5),      # 10 Omega_d" in new
           and "    (0.01,   30.0),     # 15 g_nmda" in new and "    (0.005,   30.0),    # 16 delta_gA" in new)
    expect("g_nmda keeps the box marker", BOX_MARKER in rows["g_nmda"].group("comment"))
    expect("line outside the block, continuation, g_ampa, SigmaX untouched",
           new_l[1] == old_l[1] and new_l[4] == old_l[4] and new_l[8] == old_l[8]
           and new_l[11] == old_l[11])
    compile(new, "<patched fixture>", "exec")
    expect("patched fixture compiles", True)
    try:
        import numpy  # noqa: F401  (only to execute the fixture; the patch needs no numpy)
        ns = {}
        exec(new, ns)
        expect("executed: LOG_PARAMS = rows 1-7 (row 0, Sigma at [1, 15], discarded)",
               ns["LOG_PARAMS"] == {1, 2, 3, 4, 5, 6, 7})
        ns0 = {}
        exec(_FIXTURE, ns0)
        expect("executed: LOG_PARAMS equals the unpatched fixture's", ns["LOG_PARAMS"] == ns0["LOG_PARAMS"])
    except ImportError:
        print("  (numpy not importable: fixture not executed)")
    again, st2 = patch_text(new)
    expect("second run is a no-op (already)", st2 == "already" and again == new)
    expect("CR bytes -> refused", refused(_FIXTURE.replace("\n", "\r\n"), "CR"))
    for _i, n, _o, _b in ROWS:
        miss = re.sub(r"(?m)^(    \([^\n]*#[ \t]*%d[ \t]+)%s" % (_i, n), r"\g<1>Xx" + n, _FIXTURE)
        expect("row %s missing -> refused" % n, miss != _FIXTURE and refused(miss, "found 0 times"))
    dup = _FIXTURE.replace("    (0.01,   10.0),     # 1  gbarA",
                           "    (10.0,   2000.0),   # 4  tauA dup\n    (0.01,   10.0),     # 1  gbarA")
    expect("row duplicated -> refused", refused(dup, "found 2 times"))
    expect("row holding another box -> refused",
           refused(_FIXTURE.replace("(10.0,   2000.0)", "(20.0,   2000.0)"), "expected [10, 2000]"))
    g5 = _FIXTURE.replace("    (0.01,   10.0),     # 15", "    (0.01,    5.0),     # 15")
    expect("g_nmda still at (0.01, 5.0) -> refused, names apply_box_patch.py",
           refused(g5, "apply_box_patch.py"))
    nobox = _FIXTURE.replace("# 15 g_nmda     [nS]   v1-v9 box  " + BOX_MARKER, "# 15 g_nmda     [nS]")
    expect("g_nmda without the box marker -> refused", refused(nobox, BOX_MARKER))
    for (a, b), n in ((("(3.0,    15.0),     # 0", "(1.0,    15.0),     # 0"), "Sigma"),
                      (("(10.0,   2000.0)", "(3.0,   20000.0)"), "tauA"),
                      (("(0.1,    4.5),      # 10", "(0.02,   4.5),      # 10"), "Omega_d"),
                      (("(0.01,   10.0),     # 15", "(0.01,   30.0),     # 15"), "g_nmda"),
                      (("(0.005,   10.0)", "(0.005,   30.0)"), "delta_gA")):
        expect("%s at its n02 box without the marker -> refused" % n,
               refused(_FIXTURE.replace(a, b, 1), "without this patch's marker"))
    marks = [i for i, ln in enumerate(new_l) if MARKER in ln]
    for k in range(1, N_MARKERS):
        part = list(new_l)
        for i in marks[k:]:
            part[i] = part[i].replace("  " + MARKER, "").replace(" " + MARKER, "")
        txt = "\n".join(part)
        expect("%d of %d markers (partial patch) -> refused" % (k, N_MARKERS),
               txt.count(MARKER) == k and refused(txt, "partially patched"))
    expect("no LOG_PARAMS statement -> refused",
           refused(_FIXTURE.replace("LOG_PARAMS = {", "LOGP = {"), "found 0 times"))
    two = _FIXTURE + "LOG_PARAMS = {\n    1,\n}\n"
    expect("two LOG_PARAMS statements -> refused", refused(two, "found 2 times"))
    unclosed = _FIXTURE.replace("\n}\n\nKERNEL", "\n }\n\nKERNEL").replace("    'a': 1,\n}\n", "    'a': 1}\n")
    expect("LOG_PARAMS without a closing '}' line -> refused", refused(unclosed, "no closing"))
    hand = _FIXTURE.replace("}\n\nKERNEL", "}\nLOG_PARAMS.discard(0)\n\nKERNEL")
    expect("discard line already present without the marker -> refused",
           refused(hand, "already present"))
    expect("no PARAM_BOUNDS block -> refused",
           refused(_FIXTURE.replace("PARAM_BOUNDS = np.array([", "BOUNDS = np.array(["), "block found 0"))
    expect("inserted text is pure ASCII", all(ord(c) < 128 for c in new))
    tmpd = tempfile.mkdtemp(prefix="n02ranges_selftest_")
    try:
        f = os.path.join(tmpd, "HPC_main_sweep.py")

        def backups():
            return [n for n in os.listdir(tmpd) if n.startswith("HPC_main_sweep.py.bak-n02ranges-")]
        open(f, "w").write(_FIXTURE)
        os.chmod(f, 0o640)
        expect("file: --check writes nothing", apply_to_file(f, check_only=True) == 0
               and open(f).read() == _FIXTURE and not backups())
        expect("file: patch returns 0", apply_to_file(f) == 0 and open(f).read() == new)
        expect("file: permissions kept, one backup equal to the original",
               (os.stat(f).st_mode & 0o777) == 0o640 and len(backups()) == 1
               and open(os.path.join(tmpd, backups()[0])).read() == _FIXTURE)
        expect("file: no temporary file left",
               not [n for n in os.listdir(tmpd) if n.startswith(".n02ranges_patch_")])
        expect("file: second run is a no-op", apply_to_file(f) == 0 and open(f).read() == new
               and len(backups()) == 1)
        crlf = _FIXTURE.replace("\n", "\r\n").encode()
        open(f, "wb").write(crlf)
        expect("file: CR bytes -> refused, nothing written",
               apply_to_file(f) == 1 and open(f, "rb").read() == crlf)
        bad = _FIXTURE.encode() + b"# \xff\n"
        open(f, "wb").write(bad)
        expect("file: not UTF-8 -> refused, nothing written",
               apply_to_file(f) == 1 and open(f, "rb").read() == bad)
        open(f, "w").write(g5)
        expect("file: refused patch -> exit 1, nothing written",
               apply_to_file(f) == 1 and open(f).read() == g5)
        broken = _FIXTURE + "def broken(:\n"
        open(f, "w").write(broken)
        expect("file: compile failure -> original restored, exit 1",
               apply_to_file(f) == 1 and open(f).read() == broken)
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
    print("SELF-TEST: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="Set the ranges of campaign lcdup15 n02 in "
                                             "HPC_main_sweep.py (LindaColloDUP, D-009).")
    ap.add_argument("--file", default="HPC_main_sweep.py")
    ap.add_argument("--check", action="store_true", help="verify only; write nothing")
    ap.add_argument("--self-test", action="store_true", help="run the embedded fixture test")
    a = ap.parse_args(argv)
    if a.self_test:
        return self_test()
    if not os.path.isfile(a.file):
        print("REFUSED: %s not found (run inside the LindaColloDUP folder)" % a.file)
        return 1
    return apply_to_file(a.file, check_only=a.check)


if __name__ == "__main__":
    raise SystemExit(main())
