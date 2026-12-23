#!/usr/bin/env python3
"""
apply_async_receptors.py -- SPEC Block 27 (specs/SPEC.md), part (b): bring rule A
(asynchronous release opens the postsynaptic receptors, SPEC Block 26) into the
other copies of the model library ASD_fun_BD_cpp.py, or report which copies
still run the earlier behaviour.

The rule's code is NOT in this file: the two marked blocks are copied, markers
included, from a reference library (default: the root pipeline's file,
../Phenomenological_finalv1/ASD_fun_BD_cpp.py next to this script's folder).

Status of a file
    REFERENCE  the reference itself; never edited
    SKIP       no Hill increment in a spike code (another receptor scheme)
    RULE A     both blocks present, identical to the reference's, in place
               (identification comments, `# codes:` lines, are not compared)
    EARLIER    a Hill copy without the blocks: only a presynaptic spike opens
               the receptors (edited with --apply)
    STALE      both blocks are present and in place, at least one differs from
               the reference's (edited with --apply)
    GIT CLONE  EARLIER or STALE, tracked by a git clone: not edited, run
               "git pull" in that clone (--allow-tracked edits it)
    REFUSED    CR bytes, not UTF-8, damaged markers, a misplaced block, or a
               Hill copy whose anchors are not recognised: look at it by hand
    NO KEY     (--apply) EARLIER or STALE with a keyless driver (below): not
               edited; --allow-keyless-driver edits it all the same
    HELD       (--apply) campaign output written less than --recent-hours ago
               next to the file; --force-running edits it all the same
    PATCHED    (--apply) edited, read again, RULE A, compiles
    FAILED     (--apply) a check after the write failed; the original is back

Keyless drivers. A driver is a file HPC_*.py that names ASD_fun_BD_cpp; it is
keyless when it does not name async_receptor_scheme (in any letter case): its
records do not say which receptor rule the library ran. For every library file
that is not SKIP or REFUSED, the drivers in its folder and below it (at most
--max-depth levels, the skipped folders of the scan, not a subfolder with its
own ASD_fun_BD_cpp.py) are read, and each keyless one gets a line
"NO KEY <driver>: does not write async_receptor_scheme" under the file's row,
marked "(allowed)" with --allow-keyless-driver. Remedy: bring the driver up to
date (git pull, or copy it from the repository).

--apply writes <file>.bak-async-<YYYYmmdd_HHMMSS> before it edits a file, and
changes nothing in it outside the two blocks and the empty lines around them.
Queued PBS jobs are NOT looked up (unlike clamp_cadex_copies.py): qdel the jobs
of a folder before patching it.

Usage
    python3 apply_async_receptors.py                 # report on the default root
    python3 apply_async_receptors.py PATH [PATH ...] # report on files or folders
    python3 apply_async_receptors.py PATH --apply    # patch
    python3 apply_async_receptors.py --self-test     # scratch folder only
    options: --reference FILE --allow-tracked --allow-keyless-driver
             --force-running --recent-hours H (6) --max-depth D (6)
Exit status
    0  every file is REFERENCE, SKIP, RULE A or PATCHED, and no keyless driver
       was found or --allow-keyless-driver was given
    3  report mode: at least one EARLIER or STALE file and nothing worse
    1  a REFUSED, NO KEY, HELD, FAILED or GIT CLONE row, a keyless driver
       without --allow-keyless-driver, no file found, or a failed self-test;
       also a PATH that does not exist: the message names it, no PATH is
       processed, no row and no verdict line is printed
    2  bad reference or bad arguments (nothing is done)

Standard library only; pure ASCII; LF line endings; Python 3.8 or later.
"""
import argparse
import contextlib
import io
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from collections import namedtuple

# The four marker lines of SPEC Block 26 (exact text of each line, without the newline).
MODULE_BEGIN = "# >>> [async receptors rule A] module block >>>"
MODULE_END = "# <<< [async receptors rule A] module block <<<"
OPERATION_BEGIN = "    # >>> [async receptors rule A] operation block >>>"
OPERATION_END = "    # <<< [async receptors rule A] operation block <<<"

# The two anchors of an EARLIER copy (SPEC Block 27).
ANCHOR_DEF = "def Neuronal_Network("                        # a line starts with this
ANCHOR_SYNAPSES = "    S = Synapses(N, N, model=eqs_Syn,"   # a line starts with this
ANCHOR_SYNAPSES_CLOSE = "                 )"                # a line equal to this, within 12 lines

DEFAULT_ROOT = "/davinci-1/home/ldellamea/ANN"
DEFAULT_RECENT_HOURS = 6.0
DEFAULT_MAX_DEPTH = 6

TARGET = "ASD_fun_BD_cpp.py"
DEFAULT_REFERENCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                                 "Phenomenological_finalv1", TARGET)
MARKERS = (MODULE_BEGIN, MODULE_END, OPERATION_BEGIN, OPERATION_END)
CLOSE_WITHIN = 12                      # lines from ANCHOR_SYNAPSES to its closing line
PRUNE_PREFIXES = ("campaign_", "scratch", "mea_out", ".", "__pycache__")
DRIVER_PREFIX, DRIVER_SUFFIX = "HPC_", ".py"     # a driver: HPC_*.py ...
LIBRARY_NAME = b"ASD_fun_BD_cpp"                 # ... whose bytes contain this
RECORD_KEY = "async_receptor_scheme"             # keyless without this (any letter case)
CODES_PREFIX = "# codes:"                        # identification comment, SPEC Block 31
TO_PATCH = ("EARLIER", "STALE")
ATTENTION = ("REFUSED", "NO KEY", "HELD", "FAILED", "GIT CLONE")

Reference = namedtuple("Reference", "path module operation")   # blocks: lists of lines
Row = namedtuple("Row", "status path detail keyless")          # keyless: its keyless drivers


class BadReference(ValueError):
    """The reference library cannot be used (exit status 2)."""


# ---------------------------------------------------------------------------
# one file's text (pure functions on the list of its lines, text.split('\n'))
# Custom: no library transplants marked blocks between files. Checked: difflib,
# the patch(1) format (needs the same context in every copy; the copies differ).
# ---------------------------------------------------------------------------
def without_codes(lines):
    """The lines without identification comments (SPEC Block 27, amendment 4):
    such a line is neither compared nor transplanted."""
    return [ln for ln in lines if not ln.lstrip(" ").startswith(CODES_PREFIX)]


def marker_spans(lines):
    """((module begin, end), (operation begin, end)) line indices, or None when
    no line holds a marker; ValueError(reason) when the markers are damaged."""
    where = [[k for k, ln in enumerate(lines) if ln == m] for m in MARKERS]
    counts = [len(w) for w in where]
    if not any(counts):
        if any(m.strip() in ln for ln in lines for m in MARKERS):
            raise ValueError("a marker line is there but altered (indentation or trailing text)")
        return None
    if counts != [1, 1, 1, 1]:
        raise ValueError("marker lines found %s times (module begin, end, operation begin, end); "
                         "each must occur once" % counts)
    mb, me, ob, oe = (w[0] for w in where)
    if me < mb or oe < ob:
        raise ValueError("an end marker comes before its begin marker")
    return (mb, me), (ob, oe)


def synapses_close(lines, k):
    """Index of the line that closes the synapses call opened at line k, or None."""
    for c in range(k + 1, min(k + CLOSE_WITHIN, len(lines) - 1) + 1):
        if lines[c] == ANCHOR_SYNAPSES_CLOSE:
            return c
    return None


def in_place(lines, spans):
    """(module block in place, operation block in place), SPEC Block 26."""
    (_, me), (ob, _) = spans
    module = (lines[me + 1:me + 3] == ["", ""] and me + 3 < len(lines)
              and lines[me + 3].startswith(ANCHOR_DEF))
    closes = [synapses_close(lines, k) for k, ln in enumerate(lines) if ln.startswith(ANCHOR_SYNAPSES)]
    operation = ob >= 2 and lines[ob - 1] == "" and (ob - 2) in closes
    return module, operation


def classify_lines(lines, ref):
    """(status, detail) of one file's lines: REFUSED, SKIP, RULE A, STALE or EARLIER."""
    try:
        spans = marker_spans(lines)
    except ValueError as e:
        return "REFUSED", str(e)
    if spans is not None and not all(in_place(lines, spans)):
        return "REFUSED", "misplaced block: restore the file by hand"
    if not any("x_r_nmda +=" in ln and "EC50_nmda" in ln for ln in lines):
        return "SKIP", "no Hill increment in a spike code: another receptor scheme"
    if spans is not None:
        (mb, me), (ob, oe) = spans
        wrong = [text for bad, text in (
            (without_codes(lines[mb:me + 1]) != ref.module,
             "the module block differs from the reference's"),
            (without_codes(lines[ob:oe + 1]) != ref.operation,
             "the operation block differs from the reference's")) if bad]
        if wrong:
            return "STALE", "; ".join(wrong)
        return "RULE A", "both blocks identical to the reference's"
    defs = [k for k, ln in enumerate(lines) if ln.startswith(ANCHOR_DEF)]
    syns = [k for k, ln in enumerate(lines) if ln.startswith(ANCHOR_SYNAPSES)]
    if len(defs) != 1 or len(syns) != 1:
        return "REFUSED", ("a Hill copy, but %d line(s) start with %r and %d with %r (one each needed)"
                           % (len(defs), ANCHOR_DEF, len(syns), ANCHOR_SYNAPSES.strip()))
    if synapses_close(lines, syns[0]) is None:
        return "REFUSED", ("a Hill copy, but the synapses call has no closing line of the known form "
                           "within %d lines" % CLOSE_WITHIN)
    return "EARLIER", "no rule A: only a presynaptic spike opens the receptors"


def patched_lines(lines, status, ref):
    """The lines of an EARLIER or STALE file with the reference's blocks."""
    if status == "STALE":
        (mb, me), (ob, oe) = marker_spans(lines)
        edits = [(mb, me + 1, ref.module), (ob, oe + 1, ref.operation)]
    else:
        d = next(k for k, ln in enumerate(lines) if ln.startswith(ANCHOR_DEF))
        s = next(k for k, ln in enumerate(lines) if ln.startswith(ANCHOR_SYNAPSES))
        c = synapses_close(lines, s) + 1
        edits = [(d, d, ref.module + ["", ""]), (c, c, [""] + ref.operation)]
    out = list(lines)
    for start, stop, new in sorted(edits, key=lambda e: e[0], reverse=True):   # last first
        out[start:stop] = new
    return out


# ---------------------------------------------------------------------------
# file system (find, git, campaign age and atomic write as in Block 5,
# hpc/refractory_audit/clamp_cadex_copies.py)
# ---------------------------------------------------------------------------
def read_lines(path):
    """The file's lines; ValueError(reason) for CR bytes, non-UTF-8 or no access."""
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as e:
        raise ValueError("cannot be read (%s)" % e)
    if b"\r" in raw:
        raise ValueError("CR bytes (CRLF line endings): fix with  sed -i 's/\\r$//' FILE")
    try:
        return raw.decode("utf-8").split("\n")
    except UnicodeDecodeError as e:
        raise ValueError("not valid UTF-8 (%s)" % e)


def load_reference(path):
    """The two blocks of the reference library; BadReference when unusable."""
    try:
        lines = read_lines(path)
        spans = marker_spans(lines)
    except ValueError as e:
        raise BadReference("%s: %s" % (path, e))
    if spans is None:
        raise BadReference("%s: no marker line of SPEC Block 26" % path)
    module, operation = (lines[b:e + 1] for b, e in spans)
    if any(ord(ch) > 127 for ln in module + operation for ch in ln):     # every line, comments included
        raise BadReference("%s: non-ASCII text between the markers" % path)
    return Reference(os.path.realpath(path), without_codes(module), without_codes(operation))


def find_copies(paths, max_depth):
    """Absolute paths: every PATH that is a file, and every TARGET under a folder."""
    out = set()
    for root in paths:
        root = os.path.abspath(root)
        if not os.path.isdir(root):
            out.add(root)
            continue
        for d, dirs, files in os.walk(root):
            rel = os.path.relpath(d, root)
            depth = 0 if rel == "." else rel.count(os.sep) + 1
            dirs[:] = [x for x in dirs if not x.startswith(PRUNE_PREFIXES)] if depth < max_depth else []
            if TARGET in files:
                out.add(os.path.join(d, TARGET))
    return sorted(out)


def keyless_drivers(folder, max_depth):
    """Paths of the keyless drivers in folder and below it, not entering a
    subfolder that holds its own TARGET. A driver that cannot be read counts."""
    out = []
    for d, dirs, files in os.walk(folder):
        if d != folder and TARGET in files:
            dirs[:] = []
            continue
        rel = os.path.relpath(d, folder)
        depth = 0 if rel == "." else rel.count(os.sep) + 1
        dirs[:] = [x for x in dirs if not x.startswith(PRUNE_PREFIXES)] if depth < max_depth else []
        for name in files:
            path = os.path.join(d, name)
            if not (name.startswith(DRIVER_PREFIX) and name.endswith(DRIVER_SUFFIX) and os.path.isfile(path)):
                continue
            try:
                with open(path, "rb") as fh:
                    raw = fh.read()
            except OSError:
                raw = LIBRARY_NAME
            if LIBRARY_NAME in raw and RECORD_KEY.encode("ascii") not in raw.lower():
                out.append(path)
    return out


def git_clone_of(path):
    """Top folder of the git clone that tracks path, or None (rule of Block 5:
    without git, any .git entry in the file's folder or above counts)."""
    folder = os.path.dirname(path)
    kw = dict(cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
              universal_newlines=True, timeout=30)
    try:
        r = subprocess.run(["git", "ls-files", "--error-unmatch", "--", os.path.basename(path)], **kw)
        if r.returncode != 0:
            return None
        return subprocess.run(["git", "rev-parse", "--show-toplevel"], **kw).stdout.strip() or folder
    except (OSError, subprocess.SubprocessError):
        d = folder
        while not os.path.exists(os.path.join(d, ".git")):
            if os.path.dirname(d) == d:
                return None
            d = os.path.dirname(d)
        return d


def newest_campaign_age_h(folder):
    """Hours since the newest campaign_*/ next to the file, or a child of one,
    was modified; None without such a folder."""
    times = []
    try:
        for e in os.scandir(folder):
            if e.name.startswith("campaign_") and e.is_dir():
                times.append(e.stat().st_mtime)
                try:
                    times += [c.stat(follow_symlinks=False).st_mtime for c in os.scandir(e.path)]
                except OSError:
                    pass
    except OSError:
        pass
    return (time.time() - max(times)) / 3600.0 if times else None


def replace_file(source_bytes, path, like):
    """Write bytes at path atomically, with the permissions of the file `like`."""
    fd, tmp = tempfile.mkstemp(prefix=".async_", dir=os.path.dirname(path))
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(source_bytes)
        shutil.copymode(like, tmp)
        os.replace(tmp, path)
    except OSError:
        os.unlink(tmp)
        raise


def verify(path, new, ref):
    """None when the file on disk is `new`, RULE A and compiles, else the reason."""
    with open(path, "rb") as fh:
        back = fh.read()
    if back != new:
        return "the bytes read back differ from those written"
    status, detail = classify_lines(back.decode("utf-8").split("\n"), ref)
    if status != "RULE A":
        return "the result is %s (%s)" % (status, detail)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # the library's own '$\mu m$' labels
            compile(back, path, "exec")          # syntax check, writes nothing
    except (SyntaxError, ValueError) as e:
        return "the result does not compile (%s)" % e
    return None


def patch_file(path, lines, status, ref):
    """Patch one EARLIER or STALE file in place; ('PATCHED' or 'FAILED', detail)."""
    new = "\n".join(patched_lines(lines, status, ref)).encode("utf-8")
    backup = None
    while backup is None or os.path.exists(backup):       # never overwrite a backup
        if backup is not None:
            time.sleep(0.2)
        backup = "%s.bak-async-%s" % (path, time.strftime("%Y%m%d_%H%M%S"))
    try:
        shutil.copy2(path, backup)
        replace_file(new, path, backup)
        reason = verify(path, new, ref)
    except OSError as e:
        reason = str(e)
    if reason is None:
        what = "blocks inserted" if status == "EARLIER" else "blocks replaced"
        return "PATCHED", "was %s, %s; backup %s" % (status, what, backup)
    try:
        original = "\n".join(lines).encode("utf-8")
        with open(path, "rb") as fh:
            changed = fh.read() != original
        if changed:
            replace_file(original, path, backup)
            shutil.copystat(backup, path)
    except OSError as e:
        return "FAILED", "%s; RESTORE BY HAND from %s (%s)" % (reason, backup, e)
    return "FAILED", "%s; the original is in place (backup %s)" % (reason, backup)


def process(path, ref, opts):
    """The Row of one file; with opts.apply it is patched when it may be."""
    real = os.path.realpath(path)        # a link: its target is judged and edited
    if real == ref.path:
        status, detail = "REFERENCE", "the reference; never edited"
    else:
        try:
            lines = read_lines(real)
        except ValueError as e:
            return Row("REFUSED", path, str(e), [])
        status, detail = classify_lines(lines, ref)
        if status in ("SKIP", "REFUSED"):
            return Row(status, path, detail, [])
    keyless = sorted({d for folder in {os.path.dirname(path), os.path.dirname(real)}      # a link: both
                      for d in keyless_drivers(folder, opts.max_depth)})
    if status not in TO_PATCH:
        return Row(status, path, detail, keyless)
    clone = None if opts.allow_tracked else git_clone_of(real)
    if clone:
        return Row("GIT CLONE", path, '%s (%s); tracked by the git clone %s: run "git pull" there'
                   % (status, detail, clone), keyless)
    if not opts.apply:
        return Row(status, path, detail, keyless)
    if keyless and not opts.allow_keyless_driver:
        return Row("NO KEY", path, "%s, not edited: %d driver(s) would run rule A without recording it; bring them "
                   "up to date or use --allow-keyless-driver" % (status, len(keyless)), keyless)
    ages = [newest_campaign_age_h(d) for d in {os.path.dirname(path), os.path.dirname(real)}]
    ages = [a for a in ages if a is not None]
    if ages and min(ages) < opts.recent_hours and not opts.force_running:
        return Row("HELD", path, "%s; campaign output written %.1f h ago: a campaign may still run here; "
                   "stop it or use --force-running" % (status, min(ages)), keyless)
    status, detail = patch_file(real, lines, status, ref)
    return Row(status, path, detail, keyless)


def exit_code(rows, allow_keyless):
    statuses = {r.status for r in rows}
    if not rows or statuses & set(ATTENTION):
        return 1
    if any(r.keyless for r in rows) and not allow_keyless:
        return 1
    return 3 if statuses & set(TO_PATCH) else 0


VERDICTS = {0: "NO COPY RUNS THE EARLIER BEHAVIOUR",
            3: "SOME COPIES RUN THE EARLIER BEHAVIOUR OR A STALE RULE: run again with --apply",
            1: "ATTENTION: a file was refused, held, failed, sits in a git clone or has a keyless driver, "
               "see the rows"}


def report(rows, allow_keyless):
    """One row per file, a line per keyless driver under it, then the verdict
    line; returns the exit status."""
    for r in rows:
        print("%-10s %s | %s" % (r.status, r.path, r.detail))
        for driver in r.keyless:
            print("    NO KEY %s: does not write %s%s" % (driver, RECORD_KEY, " (allowed)" if allow_keyless else ""))
    code = exit_code(rows, allow_keyless)
    counts = ", ".join("%s %d" % (s, sum(r.status == s for r in rows))
                       for s in sorted({r.status for r in rows}))
    n_keyless = len({d for r in rows for d in r.keyless})
    if n_keyless:
        counts += "; keyless drivers %d%s" % (n_keyless, ", allowed" if allow_keyless else "")
    print("verdict: %s (%s; exit %d)" % (VERDICTS[code] if rows else "NO FILE FOUND",
                                         counts or "no file", code))
    return code


# ---------------------------------------------------------------------------
# self-test: scratch folder, synthetic reference (the reference library with
# test text between its markers)
# ---------------------------------------------------------------------------
TEST_MODULE = [MODULE_BEGIN, "ASYNC_RECEPTOR_SCHEME = 'self-test'", MODULE_END]
TEST_OPERATION = [OPERATION_BEGIN, "    S.self_test = True", OPERATION_END]


def self_test(reference):
    """Checks P1 to P8, P10 to P12 and P18 of SPEC Block 27 in a scratch folder; 0 or 1."""
    lines = read_lines(reference)
    (mb, me), (ob, oe) = marker_spans(lines)
    earlier = lines[:mb] + lines[me + 3:ob - 1] + lines[oe + 1:]
    failed = []

    def expect(label, cond):
        print("  %s %s" % ("ok  " if cond else "FAIL", label))
        if not cond:
            failed.append(label)

    def write(rel, content):
        path = os.path.join(tmp, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as fh:
            fh.write("\n".join(content).encode("utf-8"))
        return path

    def run(*argv):
        """(exit status, {path: status}) of one call of main(); a keyless
        driver's path has the text that follows it as status."""
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            try:
                code = main(["--reference", ref] + list(argv))
            except SystemExit as e:
                code = e.code
        found = {}
        for ln in buf.getvalue().splitlines():
            if " | " in ln:
                found[ln[11:].split(" | ")[0]] = ln[:10].strip()
            elif ln.startswith("    NO KEY "):
                driver, _, text = ln[11:].partition(": ")
                found[driver] = text
        return code, found

    def content(path):
        with open(path, "rb") as fh:
            return fh.read()

    def backups(path):
        d = os.path.dirname(path)
        return [os.path.join(d, n) for n in os.listdir(d)
                if n.startswith(os.path.basename(path) + ".bak-async-")]

    print("SELF-TEST (scratch folder; reference %s)" % reference)
    tmp = os.path.realpath(tempfile.mkdtemp(prefix="async_selftest_"))
    try:
        good = lines[:mb] + TEST_MODULE + lines[me + 1:ob] + TEST_OPERATION + lines[oe + 1:]
        ref = write("ref/" + TARGET, good)
        stale = [ln.replace("'self-test'", "'older'") for ln in good]
        cases = {
            "early": (earlier, "EARLIER"), "ruleA": (good, "RULE A"), "stale": (stale, "STALE"),
            "skip": ([ln for ln in earlier if "x_r_nmda +=" not in ln], "SKIP"),
            "crlf": ([ln + "\r" for ln in earlier], "REFUSED"),
            "noend": ([ln for ln in good if ln != OPERATION_END], "REFUSED"),
            "twice": (good + [MODULE_BEGIN], "REFUSED"),
            "misplaced": (good[:mb] + good[mb + 5:] + TEST_MODULE, "REFUSED"),
            "altered": ([ln + " " if ln in MARKERS else ln for ln in good], "REFUSED"),
            "noanchor": ([ln for ln in earlier if not ln.startswith(ANCHOR_SYNAPSES)], "REFUSED"),
        }
        coded = (lines[:mb] + [TEST_MODULE[0], CODES_PREFIX + " AA-BB-01"] + TEST_MODULE[1:]
                 + lines[me + 1:ob]
                 + [TEST_OPERATION[0], "    " + CODES_PREFIX + " AA-BB-01 AA-CC-02"]
                 + TEST_OPERATION[1:] + lines[oe + 1:])
        cases["coded"] = (coded, "RULE A")
        paths = {k: write("tree/%s/%s" % (k, TARGET), v[0]) for k, v in cases.items()}
        paths["pruned"] = write("tree/early/campaign_x/" + TARGET, earlier)
        old = time.time() - 30 * 3600
        os.utime(paths["pruned"], (old, old))
        os.utime(os.path.dirname(paths["pruned"]), (old, old))
        before = {p: (content(p), os.stat(p).st_mtime) for p in paths.values()}
        code, found = run(os.path.join(tmp, "tree"), ref)
        want = {paths[k]: v[1] for k, v in cases.items()}
        want[ref] = "REFERENCE"
        expect("P1 statuses, campaign output not entered", found == want)
        expect("P8 a refused file: exit 1", code == 1)
        loaded = load_reference(paths["coded"])
        expect("P18 identification comments: a copy with them is RULE A; a reference "
               "with them is loaded without them",
               found.get(paths["coded"]) == "RULE A"
               and (loaded.module, loaded.operation) == (TEST_MODULE, TEST_OPERATION))
        code, _ = run(paths["early"], paths["stale"], paths["ruleA"])
        expect("P2 report mode: exit 3, nothing written", code == 3 and before == {
            p: (content(p), os.stat(p).st_mtime) for p in paths.values()}
            and not backups(paths["early"]))
        code, found = run("--apply", paths["early"], paths["stale"])
        expect("P3 an EARLIER file becomes the reference's text, one backup, exit 0",
               code == 0 and content(paths["early"]) == content(ref)
               and [content(b) for b in backups(paths["early"])] == [before[paths["early"]][0]])
        expect("P4 a STALE file becomes the reference's text", content(paths["stale"]) == content(ref))
        code, found = run("--apply", paths["early"], paths["stale"])
        expect("P3 a second --apply writes nothing, exit 0", code == 0
               and set(found.values()) == {"RULE A"} and len(backups(paths["early"])) == 1)
        held = write("held/" + TARGET, earlier)
        camp = os.path.join(tmp, "held", "campaign_x")
        os.makedirs(camp)
        code, found = run("--apply", held)
        expect("P6 recent campaign output: HELD, untouched, exit 1",
               (code, found[held]) == (1, "HELD") and content(held) == "\n".join(earlier).encode("utf-8"))
        code, found = run("--apply", "--force-running", held)
        expect("P6 --force-running patches it", (code, found[held]) == (0, "PATCHED"))
        bad = write("tree/early/bad_ref.py",
                    [ln + "(" if ln in TEST_MODULE[1:2] else ln for ln in good])
        victim = write("victim/" + TARGET, earlier)
        code, found = run("--reference", bad, "--apply", victim)
        expect("P7 a block that does not compile: FAILED, original restored, exit 1",
               (code, found[victim]) == (1, "FAILED")
               and content(victim) == "\n".join(earlier).encode("utf-8"))
        expect("P8 a reference with a missing marker: exit 2",
               run("--reference", paths["noend"], victim)[0] == 2)
        expect("P8 missing root: exit 1; bad argument: exit 2",
               run(os.path.join(tmp, "nowhere"))[0] == 1 and run("--max-depth", "x")[0] == 2)
        clone = write("clone/hpc/" + TARGET, earlier)
        try:
            for cmd in (["git", "init", "-q"], ["git", "add", "hpc/" + TARGET]):
                subprocess.run(cmd, cwd=os.path.join(tmp, "clone"), stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, timeout=30, check=True)
        except (OSError, subprocess.SubprocessError):
            os.makedirs(os.path.join(tmp, "clone", ".git"), exist_ok=True)   # the no-git rule
        if git_clone_of(clone):
            code, found = run("--apply", clone)
            expect("P5 tracked by a git clone: GIT CLONE, untouched, exit 1",
                   (code, found[clone]) == (1, "GIT CLONE") and not backups(clone))
            code, found = run("--apply", "--allow-tracked", clone)
            expect("P5 --allow-tracked patches it", (code, found[clone]) == (0, "PATCHED"))
        else:
            print("  SKIP P5 (git init failed)")
        lib = write("keyless/" + TARGET, earlier)
        driver = write("keyless/HPC_single_run.py", ["import ASD_fun_BD_cpp"])
        no_key = "does not write async_receptor_scheme"
        stamp = os.stat(lib).st_mtime_ns
        for label, argv, status in (("P11 a keyless driver, report mode: EARLIER", [], "EARLIER"),
                                    ("P12 a keyless driver, --apply: NO KEY", ["--apply"], "NO KEY")):
            code, found = run(*argv + [lib])
            expect(label + ", the driver named, nothing written, exit 1",
                   (code, found) == (1, {lib: status, driver: no_key}) and os.stat(lib).st_mtime_ns == stamp
                   and content(lib) == "\n".join(earlier).encode("utf-8")
                   and sorted(os.listdir(os.path.dirname(lib))) == sorted([TARGET, "HPC_single_run.py"]))
        code, found = run("--apply", "--allow-keyless-driver", lib)
        expect("P12 --allow-keyless-driver patches it, the driver marked (allowed), exit 0",
               (code, found) == (0, {lib: "PATCHED", driver: no_key + " (allowed)"}) and content(lib) == content(ref))
        own = content(os.path.abspath(__file__))
        expect("P10 this file: pure ASCII, no CR", b"\r" not in own and max(own) < 128)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("SELF-TEST: %s" % ("FAIL (%d)" % len(failed) if failed else "PASS"))
    return 1 if failed else 0


def _hours(text):
    value = float(text)
    if not math.isfinite(value) or value < 0:
        raise argparse.ArgumentTypeError("must be a finite number >= 0")
    return value


def _depth(text):
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError("must be >= 0")
    return value


def main(argv=None):
    ap = argparse.ArgumentParser(description="Report, or with --apply patch, the copies of %s that do not "
                                             "run rule A (SPEC Blocks 26 and 27)." % TARGET)
    ap.add_argument("paths", nargs="*", metavar="PATH", default=[DEFAULT_ROOT],
                    help="a file or a root folder (default %s)" % DEFAULT_ROOT)
    ap.add_argument("--reference", default=DEFAULT_REFERENCE, metavar="FILE",
                    help="library the two blocks are copied from (default: the root pipeline's)")
    ap.add_argument("--apply", action="store_true", help="patch every EARLIER or STALE file")
    ap.add_argument("--allow-tracked", action="store_true", help="edit files tracked by a git clone too")
    ap.add_argument("--allow-keyless-driver", action="store_true",
                    help="edit files whose drivers do not write %s too" % RECORD_KEY)
    ap.add_argument("--force-running", action="store_true",
                    help="edit files with recent campaign output next to them too")
    ap.add_argument("--recent-hours", type=_hours, default=DEFAULT_RECENT_HOURS, metavar="H")
    ap.add_argument("--max-depth", type=_depth, default=DEFAULT_MAX_DEPTH, metavar="D")
    ap.add_argument("--self-test", action="store_true", help="checks in a scratch folder, nothing else")
    opts = ap.parse_args(argv)
    try:
        ref = load_reference(opts.reference)
    except BadReference as e:
        print("ERROR: bad reference: %s" % e)
        return 2
    if opts.self_test:
        return self_test(opts.reference)
    missing = [p for p in opts.paths if not os.path.exists(p)]
    if missing:
        print("ERROR: no such file or folder: %s (nothing done)" % ", ".join(missing))
        return 1
    print("apply_async_receptors  %s  mode: %s\nreference: %s" % (
        time.strftime("%Y-%m-%d %H:%M"), "APPLY" if opts.apply else "report", ref.path))
    return report([process(p, ref, opts) for p in find_copies(opts.paths, opts.max_depth)],
                  opts.allow_keyless_driver)


if __name__ == "__main__":
    sys.exit(main())
