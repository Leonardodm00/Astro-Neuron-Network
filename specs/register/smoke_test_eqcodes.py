"""Smoke test for the register of identification codes -- Block 31 in
specs/SPEC.md (specs/register/eqcodes.py).

Checks, from the strongest oracle to the weakest
    test_known_answer     normalise, fingerprint, digest on fixed strings; the
                          residue of a small file written out by hand
    test_reference        a correct register of a synthetic repository gives
                          REGISTER OK with the counts expected
    test_problem_kinds    each seeded defect gives exactly the kinds of
                          problem that the definitions imply
    test_convergence      skipped: not a discretisation
    test_invariants       whitespace that changes nothing, annotate, freeze
    test_line_structure   indentation, joined and split lines are reported
    test_areas_retired    areas.yaml, watched files, retired units
    test_annotate_layout  where the `# codes:` lines go, and their width
    test_diff             two commits of the temporary repository
    test_contract         public API, output lines, exit codes, render
    test_determinism      two runs give the same bytes
    test_edge_cases       empty register, line breaks, nested functions, files
                          that are not Python, non-ASCII, missing files

Every check builds its own repository in a temporary folder (test_diff with
`git init`); nothing else is written and there is no network.

Run
    python specs/register/smoke_test_eqcodes.py
        Prints the environment and a PASS / FAIL / ERROR / TODO / SKIP table,
        then the full message of every failure. Exit code 1 if any check
        failed, errored or is still TODO.
    python -m pytest specs/register/smoke_test_eqcodes.py -q
        The same checks through pytest.

Add a check
    Define a function test_<something>() with no arguments that raises
    AssertionError on failure; the runner below and pytest both pick it up.

Keep this file pure ASCII, LF.
"""
from __future__ import annotations

import contextlib
import copy
import hashlib
import importlib.metadata
import io
import json
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
import unittest
from pathlib import Path

import yaml

sys.dont_write_bytecode = True  # leave no __pycache__ beside the tool
sys.path.insert(0, str(Path(__file__).resolve().parent))
import eqcodes  # noqa: E402

REPORT_PACKAGES = ("PyYAML",)

# Two functions; a model string with three units on two lines (NEU-VM and
# NEU-HOLD share the first); the unit SYN-REL a second time in `copy_of_it`.
MODEL = """\
import math

GAIN = 2.0


def network(n):
    eqs = '''
    dV/dt = (EL - V)/tau : volt (unless refractory)
    dg/dt = -g/tau_g     : siemens
    '''
    total = 0.0
    for k in range(n):
        total += u*x
    return eqs, total


def copy_of_it(n):
    y = n + 1
    total = 0.0
    for k in range(n):
        total += u*x
    return total + y
"""
MODEL_PATH = "model/net.py"
TABLE_PATH = "model/table.csv"
AREAS_PATH = "specs/register/areas.yaml"
TABLE = b"a,b\n1,2\n"

VM = "dV/dt = (EL - V)/tau : volt"
HOLD = "(unless refractory)"
GATE = "dg/dt = -g/tau_g     : siemens"
RELEASE = "for k in range(n):\n    total += u*x\n"


# --------------------------------------------------------------- helpers ---

def text_place(symbol, text, file=MODEL_PATH, **more):
    return dict(file=file, symbol=symbol, text=text, **more)


def unit(code, places, **more):
    revisions = [dict(rev="%02d" % n, date="2026-12-23", commit="abc1234",
                      decision="D-052", block=31, change="revision %d" % n)
                 for n in range(1, int(code[-2:]) + 1)]
    out = dict(code=code, name="unit " + code, kind="equation",
               statement="as in the source", reach="both", places=places,
               history=revisions)
    out.update(more)
    return out


def base_units():
    table = dict(file=TABLE_PATH, whole_file=True,
                 sha256=hashlib.sha256(TABLE).hexdigest())
    return [
        unit("NEU-VM-01", [text_place("network", VM)]),
        unit("NEU-HOLD-01", [text_place("network", HOLD)], kind="rule"),
        unit("SYN-GATE-02", [text_place("network", GATE)], mirrors=["NEU-VM"]),
        unit("SYN-REL-01", [text_place("network", RELEASE),
                            text_place("copy_of_it", RELEASE)],
             kind="algorithm", identical=True),
        unit("DAT-TAB-03", [table], kind="data", reach="option:table"),
    ]


RETIRED = dict(date="2026-12-24", commit="def5678", decision="D-060",
               reason="no longer needed")


def write(root, path, data):
    full = root / path
    full.parent.mkdir(parents=True, exist_ok=True)
    full.write_bytes(data if isinstance(data, bytes) else data.encode("utf-8"))


def read(root, path):
    return (root / path).read_bytes().decode("utf-8")


def write_units(root, units):
    # Through JSON, so that no YAML anchors are written for shared objects.
    plain = json.loads(json.dumps(units))
    write(root, "specs/register/units/base.yaml",
          yaml.safe_dump({"units": plain}, sort_keys=False))


def edit(root, path, old, new, count=1):
    text = read(root, path)
    assert text.count(old) >= 1, "the test's own edit finds no %r" % old
    write(root, path, text.replace(old, new, count))


def run(root, *args):
    """(exit code, lines of standard output) of one command."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = eqcodes.main([args[0], "--root", str(root)] + list(args[1:]))
    return code, out.getvalue().splitlines()


@contextlib.contextmanager
def repository(units=None, files=None, ready=True):
    """A temporary repository; annotated, frozen and clean when `ready`."""
    root = Path(tempfile.mkdtemp(prefix="eqcodes_smoke_"))
    try:
        for path, data in (files or {MODEL_PATH: MODEL,
                                     TABLE_PATH: TABLE}).items():
            write(root, path, data)
        write_units(root, base_units() if units is None else units)
        if ready:
            for command in ("annotate", "freeze", "check"):
                code, lines = run(root, command)
                assert code == 0, (command, lines)
        yield root
    finally:
        shutil.rmtree(root)


def sha16(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def kinds(root):
    return {kind for kind, _subject, _message in eqcodes.check(root)}


# ---------------------------------------------------------------- checks ---

def test_known_answer():
    cases = {
        " a \t b\r\n\n c ": b"a b c",
        "": b"",
        "x  # Keep 'Case'": b"x # Keep 'Case'",
        # Only space, tab, line feed and carriage return are whitespace.
        "a\u00a0 b\x0c c": "a\u00a0 b\x0c c".encode("utf-8"),
        "G\u00f3rski  2021": "G\u00f3rski 2021".encode("utf-8"),
    }
    for text, expected in cases.items():
        assert eqcodes.normalise(text).encode("utf-8") == expected, repr(text)
        assert (eqcodes.fingerprint(text)
                == hashlib.sha256(expected).hexdigest()[:16]), repr(text)
    # Published SHA-256 test vector for "abc" (FIPS 180-2).
    assert eqcodes.fingerprint(" abc\n") == "ba7816bf8f01cfea"
    assert (eqcodes.digest(["SYN-B-01", "NEU-A-02"])
            == hashlib.sha256(b"NEU-A-02\nSYN-B-01\n").hexdigest()[:12])

    # Residue by hand: longest text first, ties by stem; the copy of `p + q`
    # in `g`, which no place registers there, stays as it is; a text that is
    # part of a placeholder does not touch it.
    source = "def f():\n    a = p + q\n    b = p\n\n\ndef g():\n    A = p + q\n"
    units = [unit("AA-SUM-01", [text_place("f", "a = p + q", "m.py")]),
             unit("AA-ZED-01", [text_place("f", "p + q", "m.py")]),
             unit("AA-DUP-01", [text_place("f", "b = p", "m.py")]),
             unit("AA-ALSO-01", [text_place("f", "b = p", "m.py")]),
             unit("AA-CAP-01", [text_place("g", "A", "m.py")])]
    with repository(units, {"m.py": source}, ready=False) as root:
        inner = "def f():\n    <<AA-SUM>>\n    <<AA-ALSO>>"
        outer = "def g():\n    <<AA-CAP>> = p + q"
        assert eqcodes.residues(root) == {
            "files": {"m.py": sha16(inner + "\n" + outer)},
            "symbols": {"m.py": {"f": sha16(inner), "g": sha16(outer)}},
            "places": {"AA-SUM-01": [sha16("4\na = p + q")],
                       "AA-ZED-01": [sha16("4\np + q")],
                       "AA-DUP-01": [sha16("4\nb = p")],
                       "AA-ALSO-01": [sha16("4\nb = p")],
                       "AA-CAP-01": [sha16("4\nA")]},
            "watched": {}}

    # Structural text and place fingerprint by hand: tabs, line ends, runs of
    # spaces, empty lines; two occurrences in source order.
    source = "  x  =  1 \t\r\n\n\t y\t= 2\rz\n    x = 1\n  y =   2\n"
    units = [unit("AA-TWO-01", [text_place("<module>", "x = 1 y = 2", "n.txt",
                                           count=2)])]
    with repository(units, {"n.txt": source, "w.txt": source},
                    ready=False) as root:
        write(root, AREAS_PATH, "areas: {AA: all}\nwatch: [w.txt]\n")
        found = eqcodes.residues(root)
        assert found["places"] == {"AA-TWO-01": [
            sha16("2\nx = 1\n         y = 2"), sha16("4\nx = 1\n  y = 2")]}
        assert found["files"] == {"n.txt": sha16(
            "  <<AA-TWO>>\nz\n    <<AA-TWO>>")}
        assert found["watched"] == {"w.txt": sha16(
            "  x = 1\n         y = 2\nz\n    x = 1\n  y = 2")}


def test_reference():
    with repository() as root:
        code, lines = run(root, "check")
        assert (code, lines) == (0, [
            "REGISTER OK: 5 codes in force, 6 places, 2 files"]), lines
        assert eqcodes.check(root) == []
        assert eqcodes.codes_in_force(root) == [
            "DAT-TAB-03", "NEU-HOLD-01", "NEU-VM-01", "SYN-GATE-02",
            "SYN-REL-01"]


def test_problem_kinds():
    """One defect at a time in a clean repository, with the exact set of
    kinds that follows from the definitions, and no other kind."""
    def source(old, new, count=1):
        return lambda root: edit(root, MODEL_PATH, old, new, count)

    def register(change):
        def apply(root):
            units = base_units()
            change(units)
            write_units(root, units)
        return apply

    def differ(root):
        # Source and register changed together: each text is found, but the
        # two copies are no longer equal. The code is unchanged, so its
        # frozen place fingerprint is the old one: LAYOUT.
        head, tail = read(root, MODEL_PATH).split("def copy_of_it")
        write(root, MODEL_PATH, head + "def copy_of_it"
              + tail.replace("total += u*x", "total += u*z"))
        units = base_units()
        units[3]["places"][1]["text"] = RELEASE.replace("u*x", "u*z")
        write_units(root, units)

    def into_string(root):
        line = "    # codes: NEU-HOLD-01 NEU-VM-01 SYN-GATE-02\n"
        edit(root, MODEL_PATH, line, "")
        edit(root, MODEL_PATH, "    eqs = '''\n", "    eqs = '''\n" + line)

    def second_revision(units):
        units.append(copy.deepcopy(units[4]))
        units[-1].update(code="DAT-TAB-02", history=units[4]["history"][:2])

    def malformed(units):
        units.append(copy.deepcopy(units[4]))
        units[-1].update(code="dat-other-03")

    codes_line = "    # codes: NEU-HOLD-01 NEU-VM-01 SYN-GATE-02\n"
    table = [
        ("a character changed inside a unit", source("(EL - V)", "(EL + V)"),
         {"MISSING", "RESIDUE", "COMMENT"}),
        ("a unit repeated in its scope, same statement",
         source("(unless refractory)",
                "(unless refractory) (unless refractory)"),
         {"AMBIGUOUS", "RESIDUE"}),
        ("a line added outside every unit",
         source("    y = n + 1\n", "    y = n + 1\n    y = y + 1\n"),
         {"RESIDUE"}),
        ("an identical pair made to differ", differ,
         {"IDENTICAL", "LAYOUT"}),
        ("a data file changed",
         lambda root: write(root, TABLE_PATH, TABLE + b"3,4\n"), {"DATA"}),
        ("a data file removed",
         lambda root: (root / TABLE_PATH).unlink(), {"DATA"}),
        ("a codes line removed", source(codes_line, ""), {"COMMENT"}),
        ("a codes line edited", source("NEU-VM-01", "NEU-VM-02"), {"COMMENT"}),
        ("a codes line too many",
         source("    y = n", "    # codes: SYN-REL-01\n    y = n"),
         {"COMMENT"}),
        # The line is then part of the string, hence of the residue.
        ("a codes line moved into a string", into_string,
         {"COMMENT", "RESIDUE"}),
        ("a stem in force twice", register(second_revision), {"SCHEMA"}),
        ("a revision gap", register(lambda u: u[4]["history"].pop(1)),
         {"SCHEMA"}),
        ("a last revision that is not the code's",
         register(lambda u: u[4]["history"].pop()), {"SCHEMA"}),
        ("a malformed code", register(malformed), {"SCHEMA"}),
        ("two lines of a unit joined",
         source("range(n):\n        total += u*x\n    return total",
                "range(n): total += u*x\n    return total"), {"LAYOUT"}),
        ("a reach that does not exist",
         register(lambda u: u[4].update(reach="nowhere")), {"SCHEMA"}),
        ("a retired unit without `retired`",
         register(lambda u: u.append(unit("DAT-OLD-01", [], status="retired"))),
         {"SCHEMA"}),
        ("a retirement without its reason",
         register(lambda u: u.append(unit(
             "DAT-OLD-01", [], status="retired",
             retired={k: v for k, v in RETIRED.items() if k != "reason"}))),
         {"SCHEMA"}),
        ("a commit that is a number",
         register(lambda u: u[4]["history"][0].update(commit=1234567)),
         {"SCHEMA"}),
        ("residues.yaml unreadable",
         lambda root: write(root, "specs/register/residues.yaml", "files: ["),
         {"RESIDUE", "LAYOUT"}),
        ("an unknown stem in mirrors",
         register(lambda u: u[2].update(mirrors=["NEU-NONE"])), {"SCHEMA"}),
        ("a register file that is not YAML",
         lambda root: write(root, "specs/register/units/z.yaml", "units: ["),
         {"SCHEMA"}),
        ("a key given twice in a unit",
         lambda root: write(root, "specs/register/units/z.yaml",
                            "units:\n- code: A\n  code: B\n"), {"SCHEMA"}),
    ]
    for name, defect, expected in table:
        with repository() as root:
            defect(root)
            problems = eqcodes.check(root)
            assert {p[0] for p in problems} == expected, (name, problems)

    # The residue names the file and the symbol, and only the symbol touched.
    with repository() as root:
        edit(root, MODEL_PATH, "    y = n + 1\n", "    y = n + 2\n")
        found = eqcodes.check(root)
        assert [p[:2] for p in found] == [("RESIDUE", MODEL_PATH)] * 2, found
        assert "the file" in found[0][2] and "copy_of_it" in found[1][2], found
    # A character added right after a unit leaves its text in place.
    with repository() as root:
        edit(root, MODEL_PATH, "/tau : volt", "/tau : volt2")
        assert kinds(root) == {"RESIDUE"}

    # Two overlapping texts; the contained one changes no residue, so after
    # annotate the overlap is left, and the new unit is not frozen yet.
    units = base_units() + [unit("NEU-LEAK-01",
                                 [text_place("network", "(EL - V)/tau")])]
    with repository() as root:
        write_units(root, units)
        assert run(root, "annotate")[0] == 0
        assert kinds(root) == {"OVERLAP", "LAYOUT"}
        assert run(root, "freeze")[0] == 1

    # All problems are reported, not only the first.
    with repository() as root:
        edit(root, MODEL_PATH, "(EL - V)", "(EL + V)")
        write(root, TABLE_PATH, b"")
        assert kinds(root) == {"MISSING", "RESIDUE", "COMMENT", "DATA"}


def test_convergence():
    raise unittest.SkipTest("not a discretisation")


def test_invariants():
    # Whitespace that changes nothing: wider runs inside a line, trailing
    # spaces, empty lines (not between a `# codes:` line and its statement),
    # CRLF. The single space inside the `# codes:` lines is fixed.
    with repository() as root:
        rows = []
        for row in read(root, MODEL_PATH).splitlines():
            body = row.lstrip(" ")
            indent = row[:len(row) - len(body)]
            if body.startswith("# codes:"):
                rows.append(row)
            else:
                rows += [indent + body.replace(" ", "   ") + "  ", "", " \t"]
        write(root, MODEL_PATH, "\r\n".join(rows) + "\r\n\r\n")
        assert eqcodes.check(root) == [], eqcodes.check(root)

    with repository(ready=False) as root:
        before = eqcodes.residues(root)
        code, lines = run(root, "annotate", "--dry-run")
        assert (code, lines) == (1, [MODEL_PATH]), lines
        assert read(root, MODEL_PATH) == MODEL
        assert run(root, "annotate")[0] == 0
        once = read(root, MODEL_PATH)
        assert once != MODEL and eqcodes.residues(root) == before
        assert run(root, "annotate") == (0, [])
        assert run(root, "annotate", "--dry-run") == (0, [])
        assert read(root, MODEL_PATH) == once
        kept = [r for r in once.splitlines(True) if "# codes:" not in r]
        assert "".join(kept) == MODEL
        assert kinds(root) == {"RESIDUE", "LAYOUT"}  # nothing frozen yet
        assert run(root, "freeze")[0] == 0
        assert eqcodes.check(root) == []
        stored = yaml.safe_load(read(root, "specs/register/residues.yaml"))
        assert stored == before

    # A unit retired: its line is stale, annotate removes it.
    with repository() as root:
        units = base_units()
        units[3].update(status="retired", retired=RETIRED)
        write_units(root, units)
        assert "COMMENT" in kinds(root)
        assert run(root, "annotate")[0] == 0 and run(root, "freeze")[0] == 0
        assert eqcodes.check(root) == []
        assert "SYN-REL" not in read(root, MODEL_PATH)


def test_line_structure():
    """Changes that leave the words in place and alter the program."""
    source = """\
def outside(d):
    c = {}
    for k in d:
        v = d[k]
        c[k] = v
    return c


def inside(n):
    s = 0
    for k in range(n):
        s += k
        s += 1
    return s


def model():
    return '''
    Cm : farad  # capacitance
    gl : siemens
    El : volt   # rest
    VT : volt
    '''
"""
    units = [unit("AA-LOOP-01", [text_place(
                 "inside", "for k in range(n): s += k s += 1", "m.py")]),
             unit("AA-PAR-01", [text_place(
                 "model", "El : volt # rest VT : volt", "m.py")])]
    table = [
        ("outside: a statement leaves its loop",
         "        c[k] = v\n", "    c[k] = v\n", {"RESIDUE"}),
        ("inside: a statement leaves its loop",
         "        s += 1\n", "    s += 1\n", {"LAYOUT"}),
        ("outside: a declaration joins a comment",
         "# capacitance\n    gl", "# capacitance gl", {"RESIDUE"}),
        ("inside: a declaration joins a comment",
         "# rest\n    VT", "# rest VT", {"LAYOUT"}),
        ("outside: a line split at a space", "farad  #", "farad\n    #",
         {"RESIDUE"}),
        ("inside: a line split at a space", "volt   #", "volt\n    #",
         {"LAYOUT"}),
        # The indentation of the first line of a unit lies outside its text,
        # and counts in its place fingerprint: both.
        ("the first line of a unit re-indented", "    El :", "  El :",
         {"LAYOUT", "RESIDUE"}),
    ]
    for name, old, new, expected in table:
        with repository(units, {"m.py": source}) as root:
            edit(root, "m.py", old, new)
            assert kinds(root) == expected, (name, eqcodes.check(root))
            # freeze accepts it, once looked at.
            assert run(root, "freeze")[0] == 0 and eqcodes.check(root) == []

    # A copy that no place registers is ordinary text: in another function,
    # and beyond the scope of the place (`outer` around `outer.inner`).
    loop = "%sfor k in range(n):\n%s    s += k\n%s    s += 1\n"
    twins = ("def f(n):\n    s = 0\n" + loop % (("    ",) * 3)
             + "    return s\n\n\n"
             "def outer(n):\n    def inner(n, s):\n"
             + loop % (("        ",) * 3)
             + "        return s\n    s = 0\n" + loop % (("    ",) * 3)
             + "    return inner(n, s)\n\n\n"
             "def g(n):\n    s = 0\n" + loop % (("    ",) * 3)
             + "    return s\n")
    text = "for k in range(n): s += k s += 1"
    copies = [unit("AA-LOOP-01", [text_place("f", text, "m.py")]),
              unit("AA-IN-01", [text_place("outer.inner", text, "m.py")])]
    end = "        s += 1\n    return "
    table = [
        ("registered, a statement leaves the loop", "def f", "s\n\n\ndef o",
         "    s += 1\n    return ", {"LAYOUT"}),
        ("another function, a statement leaves the loop", "def g", "s\n",
         "    s += 1\n    return ", {"RESIDUE"}),
        ("another function, a word changed", "def g", "s\n",
         "        s += 2\n    return ", {"RESIDUE"}),
        ("beyond the scope, a statement leaves the loop", "def outer",
         "inner(", "    s += 1\n    return ", {"RESIDUE"}),
        ("beyond the scope, a word changed", "def outer", "inner(",
         "        s += 2\n    return ", {"RESIDUE"}),
    ]
    for name, where, after, new, expected in table:
        with repository(copies, {"m.py": twins}) as root:
            whole = read(root, "m.py")
            at = whole.index(end + after, whole.index(where))
            write(root, "m.py", whole[:at] + new + whole[at + len(end):])
            found = eqcodes.check(root)
            assert {p[0] for p in found} == expected, (name, found)

    # Two changes in one file: neither hides the other.
    with repository(units, {"m.py": source}) as root:
        edit(root, "m.py", "        s += 1\n", "    s += 1\n")
        edit(root, "m.py", "        c[k] = v\n", "    c[k] = v\n")
        assert kinds(root) == {"LAYOUT", "RESIDUE"}


def test_areas_retired():
    areas = {"areas": {"NEU": "the neuron", "SYN": "the synapse",
                       "DAT": "tables"},
             "adopted": {"commit": "abc1234", "date": "2026-12-23"},
             "watch": ["run.py", "job.sh"]}
    files = {MODEL_PATH: MODEL, TABLE_PATH: TABLE,
             AREAS_PATH: yaml.safe_dump(areas),
             "run.py": "for a in b:\n    c()\n    d()\n", "job.sh": "ls\n"}
    units = base_units() + [
        unit("OLD-RULE-02", [], status="retired", retired=RETIRED),
        unit("DAT-KEPT-01", [dict(file=TABLE_PATH, whole_file=True,
                                  sha256=hashlib.sha256(TABLE).hexdigest())],
             reach="none")]

    def described(**change):
        return lambda root: write(root, AREAS_PATH,
                                  yaml.safe_dump(dict(areas, **change)))

    # OLD has no code in force and needs no description.
    table = [
        ("a watched file, a statement leaves its loop",
         lambda root: edit(root, "run.py", "    d()", "d()"), {"RESIDUE"}),
        ("a watched file, spaces only",
         lambda root: edit(root, "run.py", "in b:\n", "in  b: \n\n"), set()),
        ("a watched file removed",
         lambda root: (root / "job.sh").unlink(), {"RESIDUE"}),
        ("a file no longer watched", described(watch=["run.py"]), {"RESIDUE"}),
        ("a watched file that holds a unit",
         described(watch=["run.py", "job.sh", MODEL_PATH]),
         {"SCHEMA", "RESIDUE"}),
        ("an area without description",
         described(areas={"NEU": "n", "DAT": "d"}), {"SCHEMA"}),
        ("an unknown key", described(area={}), {"SCHEMA"}),
        ("an adoption without date", described(adopted={"commit": "abc"}),
         {"SCHEMA"}),
    ]
    for name, defect, expected in table:
        with repository(units, files) as root:
            defect(root)
            assert kinds(root) == expected, (name, eqcodes.check(root))

    with repository(units, files) as root:
        assert run(root, "render")[0] == 0
        text = read(root, "specs/REGISTER.md")
        for row in ("| NEU | the neuron |",
                    "Adopted at commit: abc1234, 2026-12-23.",
                    "| OLD-RULE-02 | unit OLD-RULE-02 | 2026-12-24 | def5678 "
                    "| D-060 | no longer needed |",
                    "| `job.sh` | watched, whole file | `%s` |" % sha16("ls")):
            assert row in text, (row, text)


def test_annotate_layout():
    many = "    s = '''\n" + "".join("    q%d = %d\n" % (k, k)
                                     for k in range(8)) + "    '''\n"
    source = ("import functools\n\n\n"
              "@functools.lru_cache\n"
              "def f(x):\n"
              + many +
              "    a = 1; b = 2\n"
              "    return s\n\n\n"
              "def g(x): return x*2\n")
    units = [unit("MOD-Q%d-01" % k, [text_place("f", "q%d = %d" % (k, k),
                                                "m.py")]) for k in range(8)]
    units += [unit("MOD-DEC-01", [text_place("<module>", "def f(x):", "m.py")]),
              unit("MOD-SEMI-01", [text_place("f", "b = 2", "m.py")]),
              unit("MOD-ONE-01", [text_place("g", "return x*2", "m.py")])]
    with repository(units, {"m.py": source}) as root:
        rows = read(root, "m.py").splitlines()
        at = rows.index("@functools.lru_cache")
        assert rows[at - 1] == "# codes: MOD-DEC-01", rows
        at = rows.index("    s = '''")
        assert rows[at - 2:at] == [
            "    # codes: MOD-Q0-01 MOD-Q1-01 MOD-Q2-01 MOD-Q3-01 MOD-Q4-01 "
            "MOD-Q5-01",
            "    # codes: MOD-Q6-01 MOD-Q7-01"], rows
        assert max(len(r) for r in rows) <= 79
        assert rows[rows.index("    a = 1; b = 2") - 1] == (
            "    # codes: MOD-SEMI-01")
        assert rows[-2:] == ["# codes: MOD-ONE-01", "def g(x): return x*2"]
        compile("\n".join(rows), "m.py", "exec")

    # A line written inside a text that spans two statements does not hide it.
    source = "def f(a, b):\n    c = a\n    d = b; e = 1\n    return c\n"
    units = [unit("MOD-TWO-01", [text_place("f", "c = a\nd = b", "m.py")]),
             unit("MOD-END-01", [text_place("f", "e = 1", "m.py")])]
    with repository(units, {"m.py": source}) as root:
        assert read(root, "m.py").count("# codes:") == 2


def test_diff():
    def git(root, *args):
        done = subprocess.run(
            ["git", "-C", str(root), "-c", "user.name=smoke",
             "-c", "user.email=smoke@example.invalid",
             "-c", "commit.gpgsign=false", "-c", "core.autocrlf=false"]
            + list(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert done.returncode == 0, done.stdout
        return done.stdout.decode("ascii", "replace").strip()

    def commit(root):
        git(root, "add", "-A")
        git(root, "commit", "-q", "--allow-empty", "-m", "state")
        return git(root, "rev-parse", "HEAD")

    with repository() as root:
        git(root, "init", "-q")
        first = commit(root)
        same = commit(root)
        assert run(root, "diff", first, same) == (0, [])

        # One change of each sort: NEU-VM revised, NEU-NEW added, NEU-HOLD
        # retired, SYN-GATE changed under its code, a line added in copy_of_it.
        edit(root, MODEL_PATH, "(EL - V)", "(EL + V)")
        edit(root, MODEL_PATH, "-g/tau_g", "-g/tau_h")
        edit(root, MODEL_PATH, "y = n + 1", "y = n + 3")
        units = base_units()
        units[0] = unit("NEU-VM-02",
                        [text_place("network", VM.replace("-", "+"))])
        units[1].update(status="retired", retired=RETIRED)
        units[2]["places"][0]["text"] = GATE.replace("tau_g", "tau_h")
        units.append(unit("NEU-NEW-01", [text_place("network", "return eqs")]))
        write_units(root, units)
        second = commit(root)
        # The working tree is not read: spoil it.
        shutil.rmtree(root / "specs")
        (root / MODEL_PATH).unlink()
        state = git(root, "status", "--porcelain")
        code, lines = run(root, "diff", first, second)
        assert git(root, "status", "--porcelain") == state
        assert code == 1
        old, new = (eqcodes.fingerprint(t) for t in
                    (GATE, GATE.replace("tau_g", "tau_h")))
        assert lines[:4] == [
            "RETIRED: NEU-HOLD-01", "ADDED: NEU-NEW-01",
            "REVISED: NEU-VM-01 -> NEU-VM-02",
            "TEXT: SYN-GATE-02 unchanged, but %s:network: %s -> %s"
            % (MODEL_PATH, old, new)], lines
        assert [r.split(": ")[1] for r in lines[4:]] == [
            MODEL_PATH, MODEL_PATH + ":copy_of_it", MODEL_PATH + ":network"]
        assert all(r.startswith("RESIDUE: ") for r in lines[4:])

        # Only a revision: text, register and code together, no residue.
        git(root, "checkout", "-q", "-f", first)
        edit(root, MODEL_PATH, "(EL - V)", "(EL + V)")
        units = base_units()
        units[0] = unit("NEU-VM-02",
                        [text_place("network", VM.replace("-", "+"))])
        write_units(root, units)
        assert run(root, "annotate")[0] == 0
        assert run(root, "freeze")[0] == 0
        assert eqcodes.check(root) == []
        third = commit(root)
        code, lines = run(root, "diff", first, third)
        assert (code, lines) == (1, ["REVISED: NEU-VM-01 -> NEU-VM-02"]), lines

        # The layout of a unit, and a watched file.
        write(root, AREAS_PATH, "areas: {NEU: n, SYN: s, DAT: d}\n"
                                "watch: [other.txt]\n")
        write(root, "other.txt", "a\n b\n")
        fourth = commit(root)
        write(root, "other.txt", "a\nb\n")
        edit(root, MODEL_PATH, "range(n):\n        total += u*x\n    return "
             "total", "range(n): total += u*x\n    return total")
        code, lines = run(root, "diff", fourth, commit(root))
        assert (code, lines) == (1, [
            "LAYOUT: SYN-REL-01 unchanged, but %s:copy_of_it: %s -> %s" % (
                MODEL_PATH,
                sha16("4\nfor k in range(n):\n        total += u*x"),
                sha16("4\nfor k in range(n): total += u*x")),
            "RESIDUE: other.txt: %s -> %s" % (sha16("a\n b"), sha16("a\nb"))
        ]), lines
        with contextlib.redirect_stderr(io.StringIO()):
            assert run(root, "diff", first, "no-such-commit") == (2, [])


def test_contract():
    kinds_known = ("SCHEMA", "MISSING", "AMBIGUOUS", "IDENTICAL", "DATA",
                   "RESIDUE", "COMMENT", "OVERLAP", "LAYOUT", "REGISTER OK")
    with repository() as root:
        code, lines = run(root, "list")
        assert (code, lines) == (0, eqcodes.codes_in_force(root))
        code, lines = run(root, "list", "--json")
        assert json.loads("\n".join(lines)) == eqcodes.codes_in_force(root)
        code, lines = run(root, "digest")
        assert lines == [eqcodes.digest(eqcodes.codes_in_force(root))]
        units = eqcodes.load_register(root)
        assert [u["code"] for u in units] == [u["code"] for u in base_units()]

        assert run(root, "render")[0] == 0
        page = (root / "specs/REGISTER.md").read_bytes()
        assert run(root, "render")[0] == 0
        assert (root / "specs/REGISTER.md").read_bytes() == page
        text = page.decode("utf-8")
        assert ("| NEU-VM-01 | unit NEU-VM-01 | equation | both | "
                "`model/net.py:network` | `%s` |" % sha16("4\n" + VM)
                ) in text, text
        assert text.count("| DAT-TAB-0") == 4  # in force, three revisions

        good = {line.split(":")[0] for line in run(root, "check")[1]}
        assert good == {"REGISTER OK"}
        edit(root, MODEL_PATH, "(EL - V)", "(EL + V)")
        write(root, TABLE_PATH, b"")
        code, lines = run(root, "check")
        assert code == 1 and len(lines) == len(eqcodes.check(root))
        assert all(line.split(":")[0] in kinds_known for line in lines), lines
        frozen = read(root, "specs/register/residues.yaml")
        code, lines = run(root, "freeze")
        assert code == 1 and lines
        assert read(root, "specs/register/residues.yaml") == frozen

        # The command line itself, and its default root.
        script = root / "specs/register/eqcodes.py"
        shutil.copy(eqcodes.__file__, script)
        done = subprocess.run([sys.executable, str(script), "check"],
                              stdout=subprocess.PIPE, cwd=tempfile.gettempdir())
        assert done.returncode == 1
        assert done.stdout.decode("utf-8").splitlines() == run(root, "check")[1]


def test_determinism():
    results = []
    for _ in range(2):
        with repository() as root:
            assert run(root, "render")[0] == 0
            results.append([read(root, p) for p in (
                MODEL_PATH, "specs/register/residues.yaml",
                "specs/REGISTER.md")])
    assert results[0] == results[1]


def test_edge_cases():
    # Empty register: with no file, and with an empty list.
    with repository(units=[], files={"a.txt": "x"}) as root:
        expected = (0, ["REGISTER OK: 0 codes in force, 0 places, 0 files"])
        assert run(root, "check") == expected
        (root / "specs/register/units/base.yaml").unlink()
        assert run(root, "check") == expected
        (root / "specs/register/units").rmdir()
        assert kinds(root) == {"SCHEMA"}  # a wrong --root is not "OK"

    # Occurrences are counted without overlap: "zz" twice in "zzzz".
    units = [unit("AA-PAIR-01", [text_place("<module>", "zz", "a.txt",
                                            count=2)])]
    with repository(units, {"a.txt": "zzzz"}) as root:
        assert eqcodes.check(root) == []

    # Nested function; the first definition of a name at its level; a file
    # that is not Python; non-ASCII text; no line end at the end of the file;
    # a byte-order mark.
    source = ("\ufeffdef outer():\n    # G\u00f3rski \u2014 eq. 2.1\n"
              "    def inner(v):\n        w = v*2\n        return w\n"
              "    return inner\n\n\n"
              "if True:\n    def twin():\n        return 1\n"
              "else:\n    def twin():\n        return 2\n"
              "NAME = 'G\u00f3rski'; END = 1")
    notes = "step 1:  do\n  this\n# codes: not ours\n"
    units = [unit("AA-NEST-01", [text_place("outer.inner", "w = v*2", "m.py")]),
             unit("AA-TWIN-01", [text_place("twin", "return 1", "m.py")]),
             unit("AA-NAME-01", [text_place("<module>", "NAME = 'G\u00f3rski'",
                                            "m.py")]),
             unit("AA-NOTE-01", [text_place("<module>", "1: do this",
                                            "n.txt")])]
    with repository(units, {"m.py": source, "n.txt": notes}) as root:
        assert read(root, "n.txt") == notes
        text = read(root, "m.py")
        assert text.startswith("\ufeffdef outer")
        assert ("        # codes: AA-NEST-01\n        w = v*2\n") in text
        assert text.endswith("\n# codes: AA-NAME-01\n"
                             "NAME = 'G\u00f3rski'; END = 1")
        path = root / "m.py"
        assert eqcodes.scope_text(path, "outer.inner").startswith(
            "    def inner(v):\n")
        assert "return 1" in eqcodes.scope_text(path, "twin")
        assert eqcodes.scope_text(root / "n.txt", "<module>") == notes
        for name, symbol in (("m.py", "inner"), ("n.txt", "outer")):
            try:
                eqcodes.scope_text(root / name, symbol)
            except KeyError:
                continue
            raise AssertionError("no KeyError for %s in %s" % (symbol, name))
        # A comment line in a file that is not Python is ordinary text.
        edit(root, "n.txt", "not ours", "changed")
        assert kinds(root) == {"RESIDUE"}
        edit(root, "n.txt", "changed", "not ours")

        # A file that does not parse, a symbol gone, a file gone.
        edit(root, "m.py", "return inner", "return inner)")
        assert "MISSING" in kinds(root)
        edit(root, "m.py", "return inner)", "return inner")
        assert kinds(root) == set()
        edit(root, "m.py", "def inner", "def other")
        assert "MISSING" in kinds(root)
        path.unlink()
        problems = eqcodes.check(root)
        assert {p[0] for p in problems} == {"MISSING"}, problems
        assert len(problems) == 3 and "does not exist" in problems[0][2]


# ---------------------------------------------------------------- runner ---

def _environment():
    parts = [f"python {platform.python_version()}"]
    for package in REPORT_PACKAGES:
        try:
            parts.append(f"{package} {importlib.metadata.version(package)}")
        except importlib.metadata.PackageNotFoundError:
            parts.append(f"{package} (not installed)")
    parts.append(platform.platform())
    return " | ".join(parts)


def main():
    checks = [(name, obj) for name, obj in globals().items()
              if name.startswith("test_") and callable(obj)]
    print(f"== {Path(__file__).name}")
    print(_environment())

    results = []
    for name, func in checks:
        start = time.perf_counter()
        try:
            func()
            status, detail = "PASS", ""
        except unittest.SkipTest as exc:
            status, detail = "SKIP", str(exc)
        except NotImplementedError as exc:
            status, detail = "TODO", str(exc)
        except AssertionError as exc:
            status, detail = "FAIL", str(exc)
        except Exception:  # unexpected errors are reported, never hidden
            status, detail = "ERROR", traceback.format_exc()
        results.append((name, status, time.perf_counter() - start, detail))

    width = max([len(name) for name, _, _, _ in results] + [4])
    for name, status, seconds, detail in results:
        lines = detail.strip().splitlines()
        headline = lines[0] if lines else ""
        print(f"{status:<5}  {name:<{width}}  {seconds:8.3f}s  {headline}".rstrip())

    for name, status, _seconds, detail in results:
        if status in ("FAIL", "ERROR"):
            print(f"\n---- {status}: {name}\n{detail.strip()}")

    counts = {s: sum(1 for r in results if r[1] == s)
              for s in ("PASS", "FAIL", "ERROR", "TODO", "SKIP")}
    print("\n-- " + ", ".join(f"{n} {s.lower()}" for s, n in counts.items()))
    failed = counts["FAIL"] + counts["ERROR"] + counts["TODO"]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
