"""Smoke test for the register of identification codes -- Block 31 in
specs/SPEC.md (specs/register/eqcodes.py).

Checks, from the strongest oracle to the weakest
    test_known_answer     normalise, fingerprint, digest on fixed strings; the
                          residue of a small file written out by hand
    test_reference        a correct register of a synthetic repository gives
                          REGISTER OK with the counts expected
    test_problem_kinds    each seeded defect gives exactly the kinds of
                          problem that the definitions imply
    test_reregister       a text changed under its code: TEXT, and `freeze`
                          only for a code that is named
    test_links            symbolic links are refused, by check and diff alike
    test_convergence      skipped: not a discretisation
    test_invariants       whitespace that changes nothing, annotate, freeze
    test_line_structure   indentation, joined and split lines are reported
    test_areas_retired    areas.yaml, watched files, retired units
    test_mutation         the property of amendments 4 and 5 on random
                          edits of a synthetic module
    test_mutation_real    the same on a real file, named by the environment
                          variables EQCODES_MUTATION_ROOT (a repository with
                          a register) and EQCODES_MUTATION_FILE (path of the
                          file from that root); the root is only read
    test_annotate_layout  where the `# codes:` lines go, and their width
    test_diff             two commits of the temporary repository
    test_contract         public API, output lines, exit codes, render
    test_page             the rendered page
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

import ast
import contextlib
import copy
import hashlib
import importlib.metadata
import io
import json
import os
import platform
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
import tokenize
import traceback
import unittest
import unittest.mock
import warnings
from pathlib import Path

import yaml

sys.dont_write_bytecode = True  # leave no __pycache__ beside the tool
sys.path.insert(0, str(Path(__file__).resolve().parent))
import eqcodes  # noqa: E402

REPORT_PACKAGES = ("PyYAML",)
SEED = 12345
SYNTHETIC_EDITS = 1000
REAL_EDITS = 1000
NOTES = {}      # what a check has to say when it passes, by its name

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
            for command in (("annotate",), ("freeze", "--first"), ("check",)):
                code, lines = run(root, *command)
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
        inner = "def f():\n    <<AA-SUM#1.1>>\n    <<AA-ALSO#1.1>>"
        outer = "def g():\n    <<AA-CAP#1.1>> = p + q"
        assert eqcodes.residues(root) == {
            "files": {"m.py": sha16(inner + "\n" + outer)},
            "symbols": {"m.py": {"f": sha16(inner), "g": sha16(outer)}},
            "places": {"AA-SUM-01": [sha16("4\na = p + q")],
                       "AA-ZED-01": [sha16("4\np + q")],
                       "AA-DUP-01": [sha16("4\nb = p")],
                       "AA-ALSO-01": [sha16("4\nb = p")],
                       "AA-CAP-01": [sha16("4\nA")]},
            "words": {"AA-SUM-01": [sha16("a = p + q")],
                      "AA-ZED-01": [sha16("p + q")],
                      "AA-DUP-01": [sha16("b = p")],
                      "AA-ALSO-01": [sha16("b = p")],
                      "AA-CAP-01": [sha16("A")]},
            "watched": {}}

    # Structural text and place fingerprint by hand: tabs, line ends, trailing
    # spaces, empty lines (runs of spaces are kept); two occurrences in source order.
    source = "  x  =  1 \t\r\n\n\t y\t= 2\rz\n    x = 1\n  y =   2\n"
    units = [unit("AA-TWO-01", [text_place("<module>", "x = 1 y = 2", "n.txt",
                                           count=2)])]
    with repository(units, {"n.txt": source, "w.txt": source},
                    ready=False) as root:
        write(root, AREAS_PATH, "areas: {AA: all}\nwatch: [w.txt]\n")
        found = eqcodes.residues(root)
        assert found["places"] == {"AA-TWO-01": [
            sha16("2\nx  =  1\n         y      = 2"),
            sha16("4\nx = 1\n  y =   2")]}
        # One for each place, not for each occurrence.
        assert found["words"] == {"AA-TWO-01": [sha16("x = 1 y = 2")]}
        assert found["files"] == {"n.txt": sha16(
            "  <<AA-TWO#1.1>>\nz\n    <<AA-TWO#1.2>>")}
        assert found["watched"] == {"w.txt": sha16(
            "  x  =  1\n         y      = 2\nz\n    x = 1\n  y =   2")}


def test_reference():
    with repository() as root:
        code, lines = run(root, "check")
        assert (code, lines) == (0, [
            "REGISTER OK: 5 codes in force, 6 places, 2 files"]), lines
        assert eqcodes.check(root) == []
        assert eqcodes.codes_in_force(root) == [
            "DAT-TAB-03", "NEU-HOLD-01", "NEU-VM-01", "SYN-GATE-02",
            "SYN-REL-01"]


def reworded(root, code="SYN-GATE-02"):
    """One equation changed in the source and in the register together."""
    edit(root, MODEL_PATH, "-g/tau_g", "-g/tau_h")
    units = base_units()
    units[2] = unit(code, [text_place("network",
                                      GATE.replace("tau_g", "tau_h"))])
    write_units(root, units)


def rewrite_residues(root, change):
    path = "specs/register/residues.yaml"
    content = yaml.safe_load(read(root, path))
    change(content)
    write(root, path, yaml.safe_dump(content))


def test_reregister():
    """A text cannot change under its code without being said."""
    path = "specs/register/residues.yaml"
    with repository() as root:
        reworded(root)
        frozen = read(root, path)
        found = eqcodes.check(root)
        assert [p[:2] for p in found] == [("TEXT", "SYN-GATE-02")], found
        # Refused: bare, for another code, for a code that does not exist.
        for named, expected in (([], 1), (["NEU-VM-01"], 1)):
            args = ["--reregister"] + named if named else []
            code, lines = run(root, "freeze", *args)
            assert code == expected and len(lines) == 1, (named, lines)
            assert lines[0].startswith("TEXT: SYN-GATE-02: "), lines
        with contextlib.redirect_stderr(io.StringIO()):
            assert run(root, "freeze", "--reregister", "SYN-GATE-02",
                       "SYN-GATE-07") == (2, [])
        assert read(root, path) == frozen
        # A second text changed: naming one code does not pass the other.
        units = yaml.safe_load(read(root, "specs/register/units/base.yaml"))
        units["units"][1]["places"][0]["text"] = "(unless  refractory"
        write_units(root, units["units"])
        code, lines = run(root, "freeze", "--reregister", "SYN-GATE-02")
        assert code == 1 and read(root, path) == frozen
        assert [x.split(": ")[:2] for x in lines] == [["TEXT", "NEU-HOLD-01"]]
        # Both named: written, and clean.
        code, lines = run(root, "freeze", "--reregister", "SYN-GATE-02",
                          "NEU-HOLD-01")
        assert code == 0 and lines[1:] == [
            "registered again under its code: NEU-HOLD-01",
            "registered again under its code: SYN-GATE-02"], lines
        assert eqcodes.check(root) == []

    # Naming a code passes TEXT, and nothing else.
    with repository() as root:
        reworded(root)
        write(root, TABLE_PATH, b"")
        code, lines = run(root, "freeze", "--reregister", "SYN-GATE-02",
                          "DAT-TAB-03")
        assert code == 1 and [x.split(":")[0] for x in lines] == ["DATA"]

    # A file from before `words`: it holds no frozen text, so freeze refuses
    # it (Amendment 9); a first freeze completes it.
    with repository() as root:
        whole = read(root, path)
        rewrite_residues(root, lambda content: content.pop("words"))
        legacy = read(root, path)
        assert "words" not in legacy
        assert eqcodes.check(root) == []
        code, lines = run(root, "freeze")
        assert code == 1 and lines == [NO_FROZEN_TEXT % 4], lines
        assert read(root, path) == legacy
        assert run(root, "freeze", "--first")[0] == 0
        assert read(root, path) == whole


NO_FROZEN_TEXT = ("TEXT: specs/register/residues.yaml: no frozen text to "
                  "compare %d codes with: restore the file from the "
                  "repository and run freeze again, or give --first for a "
                  "first freeze")


def test_first_freeze():
    """Amendment 9: freeze never writes a frozen text it could not compare
    with an earlier one, unless it is told that this is a first freeze."""
    path = "specs/register/residues.yaml"
    file = lambda root: root / path

    # No file: refused, nothing written; --first writes it and says so.
    with repository(ready=False) as root:
        assert run(root, "annotate")[0] == 0
        assert run(root, "freeze") == (1, [NO_FROZEN_TEXT % 4])
        assert not file(root).exists()
        code, lines = run(root, "freeze", "--first")
        assert code == 0 and len(lines) == 2 and lines[0].startswith("wrote ")
        assert lines[1] == ("first freeze: 4 codes have no frozen text to "
                            "compare with"), lines
        assert eqcodes.check(root) == []

    # The scenario of the final check: a text changed in the source and in
    # the register, residues.yaml deleted. Refused; with the file restored
    # the change is reported as TEXT, and passes only when it is named.
    with repository() as root:
        frozen = read(root, path)
        digest = eqcodes.digest(eqcodes.codes_in_force(root))
        reworded(root)
        file(root).unlink()
        assert run(root, "freeze") == (1, [NO_FROZEN_TEXT % 4])
        assert not file(root).exists()
        write(root, path, frozen)
        code, lines = run(root, "freeze")
        assert code == 1 and len(lines) == 1, lines
        assert lines[0].startswith("TEXT: SYN-GATE-02: "), lines
        assert read(root, path) == frozen
        assert run(root, "freeze", "--reregister", "SYN-GATE-02")[0] == 0
        assert eqcodes.check(root) == []
        assert eqcodes.digest(eqcodes.codes_in_force(root)) == digest

    # A file that cannot be read holds no frozen text either.
    with repository() as root:
        for damaged in (b"- not a mapping\n", b"files: {}\n", b"\xff\xfe"):
            write(root, path, damaged)
            code, lines = run(root, "freeze")
            assert (code, lines) == (1, [NO_FROZEN_TEXT % 4]), (damaged,
                                                                 lines)
            assert file(root).read_bytes() == damaged, damaged

    # No code with a text: nothing to compare, with or without --first.
    table = [u for u in base_units() if u["code"] == "DAT-TAB-03"]
    for more in ((), ("--first",)):
        with repository(table, ready=False) as root:
            code, lines = run(root, "freeze", *more)
            assert code == 0 and len(lines) == 1, (more, lines)
            assert lines[0].startswith("wrote "), lines
            assert eqcodes.check(root) == []

    # Frozen texts exist, and one code has its places frozen without its
    # text: TEXT for that code, passed only by naming it.
    with repository() as root:
        whole = read(root, path)
        rewrite_residues(root, lambda c: c["words"].pop("SYN-GATE-02"))
        partial = read(root, path)
        expected = ("TEXT: SYN-GATE-02: residues.yaml holds its places and "
                    "no frozen text, under an unchanged code")
        for more in ((), ("--reregister", "NEU-VM-01")):
            assert run(root, "freeze", *more) == (1, [expected]), more
            assert read(root, path) == partial
        code, lines = run(root, "freeze", "--reregister", "SYN-GATE-02")
        assert code == 0 and lines[1:] == [
            "registered again under its code: SYN-GATE-02"], lines
        assert read(root, path) == whole and eqcodes.check(root) == []

    # --first where frozen texts exist is a mistake: exit 2, nothing written.
    with repository() as root:
        whole = read(root, path)
        with contextlib.redirect_stderr(io.StringIO()) as said:
            assert run(root, "freeze", "--first") == (2, [])
        assert "--first" in said.getvalue(), said.getvalue()
        assert read(root, path) == whole

    # A code that is new to the file (in neither mapping) is frozen as before.
    with repository() as root:
        units = base_units()
        units.append(unit("NEU-NEW-01",
                          [text_place("copy_of_it", "y = n + 1")]))
        write_units(root, units)
        assert run(root, "annotate")[0] == 0
        code, lines = run(root, "freeze")
        assert code == 0 and len(lines) == 1, lines
        assert eqcodes.check(root) == []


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
        # two copies are no longer equal. The code is unchanged: TEXT.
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
         {"IDENTICAL", "TEXT"}),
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
        ("a text changed with the source, its code kept", reworded, {"TEXT"}),
        ("a text changed in the register only, its code kept",
         register(lambda u: u[2]["places"][0].update(text="-g/tau_g")),
         {"TEXT", "RESIDUE"}),
        ("a text of a frozen code taken out of the register",
         register(lambda u: u[3]["places"].pop()),
         {"TEXT", "RESIDUE", "COMMENT"}),
        ("a text changed with the source and its code revised",
         lambda root: reworded(root, "SYN-GATE-03"),
         {"LAYOUT", "RESIDUE", "COMMENT"}),
        ("`words` without a code that `places` holds",
         lambda root: rewrite_residues(
             root, lambda c: c["words"].pop("NEU-VM-01")), {"RESIDUE"}),
        ("a stem in force twice", register(second_revision), {"SCHEMA"}),
        ("a revision gap", register(lambda u: u[4]["history"].pop(1)),
         {"SCHEMA"}),
        ("a last revision that is not the code's",
         register(lambda u: u[4]["history"].pop()), {"SCHEMA"}),
        ("a malformed code", register(malformed), {"SCHEMA"}),
        ("two lines of a unit joined",
         source("range(n):\n        total += u*x\n    return total",
                "range(n): total += u*x\n    return total"), {"LAYOUT"}),
        ("spaces changed inside a string of a unit",
         source("-g/tau_g     :", "-g/tau_g    :"), {"LAYOUT"}),
        ("spaces changed inside a string outside every unit",
         source("siemens\n    '''", "siemens\n     '''"), {"RESIDUE"}),
        ("a placeholder of a code in force typed in the source",
         source("    y = n + 1\n", "    y = n + 1  # <<NEU-VM#7.12>>\n"),
         {"SCHEMA", "RESIDUE"}),
        ("a unit exchanged with its placeholder",
         source("(unless refractory)", "<<NEU-HOLD#1.1>>"),
         {"SCHEMA", "MISSING", "COMMENT"}),
        ("the like of a placeholder, of no code in force",
         source("    y = n + 1\n", "    y = n + 1  # <<NEU-XX#1.1>>\n"),
         {"RESIDUE"}),
        ("a register file with an anchor and an alias",
         lambda root: edit(root, "specs/register/units/base.yaml",
                           "block: 31\n    change: revision 1",
                           "block: &b 31\n    change: revision 1"),
         {"SCHEMA", "RESIDUE", "COMMENT"}),
        ("an alias that contains itself",
         lambda root: write(root, "specs/register/units/z.yaml",
                            "units: &u [*u]\n"), {"SCHEMA"}),
        ("a register file named *.yml",
         lambda root: write(root, "specs/register/units/z.yml",
                            "units: []\n"), {"SCHEMA"}),
        ("another file in units/",
         lambda root: write(root, "specs/register/units/note.txt", ""),
         {"SCHEMA"}),
        ("a subfolder of units/",
         lambda root: write(root, "specs/register/units/sub/a.yaml",
                            "units: []\n"), {"SCHEMA"}),
        (".gitkeep in units/",
         lambda root: write(root, "specs/register/units/.gitkeep", ""), set()),
        ("a folder named like a register file",
         lambda root: (root / "specs/register/units/d.yaml").mkdir(),
         {"SCHEMA"}),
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
        assert kinds(root) == {"OVERLAP", "LAYOUT"}  # a code not yet frozen
        assert run(root, "freeze")[0] == 1

    # All problems are reported, not only the first.
    with repository() as root:
        edit(root, MODEL_PATH, "(EL - V)", "(EL + V)")
        write(root, TABLE_PATH, b"")
        assert kinds(root) == {"MISSING", "RESIDUE", "COMMENT", "DATA"}


def as_link(root, path):
    """Moves a file aside and leaves a symbolic link to it."""
    (root / path).rename(root / "aside")
    (root / path).symlink_to(root / "aside")


def git(root, *args):
    done = subprocess.run(
        ["git", "-C", str(root), "-c", "user.name=smoke",
         "-c", "user.email=smoke@example.invalid",
         "-c", "commit.gpgsign=false", "-c", "core.autocrlf=false",
         "-c", "core.symlinks=true"]
        + list(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert done.returncode == 0, done.stdout
    return done.stdout.decode("ascii", "replace").strip()


def commit(root):
    git(root, "add", "-A")
    git(root, "commit", "-q", "--allow-empty", "-m", "state")
    return git(root, "rev-parse", "HEAD")


def test_links():
    """A file under control that is a symbolic link: SCHEMA, for `check` and
    for `diff` alike, and nothing is written."""
    areas = "areas: {NEU: n, SYN: s, DAT: d}\nwatch: [w.txt]\n"
    files = {MODEL_PATH: MODEL, TABLE_PATH: TABLE, AREAS_PATH: areas,
             "w.txt": "w\n"}
    register = "specs/register/units/base.yaml"
    for path in (register, "specs/register/residues.yaml", AREAS_PATH,
                 MODEL_PATH, TABLE_PATH, "w.txt"):
        with repository(files=files) as root:
            git(root, "init", "-q")
            as_link(root, path)
            message = ("SCHEMA", path, "is a symbolic link")
            assert message in eqcodes.check(root), path
            at = commit(root)
            code, lines = run(root, "diff", at, at)
            assert code == 1 and "SCHEMA: %s: %s: %s" % (
                (at[:12],) + message[1:]) in lines, (path, lines)
            # Both read the same: the same kinds, but for those that `diff`
            # does not print.
            said = {line.split(":")[0] for line in lines}
            assert said == kinds(root) - {"RESIDUE", "LAYOUT", "COMMENT", "TEXT"}, (
                path, said, kinds(root))
            for command in ("freeze", "annotate"):
                assert run(root, command)[0] == 1, (path, command)
            with contextlib.redirect_stderr(io.StringIO()):
                for command in ("list", "digest", "render"):
                    assert run(root, command) == (2, []), (path, command)
            assert not (root / "specs/REGISTER.md").exists()
    # A folder on the way that is a link: the same.
    with repository() as root:
        as_link(root, "model")
        assert ("SCHEMA", MODEL_PATH, "is a symbolic link"
                ) in eqcodes.check(root)


def test_convergence():
    raise unittest.SkipTest("not a discretisation")


def test_invariants():
    # Whitespace that changes nothing: trailing spaces, empty lines (also
    # between a `# codes:` line and its statement), CRLF; and
    # annotate leaves all of it alone.
    with repository() as root:
        rows = []
        for row in read(root, MODEL_PATH).splitlines():
            rows += [row if "# codes:" in row else row + "  \t", "", " \t"]
        write(root, MODEL_PATH, "\r\n".join(rows) + "\r\n\r\n")
        assert eqcodes.check(root) == [], eqcodes.check(root)
        assert run(root, "annotate") == (0, [])
    # A run of spaces inside a line is not such whitespace (a string literal).
    with repository() as root:
        edit(root, MODEL_PATH, "     : siemens", "      : siemens")
        assert kinds(root) == {"LAYOUT"}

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
        assert run(root, "freeze", "--first")[0] == 0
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
         lambda root: edit(root, "run.py", "in b:\n", "in b: \n\n"), set()),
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


# The property of amendment 4, item 5, with amendment 5. S(T) and the segments are computed here
# without the tool.

TWISTED = """\
import functools


def step(x, y, n):
    # two places of one unit, and a statement of no unit
    x = x + y
    y = 2*x
    z = 'a  b' + "c # d"
    for k in range(n):
        x += k
        y += x
    return x, y, z


def model(kind):
    eqs = '''
    dV/dt  = (EL - V)/tau  : volt (unless refractory)   # leak only
    dg/dt  = -g/tau_g      : siemens
    x_S -= r_Sr            # G\u00f3rski
    noise = sigma*randn()  : volt
    '''
    if kind:
        eqs += '''
        x_S -= r_Sr
        '''
    return eqs


def twin(x, y, n):
    for k in range(n):
        x += k
        y += x
    return x + \\
        y


@functools.lru_cache
def one(x): return x*2


def indented():
\treturn 'aa bb cc dd ee'
"""


def twisted_units():
    def place(symbol, text, **more):
        return text_place(symbol, text, "m.py", **more)
    return [
        unit("AA-MAP-01", [place("step", "x = x + y"),
                           place("step", "y = 2*x")]),
        unit("AA-LOOP-01", [place("step",
                                  "for k in range(n): x += k y += x")]),
        unit("AA-VM-01", [place("model", "dV/dt = (EL - V)/tau : volt")]),
        unit("AA-HOLD-01", [place("model", "(unless refractory)")]),
        unit("AA-GATE-01", [place("model",
                                  "dg/dt = -g/tau_g : siemens")]),
        unit("AA-REL-01", [place("model", "x_S -= r_Sr", count=2)]),
        unit("AA-ONE-01", [place("one", "return x*2")]),
    ] + [unit("LNG-OBJCT%d-01" % k, [place("indented", text)])
         for k, text in enumerate(("aa", "bb", "cc", "dd", "ee"))]


def own_structural(text):
    lines = []
    for line in text.replace("\r\n", "\n").replace("\r", "\n").split("\n"):
        out = ""
        for char in line:
            out += " " * (8 - len(out) % 8) if char == "\t" else char
        while out.endswith(" "):
            out = out[:-1]
        if out:
            lines.append(out)
    return "\n".join(lines)


def own_view(text):
    """(S(T), `# codes:` lines with the number of the non-empty line of T that
    follows each); None when the text is not Python any more."""
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ast.parse("\n".join(lines))
        tokens = list(tokenize.generate_tokens(
            io.StringIO("\n".join(lines)).readline))
    except (SyntaxError, ValueError, tokenize.TokenError):
        return None
    codes = {t.start[0] - 1 for t in tokens if t.type == tokenize.COMMENT
             and t.string.startswith("# codes:")
             and not lines[t.start[0] - 1][:t.start[1]].strip()}
    kept, notes = [], []
    for index, line in enumerate(lines):
        if index in codes:
            body = line.lstrip(" \t")
            notes.append((len(kept), line[:len(line) - len(body)]
                          .expandtabs(8) + body))
        elif line.strip(" \t"):
            kept.append(line)
    return own_structural("\n".join(kept)), notes


def own_segments(text, units, path):
    """{stem: [(start, end)]} of the registered texts in their symbols, found
    with a regular expression; a text with a `# codes:` line inside is left
    out."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = ast.parse(text)
    starts = [0]
    for line in text.split("\n"):
        starts.append(starts[-1] + len(line) + 1)
    found = {}
    for entry in units:
        if entry.get("status") == "retired":
            continue
        for place in entry["places"]:
            if place["file"] != path or "text" not in place:
                continue
            node = tree
            names = ([] if place["symbol"] == "<module>"
                     else place["symbol"].split("."))
            for name in names:
                node = next(d for d in ast.walk(node)
                            if getattr(d, "name", None) == name
                            and d is not node)
            first, last = ((starts[node.lineno - 1], starts[node.end_lineno])
                           if names else (0, len(text)))
            pattern = r"[ \t\r\n]+".join(re.escape(word) for word in
                                         place["text"].split())
            for match in re.compile(pattern).finditer(text, first, last):
                found.setdefault(entry["code"][:-3], []).append(match.span())
    return found


def random_edit(rng, text, segments):
    """(name, edited text) of one random edit. Half of the edits of single
    characters fall inside a segment."""
    alphabet = "abkxyV019 \t\n\r#'\"\\()=+-*/:.\u00e9"
    lines = text.splitlines(True)
    spans = [span for own in segments.values() for span in own]

    def position():
        if rng.random() < 0.5:
            start, end = rng.choice(spans)
            return rng.randrange(start, end)
        return rng.randrange(len(text))

    def exchange(one, two):
        (a, b), (c, d) = sorted((one, two))
        return text[:a] + text[c:d] + text[b:c] + text[a:b] + text[d:]

    def with_line(change):
        index = rng.randrange(len(lines))
        return "".join(lines[:index] + change(lines[index])
                       + lines[index + 1:])

    def reindent(line):
        body = line.lstrip(" ")
        width = len(line) - len(body)
        return [rng.choice(["\t" * (width // 8) + " " * (width % 8),
                            " " * max(0, width + rng.choice(
                                [-8, -4, -2, -1, 1, 2, 4, 8]))]) + body]

    def several():
        return [stem for stem, own in segments.items() if len(own) > 1]

    def blank(line):
        return [rng.choice(["\n", "  \n", "\t\n"]), line]

    def pad(line):
        bare = line.rstrip("\n")
        return [bare + rng.choice([" ", "\t", "   "]) + line[len(bare):]]

    name = rng.choice(["replace", "insert", "delete", "space", "drop line",
                       "repeat line", "re-indent", "swap lines", "join",
                       "split", "swap own segments", "swap segments",
                       "empty line", "trailing space", "line end"])
    if name in ("replace", "insert", "delete"):
        at = position()
        new = "" if name == "delete" else rng.choice(alphabet)
        return name, text[:at] + new + text[at + (name != "insert"):]
    if name == "space":       # a run of spaces inside a line, retyped
        runs = [m for m in re.finditer(r"(?<=[^ \n]) +(?=[^ \n])", text)]
        run = rng.choice(runs)
        new = rng.choice([run.group() + " ", run.group()[1:] + "\t",
                          run.group()[1:] or "  "])
        return name, text[:run.start()] + new + text[run.end():]
    if name in ("swap lines", "join"):
        index = rng.randrange(len(lines) - 1)
        pair = lines[index:index + 2]
        new = (pair[::-1] if name == "swap lines" else
               [pair[0].rstrip("\n") + rng.choice(["", " "])
                + pair[1].lstrip(" ")])
        return name, "".join(lines[:index] + new + lines[index + 2:])
    if name == "split":
        at = position()
        return name, text[:at] + rng.choice(["\n", "\n    "]) + text[at:]
    if name == "swap own segments" and several():
        return name, exchange(*rng.sample(segments[rng.choice(several())], 2))
    if name in ("swap own segments", "swap segments"):
        one, two = rng.sample(sorted(segments), 2)
        return "swap segments", exchange(rng.choice(segments[one]),
                                         rng.choice(segments[two]))
    return name, with_line({
        "drop line": lambda line: [],
        "repeat line": lambda line: [line, line],
        "re-indent": reindent, "empty line": blank, "trailing space": pad,
        "line end": lambda line: [line.replace("\n", rng.choice(
            ["\r\n", "\r"]))]}[name])


def mutate(root, path, units, edits, name):
    """Applies `edits` random edits to the file, each alone, and asserts the
    property in both directions."""
    clean = read(root, path)
    assert "\r" not in clean and clean.endswith("\n")
    before = own_view(clean)
    segments = own_segments(clean, units, path)
    rng = random.Random(SEED)
    counts = dict.fromkeys(
        ["edits", "reported", "no report, S unchanged",
         "COMMENT, a codes line touched", "reported, no longer Python",
         "of these S unchanged"], 0)
    lines_only = re.compile(r"(?m)^[ \t]*# codes:.*\n?")
    flat = own_structural(lines_only.sub("", clean))
    tried, escapes, false = {}, [], []
    # First the targeted edits, of each sort at most a tenth of the edits,
    # drawn at random: the spaces inside a segment typed as a tab, the
    # exchanges of two segments of one unit, and the placeholders (typed at
    # some place, in the place of a segment, and there with the segment moved
    # to some other place), and the indentation of a statement under a
    # `# codes:` line retyped, tabs as spaces and spaces as tabs. Then random
    # edits of every sort.
    tabs = [("space to tab", clean[:at] + "\t" + clean[at + 1:])
             for own in segments.values() for a, b in own
             for at in range(a, b) if clean[at] == " "
             and "\n" not in (clean[at - 1], clean[at + 1])
             and clean[at - 1] != " "]
    swaps = []
    for own in segments.values():
        for one in range(len(own)):
            for two in range(one):
                (a, b), (c, d) = sorted((own[one], own[two]))
                swaps.append(("swap own segments", clean[:a] + clean[c:d]
                              + clean[b:c] + clean[a:b] + clean[d:]))
    typed = []
    for stem in sorted(segments):
        for number, (a, b) in enumerate(segments[stem], 1):
            for token in ("<<%s#1.%d>>" % (stem, number),
                          "<<%s#%d.1>>" % (stem, number)):
                at = rng.randrange(len(clean))
                gone = clean[:a] + token + clean[b:]
                to = rng.randrange(len(gone))
                typed += [("placeholder", clean[:at] + token + clean[at:]),
                          ("placeholder", gone),
                          ("placeholder", gone[:to] + clean[a:b] + gone[to:])]
    literal = re.compile(r"<<(?:%s)#\d+\.\d+>>" % "|".join(segments))
    retyped = []
    for match in re.finditer(r"(?m)^[ \t]*# codes:.*\n([ \t]+)(?!# codes:)\S",
                             clean):
        indent = match.group(1)
        wide = indent.expandtabs(8)
        for new in (wide, "\t" * (len(wide) // 8) + " " * (len(wide) % 8)):
            retyped.append(("indentation retyped", clean[:match.start(1)] + new
                            + clean[match.end(1):]))
    retyped = [case for case in retyped if case[1] != clean]
    fixed = [case for cases in (tabs, swaps, typed, retyped)
             for case in rng.sample(cases, min(len(cases), edits // 10))]
    while counts["edits"] < edits:
        kind, text = fixed.pop() if fixed else random_edit(rng, clean, segments)
        if text == clean:
            continue
        counts["edits"] += 1
        tried[kind] = tried.get(kind, 0) + 1
        write(root, path, text)
        problems = eqcodes.check(root)
        after = own_view(text)
        where = next((i for i, (a, b) in enumerate(zip(clean, text))
                      if a != b), min(len(clean), len(text)))
        case = (kind, clean[max(0, where - 25):where + 15],
                text[max(0, where - 25):where + 15], problems[:2])
        if literal.search(text) and "SCHEMA" not in {p[0] for p in problems}:
            escapes.append(case)
        if after is None:
            counts["reported, no longer Python"] += bool(problems)
            unified = text.replace("\r\n", "\n").replace("\r", "\n")
            counts["of these S unchanged"] += (
                own_structural(lines_only.sub("", unified)) == flat)
            if not problems:
                escapes.append(case)
            elif {p[0] for p in problems}.isdisjoint({"MISSING"}):
                false.append(case)
        elif after[0] != before[0]:
            counts["reported"] += bool(problems)
            if not problems:
                escapes.append(case)
        elif after[1] != before[1]:
            counts["COMMENT, a codes line touched"] += 1
            # A placeholder typed into such a line is in the file: SCHEMA too.
            expected = {"COMMENT"} | ({"SCHEMA"} if literal.search(text)
                                      else set())
            if {p[0] for p in problems} != expected:
                false.append(case)
        else:
            counts["no report, S unchanged"] += not problems
            if problems:
                false.append(case)
    write(root, path, clean)
    NOTES[name] = ", ".join("%s %d" % item for item in counts.items()) + (
        ", escapes %d, reported without cause %d" % (len(escapes), len(false)))
    assert not escapes and not false, "%s; %s\n%s" % (
        NOTES[name], tried, "\n".join(
            "%s: %r" % (sort, case) for sort, cases in
            (("ESCAPE", escapes), ("WITHOUT CAUSE", false))
            for case in cases[:6]))


def test_mutation():
    units = twisted_units()
    with repository(units, {"m.py": TWISTED}) as root:
        mutate(root, "m.py", units, SYNTHETIC_EDITS, "test_mutation")


def test_mutation_real():
    origin = os.environ.get("EQCODES_MUTATION_ROOT")
    path = os.environ.get("EQCODES_MUTATION_FILE")
    if not origin or not path:
        raise unittest.SkipTest("EQCODES_MUTATION_ROOT and "
                                "EQCODES_MUTATION_FILE are not set")
    origin = Path(origin)
    units = eqcodes.load_register(origin)
    files = {p["file"] for u in units for p in u.get("places", [])}
    if (origin / AREAS_PATH).is_file():
        files.add(AREAS_PATH)
        files.update(yaml.safe_load(read(origin, AREAS_PATH)).get("watch")
                     or [])
    with repository(units, {f: (origin / f).read_bytes()
                            for f in sorted(files)}) as root:
        mutate(root, path, units, REAL_EDITS, "test_mutation_real")


def test_annotate_layout():
    many = "    s = '''\n" + "".join("    q%d = %d\n" % (k, k)
                                     for k in range(8)) + "    '''\n"
    source = ("import functools\n\n\n"
              "@functools.lru_cache\n"
              "def f(x):\n"
              + many +
              "    a = 1; b = 2\n"
              "    return s\n\n\n"
              "def g(x): return x*2\n\n\n"
              "@functools.lru_cache\n"
              "@functools.wraps(g)\n"
              "def h(x): return x*3\n")
    units = [unit("MOD-Q%d-01" % k, [text_place("f", "q%d = %d" % (k, k),
                                                "m.py")]) for k in range(8)]
    units += [unit("MOD-DEC-01", [text_place("<module>", "def f(x):", "m.py")]),
              unit("MOD-SEMI-01", [text_place("f", "b = 2", "m.py")]),
              unit("MOD-WRAP-01", [text_place("h", "return x*3", "m.py")]),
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
        assert rows[-8:] == [
            "# codes: MOD-ONE-01", "def g(x): return x*2", "", "",
            "# codes: MOD-WRAP-01", "@functools.lru_cache",
            "@functools.wraps(g)", "def h(x): return x*3"], rows
        compile("\n".join(rows), "m.py", "exec")

    # A text in the header of its own scope: above the definition and its
    # decorators, wherever the body stands and the signature ends. In `g` it
    # joins the code of a text registered in the enclosing scope.
    source = ("def f(x=K*2): return x\n\n\n"
              "@wraps\n@cached(1)\ndef g(x=K*3):\n    return x\n\n\n"
              "class C(Base):\n\n"
              "    def h(y,\n          x=K*4):  # why\n        return x\n")
    units = [unit("MOD-FF-01", [text_place("f", "x=K*2", "m.py")]),
             unit("MOD-GG-01", [text_place("g", "x=K*3", "m.py")]),
             unit("MOD-MM-01", [text_place("<module>", "def g(", "m.py")]),
             unit("MOD-CC-01", [text_place("C", "(Base)", "m.py")]),
             unit("MOD-HH-01", [text_place("C.h", "x=K*4", "m.py")])]
    with repository(units, {"m.py": source}) as root:
        once = read(root, "m.py")
        assert once == (
            "# codes: MOD-FF-01\ndef f(x=K*2): return x\n\n\n"
            "# codes: MOD-GG-01 MOD-MM-01\n"
            "@wraps\n@cached(1)\ndef g(x=K*3):\n    return x\n\n\n"
            "# codes: MOD-CC-01\nclass C(Base):\n\n"
            "    # codes: MOD-HH-01\n"
            "    def h(y,\n          x=K*4):  # why\n        return x\n"), once
        assert run(root, "check")[0] == 0
        assert run(root, "annotate") == (0, [])
        assert read(root, "m.py") == once

    # Under a tab the 79 columns count it as 8 (five codes of 13 characters),
    # and the same indentation typed as spaces is the same.
    source = "def f():\n\ts = 'aa bb cc dd ee'\n\treturn s\n"
    units = [unit("LNG-OBJCT%d-01" % k, [text_place("f", text, "m.py")])
             for k, text in enumerate(("aa", "bb", "cc", "dd", "ee"))]
    with repository(units, {"m.py": source}) as root:
        rows = read(root, "m.py").splitlines()
        assert sum("# codes:" in row for row in rows) == 2, rows
        assert max(len(row.expandtabs(8)) for row in rows) <= 79, rows
        write(root, "m.py", read(root, "m.py").replace(
            "\ts =", "        s =").replace("\treturn", "        return"))
        assert eqcodes.check(root) == [], eqcodes.check(root)
        assert run(root, "annotate", "--dry-run") == (0, [])

    # A line written inside a text that spans two statements does not hide it.
    source = "def f(a, b):\n    c = a\n    d = b; e = 1\n    return c\n"
    units = [unit("MOD-TWO-01", [text_place("f", "c = a\nd = b", "m.py")]),
             unit("MOD-END-01", [text_place("f", "e = 1", "m.py")])]
    with repository(units, {"m.py": source}) as root:
        assert read(root, "m.py").count("# codes:") == 2


def test_diff():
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

        # Descriptions changed, the texts and the codes not: nothing for
        # `check`, the same digest, one line per code for `diff`.
        git(root, "checkout", "-q", "-f", first)
        before = run(root, "digest")
        units = base_units()
        units[0].update(statement="another", mirrors=["SYN-GATE"])
        units[1].update(name="hold", kind="equation", reach="full",
                        stated_in="a paper", label="HOLD_V")
        units[3]["history"][0]["evidence"] = "not a description"
        write_units(root, units)
        assert eqcodes.check(root) == [] and run(root, "digest") == before
        code, lines = run(root, "diff", first, commit(root))
        assert (code, lines) == (1, [
            "DESCRIPTION: NEU-HOLD-01: name, kind, reach, stated_in, label",
            "DESCRIPTION: NEU-VM-01: statement, mirrors"]), lines

        # The bytes of a table changed, the register not: said of the second
        # commit, and as a difference.
        git(root, "checkout", "-q", "-f", third)
        write(root, TABLE_PATH, TABLE + b"3,4\n")
        fifth = commit(root)
        code, lines = run(root, "diff", third, fifth)
        old, new = (hashlib.sha256(t).hexdigest()
                    for t in (TABLE, TABLE + b"3,4\n"))
        assert (code, lines) == (1, [
            "DATA: %s: DAT-TAB-03: %s has SHA-256 %s, registered %s"
            % (fifth[:12], TABLE_PATH, new, old),
            "DATA: DAT-TAB-03 unchanged, but the bytes of %s: %s -> %s"
            % (TABLE_PATH, old, new)]), lines
        # A source that parses at neither commit.
        git(root, "checkout", "-q", "-f", third)
        write(root, MODEL_PATH, read(root, MODEL_PATH) + "def (\n")
        broken = commit(root)
        write(root, "note.txt", "x")
        code, lines = run(root, "diff", broken, commit(root))
        assert code == 1 and len(lines) == 10, lines
        assert all(r.startswith("MISSING: ") for r in lines), lines


def test_contract():
    kinds_known = ("SCHEMA", "MISSING", "AMBIGUOUS", "IDENTICAL", "DATA",
                   "RESIDUE", "COMMENT", "OVERLAP", "LAYOUT", "TEXT",
                   "REGISTER OK")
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

        # No list or digest of a register that is absent or not sound; no
        # traceback from anything.
        def refused(*args):
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                assert run(root, *args) == (2, []), args
            assert len(err.getvalue().splitlines()) == 1, err.getvalue()

        units_dir = root / "specs/register/units"
        (units_dir / "d.yaml").mkdir()
        assert run(root, "check")[0] == 1
        refused("list")
        refused("digest")
        (units_dir / "d.yaml").rmdir()
        whole = read(root, MODEL_PATH)
        write(root, MODEL_PATH, whole + "# <<NEU-VM#1.1>>\n")
        refused("list")
        refused("digest")
        write(root, MODEL_PATH, whole)
        units_dir.rename(root / "elsewhere")
        page = (root / "specs/REGISTER.md").read_bytes()
        for command in ("list", "digest", "render"):
            refused(command)
        assert run(root, "check")[0] == 1
        (root / "elsewhere").rename(units_dir)
        # A SCHEMA problem: `render` leaves the page as it was.
        whole = read(root, "specs/register/units/base.yaml")
        edit(root, "specs/register/units/base.yaml", "kind: rule", "kind: law")
        write(root, "specs/REGISTER.md", "old")
        refused("render")
        assert read(root, "specs/REGISTER.md") == "old"
        write(root, "specs/register/units/base.yaml", whole)
        write(root, "specs/REGISTER.md", page)
        # An alias that contains itself ends every command, at once.
        write(root, "specs/register/units/z.yaml", "units: &u [*u]\n")
        for command in ("list", "digest", "render"):
            refused(command)
        (root / "specs/register/units/z.yaml").unlink()
        (root / "specs/REGISTER.md").unlink()
        (root / "specs/REGISTER.md").mkdir()
        refused("render")
        with unittest.mock.patch.object(eqcodes, "_State",
                                        side_effect=RuntimeError("a\nb")):
            refused("check")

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


def test_page():
    """The rendered page: what it covers, its terms, every unit in full."""
    long = ("dV/dt = (EL - V)/tau, with  two spaces, a | bar, <x>, *y* and "
            + " ".join("word%d" % k for k in range(40)))
    units = base_units()
    units[0].update(statement=long + "\n  second line", stated_in="a paper",
                    label="V_SCHEME", mirrors=["SYN-GATE", "SYN-REL"])
    units.append(unit("OLD-RULE-01", [], status="retired", retired=RETIRED,
                      statement="a retired statement"))
    with repository(units) as root:
        assert run(root, "render")[0] == 0
        text = read(root, "specs/REGISTER.md")
    head = text[:text.index("## 1. ")]
    for term in ("What the register covers", "What it does not cover",
                 "values of the parameters", "plotting", "*Fingerprint*",
                 "*Residue*", "*Reach*", "`option:<name>`", "*(doubtful)*",
                 "`# codes: <CODE> ...`", "not repeated",
                 "same quantity or step of the model again",
                 "`specs/SPEC.md`, entry \"Block 31\"",
                 "- `%s`\n- `%s`\n" % (MODEL_PATH, TABLE_PATH)):
        assert term in " ".join(head.split(" ")), term
    assert "scientific-coding" not in text and "%" not in head
    assert "same mathematics" not in text
    assert re.findall(r"(?m)^## (.*)$", text) == [
        "1. Codes in force", "2. Statements", "3. History",
        "4. Retired codes", "5. Residues"]
    # One block for each code in force, in the order of the table.
    codes = ["DAT-TAB-03", "NEU-HOLD-01", "NEU-VM-01", "SYN-GATE-02",
             "SYN-REL-01"]
    assert re.findall(r"(?m)^### (.*)$", text) == codes
    block = text[text.index("### NEU-VM-01"):text.index("### SYN-GATE-02")]
    assert block.endswith("```\n\n- Stated in: a paper\n- Label: V_SCHEME\n"
                          "- Mirrors: SYN-GATE, SYN-REL\n\n"), block
    body = block[block.index("```text\n") + 8:block.index("\n```\n")]
    assert body.endswith("\n  second line")
    assert body.replace("\n", " ") == long + "   second line", body
    assert max(len(row) for row in body.split("\n")) <= 79
    block = text[text.index("### NEU-HOLD-01"):text.index("### NEU-VM-01")]
    assert "Stated in" not in block and "Mirrors" not in block, block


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
            status, detail = "PASS", NOTES.get(name, "")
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
