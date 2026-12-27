#!/usr/bin/env python3
"""Register of identification codes: the tool (SPEC Block 31, decision D-052).

Every equation and every implementation of an algorithm has an identification
code <AREA>-<OBJECT>-<NN>. The register (specs/register/units/*.yaml) ties each
code to the exact text of its unit in the source; this tool checks that tie.

The full contract (definitions, file format, residue, code comments, command
line, problem kinds, test oracles) is the entry "Block 31" of specs/SPEC.md,
with its Amendments 2 to 9 (4 and 5 restate what is compared). A registered text is found by its normalised text, in
which line breaks and indentation do not count; what is compared is the
structural text, in which they do.

Commands:  check | freeze [--reregister CODE ...] [--first] | annotate [--dry-run] | list [--json] |
           digest | render | diff <commit_a> <commit_b>      (all take --root <repo root>)

Order after a change of the source: edit the register, `annotate`, `freeze`,
`check`, `render`.

Exit codes: 0 nothing to report, 1 problems or differences reported, 2 the
command could not run (bad arguments, unreadable register, unknown commit).

Python 3.9 or later; standard library and PyYAML only. Pure ASCII, LF.
"""
import argparse
import ast
import bisect
import datetime
import hashlib
import io
import json
import re
import subprocess
import sys
import textwrap
import tokenize
import warnings
from collections import Counter
from pathlib import Path, PurePosixPath

import yaml

UNITS_DIR = "specs/register/units"
RESIDUES_FILE = "specs/register/residues.yaml"
AREAS_FILE = "specs/register/areas.yaml"
RENDERED_FILE = "specs/REGISTER.md"

CODE_RE = re.compile(r"[A-Z]{2,4}-[A-Z0-9]{2,6}-[0-9]{2}")
STEM_RE = re.compile(r"[A-Z]{2,4}-[A-Z0-9]{2,6}")
REACH_RE = re.compile(r"both|full|neuronal|none|option:\S.*")
KINDS = ("equation", "rule", "algorithm", "coupling", "scheme", "table", "data")
STATUSES = ("in force", "retired")
UNIT_KEYS = {"code", "name", "kind", "statement", "stated_in", "reach",
             "mirrors", "label", "status", "places", "identical", "history",
             "retired"}
REVISION_REQUIRED = ("rev", "date", "commit", "decision", "block", "change")
REVISION_KEYS = set(REVISION_REQUIRED) | {"evidence", "results"}
RETIRED_KEYS = ("date", "commit", "decision", "reason")
TEXT_PLACE_KEYS = {"file", "symbol", "text", "count", "whole_file"}
FILE_PLACE_KEYS = {"file", "whole_file", "sha256"}

MODULE = "<module>"
COMMENT_PREFIX = "# codes:"
COMMENT_COLUMNS = 79
PAGE_COLUMNS = 79
TAB_COLUMNS = 8

# The whitespace of the contract, and nothing else (not form feed, not the
# Unicode spaces that the class \s would take).
NOT_SPACE_RE = re.compile(r"[^ \t\n\r]+")
LINE_RE = re.compile(r"[^\r\n]*(?:\r\n|\n|\r)|[^\r\n]+")


# -------------------------------------------------------------- definitions ---

def normalise(text: str) -> str:
    """N(text): every maximal run of whitespace becomes one space; leading and
    trailing space removed; nothing else altered."""
    return " ".join(NOT_SPACE_RE.findall(text))


def fingerprint(text: str) -> str:
    """First 16 hexadecimal digits of the SHA-256 of normalise(text), UTF-8."""
    return hashlib.sha256(normalise(text).encode("utf-8")).hexdigest()[:16]


def _structural(text):
    """S(text): line ends read as LF, tabs expanded, trailing whitespace and
    empty lines removed; nothing else altered."""
    lines = (line.expandtabs(TAB_COLUMNS).rstrip(" ")
             for line in re.split(r"\r\n|\r|\n", text))
    return "\n".join(line for line in lines if line)


def _structural_fingerprint(text):
    """First 16 hexadecimal digits of the SHA-256 of S(text). Not
    `fingerprint`, which would normalise the line structure away."""
    return hashlib.sha256(_structural(text).encode("utf-8")).hexdigest()[:16]


def digest(codes: list) -> str:
    """First 12 hexadecimal digits of the SHA-256 of the sorted codes joined
    by line feeds, with a final line feed."""
    joined = "\n".join(sorted(codes)) + "\n"
    return hashlib.sha256(joined.encode("utf-8")).hexdigest()[:12]


def _stem(code):
    return code.rsplit("-", 1)[0]


class _Normalised:
    """N(text) with the position in `text` of each of its characters."""

    def __init__(self, text):
        words = list(NOT_SPACE_RE.finditer(text))
        self.text = " ".join(m.group() for m in words)
        self._origin = [m.start() for m in words]
        self._start = []
        position = 0
        for match in words:
            self._start.append(position)
            position += len(match.group()) + 1

    def _to_source(self, position):
        word = bisect.bisect_right(self._start, position) - 1
        return self._origin[word] + position - self._start[word]

    def occurrences(self, target):
        """[(start, end)] in the source text of the non-overlapping
        occurrences, left to right, of the normalised, non-empty `target`."""
        found = []
        position = self.text.find(target)
        while position >= 0:
            last = position + len(target) - 1
            found.append((self._to_source(position), self._to_source(last) + 1))
            position = self.text.find(target, last + 1)
        return found


# ------------------------------------------------------------ source files ---

class _SourceError(Exception):
    """A source file that cannot be decoded, tokenized or parsed."""


class _Scope:
    """A symbol: its character span and the first and last line (from 0) of
    each of its top-level statements; `header` is the line of its own `def` or
    `class`, None for a module."""

    def __init__(self, start, end, statements, header=None):
        self.start, self.end, self.statements = start, end, statements
        self.header = header


def _decode(data, is_python):
    """(text, encoding) of a source file."""
    encoding = "utf-8"
    if is_python:
        encoding = tokenize.detect_encoding(io.BytesIO(data).readline)[0]
    return data.decode(encoding), encoding


def _parse(text):
    """ast.parse without the warnings about the source it reads."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ast.parse(text)


def _is_python(path):
    return str(path).endswith(".py")


class _Source:
    """One source file. With strip=True, `text` is the file without its
    `# codes:` comment lines, which are kept apart in `comments`: {index of the
    line of `text` they stand above: [raw lines]}, and by the statement they
    belong to in `anchored`: empty lines between the two do not count."""

    def __init__(self, data, is_python, strip=True):
        self.is_python = is_python
        self.comments = {}
        self.raw_numbers = []     # line of the raw file of each line of text
        try:
            text, self.encoding = _decode(data, is_python)
            self.lines = LINE_RE.findall(text)
            if is_python:
                self._read_python(strip)
        except (SyntaxError, ValueError, tokenize.TokenError,
                RecursionError) as exc:
            raise _SourceError("%s: %s" % (type(exc).__name__, exc)) from None
        if not self.raw_numbers:
            self.raw_numbers = list(range(1, len(self.lines) + 1))
        self.text = "".join(self.lines)
        self._offsets = [0]
        for line in self.lines:
            self._offsets.append(self._offsets[-1] + len(line))
        # What is compared is cut from the text with its tabs expanded line by
        # line: a tab is as wide as its column in the file makes it.
        wide = [line.expandtabs(TAB_COLUMNS) for line in self.lines]
        self._wide_text = "".join(wide)
        self._wide_offsets = [0]
        for line in wide:
            self._wide_offsets.append(self._wide_offsets[-1] + len(line))
        self._scopes = {}
        self._normalised = {}
        self.anchored = {}
        for index in sorted(self.comments):
            self.anchored.setdefault(self._anchor(index), []).extend(
                self.comments[index])

    def _read_python(self, strip):
        # One line end for the parser and the tokenizer, which do not agree on
        # a lone carriage return.
        lines = [re.sub(r"[\r\n]+$", "\n", line) for line in self.lines]
        # Parsed first: ast gives the clearer message on a broken file.
        tree = _parse("".join(lines))
        own, logical, first = set(), {}, None
        silent = (tokenize.NL, tokenize.INDENT, tokenize.DEDENT,
                  tokenize.ENDMARKER)
        for token in tokenize.generate_tokens(iter(lines + [""]).__next__):
            row = token.start[0] - 1
            if token.type == tokenize.COMMENT:
                if (token.string.startswith(COMMENT_PREFIX)
                        and not lines[row][:token.start[1]].strip()):
                    own.add(row)
            elif token.type == tokenize.NEWLINE:
                for index in range(first if first is not None else row, row + 1):
                    logical.setdefault(index, first if first is not None else row)
                first = None
            elif token.type not in silent and first is None:
                first = row
        if strip and own:
            kept = [i for i in range(len(lines)) if i not in own]
            new_index = {old: new for new, old in enumerate(kept)}
            for row in sorted(own):
                above = bisect.bisect_right(kept, row)
                self.comments.setdefault(above, []).append(self.lines[row])
            self.lines = [self.lines[i] for i in kept]
            self.raw_numbers = [i + 1 for i in kept]
            logical = {new_index[i]: new_index[f] for i, f in logical.items()
                       if i in new_index}
            tree = _parse("".join(lines[i] for i in kept))
        self._tree = tree
        self._logical = logical
        self._decorated = {
            node.lineno - 1: min(d.lineno for d in node.decorator_list) - 1
            for node in ast.walk(tree) if getattr(node, "decorator_list", None)}

    def _anchor(self, index):
        """Index of the first line from `index` on that is not empty."""
        while index < len(self.lines) and not NOT_SPACE_RE.search(
                self.lines[index]):
            index += 1
        return index

    def scope(self, symbol):
        """The _Scope of `symbol`; KeyError when it does not exist."""
        if symbol not in self._scopes:
            self._scopes[symbol] = self._find_scope(symbol)
        return self._scopes[symbol]

    def _find_scope(self, symbol):
        if symbol == MODULE:
            body = self._tree.body if self.is_python else []
            return _Scope(0, len(self.text), self._statements(body))
        if not self.is_python:
            raise KeyError(symbol)
        node = self._tree
        for name in symbol.split("."):
            node = next((d for d in _definitions(node) if d.name == name), None)
            if node is None:
                raise KeyError(symbol)
        return _Scope(self._offsets[node.lineno - 1],
                      self._offsets[node.end_lineno],
                      self._statements(node.body), node.lineno - 1)

    @staticmethod
    def _statements(body):
        spans = []
        for node in body:
            first = min([node.lineno] + [d.lineno for d in
                                         getattr(node, "decorator_list", [])])
            spans.append((first - 1, node.end_lineno - 1))
        return spans

    def normalised(self, symbol):
        """_Normalised of the scope text of `symbol`."""
        if symbol not in self._normalised:
            scope = self.scope(symbol)
            self._normalised[symbol] = _Normalised(
                self.text[scope.start:scope.end])
        return self._normalised[symbol]

    def occurrences(self, symbol, target):
        """Character spans in `text` of `target` within the scope."""
        base = self.scope(symbol).start
        return [(base + a, base + b)
                for a, b in self.normalised(symbol).occurrences(target)]

    def _wide(self, offset):
        """Position in the expanded text of the character `offset` of text."""
        line = bisect.bisect_right(self._offsets, offset) - 1
        if line == len(self.lines):
            return self._wide_offsets[line]
        before = self.lines[line][:offset - self._offsets[line]]
        return self._wide_offsets[line] + len(before.expandtabs(TAB_COLUMNS))

    def with_placeholders(self, symbol, segments):
        """The scope text of `symbol` with each (start, end, name) of
        `segments` that lies inside it replaced by <<name>>. `segments` are
        character spans in `text`, sorted and disjoint."""
        scope = self.scope(symbol)
        out, done = [], self._wide(scope.start)
        for start, end, name in segments:
            if scope.start <= start and end <= scope.end:
                out += [self._wide_text[done:self._wide(start)],
                        "<<%s>>" % name]
                done = self._wide(end)
        return "".join(out) + self._wide_text[done:self._wide(scope.end)]

    def place_fingerprints(self, symbol, target):
        """The place fingerprint of each occurrence of `target` within the
        scope: of the indentation of the line on which it starts and S(its
        source text)."""
        out = []
        for start, end in self.occurrences(symbol, target):
            line = self.lines[bisect.bisect_right(self._offsets, start) - 1]
            line = line.expandtabs(TAB_COLUMNS)
            indent = len(line) - len(line.lstrip(" "))
            out.append(hashlib.sha256(("%d\n%s" % (
                indent, _structural(
                    self._wide_text[self._wide(start):self._wide(end)]))).encode("utf-8")
                ).hexdigest()[:16])
        return out

    def comment_line(self, symbol, offset):
        """Index of the line above which the code of a text starting at
        `offset` is written: the first line of the top-level statement of the
        scope that holds it; the scope's own definition for a text in its
        header, before the first statement; None for a text between two
        statements. A statement that does not begin its own logical line (`def
        f(x): return x`, `a = 1; b = 2`) takes the beginning of that line, and
        a decorated definition its first decorator."""
        line = bisect.bisect_right(self._offsets, offset) - 1
        scope = self.scope(symbol)
        if scope.header is not None and line < scope.statements[0][0]:
            return self._decorated.get(scope.header, scope.header)
        for first, last in scope.statements:
            if first <= line <= last:
                first = self._logical.get(first, first)
                return self._decorated.get(first, first)
        return None

    def eol(self, index):
        """Line end of line `index`, or of the file when that line has none."""
        for line in [self.lines[index]] + self.lines:
            match = re.search(r"[\r\n]+$", line)
            if match:
                return match.group()
        return "\n"

    def comments_differ(self, expected):
        """Indices of the lines above which the `# codes:` lines are not the
        `expected` {index: [lines]}. Line ends and the way in which the
        indentation is typed do not count: the structural text is blind to
        them on the statement itself."""
        def seen(rows):
            out = []
            for row in rows:
                row = row.rstrip("\r\n")
                body = row.lstrip(" \t")
                out.append(row[:len(row) - len(body)].expandtabs(TAB_COLUMNS)
                           + body)
            return out
        return [index for index in sorted(set(expected) | set(self.anchored))
                if seen(expected.get(index, [])) != seen(
                    self.anchored.get(index, []))]

    def with_comments(self, expected):
        """Bytes of the file with the `expected` `# codes:` lines; those that
        are right already stay as they are."""
        wrong = set(self.comments_differ(expected))
        out = []
        for index, line in enumerate(self.lines + [""]):
            if self._anchor(index) not in wrong:
                out.extend(self.comments.get(index, ()))
            if index in wrong:
                out.extend(expected.get(index, ()))
            out.append(line)
        return "".join(out).encode(self.encoding)


def _definitions(node):
    """Functions and classes at the level of `node`, in source order; those
    inside an `if`, `try`, `with` or loop of that level belong to it."""
    for child in ast.iter_child_nodes(node):
        if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef,
                              ast.ClassDef)):
            yield child
        elif not isinstance(child, (ast.expr, ast.arguments)):
            yield from _definitions(child)


def scope_text(path: Path, symbol: str) -> str:
    """Source text of `symbol` in the file `path`: the whole file for
    '<module>', the only symbol of a file that is not Python; otherwise the
    lines lineno..end_lineno of the function or class with that dotted
    qualified name. Raises KeyError when the symbol does not exist."""
    path = Path(path)
    try:
        source = _Source(path.read_bytes(), _is_python(path), strip=False)
    except _SourceError as exc:
        raise ValueError("%s: %s" % (path, exc)) from None
    scope = source.scope(symbol)
    return source.text[scope.start:scope.end]


# ------------------------------------------- where the files are read from ---

class _WorkTree:
    """Files of the working tree under `root`."""

    def __init__(self, root):
        self.root = Path(root)

    def kind(self, path):
        """'link' (the entry, or a folder on the way to it below the root),
        'file', 'other', or None when there is nothing."""
        full = self.root
        for part in path.split("/"):
            full = full / part
            if full.is_symlink():
                return "link"
        if full.is_file():
            return "file"
        return "other" if full.exists() else None

    def read(self, path):
        """Bytes of a regular file, else None. No link is followed: git holds
        its target's name, not its target."""
        if self.kind(path) != "file":
            return None
        return (self.root / path).read_bytes()

    def unit_entries(self):
        """Paths of all the entries of the register folder, sorted; None
        without the folder."""
        folder = self.root / UNITS_DIR
        if not folder.is_dir():
            return None
        return sorted("%s/%s" % (UNITS_DIR, p.name) for p in folder.iterdir())


class _GitError(Exception):
    """git refused a command."""


class _CommitTree:
    """Files of one commit, read from the git objects only."""

    def __init__(self, root, commit):
        self.root = str(root)
        self.commit = self._git("rev-parse", "--verify", "--quiet",
                                commit + "^{commit}").decode("ascii").strip()
        self.modes = {}
        listing = self._git("ls-tree", "-r", "-z", self.commit)
        for entry in listing.decode("utf-8", "surrogateescape").split("\0"):
            if entry:
                mode, path = entry.split("\t", 1)
                self.modes[path] = mode[:3]

    def _git(self, *args):
        done = subprocess.run(("git", "-C", self.root) + args,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if done.returncode:
            raise _GitError("git %s failed: %s" % (
                " ".join(args),
                done.stderr.decode("utf-8", "replace").strip() or "no message"))
        return done.stdout

    def kind(self, path):
        """As _WorkTree.kind."""
        parts = path.split("/")
        if any(self.modes.get("/".join(parts[:n])) == "120"
               for n in range(1, len(parts) + 1)):
            return "link"
        if path in self.modes:
            return "file" if self.modes[path] == "100" else "other"
        return "other" if any(p.startswith(path + "/")
                              for p in self.modes) else None

    def read(self, path):
        """As _WorkTree.read."""
        if self.kind(path) != "file":
            return None
        return self._git("show", "--no-textconv",
                         "%s:./%s" % (self.commit, path))

    def unit_entries(self):
        """As _WorkTree.unit_entries, but empty without the folder: a commit
        from before the register has no codes."""
        names = {p[len(UNITS_DIR) + 1:].split("/")[0] for p in self.modes
                 if p.startswith(UNITS_DIR + "/")}
        return sorted("%s/%s" % (UNITS_DIR, name) for name in names)


def _absent(tree, path):
    """Why `tree` gives no bytes for `path`."""
    return {"link": "is a symbolic link", None: "does not exist"}.get(
        tree.kind(path), "is not a regular file")


# ----------------------------------------------------------- register files ---

class _Loader(yaml.SafeLoader):
    """yaml.SafeLoader without anchors and aliases: with them a node can hold
    itself, and what a unit says is no longer written where the unit is."""

    def compose_node(self, parent, index):
        event = self.peek_event()
        if getattr(event, "anchor", None) is not None:
            raise yaml.composer.ComposerError(
                None, None, "an anchor or alias (%s) is not allowed"
                % event.anchor, event.start_mark)
        return super().compose_node(parent, index)


def _repeated_key(node):
    """A key given twice in one mapping of a YAML node, or None. PyYAML keeps
    the last one silently, which would merge two units after a lost dash."""
    stack = [node]
    while stack:
        current = stack.pop()
        if isinstance(current, yaml.MappingNode):
            seen = set()
            for key, value in current.value:
                if isinstance(key, yaml.ScalarNode):
                    if key.value in seen:
                        return "%s (line %d)" % (key.value,
                                                 key.start_mark.line + 1)
                    seen.add(key.value)
                stack.append(value)
        elif isinstance(current, yaml.SequenceNode):
            stack.extend(current.value)
    return None


def _load_yaml(data, path):
    """Content of a YAML file; ValueError when it cannot be read or gives a
    key twice."""
    try:
        # yaml.safe_load in its two steps, to see the repeated keys between.
        loader = _Loader(data.decode("utf-8"))
        try:
            node = loader.get_single_node()
            repeated = _repeated_key(node)
            content = loader.construct_document(node) if node else None
        finally:
            loader.dispose()
    except (yaml.YAMLError, ValueError) as exc:
        raise ValueError("%s: not valid YAML: %s"
                         % (path, normalise(str(exc)))) from None
    if repeated:
        raise ValueError("%s: key given twice: %s" % (path, repeated))
    return content


def _parse_units(data, path):
    """The list `units` of one register file; ValueError when it has none."""
    content = _load_yaml(data, path)
    if (not isinstance(content, dict) or set(content) != {"units"}
            or not isinstance(content["units"], list)):
        raise ValueError("%s: the only top-level key must be `units`, a list"
                         % path)
    if not all(isinstance(unit, dict) for unit in content["units"]):
        raise ValueError("%s: every unit must be a mapping" % path)
    return content["units"]


def _tolerant_units(tree):
    """(units of the readable register files, SCHEMA problems of the rest).
    Nothing in the register folder is passed over but `.gitkeep`."""
    entries = tree.unit_entries()
    if tree.kind(UNITS_DIR) == "link":
        return [], [("SCHEMA", UNITS_DIR, "the folder is a symbolic link")]
    if entries is None:
        return [], [("SCHEMA", UNITS_DIR, "the folder does not exist")]
    units, problems = [], []
    for path in entries:
        if tree.kind(path) != "file":
            problems.append(("SCHEMA", path, _absent(tree, path)))
        elif path.endswith(".yaml"):
            try:
                units.extend(_parse_units(tree.read(path), path))
            except ValueError as exc:
                problems.append(("SCHEMA", path, str(exc)[len(path) + 2:]))
        elif path != UNITS_DIR + "/.gitkeep":
            problems.append(("SCHEMA", path, "only register files, named "
                             "*.yaml, may lie here"))
    return units, problems


def _load_units(tree):
    units, problems = _tolerant_units(tree)
    if problems:
        raise ValueError("%s: %s" % problems[0][1:])
    return units


def load_register(root: Path) -> list:
    """All units of specs/register/units/*.yaml under `root`, as dicts, in
    file-name order then file order. Raises ValueError on a file that is not
    valid YAML or has no top-level list `units`, on any other entry of that
    folder, and without it."""
    return _load_units(_WorkTree(root))


def _in_force(units):
    return [u for u in units if u.get("status", "in force") != "retired"]


def _codes(units):
    return sorted(u["code"] for u in _in_force(units)
                  if isinstance(u.get("code"), str))


def codes_in_force(root: Path) -> list:
    """The codes in force (status not 'retired'), sorted."""
    return _codes(load_register(root))


class _Place:
    """One well-formed place of a unit in force, the `number`-th of the unit
    (from 1, in register order)."""

    def __init__(self, code, number, entry):
        self.code = code
        self.number = number
        self.stem = _stem(code)
        self.file = entry["file"]
        self.whole = entry.get("whole_file") is True
        self.symbol = None if self.whole else entry["symbol"]
        self.text = None if self.whole else normalise(entry["text"])
        self.count = 1 if self.whole else entry.get("count", 1)
        self.sha256 = entry["sha256"] if self.whole else None

    @property
    def where(self):
        return self.file if self.whole else "%s:%s" % (self.file, self.symbol)

    @property
    def fingerprint(self):
        return self.sha256[:16] if self.whole else fingerprint(self.text)


def _is_plain_path(path):
    """Whether `path` is a normal relative path that stays under the root."""
    return (isinstance(path, str) and bool(path) and not path.startswith("/")
            and ".." not in path.split("/") and str(PurePosixPath(path)) == path)


def _place_errors(entry):
    """What is wrong with the format of one place."""
    if not isinstance(entry, dict):
        return ["a place must be a mapping"]
    errors = []
    file = entry.get("file")
    if not _is_plain_path(file):
        errors.append("`file` must be a plain path from the repository root, "
                      "got %s" % ascii(file))
    whole = entry.get("whole_file", False)
    if not isinstance(whole, bool):
        errors.append("`whole_file` must be true or false")
    if whole is True:
        allowed = FILE_PLACE_KEYS
        if not re.fullmatch(r"[0-9a-f]{64}", str(entry.get("sha256"))):
            errors.append("`sha256` must be 64 lower-case hexadecimal digits "
                          "in quotes")
    else:
        allowed = TEXT_PLACE_KEYS
        if not isinstance(entry.get("symbol"), str) or not entry["symbol"]:
            errors.append("`symbol` must be a non-empty string")
        text = entry.get("text")
        if not isinstance(text, str) or not normalise(text):
            errors.append("`text` must be a non-empty string")
        count = entry.get("count", 1)
        if type(count) is not int or count < 1:
            errors.append("`count` must be a positive integer")
    unknown = sorted(str(k) for k in set(entry) - allowed)
    if unknown:
        errors.append("unknown key of a place: %s" % ", ".join(unknown))
    return errors


def _revision(value):
    """A `rev` as two digits: YAML reads an unquoted 01 as the integer 1."""
    if type(value) is int:
        return "%02d" % value
    return value if isinstance(value, str) else None


def _history_errors(unit, code):
    history = unit.get("history")
    if (not isinstance(history, list) or not history
            or not all(isinstance(row, dict) for row in history)):
        return ["`history` must be a non-empty list of revisions"]
    errors = []
    for number, row in enumerate(history, 1):
        for key in REVISION_REQUIRED:
            if row.get(key) in (None, ""):
                errors.append("history entry %d has no `%s`" % (number, key))
        # An unquoted hash of digits only is read as a number, and as octal
        # with a leading zero, so the hash written would be lost.
        if row.get("commit") and not isinstance(row["commit"], str):
            errors.append("history entry %d: `commit` must be a string, in "
                          "quotes" % number)
        unknown = sorted(str(k) for k in set(row) - REVISION_KEYS)
        if unknown:
            errors.append("history entry %d: unknown key: %s"
                          % (number, ", ".join(unknown)))
    revisions = [_revision(row.get("rev")) for row in history]
    if revisions != ["%02d" % n for n in range(1, len(history) + 1)]:
        errors.append("the revisions are %s, not 01, 02, ... without a gap"
                      % ", ".join(str(r) for r in revisions))
    elif CODE_RE.fullmatch(code) and code[-2:] != revisions[-1]:
        errors.append("the last revision is %s, the code says %s"
                      % (revisions[-1], code[-2:]))
    return errors


def _retired_errors(unit):
    """What is wrong with `retired`, which a retired unit alone must have."""
    entry = unit.get("retired")
    if unit.get("status") != "retired":
        return [] if "retired" not in unit else [
            "`retired` is given but `status` is not retired"]
    if not isinstance(entry, dict):
        return ["a retired unit needs `retired`: %s" % ", ".join(RETIRED_KEYS)]
    errors = ["`retired` has no `%s`" % key for key in RETIRED_KEYS
              if entry.get(key) in (None, "")]
    if entry.get("commit") and not isinstance(entry["commit"], str):
        errors.append("`retired`: `commit` must be a string, in quotes")
    unknown = sorted(str(k) for k in set(entry) - set(RETIRED_KEYS))
    if unknown:
        errors.append("`retired`: unknown key: %s" % ", ".join(unknown))
    return errors


def _examine(units):
    """(problems, places): the SCHEMA problems of the units, and the
    well-formed places of those in force, in register order."""
    problems, places = [], []
    stems = {_stem(u["code"]) for u in units if isinstance(u.get("code"), str)}
    in_force, seen = {}, set()
    for number, unit in enumerate(units, 1):
        code = unit.get("code")
        errors = []
        if not isinstance(code, str):
            code = "unit %d" % number
            errors.append("`code` must be a string")
        elif not CODE_RE.fullmatch(code):
            errors.append("the code does not have the form <AREA>-<OBJECT>-<NN>")
        for key in ("name", "statement"):
            if not isinstance(unit.get(key), str) or not unit[key].strip():
                errors.append("`%s` must be a non-empty string" % key)
        if unit.get("kind") not in KINDS:
            errors.append("`kind` must be one of %s" % ", ".join(KINDS))
        reach = unit.get("reach")
        if not isinstance(reach, str) or not REACH_RE.fullmatch(reach):
            errors.append("`reach` must be both, full, neuronal, none "
                          "or option:<name>, got %s" % ascii(reach))
        status = unit.get("status", "in force")
        if status not in STATUSES:
            errors.append("`status` must be one of %s" % ", ".join(STATUSES))
        if not isinstance(unit.get("identical", False), bool):
            errors.append("`identical` must be true or false")
        mirrors = unit.get("mirrors", [])
        if not isinstance(mirrors, list):
            errors.append("`mirrors` must be a list of stems")
        else:
            for stem in mirrors:
                if not isinstance(stem, str) or stem not in stems:
                    errors.append("`mirrors` names the unknown stem %s" % stem)
        unknown = sorted(str(k) for k in set(unit) - UNIT_KEYS)
        if unknown:
            errors.append("unknown key: %s" % ", ".join(unknown))
        errors.extend(_history_errors(unit, code))
        errors.extend(_retired_errors(unit))

        stem = _stem(code)
        twice = status != "retired" and stem in in_force
        if status != "retired":
            if twice:
                errors.append("the stem %s is in force twice (%s and %s)"
                              % (stem, in_force[stem], code))
            in_force.setdefault(stem, code)
        if code in seen and not twice:
            errors.append("the code is registered twice")
        seen.add(code)

        entries = unit.get("places", [])
        if not isinstance(entries, list) or (not entries and status != "retired"):
            errors.append("`places` must be a list of one or more places")
            entries = []
        for place_number, entry in enumerate(entries, 1):
            wrong = _place_errors(entry)
            errors.extend(wrong)
            if not wrong and status != "retired":
                places.append(_Place(code, place_number, entry))
        problems.extend(("SCHEMA", code, message) for message in errors)
    return problems, places


class _Areas:
    """specs/register/areas.yaml. Without the file, or with one that cannot be
    read, `areas` and `adopted` are None and nothing is watched."""

    def __init__(self, tree, units, places):
        self.areas, self.adopted, self.watch, self.problems = None, None, [], []
        data = tree.read(AREAS_FILE)
        if data is None:
            return
        try:
            content = _load_yaml(data, AREAS_FILE)
        except ValueError as exc:
            self._wrong(str(exc)[len(AREAS_FILE) + 2:])
            return
        if not isinstance(content, dict):
            self._wrong("it must hold the keys `areas`, `adopted` and `watch`")
            return
        unknown = sorted(str(k) for k in
                         set(content) - {"areas", "adopted", "watch"})
        if unknown:
            self._wrong("unknown key: %s" % ", ".join(unknown))
        self._read_areas(content.get("areas"), units)
        self._read_adopted(content.get("adopted"))
        self._read_watch(content.get("watch"), places)

    def _wrong(self, message):
        self.problems.append(("SCHEMA", AREAS_FILE, message))

    def _read_areas(self, areas, units):
        if not isinstance(areas, dict) or not all(
                isinstance(k, str) and isinstance(v, str) and v.strip()
                for k, v in areas.items()):
            self._wrong("`areas` must give a description for each area")
            return
        self.areas = areas
        used = {c.split("-")[0] for c in _codes(units) if CODE_RE.fullmatch(c)}
        for area in sorted(used - set(areas)):
            self._wrong("the area %s has codes in force and no description"
                        % area)

    def _read_adopted(self, adopted):
        if adopted is None:
            return
        if (not isinstance(adopted, dict)
                or set(adopted) != {"commit", "date"} or not adopted["date"]
                or not isinstance(adopted["commit"], str)
                or not adopted["commit"]):
            self._wrong("`adopted` must have `commit`, in quotes, and `date`")
            return
        self.adopted = adopted

    def _read_watch(self, watch, places):
        if watch is None:
            return
        if (not isinstance(watch, list)
                or not all(_is_plain_path(path) for path in watch)
                or len(set(watch)) != len(watch)):
            self._wrong("`watch` must be a list of different plain paths from "
                        "the repository root")
            return
        self.watch = watch
        registered = {p.file for p in places if not p.whole}
        for path in sorted(registered & set(watch)):
            self._wrong("the watched file %s holds a registered text" % path)


# ----------------------------------------------------- sources of a register ---

class _Sources:
    """The source files of a tree, read once each."""

    def __init__(self, tree):
        self._tree = tree
        self._read = {}

    def get(self, path):
        """The _Source of `path`, or a string saying why there is none."""
        if path not in self._read:
            data = self._tree.read(path)
            if data is None:
                self._read[path] = "the file " + _absent(self._tree, path)
            else:
                try:
                    self._read[path] = _Source(data, _is_python(path))
                except _SourceError as exc:
                    self._read[path] = "the file cannot be read (%s)" % exc
        return self._read[path]

    def symbol(self, path, symbol):
        """The _Source of `path` when it holds `symbol`, else the reason."""
        source = self.get(path)
        if isinstance(source, _Source):
            try:
                source.scope(symbol)
            except KeyError:
                return "the symbol %s does not exist" % symbol
        return source


def _watched_residue(tree, path):
    """(residue, None) of a watched file, or (None, why there is none)."""
    data = tree.read(path)
    if data is None:
        return None, _absent(tree, path)
    try:
        return _structural_fingerprint(_decode(data, _is_python(path))[0]), None
    except (SyntaxError, ValueError) as exc:
        return None, "cannot be read (%s: %s)" % (type(exc).__name__, exc)


def _segments(places, source):
    """[(start, end, name)], sorted and disjoint: the occurrences that the
    places of one file register, each within its own scope, named STEM#p.k
    (place p of the unit, occurrence k of the place). Where two overlap, which
    is a problem of its own (OVERLAP), the longer text stays, then the first
    stem."""
    segments = []
    for place in sorted(places, key=lambda p: (-len(p.text), p.stem, p.number)):
        try:
            found = source.occurrences(place.symbol, place.text)
        except KeyError:
            continue
        for number, (start, end) in enumerate(found, 1):
            if all(end <= a or b <= start for a, b, _name in segments):
                segments.append((start, end, "%s#%d.%d" % (
                    place.stem, place.number, number)))
    return sorted(segments)


def _residues(places, sources, tree, watch):
    """The content of residues.yaml: the residues of every file and symbol
    with a text place that exists and of every watched file that exists; for
    every unit with a text place, its place fingerprints (one per occurrence)
    and the fingerprints of its registered texts N(text) (`words`, one per
    place)."""
    by_file = {}
    out = {"files": {}, "symbols": {}, "places": {}, "watched": {}, "words": {}}
    for place in places:
        if not place.whole:
            by_file.setdefault(place.file, []).append(place)
            out["places"].setdefault(place.code, []).extend(
                _place_fingerprints(place, sources))
            out["words"].setdefault(place.code, []).append(place.fingerprint)
    for path in sorted(by_file):
        source = sources.get(path)
        if not isinstance(source, _Source):
            continue
        segments = _segments(by_file[path], source)
        symbols = sorted({p.symbol for p in by_file[path]})
        found = {}
        for symbol in [MODULE] + symbols:
            if symbol not in found and isinstance(
                    sources.symbol(path, symbol), _Source):
                found[symbol] = _structural_fingerprint(
                    source.with_placeholders(symbol, segments))
        out["files"][path] = found[MODULE]
        out["symbols"][path] = {s: found[s] for s in symbols if s in found}
    for path in sorted(watch):
        value, _reason = _watched_residue(tree, path)
        if value is not None:
            out["watched"][path] = value
    return out


def _place_fingerprints(place, sources):
    """The place fingerprints of the occurrences found of a text place."""
    source = sources.symbol(place.file, place.symbol)
    if not isinstance(source, _Source):
        return []
    return source.place_fingerprints(place.symbol, place.text)


def residues(root: Path) -> dict:
    """{'files': {path: fingerprint}, 'symbols': {path: {symbol: fingerprint}},
    'places': {code: [place fingerprints]}, 'watched': {path: fingerprint},
    'words': {code: [fingerprints of its texts]}} computed from the present
    source and register (SPEC Block 31, Amendments 4, 5 and 8)."""
    tree = _WorkTree(root)
    units = _load_units(tree)
    places = _examine(units)[1]
    return _residues(places, _Sources(tree), tree,
                     _Areas(tree, units, places).watch)


def _frozen_residues(tree):
    """(content of residues.yaml, error); empty without a readable file.
    `words` is None in a file from before Amendment 8, and without a file."""
    empty = {"files": {}, "symbols": {}, "places": {}, "watched": {}}
    nothing = dict(empty, words=None)
    data = tree.read(RESIDUES_FILE)
    if data is None:
        return nothing, None
    try:
        content = _load_yaml(data, RESIDUES_FILE)
    except ValueError as exc:
        return nothing, str(exc)[len(RESIDUES_FILE) + 2:]
    if (not isinstance(content, dict) or set(content) - {"words"} != set(empty)
            or not all(isinstance(part, dict) for part in content.values())
            or not all(isinstance(v, dict) for v in content["symbols"].values())
            or not all(isinstance(v, list) for part in ("places", "words")
                       for v in content.get(part, {}).values())):
        return nothing, ("not readable: it must hold the mappings %s"
                         % ", ".join(nothing))
    return dict(nothing, **content), None


# ------------------------------------------------------------------ checks ---

def _check_places(places, sources, tree):
    """MISSING, AMBIGUOUS, DATA and OVERLAP. Overlap is judged between the
    occurrences that the places register, each within its own scope."""
    problems, spans = [], {}
    for number, place in enumerate(places):
        if place.whole:
            data = tree.read(place.file)
            if data is None:
                problems.append(("DATA", place.code,
                                 "%s %s" % (place.file,
                                            _absent(tree, place.file))))
            elif hashlib.sha256(data).hexdigest() != place.sha256:
                problems.append(("DATA", place.code,
                                 "%s has SHA-256 %s, registered %s" % (
                                     place.file,
                                     hashlib.sha256(data).hexdigest(),
                                     place.sha256)))
            continue
        source = sources.symbol(place.file, place.symbol)
        found, reason = [], ""
        if isinstance(source, _Source):
            found = source.occurrences(place.symbol, place.text)
            spans.setdefault(place.file, []).extend(
                (start, end, number) for start, end in found)
        else:
            reason = "; " + source
        if len(found) != place.count:
            kind = "MISSING" if len(found) < place.count else "AMBIGUOUS"
            problems.append((kind, place.code, "%s: found %d times, expected %d"
                             "%s: %s" % (place.where, len(found), place.count,
                                         reason, ascii(place.text[:60]))))
    for path in sorted(spans):
        ordered = sorted(spans[path])
        reported = set()
        for index, (_start, end, first) in enumerate(ordered):
            for start, _end, second in ordered[index + 1:]:
                if start >= end:
                    break
                pair = (min(first, second), max(first, second))
                if pair not in reported:
                    reported.add(pair)
                    problems.append((
                        "OVERLAP", places[pair[0]].code,
                        "%s: its text overlaps a text of %s"
                        % (places[pair[0]].where, places[pair[1]].code)))
    return problems


def _check_placeholders(units, places, tree):
    """SCHEMA: a file with a registered text in which a placeholder of a code
    in force is typed out. In a residue it could not be told from a segment."""
    stems = sorted({_stem(code) for code in _codes(units)})
    pattern = re.compile(r"<<(?:%s)#[0-9]+\.[0-9]+>>"
                         % "|".join(re.escape(stem) for stem in stems))
    problems = []
    for path in sorted({p.file for p in places if not p.whole}):
        data = tree.read(path)
        try:
            text = _decode(data or b"", _is_python(path))[0]
        except (SyntaxError, ValueError):
            continue                     # reported as MISSING
        found = sorted(set(pattern.findall(text)))
        if found:
            problems.append(("SCHEMA", path, "the file contains %s, which is "
                             "the form of a placeholder of a residue"
                             % ", ".join(found)))
    return problems


def _check_regular(places, watch, tree):
    """SCHEMA: a file of the register, a registered or a watched file that is
    a symbolic link; a file of the register that is no file at all."""
    problems = []
    for path in (RESIDUES_FILE, AREAS_FILE):
        if tree.kind(path) in ("link", "other"):
            problems.append(("SCHEMA", path, _absent(tree, path)))
    for path in sorted({p.file for p in places} | set(watch)):
        if tree.kind(path) == "link":
            problems.append(("SCHEMA", path, _absent(tree, path)))
    return problems


def _check_identical(units):
    problems = []
    for unit in _in_force(units):
        entries = unit.get("places")
        if unit.get("identical") is not True or not isinstance(entries, list):
            continue
        texts = {normalise(e["text"]) for e in entries
                 if isinstance(e, dict) and isinstance(e.get("text"), str)}
        if len(texts) > 1:
            problems.append(("IDENTICAL", str(unit.get("code")),
                             "its places have %d different texts" % len(texts)))
    return problems


def _check_words(places, frozen):
    """(TEXT problems, the places concerned): the registered texts of a frozen
    code are, place by place, the frozen ones; a place more or less under the
    same code is a change of its texts too."""
    problems, changed, by_code = [], set(), {}
    for place in places:
        if not place.whole:
            by_code.setdefault(place.code, []).append(place)
    for code, here in by_code.items():
        old = (frozen["words"] or {}).get(code)
        if old is None:
            continue
        for index, place in enumerate(here):
            before = old[index] if index < len(old) else "no text"
            if place.fingerprint != before:
                changed.add(place)
                problems.append((
                    "TEXT", code, "%s: the registered text is %s, frozen %s, "
                    "under an unchanged code"
                    % (place.where, place.fingerprint, before)))
        if len(old) > len(here):
            problems.append(("TEXT", code, "it has %d registered texts, frozen "
                             "%d, under an unchanged code"
                             % (len(here), len(old))))
    return problems, changed


def _check_layout(places, sources, frozen, changed):
    """LAYOUT: a text found the right number of times whose line breaks or
    indentation are not the frozen ones, unless its words are `changed`
    (TEXT). The frozen list of a code is read by the counts of its places, so
    that a MISSING text shifts nothing."""
    problems, offsets = [], Counter()
    for place in places:
        if place.whole:
            continue
        first = offsets[place.code]
        offsets[place.code] += place.count
        old = frozen["places"].get(place.code, [])[first:first + place.count]
        new = _place_fingerprints(place, sources)
        if len(new) != place.count or place in changed:
            continue
        for number, value in enumerate(new):
            if number >= len(old):
                message = "is not in residues.yaml (now %s)" % value
            elif old[number] != value:
                message = "is %s, frozen %s" % (value, old[number])
            else:
                continue
            which = ("" if place.count == 1
                     else " of occurrence %d" % (number + 1))
            problems.append(("LAYOUT", place.code,
                             "%s: the place fingerprint%s %s"
                             % (place.where, which, message)))
    for code, values in frozen["places"].items():
        if len(values) > offsets[code]:
            problems.append(("RESIDUE", str(code), "residues.yaml holds %d "
                             "place fingerprints, the register has %d places"
                             % (len(values), offsets[code])))
    # `words`, where the file has them, goes with `places`, code by code.
    words = frozen["words"]
    if words is not None:
        for code in sorted(set(words) ^ set(frozen["places"]), key=str):
            problems.append(("RESIDUE", str(code), "residues.yaml holds only "
                             "one of its `places` and `words`"))
    return problems


def _check_residues(places, sources, tree, watch, frozen):
    """A residue of today that differs from the frozen one or is not frozen,
    and a frozen one for which the register has no place any more."""
    problems = []
    now = _residues(places, sources, tree, watch)

    def compare(path, what, new, old):
        if old is None:
            message = "is not in residues.yaml (now %s)" % new
        elif new != old:
            message = "is %s, frozen %s" % (new, old)
        else:
            return
        problems.append(("RESIDUE", path, "the residue of %s %s"
                         % (what, message)))

    for path, value in now["files"].items():
        compare(path, "the file", value, frozen["files"].get(path))
        for symbol, inner in now["symbols"][path].items():
            compare(path, "the symbol %s" % symbol, inner,
                    frozen["symbols"].get(path, {}).get(symbol))
    for path in sorted(watch):
        if path in now["watched"]:
            compare(path, "the watched file", now["watched"][path],
                    frozen["watched"].get(path))
        else:
            problems.append(("RESIDUE", path, "the watched file %s"
                             % _watched_residue(tree, path)[1]))
    registered = {(p.file, p.symbol) for p in places if not p.whole}
    files = {path for path, _symbol in registered}
    stale = [(p, "the file") for p in frozen["files"] if p not in files]
    stale += [(p, "the symbol %s" % s) for p, inner in frozen["symbols"].items()
              for s in inner if (p, s) not in registered]
    for path, what in sorted((str(p), w) for p, w in stale):
        problems.append(("RESIDUE", path, "residues.yaml holds a residue of %s, "
                         "which has no registered text" % what))
    for path in sorted(str(p) for p in set(frozen["watched"]) - set(watch)):
        problems.append(("RESIDUE", path, "residues.yaml holds a residue of a "
                         "watched file, which is not watched"))
    return problems


def _expected_comments(source, places):
    """{line index: [`# codes:` lines]} for one Python file."""
    codes = {}
    for place in places:
        try:
            found = source.occurrences(place.symbol, place.text)
        except KeyError:
            continue
        for start, _end in found:
            line = source.comment_line(place.symbol, start)
            if line is not None:
                codes.setdefault(line, set()).add(place.code)
    comments = {}
    for index, here in codes.items():
        indent = re.match(r"[ \t\f]*", source.lines[index]).group()
        rows = []
        for code in sorted(here):
            if rows and (len(rows[-1].expandtabs(TAB_COLUMNS)) + 1 + len(code)
                         <= COMMENT_COLUMNS):
                rows[-1] += " " + code
            else:
                rows.append(indent + COMMENT_PREFIX + " " + code)
        comments[index] = [row + source.eol(index) for row in rows]
    return comments


def _commented_files(units, places, frozen):
    """Python files whose `# codes:` lines are under control: those with a
    registered text now, and those that had one (a retired unit, an entry of
    residues.yaml), where a line left behind is stale."""
    files = {p.file for p in places if not p.whole}
    files.update(str(path) for path in frozen["files"])
    for unit in units:
        entries = unit.get("places")
        for entry in entries if isinstance(entries, list) else []:
            if not _place_errors(entry) and entry.get("whole_file") is not True:
                files.add(entry["file"])
    return sorted(f for f in files if _is_python(f))


def _comment_state(units, places, sources, frozen):
    """[(path, source, expected comments)] of the files that can be read."""
    state = []
    for path in _commented_files(units, places, frozen):
        source = sources.get(path)
        if isinstance(source, _Source):
            here = [p for p in places if p.file == path and not p.whole]
            state.append((path, source, _expected_comments(source, here)))
    return state


def _check_comments(state):
    problems = []
    for path, source, expected in state:
        for index in source.comments_differ(expected):
            want = expected.get(index, [])
            have = source.anchored.get(index, [])
            if index < len(source.raw_numbers):
                where = "above line %d" % source.raw_numbers[index]
            else:
                where = "at the end of the file"
            shown = [ascii(" / ".join(r.strip() for r in rows)) if rows
                     else "no line" for rows in (want, have)]
            if want and have and shown[0] == shown[1]:
                shown[1] += " with other spaces around it"
            problems.append(("COMMENT", path, "%s: expected %s, found %s"
                             % (where, shown[0], shown[1])))
    return problems


class _Register:
    """The register of a tree and every SCHEMA problem of it."""

    def __init__(self, tree):
        self.units, problems = _tolerant_units(tree)
        schema, self.places = _examine(self.units)
        self.areas = _Areas(tree, self.units, self.places)
        self.problems = (problems + schema + self.areas.problems
                         + _check_regular(self.places, self.areas.watch, tree)
                         + _check_placeholders(self.units, self.places, tree))


class _State:
    """The register of a tree with everything `check` says about it."""

    def __init__(self, tree):
        register = _Register(tree)
        self.units, self.places = register.units, register.places
        self.watch = register.areas.watch
        self.problems = list(register.problems)
        self.sources = _Sources(tree)
        frozen, error = _frozen_residues(tree)
        self.frozen = frozen
        self.comments = _comment_state(self.units, self.places, self.sources,
                                       frozen)
        self.problems += _check_places(self.places, self.sources, tree)
        self.problems += _check_identical(self.units)
        if error:
            self.problems.append(("RESIDUE", RESIDUES_FILE, error))
        texts, changed = _check_words(self.places, frozen)
        self.problems += texts
        self.problems += _check_layout(self.places, self.sources, frozen,
                                       changed)
        self.problems += _check_residues(self.places, self.sources, tree,
                                         self.watch, frozen)
        self.problems += _check_comments(self.comments)


def check(root: Path) -> list:
    """Every problem found, as (kind, subject, message) with kind one of
    SCHEMA, MISSING, AMBIGUOUS, IDENTICAL, DATA, TEXT, LAYOUT, RESIDUE,
    COMMENT, OVERLAP.
    An empty list means the register and the source agree."""
    return _State(_WorkTree(root)).problems


# ---------------------------------------------------------------- commands ---

def _print_problems(problems):
    for problem in problems:
        print("%s: %s: %s" % tuple(normalise(str(part)) for part in problem))


def _command_check(root, _args):
    state = _State(_WorkTree(root))
    if state.problems:
        _print_problems(state.problems)
        return 1
    print("REGISTER OK: %d codes in force, %d places, %d files"
          % (len(_codes(state.units)), len(state.places),
             len({p.file for p in state.places})))
    return 0


def _unfrozen_texts(places, frozen, first):
    """(TEXT problems, the number of codes freeze takes without a frozen text)
    for the codes whose registered text has nothing frozen to be compared
    with (Amendment 9). Without frozen texts at all (no residues.yaml, one
    that cannot be read, one from before Amendment 8) that is every code with
    a text, and only `first` lets them pass; with frozen texts, a code whose
    places are frozen and whose text is not."""
    with_text = sorted({p.code for p in places if not p.whole})
    words = frozen["words"]
    if words is None:
        if first or not with_text:
            return [], len(with_text)
        return [("TEXT", RESIDUES_FILE,
                 "no frozen text to compare %d codes with: restore the file "
                 "from the repository and run freeze again, or give --first "
                 "for a first freeze" % len(with_text))], 0
    if first:
        raise ValueError("--first: %s holds frozen texts" % RESIDUES_FILE)
    return [("TEXT", code, "residues.yaml holds its places and no frozen "
             "text, under an unchanged code")
            for code in with_text
            if code in frozen["places"] and code not in words], 0


def _command_freeze(root, args):
    tree = _WorkTree(root)
    state = _State(tree)
    named = set(args.reregister)
    unknown = sorted(named - set(_codes(state.units)))
    if unknown:
        raise ValueError("--reregister: no such code in force: %s"
                         % ", ".join(unknown))
    unfrozen, taken = _unfrozen_texts(state.places, state.frozen, args.first)
    problems = state.problems + unfrozen
    # What freeze itself writes cannot stand in its way; a watched file that
    # cannot be read has nothing to write. A changed text under its old code
    # passes only when the code is named.
    blocking = [p for p in problems
                if p[0] not in ("RESIDUE", "LAYOUT")
                and not (p[0] == "TEXT" and p[1] in named)]
    if blocking:
        _print_problems(blocking)
        return 1
    content = _residues(state.places, state.sources, tree, state.watch)
    text = yaml.safe_dump(content, sort_keys=True, allow_unicode=True)
    (root / RESIDUES_FILE).write_bytes(text.encode("utf-8"))
    print("wrote %s: %d files, %d symbols, %d places, %d watched files" % (
        RESIDUES_FILE, len(content["files"]),
        sum(len(s) for s in content["symbols"].values()),
        sum(len(p) for p in content["places"].values()),
        len(content["watched"])))
    if taken:
        print("first freeze: %d codes have no frozen text to compare with"
              % taken)
    for code in sorted({p[1] for p in problems if p[0] == "TEXT"}):
        print("registered again under its code: %s" % code)
    return 0


def _command_annotate(root, args):
    state = _State(_WorkTree(root))
    # With a unit that cannot be read, its codes would be taken out of the
    # source as stale.
    schema = [p for p in state.problems if p[0] == "SCHEMA"]
    if schema:
        _print_problems(schema)
        return 1
    changed = [(path, source.with_comments(expected))
               for path, source, expected in state.comments
               if source.comments_differ(expected)]
    for path, data in changed:
        if not args.dry_run:
            (root / path).write_bytes(data)
        print(path)
    return 1 if args.dry_run and changed else 0


def _sound_register(tree):
    """The _Register of a tree; ValueError when it has a SCHEMA problem: no
    list, digest or page is given of a register read in part."""
    register = _Register(tree)
    if register.problems:
        raise ValueError("the register has %d SCHEMA problems, the first: %s: "
                         "%s" % ((len(register.problems),)
                                 + register.problems[0][1:]))
    return register


def _command_list(root, args):
    codes = _codes(_sound_register(_WorkTree(root)).units)
    if args.json:
        print(json.dumps(codes, indent=1))
    else:
        for code in codes:
            print(code)
    return 0


def _command_digest(root, _args):
    print(digest(_codes(_sound_register(_WorkTree(root)).units)))
    return 0


# ------------------------------------------------------------------ render ---

HEADER = """\
# Register of identification codes -- Astro-Neuron-Network

What a code is. An equation, or an implementation of an algorithm, has an
identification code `<AREA>-<OBJECT>-<NN>` (capitals and digits). `<NN>` is
the revision, two digits, from `01`: when the equation or algorithm changes
in the source, the code goes to the next revision. A correction of this
register that changes no source file keeps the code.

What the register covers. The units (one equation, rule or algorithm each)
that the main path of the pipeline reaches, that is, the building, simulation
and record of a network by the single run or by the sweep, in these source
files:

%s

What it does not cover: the values of the parameters (defaults, prior boxes,
tables of values); code that the main path does not reach (a unit that
stopped being reached may be kept, with reach `none`); plotting; every file
without a registered place, whose changes are not seen here unless section 5
lists the file as watched. A change of such code or values inside the files
above gives no new code, but it changes a residue.

How to read it:

- Section 1 lists the codes in force; section 2 states each of them in full,
  as it is implemented. *Stated in* names where else it is written down,
  *Label* the constant in the code whose value changes with this unit's
  scheme, *Mirrors* the other codes (without revision) that implement the
  same quantity or step of the model again, so that a change of one for a
  reason of the model must be made in them too.
- *Place*: the file and the function or class that hold the text;
  `<module>` is the level of the file itself.
- *Reach*: the modes in which a run uses the unit's result. `both`: with and
  without astrocytes (modes Full and Neuronal); `full`, `neuronal`: in that
  mode only; `option:<name>`: only when the option `<name>` has another value
  than its default, which the statement names; `none`: not reached from the
  main path.
- *(doubtful)* in a name: it was doubtful, when the unit was registered,
  whether these lines are an equation or algorithm or only plumbing.
- *Fingerprint*: 16 hexadecimal digits that identify the text of the unit at
  one place, its line breaks and indentation included; one for each
  occurrence. It differs when the text differs.
- *Residue* (section 5): the same for all the rest of a file, or of a
  function that holds a unit, once the registered texts are taken out. It
  differs when something outside every unit differs.

In the source, a comment line `# codes: <CODE> ...` above a statement names
the codes whose text starts in that statement. A code whose text starts
earlier and goes on into the statement is not repeated there.

This page is written by `python specs/register/eqcodes.py render` from
`specs/register/units/*.yaml` and is not edited by hand. `python
specs/register/eqcodes.py check` compares the register with the source. The
exact definitions are in `specs/SPEC.md`, entry "Block 31".
"""


def _cell(value):
    """One Markdown table cell."""
    if value is None:
        return ""
    if isinstance(value, (list, tuple)):
        return ", ".join(_cell(v) for v in value)
    if isinstance(value, datetime.date):
        value = value.isoformat()
    return normalise(str(value)).replace("|", "\\|")


def _table(titles, rows):
    lines = ["| %s |" % " | ".join(titles), "|%s" % ("---|" * len(titles))]
    lines += ["| %s |" % " | ".join(_cell(c) for c in row) for row in rows]
    return "\n".join(lines) + "\n"


def _described(unit):
    """The block of section 2 for one unit: its statement in full, wrapped at
    spaces, and what else is said of it."""
    lines = []
    for line in unit["statement"].strip().splitlines():
        lines += textwrap.wrap(line, PAGE_COLUMNS, break_long_words=False,
                               break_on_hyphens=False) or [""]
    fence = "```"
    while fence in unit["statement"]:
        fence += "`"
    out = ["### %s" % unit["code"], "", _cell(unit["name"]), "",
           fence + "text"] + lines + [fence]
    more = [("Stated in", _cell(unit.get("stated_in"))),
            ("Label", _cell(unit.get("label"))),
            ("Mirrors", _cell(unit.get("mirrors")))]
    more = ["- %s: %s" % pair for pair in more if pair[1]]
    return "\n".join(out + ([""] + more if more else [])) + "\n"


def _render(units, places, areas, frozen):
    """The text of specs/REGISTER.md."""
    units = sorted(units, key=lambda u: str(u.get("code")))
    in_force = _in_force(units)
    by_code = {}
    for place in places:
        by_code.setdefault(place.code, []).append(place)

    def history(unit):
        rows = unit.get("history")
        return [r for r in rows if isinstance(r, dict)] \
            if isinstance(rows, list) else []

    files = sorted({place.file for place in places})
    header = HEADER % ("\n".join("- `%s`" % f for f in files) or "- none yet")
    counts = Counter(str(u.get("code")).split("-")[0] for u in in_force)
    if areas.areas is not None:
        parts = [header, "Areas:\n",
                 _table(("Area", "What it covers"), sorted(areas.areas.items()))]
    else:
        parts = [header, "Areas:\n",
                 _table(("Area", "Codes in force"), sorted(counts.items()))]
    firsts = [(_cell(row.get("date")), _cell(row.get("commit")))
              for unit in units for row in history(unit)[:1]]
    if areas.adopted is not None:
        parts.append("Adopted at commit: %s, %s.\n" % (
            _cell(areas.adopted["commit"]), _cell(areas.adopted["date"])))
    elif firsts:
        parts.append("Earliest first revision: %s, commit %s.\n" % min(firsts))

    def shown(code, here):
        """The frozen fingerprints of each place, one line per place."""
        values, lines = iter(frozen["places"].get(code, [])), []
        for place in here:
            own = [place.sha256[:16]] if place.whole else [
                next(values, None) for _ in range(place.count)]
            lines.append(" ".join("`%s`" % v if v else "not frozen"
                                  for v in own))
        return "<br>".join(lines)

    rows = []
    for unit in in_force:
        here = by_code.get(unit.get("code"), [])
        rows.append((unit.get("code"), unit.get("name"), unit.get("kind"),
                     unit.get("reach"),
                     "<br>".join("`%s`" % p.where for p in here),
                     shown(unit.get("code"), here)))
    parts += ["## 1. Codes in force\n",
              _table(("Code", "Name", "Kind", "Reach", "Places",
                      "Fingerprint"), rows),
              "## 2. Statements\n"] + [_described(u) for u in in_force]

    rows = []
    for unit in units:
        stem = _stem(str(unit.get("code")))
        for row in history(unit):
            rows.append(["%s-%s" % (stem, _revision(row.get("rev")))]
                        + [row.get(k) for k in REVISION_REQUIRED[1:]]
                        + [row.get("evidence"), row.get("results")])
    parts += ["## 3. History\n",
              _table(("Code", "Date", "Commit", "Decision", "Block",
                      "What changed from the previous revision, and why",
                      "Evidence", "Results produced with it"), rows)]

    rows = []
    for unit in units:
        if unit.get("status") == "retired":
            entry = unit.get("retired")
            entry = entry if isinstance(entry, dict) else {}
            rows.append([unit.get("code"), unit.get("name")]
                        + [entry.get(key) for key in RETIRED_KEYS])
    parts += ["## 4. Retired codes\n",
              _table(("Code (last revision)", "Name", "Retired on", "Commit",
                      "Decision", "What replaced it, or why it went"), rows)]

    rows = []
    for path in sorted(frozen["files"]):
        rows.append(("`%s`" % path, "whole file",
                     "`%s`" % frozen["files"][path]))
        for symbol, value in sorted(frozen["symbols"].get(path, {}).items()):
            if symbol == MODULE:
                continue                 # the whole file, said already
            rows.append(("`%s`" % path, "`%s`" % symbol, "`%s`" % value))
    for path, value in sorted(frozen["watched"].items()):
        rows.append(("`%s`" % path, "watched, whole file", "`%s`" % value))
    parts += ["## 5. Residues\n",
              "As frozen in `specs/register/residues.yaml`.\n",
              _table(("File", "Symbol", "Residue"), rows)]
    return "\n".join(parts)


def _command_render(root, _args):
    tree = _WorkTree(root)
    register = _sound_register(tree)
    text = _render(register.units, register.places, register.areas,
                   _frozen_residues(tree)[0])
    (root / RENDERED_FILE).write_bytes(text.encode("utf-8"))
    print("wrote %s" % RENDERED_FILE)
    return 0


# -------------------------------------------------------------------- diff ---

DESCRIPTION_KEYS = ("name", "kind", "statement", "reach", "stated_in", "label",
                    "mirrors")


def _described_differently(old, new):
    """DESCRIPTION lines: the codes registered in both lists of units whose
    description is not the same, with the fields that differ."""
    sides = []
    for units in (old, new):
        sides.append({u["code"]: u for u in units
                      if isinstance(u.get("code"), str)})
    lines = []
    for code in sorted(set(sides[0]) & set(sides[1])):
        a, b = (side[code] for side in sides)
        fields = [key for key in DESCRIPTION_KEYS if a.get(key) != b.get(key)]
        if fields:
            lines.append("DESCRIPTION: %s: %s" % (code, ", ".join(fields)))
    return lines


def _diff(old, new):
    """Lines saying how two trees differ (SPEC Block 31, `diff`)."""
    lines, codes, texts, layouts, found, whole = [], [], [], [], [], []
    registered = []
    for tree in (old, new):
        register = _Register(tree)
        units, places = register.units, register.places
        sources = _Sources(tree)
        lines += ["%s: %s: %s: %s" % ((p[0], tree.commit[:12]) + p[1:])
                  for p in register.problems
                  + _check_places(places, sources, tree)]
        by_stem, by_code, by_layout, by_file = {}, {}, {}, {}
        for code in _codes(units):
            by_stem.setdefault(_stem(code), []).append(code)
        for place in places:
            by_code.setdefault(place.code, {}).setdefault(
                place.where, []).append((place.fingerprint, place.count))
            if place.whole:
                data = tree.read(place.file)
                by_file[place.code, place.file] = (
                    "none" if data is None else hashlib.sha256(data).hexdigest())
            else:
                values = _place_fingerprints(place, sources)
                by_layout.setdefault((place.code, place.where), []).append(
                    values if len(values) == place.count else None)
        registered.append(units)
        codes.append(by_stem)
        texts.append(by_code)
        layouts.append(by_layout)
        whole.append(by_file)
        found.append(_residues(places, sources, tree, register.areas.watch))

    for stem in sorted(set(codes[0]) | set(codes[1])):
        a, b = codes[0].get(stem), codes[1].get(stem)
        if a is None:
            lines.append("ADDED: %s" % " ".join(b))
        elif b is None:
            lines.append("RETIRED: %s" % " ".join(a))
        elif a != b:
            lines.append("REVISED: %s -> %s" % (" ".join(a), " ".join(b)))

    def show(entries):
        return ", ".join(f if n == 1 else "%s (%d times)" % (f, n)
                         for f, n in sorted(entries or [])) or "no place"

    for code in sorted(set(texts[0]) & set(texts[1])):
        for where in sorted(set(texts[0][code]) | set(texts[1][code])):
            a, b = (side[code].get(where) for side in texts)
            if sorted(a or []) != sorted(b or []):
                lines.append("TEXT: %s unchanged, but %s: %s -> %s"
                             % (code, where, show(a), show(b)))
                continue
            # A text not found as often as registered has no layout to
            # compare; the residue shows that change.
            a, b = (side.get((code, where), []) for side in layouts)
            if None not in a + b and sorted(a) != sorted(b):
                a, b = (" ".join(v for one in side for v in one)
                        for side in (a, b))
                lines.append("LAYOUT: %s unchanged, but %s: %s -> %s"
                             % (code, where, a, b))

    lines += _described_differently(*registered)

    for code, path in sorted(set(whole[0]) & set(whole[1])):
        a, b = (side[code, path] for side in whole)
        if a != b:
            lines.append("DATA: %s unchanged, but the bytes of %s: %s -> %s"
                         % (code, path, a, b))

    flat = [{**{(p, ""): v for p, v in side["files"].items()},
             **{(p, s): v for p, inner in side["symbols"].items()
                for s, v in inner.items()},
             **{(p, ""): v for p, v in side["watched"].items()}}
            for side in found]
    for path, symbol in sorted(set(flat[0]) | set(flat[1])):
        a, b = (side.get((path, symbol), "none") for side in flat)
        if a != b:
            lines.append("RESIDUE: %s: %s -> %s"
                         % (path + (":" + symbol if symbol else ""), a, b))
    return lines


def _command_diff(root, args):
    lines = _diff(_CommitTree(root, args.commit_a),
                  _CommitTree(root, args.commit_b))
    for line in lines:
        print(normalise(line))
    return 1 if lines else 0


# ------------------------------------------------------------ command line ---

def _parser():
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--root", type=Path,
                        default=Path(__file__).resolve().parents[2],
                        help="repository root (default: two levels above "
                             "this script)")
    parser = argparse.ArgumentParser(
        prog="eqcodes.py", description="Register of identification codes "
        "(SPEC Block 31).")
    commands = parser.add_subparsers(dest="command", required=True)

    def add(name, function, text):
        command = commands.add_parser(name, parents=[common], help=text)
        command.set_defaults(function=function)
        return command

    add("check", _command_check, "compare the register with the source")
    freeze = add("freeze", _command_freeze, "write residues.yaml")
    freeze.add_argument("--reregister", nargs="+", default=[], metavar="CODE",
                        help="codes whose registered text is corrected with "
                             "no change of the source")
    freeze.add_argument("--first", action="store_true",
                        help="a first freeze: there is no residues.yaml with "
                             "frozen texts to compare the register with")
    add("annotate", _command_annotate, "write the `# codes:` lines"
        ).add_argument("--dry-run", action="store_true",
                       help="print the files it would change; exit 1 if any")
    add("list", _command_list, "the codes in force"
        ).add_argument("--json", action="store_true", help="as a JSON array")
    add("digest", _command_digest, "one value for the set of codes in force")
    add("render", _command_render, "write specs/REGISTER.md")
    diff = add("diff", _command_diff, "compare two commits")
    diff.add_argument("commit_a")
    diff.add_argument("commit_b")
    return parser


def main(argv=None) -> int:
    """Command line; returns the exit code."""
    args = _parser().parse_args(argv)
    try:
        return args.function(args.root, args)
    except (ValueError, _GitError) as exc:
        message = str(exc)
    except Exception as exc:  # no traceback: one line and exit code 2
        message = "%s: %s" % (type(exc).__name__, exc)
    print("eqcodes.py %s: %s" % (args.command, normalise(message)),
          file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
