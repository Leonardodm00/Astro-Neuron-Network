# Change audit report -- 2026-12-23

Base: fc3ededd148d4853052f640b028c832dfcb3d99d   Head: 148879f928d754ca2b152aa0422294c200d5d548

Declared change: `specs/SPEC.md` (head), entry "Block 27", bullet "Amendment 4", item 5, read with the change scope of item 4

## Verdict

**ONLY THE DECLARED CHANGE.** The one executable change is in `load_reference` of the patcher: the check for non-ASCII text between the reference's markers is made before the identification comments are left out, not after. The tool now refuses (exit 2) a reference with a non-ASCII character in a `# codes:` line, with the same output as before the amendment (commit 5b1b952). In every other case run, rows, verdict lines, exit statuses and written bytes equal those of the old version. No behaviour is lost. The other differences are comment and docstring text, and documents of Block 31 that item 5 does not name but the audit's brief does; nothing else changed. Two notes, no effect on behaviour.

## The declaration, as read

- D1: the rule "non-ASCII text between the reference's markers is a bad reference, exit 2" covers every line between the markers, identification comments included; the check is made before those lines are left out.
- D2: text only: the header of the patcher, the docstring of its self-test and the headers of the two smoke tests name the identification comments.
- U1: the printed rows.
- U2: what the amendment itself introduced (items 1 to 3): `# codes:` lines are neither compared nor transplanted; P18, P9 and A11 as amended.
- U3 (item 4): the status of files without identification comments; what `--apply` writes; markers, anchors, placement, keyless driver, git-clone and campaign-age rules; the other checks of the smoke tests; the library and the drivers.

## Files

| file | status | expected | covered by |
|---|---|---|---|
| hpc/async_receptors/apply_async_receptors.py | changed | yes | D1, D2 |
| hpc/async_receptors/smoke_test_apply_async_receptors.py | changed | yes | D2 |
| hpc/Phenomenological_finalv1/smoke_test_async_receptors.py | changed | yes | D2 |
| specs/SPEC.md | changed | yes | the declaration; Block 31 text (F2) |
| specs/register/areas.yaml | changed | yes | the brief, not item 5 (F2) |
| specs/REGISTER.md | changed | yes | rendered from areas.yaml (F2) |
| specs/test_reports/2026-12-23_1900_incremental.md | added | yes | document |
| specs/change_audits/2026-12-23_2030_block27_amendment4.md | added | yes | document |

Nothing was deleted or renamed, no mode changed, and no file outside the expected list is in the diff.

## Hunks

| file | lines old -> new | class | declared item, or the reason |
|---|---|---|---|
| apply_async_receptors.py | after 15 -> 16 | DECLARED | D2, module header. `--help` output is identical |
| apply_async_receptors.py | 236-239 -> 237-240 | DECLARED | D1, `load_reference` |
| apply_async_receptors.py | 458 -> 459 | DECLARED | D2, docstring of `self_test`; it names P18, not the comments (F1) |
| smoke_test_apply_async_receptors.py | 25 -> 25-26 | NEUTRAL, DECLARED | D2, header; `__doc__` is not used |
| smoke_test_async_receptors.py | after 21 -> 22 | NEUTRAL, DECLARED | D2, header; `__doc__` is not used |
| specs/SPEC.md | after 3816 -> 3817-3825 | DECLARED | the declaration itself |
| specs/SPEC.md | after 4779 -> 4789-4800 | NEUTRAL | Block 31, content item 2: the rule for `reach: option:<name>`, and "values are outside the register". Document (F2) |
| specs/SPEC.md | 4852 -> 4873-4874 | NEUTRAL | Block 31, content item 10: "73 stems (74 units)" becomes 73 units; the counts per area listed there add up to 73 (F2) |
| specs/register/areas.yaml | 12 -> 12 | NEUTRAL | description of area PRI; `check`, `digest`, `list` and `annotate --dry-run` print the same (F2) |
| specs/REGISTER.md | 24 -> 24 | CONSEQUENCE | the same description; `eqcodes.py render` on a clone reproduces the committed file |
| specs/test_reports/2026-12-23_1900_incremental.md | new | NEUTRAL | document |
| specs/change_audits/2026-12-23_2030_block27_amendment4.md | new | NEUTRAL | document: the first 12285 bytes equal the untracked report in the old checkout; a settlement section follows |

## Removed or replaced behaviour

| old location | what it did | in the new code |
|---|---|---|
| apply_async_receptors.py:236 | took the two blocks of the reference and left out the identification comments | still done: blocks taken at 237, comments left out at 240 |
| apply_async_receptors.py:237-238 | refused non-ASCII text in the lines that remained | still done at 238-239, now on every line (D1) |
| apply_async_receptors.py:239 | returned the filtered blocks | still done at 240 |
| the other replaced lines | docstring text | reworded (D2) |

## Path inventory

Syntax trees were compared with docstrings removed: `load_reference` is the only unit that differs in the patcher (24 top-level units); none differs in the two smoke tests (29 and 36).

| unit | old paths, in order | new paths, in order | missing | added |
|---|---|---|---|---|
| `load_reference` | unreadable, CR, not UTF-8 or damaged markers: BadReference; no marker: BadReference; filter; non-ASCII in what is left: BadReference; `Reference(real path, filtered module, filtered operation)` | the same first two; non-ASCII in any line of a block, marker lines included: BadReference; filter; the same `Reference` | none | refusal of a non-ASCII `# codes:` line (D1) |

The messages are unchanged. The function's callers are unchanged.

## Identification codes

| code | old revision | new revision | region changed | named by the declaration |
|---|---|---|---|---|
| none changed, appeared, disappeared or retired | - | - | no | - |

- `eqcodes.py check` on both clones: `REGISTER OK: 272 codes in force, 421 places, 3 files`.
- `list` is identical, the digest is `3a8dd97c3277` on both, and `annotate --dry-run` gives the same output.
- `eqcodes.py diff <old> <new>`: empty, exit 0.
- `smoke_test_eqcodes.py`: 13 pass, 2 skip on both.
- The patcher and the smoke tests are not registered files, so the codes say nothing about them.

## Behavioural comparison

Clones of the old and new commits, and of 5b1b952 (the last commit before the amendment), in a temporary directory; `/home/claude/venv_b2/bin/python`. Each scenario was rebuilt for each version at the same paths. Compared: standard output and error (times masked), exit status, and the bytes and mode of every file.

| what | command | result |
|---|---|---|
| 19 copies in one tree (RULE A, EARLIER, STALE, SKIP and REFUSED kinds; `# codes:` lines in and outside the blocks, tab-indented, without the space, non-ASCII) x 17 references x 4 surroundings (plain, keyless driver, recent campaign, git clone) x 3 modes (report, `--apply`, `--apply` with the three overrides) | `apply_async_receptors.py --reference REF TREE ...` | 156 of 204 identical. The other 48 are the 4 references with a non-ASCII `# codes:` line inside a block (first or last line, module or operation block, one after an ASCII `# codes:` line): old used them, new exits 2 and writes nothing (D1) |
| "as before the amendment" | those 4 references, 5b1b952 against new, report mode | the same output, message and exit 2 |
| references refused by both | non-ASCII ordinary comment, tab-indented non-ASCII `# codes:` line, missing marker, no markers, CR, not UTF-8 | identical, exit 2 |
| references with non-ASCII text outside the blocks only | the same 12 scenarios each | identical, accepted by both |
| the same copies one at a time | 19 copies x 6 usable references x 3 modes | 342 of 342 identical; exits 0, 1 and 3 all occur |
| bytes written | `--apply` on an EARLIER copy, the real library as reference | the library without its identification comments, exit 0 |
| tool on the repository | `apply_async_receptors.py hpc` | identical: REFERENCE 1, RULE A 2, exit 0 |
| self-test | `--self-test` | identical lines, PASS on both |
| smoke test of the tool | `smoke_test_apply_async_receptors.py` | 77 passed, 0 failed on both, same lines; the old test file on the new tool: 77 passed, 0 failed |
| smoke test of rule A | `smoke_test_async_receptors.py --no-sim` | 38 passed, 0 failed, 4 skipped on both; the outputs differ in the clone's path and one run time only |
| library, drivers, register units, residues | `git diff --name-only` | unchanged |

## Findings

| ID | severity | old location | new location | what differs | evidence | reproducer |
|---|---|---|---|---|---|---|
| F1 | NOTE | apply_async_receptors.py:458 | :459 | Item 5 says the docstring of the self-test names the identification comments. It names the check P18, which tests them, and not the comments. Text only. | reading | - |
| F2 | NOTE | specs/SPEC.md:4779, 4852; specs/register/areas.yaml:12; specs/REGISTER.md:24 | :4789-4800, 4873-4874; :12; :24 | Block 31 text that item 5 does not name (the brief of this audit does). Two of the additions in SPEC.md state rules: how `reach: option:<name>` is chosen, and that parameter values are not registered. No code, unit, `reach` value or digest changed with them. | `git diff`; `eqcodes.py` output equal on both commits | - |

## Not compared, and why

- The copies and campaigns on davinci: not reachable.
- The compiled runs of `smoke_test_async_receptors.py`, skipped by `--no-sim`: the library, the drivers and the test's code are unchanged.
- Whether the statements in the two filed reports are true: they are documents, and only the audit report's identity with the auditor's copy was checked.
- The claim in the new Block 31 text that a changed value is reported as RESIDUE: not run; the register tool is unchanged.
- Decision D-057: it is not in the copy of the decision log on this branch, so it was not read.

## Weaknesses of the declaration

- Item 5 is short but precise, and could be tested in full. It has no "must not change" part beyond "the printed rows are unchanged"; U2 and U3 were taken from items 1 to 4.
- It does not name the Block 31 edits made in the same commits (F2).
- It asks for no test of the restored rule. The self-test and the smoke test of the patcher pass on the old and on the new version alike, so neither would show it if the rule were lost again.

## Settlement by the project (2026-12-23, orchestrator; decision D-057)

Filed with the auditor's text unchanged above. Verdict ONLY THE DECLARED CHANGE; two notes.

| ID | Settled as | How |
|---|---|---|
| F1 | Declared | SPEC Block 27, amendment 4, item 5 is corrected to say what the docstring holds: it names the check P18. |
| F2 | Declared | The two rules added to the Block 31 entry (how `reach: option:<name>` is chosen; values are outside the register) are decisions on the final check of the first registration (`specs/test_reports/2026-12-23_1900_incremental.md`, S4 and F2). The second is put to the author. |

