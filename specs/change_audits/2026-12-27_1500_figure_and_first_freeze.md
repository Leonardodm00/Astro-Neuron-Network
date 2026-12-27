# Change audit report -- 2026-12-27

Base: 564278af47610e056dbf2ba38b6a7380c889b7ca   Head: 8974c8507e4cefa375703cdae1046d25c662e220

Declared change: `specs/SPEC.md` of the head, (1) entry "Block 34", bullet "Change scope (for the change audit)", with the rest of the entry; (2) entry "Block 31", "Amendment 9", item 7, with items 1 to 6. Both cite D-065.

## Verdict

**ONLY THE DECLARED CHANGE.** Undoing the helper and the one replaced call in the new `HPC_single_run.py` gives the old file byte for byte; `ASD_fun_BD_cpp.py` and `HPC_main_sweep.py` are byte-identical. Compiled single runs of both versions, in Full and Neuronal mode, give bit-identical topologies, results and figures, except that the old one failed at the 3-D figure in 4 of 5 Full runs. In the register tool, `freeze` differs only in the cases items 2 and 3 name, and `render` only in the header sentence; every other command gave the same output, error text and exit code in all scenarios tried. All 276 codes, 427 places and the digest are unchanged. No lost behaviour was found. One MINOR finding (the new smoke test is not the oracle the declaration describes) and one NOTE (the regenerated roadmap page) do not touch code that a run or the tool executes.

## The declaration, as read

Says it changes:
- D1: new helper `_add_collection3d_fixed_limits` above `_draw_voronoi_3d_at_z`, falling back to the call without `autolim`.
- D2: the one call in `_draw_voronoi_3d_at_z` goes through it.
- D3: new `smoke_test_topology_figure.py`, oracles 1 to 5 (6 is an existing script).
- D4: the residue fingerprints of `HPC_single_run.py` in `residues.yaml` and `REGISTER.md`.
- D5: the Block 34 entry, its coverage and entry-point rows, its roadmap stage, the open question of section 8 closed.
- D6: `freeze` without frozen texts (W) and n >= 1 codes with a text: refused, one TEXT line, exit 1, nothing written; `--first` accepts it and prints a line; n = 0 as before.
- D7: `freeze` with W: a code in `places` and not in `words` is TEXT, passed by `--reregister`; `--first` is then exit 2.
- D8: the `render` header defines "Mirrors" by rule c; the same sentence in `REGISTER.md`.
- D9: the docstring's command line and the `--first` option.
- D10: `smoke_test_eqcodes.py`: a case for each of items 2 to 5; fixtures use `--first`.
- D11: the text of Block 31 (Amendment 9 rewritten).

Says it must not change:
- U1: every other line of `HPC_single_run.py`.
- U2: every registered text, code, fingerprint and the digest.
- U3: what a run builds, draws at random, computes, records or prints, apart from the figure no longer failing.
- U4: the pixels of the figure when it is drawn.
- U5: the problems `check` reports for any tree; the output of every other command.
- U6: `freeze` on a file with W for every code.
- U7: `residues.yaml`, apart from D4.
- U8: a figure that fails for another reason still stops the run.

## Files

| file | status | expected | covered by |
|---|---|---|---|
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | changed | yes | D1, D2 |
| `hpc/Phenomenological_finalv1/smoke_test_topology_figure.py` | added | yes | D3 |
| `specs/register/eqcodes.py` | changed | yes | D6 to D9 |
| `specs/register/smoke_test_eqcodes.py` | changed | yes | D10 |
| `specs/register/residues.yaml` | changed | yes | D4 |
| `specs/REGISTER.md` | changed | yes | D4, D8 |
| `specs/SPEC.md` | changed | yes | D5, D11 |
| `specs/roadmap/ANN.yaml` | changed | yes | D5 |
| `specs/roadmap/ANN.md` | changed | yes | D5; other rows: F2 |

No file deleted or renamed, no mode changed, nothing outside the expected list.

## Hunks

Line numbers are those of `git diff -U0`.

| file | lines old -> new | class | declared item, or the reason |
|---|---|---|---|
| `HPC_single_run.py` | after 2228 -> 2229-2245 | DECLARED | D1 |
| `HPC_single_run.py` | 2271 -> 2288 | DECLARED | D2 |
| `smoke_test_topology_figure.py` | new, 1-341 | DECLARED | D3; its oracles differ from those stated, F1 |
| `eqcodes.py` | 10 -> 10 | NEUTRAL | docstring, "Amendments 2 to 9"; the docstring is not parsed |
| `eqcodes.py` | 14-15 -> 14-15 | DECLARED | D9 |
| `eqcodes.py` | after 1322 -> 1323 | CONSEQUENCE | D6, D7: `_State` keeps the frozen content for `freeze`; nothing else reads it |
| `eqcodes.py` | after 1363 -> 1365-1388 | DECLARED | D6, D7: the helper `_unfrozen_texts` |
| `eqcodes.py` | after 1371 -> 1397-1398 | DECLARED | D6, D7 |
| `eqcodes.py` | 1375 -> 1402 | DECLARED | D6, D7: the same filter over the old problems plus the new ones |
| `eqcodes.py` | 1389 -> 1416-1419 | DECLARED | D6 (the `first freeze:` line), D7 |
| `eqcodes.py` | 1468-1469 -> 1498-1500 | DECLARED | D8 |
| `eqcodes.py` | 1765-1768 -> 1796-1802 | DECLARED | D9; `--reregister` keeps its nargs, default, metavar and help |
| `smoke_test_eqcodes.py` | 199-200 -> 199-200 | DECLARED | D10, fixture |
| `smoke_test_eqcodes.py` | 350-356 -> 350-458 | DECLARED | D10: the case without `words` now expects the refusal, then `--first`; new `test_first_freeze` |
| `smoke_test_eqcodes.py` | 629 -> 731 | DECLARED | D10, fixture |
| `smoke_test_eqcodes.py` | after 1441, 1445 -> 1544, 1549 | DECLARED | D10, header sentence |
| `residues.yaml` | 4, 770 | DECLARED | D4: whole file and `<module>` of `HPC_single_run.py` |
| `REGISTER.md` | 30-31 -> 30-32 | DECLARED | D8 |
| `REGISTER.md` | 4376 -> 4377 | DECLARED | D4 |
| `SPEC.md` | after 139 -> 140-143 | DECLARED | D5, coverage row |
| `SPEC.md` | 5130 -> 5134-5135 | CONSEQUENCE | D6: marks the Amendment 8 sentence it supersedes |
| `SPEC.md` | 5219-5238 -> 5224-5281 | DECLARED | D11 |
| `SPEC.md` | after 5462 -> 5506-5568 | DECLARED | D5 |
| `SPEC.md` | after 5475 -> 5582 | DECLARED | D5, entry-point row |
| `SPEC.md` | after 5961 -> 6069-6072 | DECLARED | D5, open question |
| `ANN.yaml` | after 273 -> 274-282 | DECLARED | D5, stage I23 |
| `ANN.md` | I23, in two hunks | DECLARED | D5 |
| `ANN.md` | 3, 29, 36, 38, 131, 136, 142, and I20 to I22 | CONSEQUENCE | the page is generated; adding I23 rendered it again and refreshed the rest, F2 |

UNDECLARED: none.

## Removed or replaced behaviour

| old location | what it did | in the new code |
|---|---|---|
| `HPC_single_run.py` 2271 | `ax.add_collection3d(pc3)`: adds the cells and autoscales | adds them at 2288 through 2229-2245; the autoscale is declared removed (D1, D2) |
| `eqcodes.py` 1375 | blocks `freeze` on `state.problems` other than RESIDUE, LAYOUT, named TEXT | 1402, over a superset |
| `eqcodes.py` 1389 | prints the re-registered codes | 1419, over a superset |
| `eqcodes.py` 1468-1469 | the "Mirrors" sentence | replaced, D8 |
| `eqcodes.py` 1765-1768 | the parser of `freeze` | 1796-1802, all kept, `--first` added |
| `freeze` without `words` | wrote the file, exit 0 | declared removed (D6); available with `--first` |
| `freeze` with a code in `places` only | wrote the file, exit 0 | declared removed (D7); available with `--reregister` |
| `smoke_test_eqcodes.py` 350, 354, 356 | asserted that a file without `words` is completed by plain `freeze` | asserted with `--first`, D10 |
| `SPEC.md` 5219-5238 | the stated limit and the rule never to delete `residues.yaml`, "until item 2 is implemented" | expired by its own terms; replaced, D11 |

LOST: none.

## Path inventory

- `_draw_voronoi_3d_at_z`. Old paths: fewer than 3 cells, return; Voronoi raises, return; no polygon, return; otherwise one collection added. New: the same, in the same order, with the same collection arguments. Added: the fallback call on a TypeError that names `autolim`; any other TypeError passes on (U8).
- `plot_3d_layered_topology`. Not touched. It sets all three limits unconditionally after every artist, in both modes, so the removed autoscale had no later reader.
- `_command_freeze`. Old: unknown `--reregister` code, exit 2; blocking problems printed, exit 1; else write, print `wrote`, print re-registered codes. New: the same order, with the helper between the first two. The new TEXT line follows the other blocking problems, as declared. Nothing is written on a refused path.
- `_unfrozen_texts` (new). `words` None, by absence, unreadable file, missing or null `words`: refusal or count. `words` present: `--first` error, or TEXT for codes in `places` only. It reads places in force only; retired units do not count.
- `_State`. One attribute added; the problems and their order are unchanged, so `check` is too.
- `render`. The header constant only.
- Missing: none. Defaults, signs, units, random draws: none touched.

## Identification codes

| code | old revision | new revision | region changed | named by the declaration |
|---|---|---|---|---|
| all 276 | same | same | none | yes, as unchanged (U2) |

`check` on both: `REGISTER OK: 276 codes in force, 427 places, 3 files`. `digest` on both: `2a4c7229c907`. The two `list` outputs and the `units/` folders are identical. No code revised, added or retired. `eqcodes.py diff 564278a 8974c85`, with either version of the tool, prints two lines only: RESIDUE of `HPC_single_run.py`, whole file and `<module>`, `0df634f7f41feac3 -> a5cc920d162cdf0a`; both are named (D4).

## Behavioural comparison

All on copies in a temporary directory.

1. Sources (bytes, syntax tree, tokens). `ASD_fun_BD_cpp.py`, `HPC_main_sweep.py`: equal in all three. `HPC_single_run.py`: one definition added, only `_draw_voronoi_3d_at_z` differs; with the two edits undone, equal by bytes.
2. Compiled Full run (the brief's command, seed 7, 1 s). Old: exit 1 in 4 of 5 runs, "Axis limits cannot be NaN or Inf"; exit 0 in the fifth. New: exit 0 in 2 of 2. Fifth old run against new: `topology.npz` (14 keys) and `iter_0000000.npz` (16 keys) bit-identical, all 5 PNG files byte-identical. `run_summary.txt` and the log differ in wall-clock times, the output path and matplotlib's overflow warnings, which the new one no longer prints. The topology and the two 2-D figures of a failed old run also equal the new ones.
3. Compiled Neuronal run, same settings: both exit 0; `topology.npz`, `iter_0000000.npz` (11 keys) and all 4 PNG files identical; the summary differs in times and path only.
4. The 3-D figure alone, 4 topologies (three Full, one Neuronal), `numpy.empty` left alone or filled with 0, 100, 1e6 or the largest double. Old and new files byte-identical, with equal limits and ticks, and numpy's global random state untouched, in all 17 cases in which the old code draws. In the other 3 (Full, largest double) the old code raises and the new one draws the same file as in the other cases.
5. The two tools on the real register. Same stdout, stderr, exit code and files unless stated:

| state of the tree | commands | result |
|---|---|---|
| as committed | check, list, list --json, digest, annotate --dry-run, freeze, render | same; `render` differs in the header sentence only |
| `residues.yaml` absent, without `words`, `words: null`, or unreadable | check, digest (list, render, annotate in part) | same, header apart |
| the same four | freeze | old writes, exit 0; new prints the declared line with n = 276, exit 1, nothing written (D6) |
| the same four | freeze --first | writes the file, prints the declared line; `check` is then clean |
| `words` lacks NET-WBKERN-01 | freeze, alone or naming another code | new: the declared TEXT line, exit 1 (D7); accepted when that code is named |
| `places` lacks it, or both do | check, freeze | same |
| NET-WBKERN text changed in source and register | check, freeze, freeze --reregister, digest | same |
| the same, `residues.yaml` deleted | freeze | old writes and passes `check`; new refuses (D6) |
| a residue changed; a unit broken in the source; an unknown code | check, freeze, annotate, render | same, header apart |
| a SCHEMA problem, file absent | freeze | the same SCHEMA lines, then the new TEXT line, as declared |
| file intact | freeze --first | exit 2, one line on stderr, nothing written (D7) |

   `diff` over two older ranges (`564278a~3` and `564278a~8` to `564278a`): identical output, 9 and 185 lines.
6. `annotate`, `freeze`, `render` with the new tool on the head reproduce its committed files byte for byte. The old tool finds the head clean and differs only in the header sentence.
7. Tests. New `smoke_test_eqcodes.py`: 16 pass, 2 skip. Old one on the old tool: 15 pass, 2 skip. Old one on the new tool: 14 of 15 fail, all at the fixture's `freeze` without a file, the declared consequence (D6). With only that fixture given `--first`: 13 pass, 2 fail, `test_reregister` (a file without `words`) and `test_invariants` (its own first `freeze`), both D6. No other old assertion fails.
8. `smoke_test_topology_figure.py`: new code 6 pass, 1 skip; old code 2 fail, 2 error (the helper is absent). `smoke_test_astro_drive.py` on the new code: 13 passed, 0 failed (one run).

## Findings

| ID | severity | old location | new location | what differs | evidence | reproducer |
|---|---|---|---|---|---|---|
| F1 | MINOR | none (new file) | `smoke_test_topology_figure.py` 1-56, 90-91, 202-219; `SPEC.md` Block 34, "Test oracles" and entry-point row | The test is not the one declared. Declared: 8 fresh processes, about half of which failed before the fix, about 15 s. Written: 6 processes with `numpy.empty` filled with chosen values, and a docstring that says 8 plain processes all passed on the old code and gives about 1 min. The declared statement and the docstring contradict each other. No effect on any run; the written test does fail on the old code | reading; the old code drew all 4 topologies when memory was left alone (comparison 4), while the old driver failed 4 of 5 times | `grep -n POISONS smoke_test_topology_figure.py`, against oracles 1 and 2 of Block 34 |
| F2 | NOTE | `ANN.md` 3, 29, 36, 38, 131, 136, 142 | `ANN.md`, same rows, and I20 to I23 | The declaration names only the stage of Block 34. The regenerated page also adds I20 to I22 (already in the old `ANN.yaml`), moves I18 from pushed to done and updates two commits. It was rendered against `main` at c510053, so it says "no entry in SPEC.md" for Blocks 31 to 34, which is untrue of the commit that holds it | `git show c510053:specs/SPEC.md` has no entry for Blocks 31 to 34; the head has all four | `git diff 564278a 8974c85 -- specs/roadmap/ANN.md` |

## Not compared, and why

- davinci: PBS jobs, the campaigns, its matplotlib. Not reachable.
- The fallback without `autolim` on a real matplotlib of that kind: none here. Only a stand-in axes was used, by the block's own test.
- The mutation test on a real source file (`test_mutation_real`): skipped, its variables were not set. The synthetic one ran.
- `check` "for any tree" (U5): compared in the states listed and by reading; the code it runs has no changed line except the added attribute.
- The roadmap page was not rendered again; its hunks were read.
- Sweeps were not run: `HPC_main_sweep.py` and the library are byte-identical.

## Weaknesses of the declaration

- Both parts have an explicit "must not change" list, so the audit is a strong one. The points below are small.
- Block 34's oracles and runtime are not those of the delivered test (F1).
- Block 34's "Not done" names the library's MEA figure only. The same `ax.add_collection3d(pc3)` stands in three other copies, not changed: `hpc/Single Test Run/HPC_single_run.py` 1535, `hpc/Single Test Run/TEST TIME/HPC_single_run_test.py` 1536, `hpc/Multiple Sweeps/HPC_single_run.py` 1535.
- Item 3 declares that a code in neither `places` nor `words` is new. So a text changed under its code still passes `freeze` and `check` with the old digest if the code is removed from both mappings, or if both are emptied (run: old and new alike). This is as declared, but the opening description of the defect reads as if every such route were closed.
- "Its roadmap stage" does not say that the page is generated and that other rows move with it (F2).

## Settlement by the project (2026-12-27, orchestrator; decision D-066)

Filed with the auditor's text unchanged above. Verdict ONLY THE DECLARED CHANGE; one MINOR finding, one NOTE, and four notes on the declaration.

| ID | Settled as | How |
|---|---|---|
| F1 | Corrected | Block 34's "Test oracles" now describe the test as delivered (six fresh processes with `numpy.empty` left alone or filled with chosen values; why plain repetition does not discriminate; about 15 s), with a note that the entry was written before the test. The test's docstring says which topology passed 8 times on the old code and gives about 15 s. No code that a run or the tool executes changes. |
| F2 | Declared | Block 34's change scope says that the roadmap page is generated, that its other rows move with the new stage, and that on this branch it reads the statuses against `main`; it is rendered again at the merge. |
| Weakness: three older copies of the driver hold the same call | Declared | Block 34, "Not done": not corrected, they are to be removed (D-051, D-059). |
| Weakness: a code taken out of both mappings by hand is new | Declared | Block 31, amendment 9, item 7: the limit that remains, and where it is still seen. |

