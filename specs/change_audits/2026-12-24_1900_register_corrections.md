# Change audit report -- 2026-12-24

Base: bf6643f98939b2e6bdb463910783f0c3fbe68647   Head: dcb9ac8028121e041229e366a4e134889961801e

Declared change: `specs/SPEC.md` of the head, Block 31, "Register content, first registration", item 13, "Change scope (for the change audit)", read with items 12 and 13 (D-058, D-062).

## Verdict

**ONLY THE DECLARED CHANGE.** The three source files differ by `# codes:` comment lines only: with those lines removed, old and new are byte-identical, and their syntax trees, token streams and remaining comments are equal. No other file under `hpc/` differs. Compiled single runs and sweeps, in both modes, give byte-equal arrays and figures; what differs is wall-clock times, a start or update time, and the output paths I gave. In the register, exactly the nine codes the declaration names have changed places, five codes appear and one goes, all named. The descriptions of 197 units that stay in force changed; each has a recorded reason that is a review finding or a rule of item 12. Six NOTES, no BLOCKER, MAJOR or MINOR. The verdict covers scope only: I did not judge whether the new statements are right.

## The declaration, as read

Says it changes:
- D1: the four files of `specs/register/units/`, corrected by the rules of item 12 (a to j).
- D2: `specs/register/residues.yaml`, frozen again; nine codes re-registered under their code: SYN-XINI, AST-GJLNK, AIC-LINK, AST-EXO, RNG-INST, RNG-APPLY, STA-LINKS, REC-KASY, REC-MANIF.
- D3: `specs/REGISTER.md`, rendered again.
- D4: `# codes:` comment lines in the three sources, for units added, removed or delimited anew; line counts 114 to 115, 95 to 91, 66 to 68.
- D5: added SYN-MODE, AST-PDEF, GLT-PDEF, REC-TMETA, REC-JARGS; removed TOP-VPOLY.
- D6: the SHA-256 of the three sources changes.
- D7: `specs/SPEC.md` gains item 13. The scope paragraph does not list this file; the audit brief does.

Says it must not change:
- U1: every other byte of the three source files.
- U2: what any run computes, draws, records or prints.
- U3: every other file under `hpc/`.
- U4 (item 12 a): a corrected unit stays at its revision.

## Files

| file | status | expected | covered by |
|---|---|---|---|
| hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py | changed | yes | D4 |
| hpc/Phenomenological_finalv1/HPC_main_sweep.py | changed | yes | D4 |
| hpc/Phenomenological_finalv1/HPC_single_run.py | changed | yes | D4 |
| specs/register/units/neuron_synapse.yaml | changed | yes | D1, D5 |
| specs/register/units/astrocyte_couplings.yaml | changed | yes | D1, D5 |
| specs/register/units/network_geometry.yaml | changed | yes | D1 |
| specs/register/units/drivers.yaml | changed | yes | D1, D5 |
| specs/register/residues.yaml | changed | yes | D2 |
| specs/REGISTER.md | changed | yes | D3 |
| specs/SPEC.md | changed | yes | D7 |

Ten files, none added, deleted or renamed; file modes of the sources unchanged. `specs/register/eqcodes.py`, its smoke test and `areas.yaml` are not in the range.

## Hunks

Source files (all 13 hunks):

| file | lines old -> new | class | declared item, or the reason |
|---|---|---|---|
| ASD_fun_BD_cpp.py | 1133-1135 -> 1133-1135 | DECLARED | D4, D5: SYN-MODE inserted; the other names are the same set, wrapped again |
| ASD_fun_BD_cpp.py | 1665 -> removed | DECLARED | D4, D2: AIC-LINK loses the place `ASTRO_IC_Y_REF_UM = 1700.0`; the statement itself is untouched |
| ASD_fun_BD_cpp.py | none -> 2101 | DECLARED | D4, D5: AST-PDEF |
| ASD_fun_BD_cpp.py | none -> 2304 | DECLARED | D4, D5: GLT-PDEF |
| HPC_main_sweep.py | none -> 813 | DECLARED | D4, D2: REC-MANIF, new place |
| HPC_main_sweep.py | 1218 -> 1219 | DECLARED | D4, D2: RNG-APPLY becomes RNG-INST (the place moved) |
| HPC_main_sweep.py | none -> 1895 | DECLARED | D4, D5: REC-JARGS |
| HPC_main_sweep.py | 1946-1947 -> 1948-1949 | DECLARED | D4, D5: REC-TMETA inserted, wrapped again |
| HPC_single_run.py | 1659, 1792, 1822, 1831 -> removed (4 hunks) | DECLARED | D4, D5: TOP-VPOLY removed |
| HPC_single_run.py | 2289 -> 2285 | DECLARED | D4, D2: REC-KASY added before the summary lines |

AST-EXO, AST-GJLNK, STA-LINKS and SYN-XINI changed places without a change of a comment line; the empty `annotate --dry-run` on the head confirms that none is missing.

Register and documents (compared as parsed entries, unit by unit and field by field, then the statements word by word):

| file | hunks | class | declared item, or the reason |
|---|---|---|---|
| neuron_synapse.yaml | 114 | DECLARED | D1, D2, D5 |
| astrocyte_couplings.yaml | 127 | DECLARED | D1, D2, D5 |
| network_geometry.yaml | 27 | DECLARED | D1 |
| drivers.yaml | 180 | DECLARED | D1, D2, D5 |
| residues.yaml | 43 | DECLARED | D2: `freeze` on a clone of the head writes the committed file, byte for byte |
| REGISTER.md | 318 | DECLARED | D3: `render` on a clone of the head writes the committed file, byte for byte |
| SPEC.md | 1 (5004-5041 added) | DECLARED | D7: item 13; no line removed |

In the unit files: 272 old units, 271 kept, in the same order. Of the kept, 74 are equal in every field and 197 differ. In all 197 the `history` differs only by the `evidence` text (date, commit, decision, block and change are equal), as item 12 a says. REC-AXES keeps its earlier evidence and appends the new one.

## Removed or replaced behaviour

| old location | what it did | in the new code |
|---|---|---|
| the comment lines listed above | nothing at run time | declared (D4) |
| TOP-VPOLY-01, four places in HPC_single_run.py | registered the polygon functions of the figures | declared removed (D5, item 12 h); the functions are unchanged and their lines are now in the residue of `<module>`, so a change is still reported |
| AIC-LINK-01, place in `<module>` | registered a default value | declared (D2; item 2, review finding R3); now residue |
| AST-GJLNK-01, branch `connections is True` | registered an unreached branch | declared (D2; R10); now residue; the code of the branch is unchanged |
| RNG-APPLY-01, place in `_worker_entry` | registered the installation of the holder | still registered, under RNG-INST-01 (D2; F4) |
| STA-LINKS-01, receptor-rule line | registered one line of `run_summary.txt` | still registered, under REC-KASY-01 (D2; F3) |

No line of executable code was removed or replaced. LOST: none.

## Path inventory

No function, equation string, event handler, configuration table or command sequence is touched: the hunks in the sources hold comment lines only. No such line lies inside a string token (checked on the token stream), so no Brian2 equation or inserted C++ changes.

| unit touched | old paths | new paths | missing | added |
|---|---|---|---|---|
| Neuronal_Network, Astrocyte_Group, Gliotransmission, module level (ASD_fun_BD_cpp.py) | as in the base | the same syntax tree and tokens | none | none |
| rebuild_manifest, _worker_entry, main (HPC_main_sweep.py) | as in the base | the same | none | none |
| the four polygon functions, write_summary (HPC_single_run.py) | as in the base | the same | none | none |

Readers of the comment lines or of the raw files: the register tool; the rule A patcher (same report on both, below); the launchers `launch_LCDUP.sh`, `launch_LCF.sh` and `replay_sets.py`, which record the SHA-256 (D6).

## Identification codes

`python specs/register/eqcodes.py check`: base REGISTER OK, 272 codes, 421 places, digest `4e3b6e1efa45`; head REGISTER OK, 276 codes, 427 places, digest `6296f4a67976`. My own search, not the tool's, finds every registered text the stated number of times in its symbol (435 and 441 occurrences) with no overlap, on both commits.

Codes revised, added, gone or with changed places:

| code | old revision | new revision | region changed | named by the declaration |
|---|---|---|---|---|
| SYN-MODE | - | 01 | new | yes (D5) |
| AST-PDEF | - | 01 | new | yes (D5) |
| GLT-PDEF | - | 01 | new | yes (D5) |
| REC-TMETA | - | 01 | new | yes (D5) |
| REC-JARGS | - | 01 | new | yes (D5) |
| TOP-VPOLY | 01 | gone | the source is unchanged | yes (D5) |
| SYN-XINI | 01 | 01 | delimitation: the condition `if len(S) > 0:` added | yes (D2) |
| AST-GJLNK | 01 | 01 | delimitation: the list branch only | yes (D2) |
| AIC-LINK | 01 | 01 | delimitation: one place less | yes (D2) |
| AST-EXO | 01 | 01 | delimitation: one place more | yes (D2) |
| RNG-INST | 01 | 01 | delimitation: one place more | yes (D2) |
| RNG-APPLY | 01 | 01 | delimitation: one place less | yes (D2) |
| STA-LINKS | 01 | 01 | delimitation: one text split in two around the receptor-rule line | yes (D2) |
| REC-KASY | 01 | 01 | delimitation: one place more | yes (D2) |
| REC-MANIF | 01 | 01 | delimitation: one place more | yes (D2) |

No code changed its revision; PRI-KERBOX is at 02 in both. The source text under every region is unchanged: what changed is which lines a code covers.

Descriptions changed under an unchanged code (197 units, the same number of codes as the DESCRIPTION lines of `diff bf6643f dcb9ac8`):

| fields changed | units | which |
|---|---|---|
| statement | 139 | NEU-VM, NEU-HOLD, NEU-REFR, NEU-GA, NEU-NOISE, NEU-BIAS, NEU-VSPAN, NEU-VINIT, NEU-THR, NEU-RESET, NEU-GAINC, NEU-INT, NEU-POS, SYN-XS, SYN-USR, SYN-RAR, SYN-NAR, SYN-UAR, SYN-GAMMA, SYN-U0N, SYN-U0A, SYN-FACIL, SYN-REL, SYN-DEPL, SYN-UARK, SYN-AMPA, SYN-NMDAX, SYN-NMDAR, SYN-SUMA, SYN-SUMN, SYN-PREORD, SYN-ISYN, SYN-ISYNF, SYN-IAMPA, SYN-INMDA, SYN-ISIC, SYN-SICON, SYN-GSICD, SYN-INT, SYN-BPOS, SYN-XINI, SYN-PDEF, AST-IP3, AST-CA, AST-HGATE, AST-MINF, AST-HINF, AST-TAUH, AST-Q2, AST-NUM, AST-GJSUM, AST-GJLNK, AST-POS, GLT-XA, GLT-GA, GLT-CLINK, GLT-REL, GLT-DEP, GLT-NUM, CPL-SPILL, CPL-MEDC, CPL-YEXT, CPL-GASYN, CPL-SICX, CPL-SICR, CPL-SICSM, CPL-SICNM, AIC-QMINF, AIC-QQ2, AIC-QHINF, AIC-QTAUH, AIC-QGAMA, AIC-QIP3, AIC-QCA, AIC-QHGAT, AIC-QINT, AIC-JIT, AIC-ASREF, AIC-DINT, AIC-DOSC, AIC-DTRGH, AIC-DCYC, AIC-PHASE, AIC-LINK, AIC-PHIDX, AIC-GLREF, AIC-XAJIT, NET-WBDIST, NET-WBWRAP, NET-WBKERN, NET-WBAUT, NET-WBDRAW, NET-XYLIB, NET-GJVOR, NET-GJCAP, NET-GJBID, NET-STANN, NET-STCUT, REG-CLI, REG-ASTRO, RNG-NETS, RNG-VALID, RNG-TOPO, RNG-GATE, RNG-BINOM, TOP-SIZEN, TOP-CALL, TOP-NPOS, TOP-FLAT, TOP-WEIB, TOP-PDIST, TOP-BREJ, TOP-APOS, TOP-SAGAU, TOP-GATE, RUN-DT, RUN-NET, RUN-ASTIC, STA-TRACE, STA-GJU, REC-SPK, REC-KAST, REG-REPAIR, PRI-DRAW, PRI-KERDRW, PRI-GATEP, RNG-TROOT, RNG-RUN, SWP-DEVICE, SWP-DT, SWP-BINOM, SWP-BIAS, SWP-NET, STA-SPIKES, STA-TOPO, KEEP-DISC, KEEP-ABORT, REC-AXES, REC-MANIF |
| statement + mirrors | 18 | SYN-YS, SYN-YSK, SYN-KAMPA, SYN-KNMDA, SYN-AHILL, SYN-RAA, SYN-RAN, AST-GAMMA, AST-EXO, AST-EVTH, AST-EVRF, AST-GJFLX, GLT-THR, GLT-RFR, AIC-DDRV, AIC-DEXO, RNG-INST, STA-NRATE |
| kind | 8 | RUN-GLIO, RUN-STOA, RUN-ATOS, RUN-SIC, SWP-GLIO, SWP-STOA, SWP-ATOS, SWP-SIC |
| statement + label | 7 | RNG-BIAS, REC-RUN, REC-KASY, REC-KSIC, REC-KIC, REC-NPZ, REC-SIDE |
| kind + statement | 5 | AIC-QUNIT, AIC-DUNIT, RUN-NEUNT, RUN-ASTRO, SWP-ASTMOD |
| statement + reach | 5 | TOP-SIZEA, STA-LINKS, KEEP-MIXAST, KEEP-OLDMAN, REC-GATE |
| name + statement | 4 | AIC-STEAD, NET-GJDEG, RNG-ICS, KEEP-CRASH |
| statement + stated_in | 3 | NEU-PDEF, NET-SICCAP, PRI-CONNP |
| statement + reach + mirrors | 2 | SYN-YA, SYN-YAK |
| statement + label + mirrors | 2 | RNG-APPLY, PRI-THBOX |
| mirrors | 2 | STA-MFRN, PRI-TOTHET |
| stated_in | 1 | RNG-MASTER |
| kind + statement + label | 1 | SWP-NEUR |

The reach changes are SYN-YA, SYN-YAK, KEEP-MIXAST, KEEP-OLDMAN, REC-GATE (both to full), STA-LINKS (full to both) and TOP-SIZEA (full to option:density). The counts of item 13 hold: by file 56, 77, 16, 127; by reach 138, 122, 3, 13; 441 place fingerprints in 71 symbols; 275 codes at 01 and one at 02; `mirrors` written on both sides.

RESIDUE lines of `diff`: 18, for the three files and for the symbols that hold a unit added, removed or delimited anew. None is due to a changed source line.

## Behavioural comparison

Run on git clones of the two commits in a temporary directory, python `/home/claude/venv_b2/bin/python`.

| what | command | result |
|---|---|---|
| bytes, syntax tree, tokens, comments | own script (`ast`, `tokenize`) on `git show` of both commits | equal once the `# codes:` lines are removed; 114/115, 95/91, 66/68 such lines |
| single run, Full and Neuronal | `HPC_single_run.py --mode M --Nn 30 --Na 12 --c_max 500 --simtime 5 --seed_run 7` | all arrays of `iter_0000000.npz` and `topology.npz` byte-equal (Full: 1,152 neuron spikes, 4 astrocyte events; Neuronal: 344 spikes); all figures byte-equal; summary and log differ in timings only |
| sweep, Full and Neuronal | `HPC_main_sweep.py --mode M --Nn 30 --Na 12 --c_max 500 --simtime 3 --n_workers 1 --n_topologies 1 --n_params_per_worker 2 --seed_master 11` | all arrays byte-equal; figures byte-equal; json records equal except timings, `updated_at`, `_started_at` and the output paths I gave; same 39 files in the two output trees |
| register tool | `check`, `annotate --dry-run`, `render`, `freeze` on each clone | REGISTER OK; nothing to annotate; the committed files reproduced, on both |
| rule A patcher | `python hpc/async_receptors/apply_async_receptors.py hpc` | REFERENCE 1, RULE A 2, exit 0, on both |
| its smoke test | `smoke_test_apply_async_receptors.py` | 77 passed on both |
| register smoke test | `smoke_test_eqcodes.py` | 15 pass, 2 skip on both |
| driver tests | `smoke_test_kernel_record.py`, `_kernel_box`, `_param_recording`, `_seed_allocation`, `_stoa_gate`, `_async_record` | 7 pass 1 skip; 10 pass 1 skip; 123 checks; 47 checks; 42 passed; 47 passed; the same on both |
| receptor and campaign tests | `smoke_test_async_receptors.py --no-sim`; `LindaColloDUP/smoke_test_n03.py` | 38 passed 4 skipped; 7 pass 2 skip; the same on both |

`smoke_test_async_record.py` first hit my 280 s limit on the head. With a 285 s limit it then stopped on both versions, on a machine loaded by other processes; without that limit the head passes 47 of 47, as the base did. No test file changed in the range, so no test was edited for the new code to pass.

## Findings

| ID | severity | old location | new location | what differs | evidence | reproducer |
|---|---|---|---|---|---|---|
| F1 | NOTE | drivers.yaml, TOP-VPOLY-01 | absent | The code is deleted, not kept with `status: retired`, although the register format has that status and `REGISTER.md` a table of retired codes, now empty. The removal is declared; that no trace stays in the register is not said, and the check could not notice a later reuse of the stem | `REGISTER.md` section 4 has no row; `diff` prints `RETIRED: TOP-VPOLY-01` | `grep -n VPOLY specs/REGISTER.md specs/register/units/*.yaml` |
| F2 | NOTE | neuron_synapse.yaml, SYN-YS, SYN-YA, SYN-YSK, SYN-YAK: no `mirrors` | SYN-YS with SYN-YA, SYN-YSK with SYN-YAK | Two new mirror pairs that item 13 does not name. Rule c is given as the reason, but they are equations of two variables with different clearance rates, and rule c excludes "two first-order decays", so the rule does not clearly give them. The new pairs STA-MFRN with STA-NRATE and PRI-THBOX with PRI-TOTHET are not named either | parsed `mirrors` of both commits | `eqcodes.py diff bf6643f dcb9ac8`, lines DESCRIPTION |
| F3 | NOTE | `reach` of SYN-YA, SYN-YAK, KEEP-MIXAST, REC-GATE: both | full | Changed on rule b alone, with no review finding behind them; the neuron review calls all its `reach` values right. The rule covers them, but item 13 gives only the totals | evidence fields of the four units; review neuron_synapse, Counts | as F2 |
| F4 | NOTE | SPEC item 12, "No source file changes in this wave" | SPEC item 13, comment lines rewritten in three source files | The two items of one declaration disagree. Item 13 is the scope and matches the code | the source hunks above | `git diff --stat bf6643f dcb9ac8 -- hpc` |
| F5 | NOTE | - | `evidence` in the unit files | Item 12 a asks for a report and finding IDs. 91 of the 197 corrected units cite only a rule of item 12, and the wording differs between files; the new units AST-PDEF and GLT-PDEF say "corrected after the review" where the other three say "added" or "registered" | count by script on the evidence text | parse `history[-1].evidence` |
| F6 | NOTE | line numbers of the three sources | shifted by up to +1 (ASD_fun_BD_cpp.py), -4 (HPC_single_run.py), +2 (HPC_main_sweep.py) | Item 11 declared the shift of the first registration; item 13 declares only the change of the SHA-256. Documents that cite these files by line are off by these amounts | hunk headers | `git diff -U0 bf6643f dcb9ac8 -- hpc` |

## Not compared, and why

- davinci and the campaigns (PBS): not reachable here.
- The truth of the 186 changed statements against the code, and whether every review finding was applied as proposed: outside a scope audit. I read each changed statement for whether its change falls under its recorded reason, not for its correctness.
- The options not run in the compiled comparison (`--conn_rule weibull`, `--astro_exo_flux on`, `--topology_mode distance`, a contact gate below 1, more than one worker): covered by the equality of the source without comments, not by execution.
- Item 13's report of the numerical check of the Hill increment (2,000 inputs) and the mutation tests on the real files: not repeated.
- The remaining smoke tests of `hpc/`, among them `smoke_test_n02_ranges.py`: not run.

## Weaknesses of the declaration

- For the sources it is strong: a closed list of files, the form of the lines, their counts, and an explicit "must not change".
- For the register it is weaker. The scope says that the four unit files change, and names codes only for places, additions and the removal. The 197 changed descriptions, with the seven changes of `reach` and most changes of `mirrors`, are covered only through the rules of item 12, so an unintended edit of a statement could be told from an intended one only by its `evidence` and by reading.
- It has no "must not change" for the register, for example that units without a finding stay as they were. I checked that instead: the 74 units with no new evidence are equal in every field.
- It does not list `specs/SPEC.md` in its scope, and does not mention that the line numbers shift (F6).

## Settlement by the project (2026-12-24, orchestrator; decision D-062)

Filed with the auditor's text unchanged above. Verdict ONLY THE DECLARED CHANGE; six notes.

| ID | Settled as | How |
|---|---|---|
| F1 | Corrected | TOP-VPOLY-01 is kept in the register as `status: retired`, with the date, the decision and the reason, so that the code leaves a trace and its stem is not reused. SPEC Block 31, item 12 h, says so. |
| F2 | Declared | Item 13 names the mirror pairs added by the writers under rule c. SYN-YS with SYN-YA and SYN-YSK with SYN-YAK are kept for the source term they share (the same released amount enters both pools); the writer flagged the first pair as the weakest. |
| F3 | Declared | Item 13 names the four units whose `reach` changed by rule b without a review finding. |
| F4 | Corrected | Item 12 now says that no source file changes except the `# codes:` lines that `annotate` rewrites. |
| F5 | Left | A unit corrected only by a rule cites that rule in its `evidence`; item 12 a now allows it. The wording of the two new units' evidence is left. |
| F6 | Declared | Item 13 gives the shift of the line numbers. |

