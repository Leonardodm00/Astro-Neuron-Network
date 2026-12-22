# HANDOFF 2026-12-22 -- the astrocytes' new default model, for the chat that prepares the full-model rerun

| Date | Change |
|---|---|
| 2026-12-22 (20:20) | v1. Written by the chat "Astrocyte activity in GiuliaGate simulations" after the independent check of its change. State: `main` at the commit that adds this file (code at c842b07); `sci/async-receptors` at a2a255d. |

Reader: the chat that orchestrates rule A and the rerun of the full-model campaign (branch `sci/async-receptors`; D-030, D-031, D-038, D-042).

Tags: `[USER]` the author's words; `[REPO]` read in the repository; `[SANDBOX]` run in this chat's sandbox on 2026-12-22; `[REVIEW]` verified by the independent agent of section 6; `[OWN]` own reasoning, not tested. Nothing in this file was run on davinci.

## 0. In short

- D-038 is discharged: the astrocyte changes it waited for are decided (D-039) and on `main` (SPEC Block 29).
- Your merge of 18:38 (def697d) has the change intact `[REVIEW]`. **`main` has moved since: merge it once more** (c842b07, amendment 1 of Block 29; section 2). A trial merge into a2a255d has no conflict `[SANDBOX]`.
- The rerun `lcdup15_rho1700_full_fm01` takes: FM calcium set, no exogenous IP3 flux, O_N on [0.001, 0.1], I_bias fixed and read by nothing, 21 free axes (section 3).
- With the new model the astrocytes release, where before they hardly did. Every box of the prior was calibrated with astrocytes that hardly released and without rule A: **the pilot of `APPLY_LCF.txt` step 5 is the first run that sees both changes together** (section 7).
- The independent check: PASS WITH ISSUES, no BLOCKER; its findings are settled (section 6).

## 1. What was decided and what the code now does

`[USER]` 2026-12-22 17:01: "I would definitely switch to FM, remove the bias lowering ON from [0.001 0.1]. Now implement these as defaults." 17:08: "NOting is running I've stopped everyting" (every campaign on davinci is stopped, f01 included).

| item | before (every Full-mode campaign so far) | now (default) | whose |
|---|---|---|---|
| calcium set (`oscillations`) | 'AM': K_P 0.10 uM, O_delta 0.01 uM/s | 'FM': K_P 0.05 uM, O_delta 0.05 uM/s | `[USER]` |
| exogenous IP3 flux J_ex (SPEC eq. 29.2; dossier 04 eq. A4) | in every astrocyte | absent: the term, its two definitions and the group variable `I_bias` do not exist | `[USER]` |
| O_N box, 1/(uM s), log-uniform | [0.0001, 1] | [0.001, 0.1] | `[USER]` |
| O_N nominal (registry and library) | 0.3 | 0.003 | orchestrator: 0.3 is outside the box |
| `I_bias` (registry index 23) | free, astro group, [0.3, 1] | index kept, in no sweep group, 0.8, inert | orchestrator |
| F, I_Theta, omega_I | gap junctions and J_ex | gap junctions only | follows |
| group sizes: astro / tripartite / all | 12 / 33 / 35 | 11 / 32 / 34 | follows |
| options (single run and sweep) | none | `--astro_set {FM,AM}` (FM), `--astro_exo_flux {off,on}` (off) | orchestrator |
| records, Full mode | none | `astro_set`, `astro_exo_flux` in npz, sidecar, failure record, axis declaration, manifest (version 7), run_summary.txt; `job_args.json` has them in both modes | orchestrator |
| library API | `get_Astroparam(oscillations='AM')` | `get_Astroparam('FM')`; `Astrocyte_Group`, `astro_driven_state`, `astro_driven_ics` take `oscillations=`, `exo_flux=` (a bool; a string is a TypeError) | orchestrator |

Where: `hpc/Phenomenological_finalv1/` (`ASD_fun_BD_cpp.py`, `HPC_single_run.py`, `HPC_main_sweep.py`, `GiuliaGate/`, `LindaColloDUP_Full/`), `hpc/range_check/`. Specification: `specs/SPEC.md`, Block 29. Decision: D-039. Commits on `main`: b448e3b (code and SPEC), 9c0a26f and bdd2da0 (log, dossier), c842b07 (amendment 1).

Not changed, on purpose:

| what | state | consequence |
|---|---|---|
| `hpc/ASD_fun_BD_cpp.py`, `Giulia/ASD_fun_BD_cpp.py` | the former astrocytes (AM, flux), no option `[REPO]` | on your branch these two copies have rule A and the former astrocytes: a model no campaign is meant to run `[OWN]` |
| older drivers (`hpc/Single Test Run/`, `hpc/Multiple Sweeps/`, `Burst Tests/`) | set `I_bias` on the group | with the root library they stop: `AttributeError: Could not find a state variable with name "I_bias"` `[SANDBOX]` |
| `sic_demo.py`, `sic_demo_plots.py`; `smoke_test_astro_ic.py`, S11 of `smoke_test_sic.py`, A4b of `smoke_test_astro_drive.py` | name the former model explicitly (AM, flux, O_N 0.3) | they test or show the former model, not the default |
| `ASTRO_IC_SCHEME` ('driven-v1-2026-11-04') | unchanged: same construction | the driven start follows the run's model |

## 2. State of the two branches, and the merge still to do

| ref | commit | holds |
|---|---|---|
| `main` | this file's commit; code at c842b07 | Block 29 with amendment 1; logs to D-042 |
| `sci/async-receptors` | a2a255d | rule A (Blocks 26, 27), merged with `main`'s 386a846 at def697d |

What c842b07 adds to what you merged (all in section 6): two refusals in `HPC_main_sweep.py`, stricter checks in `launch_GG.sh` and `launch_LCF.sh`, `CONN_PROB_LO` 0.01 in `submit_LCF.sh` (the value your branch already has), M8 in `smoke_test_astro_model.py`, text in SPEC Block 29 and `APPLY_GG.txt`.

```bash
git checkout sci/async-receptors && git fetch origin && git merge origin/main
```

Trial merge of c842b07 into a2a255d `[SANDBOX]`: no conflict. On the merged tree: `smoke_test_astro_model.py --no-sim` 31 passed, 2 skipped; `smoke_test_lcf.py` 41 passed, 1 skipped; `smoke_test_param_recording.py` 123 checks; `smoke_test_apply_async_receptors.py` 77 passed; `smoke_test_async_record.py` and the full `smoke_test_astro_model.py`: see section 6, last row. Not run on the merged tree: `smoke_test_async_receptors.py`, `smoke_test_sic.py`.

`PRE_COMMIT` of your two tests stays b448e3b: c842b07 does not touch the library `[SANDBOX: the patcher's P9 passes on the merged tree]`.

## 3. What binds the rerun (`LindaColloDUP_Full`)

Values as on a2a255d `[REPO]`.

| item | value |
|---|---|
| default tag | `lcdup15_rho1700_full_fm01` (f01 ran AM with the flux; the two are not pooled, D-039) |
| free axes | 21: Sigma, gbarA, delta_gA, tauA, U_0_ar, U_max, U_0_sr, Omega_f_sr, Omega_f_ar, Omega_d, alpha_syn, g_ampa, g_nmda, x0, O_G, Omega_G, F, U_A, G_T, O_N, g_sic; plus conn_prob and stoa_gate_p per network: 23 dimensions |
| `I_bias` row | fixed 0.8, outside the group; `apply_prior_patch.py` refuses it as free |
| `O_N` row | free [0.001, 0.1] log |
| `x0` row | free [0.01, 0.5] log (yours, D-031) |
| launcher | passes `ASTRO_SET=FM`, `ASTRO_EXO_FLUX=off` by `qsub -v`; prints `astrocytes     : calcium set FM, exogenous IP3 flux off`; writes both into PROVENANCE |
| step 0 of `APPLY_LCF.txt` | must be repeated on davinci (it copies the three pipeline files into the package folder); the launcher refuses a stale copy (section 4) |
| expected outputs | "BOXES OK: 21 free axes ..."; `smoke_test_lcf.py` "41 passed, 0 failed, 1 skipped"; step 8: "astrocytes FM off", 21 free axes |

`APPLY_LCF.txt` on your branch is current for steps 0 to 9; this chat did not edit it after your merge.

To check what a finished task ran:

```bash
python -c "import json,glob; d=json.load(open(sorted(glob.glob('campaign_lcdup15_rho1700_full_fm01*/sweep_*/job_args.json'))[0])); print(d['mode'], d['astro_set'], d['astro_exo_flux'])"
```

The key of rule A (`async_receptor_scheme`) is in the run records, not checked by this command (Block 27 is yours).

## 4. Refusals you can meet, and their cause

| message (start) | exit | where | cause | what to do |
|---|---|---|---|---|
| `ERROR: the pipeline copy in ... is from before 2026-12-22` | 2 | `launch_LCF.sh`, `launch_GG.sh` | one of the three copied pipeline files lacks Block 29 | step 0 again |
| `ERROR: ASTRO_SET must be FM or AM and ASTRO_EXO_FLUX off or on` | 4 | both launchers | a value such as `ON` | fix the variable |
| `ERROR: ASTRO_SET=... is not the default astrocyte model, and the tag ... names the default one` | 4 | both launchers | AM or the flux under a tag containing `_fm` | a `CAMPAIGN_TAG` of its own |
| `ERROR: <campaign> holds runs of another astrocyte model: sweep_... has calcium set AM, exogenous IP3 flux on` | 1 | `HPC_main_sweep.py`, at task start, before anything is written | a Full-mode task in a campaign folder (or resumed in a task folder) whose `job_args.json` files are of another model; no keys counts as AM with the flux | a new `CAMPAIGN_TAG`; never relaunch into a folder of f01 |
| `ERROR: ... is a Full-mode task of before 2026-12-22 (no astro_set in its job_args.json)` | 1 | `--rebuild_manifest_only` | today's code would write version 7 and today's O_N box into a former task's manifest | leave that manifest; rebuild only with the code that ran it |
| `--I_bias` ... `--astro_exo_flux on` | SystemExit | `HPC_single_run.py` | `--I_bias` given while the flux is off | drop it, or switch the flux on |
| `TypeError` from `Astrocyte_Group` / `astro_driven_state` | -- | library | `exo_flux` given as a string | pass a bool (the drivers' helper `astro_model_kwargs` converts) |

The mixed-model refusal reads `<campaign>/sweep_*_task*/job_args.json` only when the task's own folder has that naming; a hand-named out_dir is not checked.

## 5. Evidence, with its scope

All `[SANDBOX]`, code of `main` without rule A, GiuliaGate's geometry and prior unless said. None of it on `LindaColloDUP_Full`'s prior or geometry, and none with rule A.

| claim | number | scope |
|---|---|---|
| the former model is still given exactly | 6 of 6 stored runs reproduced spike for spike by the worker with `--astro_set AM --astro_exo_flux on`; M2, M6, M7 of `smoke_test_astro_model.py` against 5c13c1d | run by run (see F5, section 6) |
| one connected astrocyte releases | 71.2 % of 3,600 prior points (95 % interval over 12 networks: 59 to 84 %); 89.5 % for O_N < 0.01, 53.0 % above; former model and box: 3.3 % | recorded glutamate of 12 GiuliaGate networks, a compiled one-cell integrator, 30 to 198 s |
| by quarter decade of O_N from 0.001 | 89, 92, 100, 77, 74, 60, 42, 37 % | same |
| nominal network, releases between 2 and 30 s | O_N 0.003: 107 of 108 astrocytes, 213 releases, neurons 42.2 Hz; O_N 0.01: 29 of 108 (90 on a calcium plateau), 31.6 Hz; former model, O_N 0.3: 0 of 108, 30.1 Hz | one network, one seed: 108 + 108 cells, 300 um, conn_prob 0.225, gate 0.6 |
| driven start at the nominal point | linked (1.7 mM): a cycle, C from 0.029 to 1.109 uM, period 9.45 s; unlinked: rest, I 0.0014 uM, C 0.026 uM | `check_model_numbers.py` section E |
| where a single astrocyte stops pulsing | about O_N x Y above 8 to 9 /s it sits on a plateau (C about 0.41 to 0.44 uM, below C_Theta 0.5: no release) | one astrocyte, constant glutamate Y, other values nominal; approximate |
| `astro_driven_state` returns (D-034 point 5) | former model: no return within 20 s in 15 of 80 draws; default: 80 of 80 and 600 further draws, longest 0.8 s | registry box of the eight astrocyte parameters; your D-042 point 5 agrees |
| planted faults | 14 of 14 caught by `smoke_test_astro_model.py` | list in SPEC Block 29 |

## 6. The independent check and how it was settled

A Fable agent that wrote none of the code, asked by the author at 19:44, on `git diff ed241dc bdd2da0` and on your merge def697d. Verdict: **PASS WITH ISSUES, no BLOCKER.** It read the code, ran the uncompiled tests and its own experiments; it ran no compiled simulation and did not recompute section 5.

| finding | severity | settled (c842b07) |
|---|---|---|
| F1: `launch_campaign.sh` (`cadex_rho1300_full_v1`) and MEAMA (`meama_rho1600_full_v1`) take the new default under their old Full-mode tags; a relaunch would mix models in one folder | MAJOR if such a folder exists on davinci (not known here) | `refuse_mixed_astro_models` in the sweep worker, for every launcher (section 4). The readers (`aggregate_sweep.py`, `status_sweep.py`, `astro_inspect.py`, `campaign_inspect.py`) still ignore the keys |
| F2: `--rebuild_manifest_only` on a former task would stamp version 7 and today's O_N box | MINOR | `rebuild_manifest` refuses (section 4) |
| F3: the launchers' stale-copy test read one of three files | MINOR | all three tested |
| F4: the launchers took any value of the two options, under a tag saying `fm` | MINOR | validated (section 4) |
| F5: a sweep with `--astro_exo_flux on` holds I_bias at 0.8 and draws O_N from the new box | MINOR, a limit | stated, not changed: the former model is repeatable run by run, not as a campaign with the former prior |
| N1: `Gliotransmission()` calls `get_Astroparam()` without the set | NOTE | none: it reads neither K_P nor O_delta |
| N5: `CONN_PROB_LO` by-hand default 0.05 on `main` | NOTE | 0.01, as on your branch |
| your merge def697d | -- | "kept the change intact": same options, defaults, keys, box, nominal, groups; `launch_LCF.sh` and `apply_prior_patch.py` identical to `main`'s of then |

After the fixes `[SANDBOX]`: `smoke_test_astro_model.py` 43 passed; `smoke_test_gg.py --sim` 42; `smoke_test_lcf.py --sim` 46; `smoke_test_param_recording.py` 123; `smoke_test_stoa_gate.py` 42; `smoke_test_seeding.py` 20; `smoke_test_range_check.py` 89. On the trial merge with a2a255d: `smoke_test_async_record.py` 47 passed, `smoke_test_astro_model.py` 43 passed, and the four results of section 2.

## 7. Open, and not done

For the rerun:

| item | state |
|---|---|
| pilot or range check with the new astrocytes and rule A together | not run by anyone. The boxes of the axes through which a release acts (U_A, G_T, O_G, Omega_G, alpha_syn, g_sic) and of F were set when the astrocytes hardly released `[OWN]`; in the one nominal network above the neurons fire at 42 Hz with releasing astrocytes against 30 Hz without |
| share of releasing astrocytes under `LindaColloDUP_Full`'s prior | not measured: section 5 is GiuliaGate's prior (there gbarA, tauA, delta_gA, U_0_ar, U_max and Omega_f_ar are fixed, and the boxes of several shared axes differ) |
| rule A changes the glutamate the astrocytes see | not examined; the plateau limit of section 5 depends on Y `[OWN]` |
| 180 s network runs of the new model | not run (30 s networks; 198 s for the one-cell integrator) |
| measuring astrocyte activity of a pilot | `submit_astro_inspect.sh` with `CAMPAIGN=<folder>` (SPEC Block 25); written for GiuliaGate, not tried on a `LindaColloDUP_Full` folder |
| F's box [0.1, 10] | unchanged; F now sets the gap junctions alone (D-039, not decided) |
| budget | `APPLY_LCF.txt` estimates 600,000 runs at about 13 days on 528 cores; davinci ends about 2026-12-28 (D-022); x0 down to 0.01 raises the cost per run (D-031) |
| the two older library copies | rule A with the former astrocytes on your branch (section 1); whether they get Block 29 or are retired is not decided |
| tester | Block 29 had this one check by a Fable agent, no run of the integration tester; the merged state of both works has had none (D-042) |

The author's to decide, not settled anywhere: whether and where the rerun runs before davinci ends; which campaign the paper and the inference use (D-001, D-002); a new GiuliaGate campaign (`cadex_hhgap_clamp_fm_v1`, 15 free axes, 17 dimensions) competes for the same cores.

## 8. Where to read more

| question | place |
|---|---|
| the equations, API, records, evidence | `specs/SPEC.md`, Block 29 |
| the decision and what it implies | D-039 in `docs/project/ANN_decisions_and_ideas_log.md` |
| why (the astrocytes of the campaigns that ran) | SPEC section 8, items of 2026-12-22; dossier 07 section 5 |
| both models side by side, parameter tables | dossier 04 sections 2, 5, 6; dossier 05 sections 2, 5 |
| the test | `hpc/Phenomenological_finalv1/smoke_test_astro_model.py` (M1 to M8; `--no-sim` about 30 s) |
| GiuliaGate's steps | `hpc/Phenomenological_finalv1/GiuliaGate/APPLY_GG.txt` |
