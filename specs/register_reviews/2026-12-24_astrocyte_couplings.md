# Register review -- astrocyte_couplings -- 2026-12-24

Commit 7be2688. Unless another file is named, line numbers are those of
`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` at that commit.

## Verdict: HOLDS WITH CORRECTIONS -- every equation agrees with the code; one statement is wrong on its scope, 15 are imprecise, 3 units break a registration rule, one unit is missing by the register's own practice

## Counts
- Units reviewed: 75 of 75.
- By the most severe finding on each unit: OK 57 (some carry a NOTE);
  IMPRECISE 15; NON-COMPLIANT 2 (AIC-LINK, AIC-QUNIT); WRONG 1 (AIC-DUNIT,
  which is also NON-COMPLIANT).
- Findings: 17 (WRONG 1, IMPRECISE 10, NON-COMPLIANT 2, MISSING UNIT 1, NOTE 3).
- Reach traced for 75 units, by reading, from `main` of both drivers (sweep
  worker lines 1156-1190 and 1283-1313; `build_and_run` lines 1282-1322 and
  1392-1425, called by `main` at 2493 without `sic`, `record` or `astro_ic`).
  All library functions that hold these units are called only under
  `mode == 'Full'`. 74 `full` are right; the one `option:` is finding R11.
- Units not judged: none.

## Findings

| ID | unit | A/B/C/D/E/F | severity | what the register says | what the code does | evidence | proposed wording or fix |
|---|---|---|---|---|---|---|---|
| R1 | AIC-DUNIT | B | WRONG | "each constant of get_Astroparam(oscillations) divided by its unit" | Converts 28 of the 42 entries. Not converted: C_Theta, C_osc, G_T, Omega_A, Omega_e, U_A, rho_e, kappa_delta, c_min, c_max, conn_dist, gj_max_dist, f_in, f_c | lines 1678-1689, `c = dict(d_1=..., ... O_N=...)`; the two key sets compared by running both functions | "the 28 constants of get_Astroparam(oscillations) that the driven state reads (list them), each divided by its unit ..." |
| R2 | AIC-QUNIT, AIC-DUNIT | D, B | NON-COMPLIANT | `kind: table` | Both are unit conversions (formulas), not data. Item 6: `table` is "a table of data"; item 2: a "table of values is not a unit". AIC-QUNIT also says "each constant" without saying which: it converts 18, O_beta among them, which `rhs` never reads | lines 1587-1606 and 1678-1690, e.g. `'O_P': p['O_P'] / (umole/second)` | `kind: rule` for both; in AIC-QUNIT name the 18 constants and say that O_beta is converted and not used |
| R3 | AIC-LINK | A, D | NON-COMPLIANT | A place of the unit is `ASTRO_IC_Y_REF_UM = 1700.0` | That line is only a default value. Item 2: "a parameter value, a default ... is not a unit", and a changed value must leave the codes as they were. As registered, changing 1700 changes the unit's text and forces a new code | line 1666; SPEC Block 31, "Register content", item 2 | Remove that place (the line falls into the residue) and keep "Y_ref_uM, default ASTRO_IC_Y_REF_UM"; or state an exception in item 2 |
| R4 | AIC-STEAD | B | IMPRECISE | "Gamma_A(0) = that of the quiescent state (AIC-QINT); I(0), C(0), h(0) = the quiescent value times the per-cell jitter" | Written at build time only. On the main path of both drivers run_args replaces all four variables before the run, so no main-path run starts there. AST-POS says this of the positions; AIC-STEAD, AIC-QINT and AIC-JIT do not | sweep 1306-1313 `net['Astrocyte'].Gamma_A: _ics['Gamma_A']`; single run 1412-1425; SPEC Block 13, "Where": "are overwritten" | Add: "Build-time values; both drivers overwrite Gamma_A, I, C, h through run_args with the driven state (AIC-LINK, AIC-PHIDX, AIC-FIXPT)." Name: "Build-time start from the quiescent state with jitter" |
| R5 | AST-EVRF, GLT-RFR, AIC-GLREF | B, C | IMPRECISE | The two refractory rules read alike, "not_refractory := not_refractory or not (C > threshold)"; GLT-RFR: "one release per upward crossing" | They test C at different moments. The astrocyte tests C at the start of the step, before its own update. The release unit's updater runs after the astrocyte's, so it tests the C already advanced in that step. A crossing of C_Theta within the first step therefore gives no release, while the same crossing of C_osc gives an event | Brian2 schedule: both in slot `groups`, order 0, `Astrocyte_stateupdater` before `Gliot_release_stateupdater`. Run: C(0) = 0.49999989, C(dt) = 0.50005855 uM, no release in 200 ms; C(0) = 0.1999999, C(dt) = 0.2000348 uM, event at t = 0 | AST-EVRF: "with C at the start of the step". GLT-RFR: "with the C of astrocyte a already updated in this step". GLT-RFR, AIC-GLREF: "a crossing within the first step gives no release" |
| R6 | AST-GJSUM, CPL-GASYN, CPL-SICSM | B | IMPRECISE | Each gives the sum over the links, with no time | Each sum is evaluated once per step, before every state update, from the values left by the previous step, and held over the step. So I_coupling_tot is constant over the four RK4 stages. CPL-YEXT states this for its own input | Schedule: the three `SummedVariableUpdater` in slot `groups`, order -1; the generated astrocyte update has the same `I_coupling_tot` in `__k_1_I` to `__k_4_I`; lines 2153, 2539, 2594 | Add to each: "evaluated once per step from the values left by the previous step, held over the step" |
| R7 | CPL-SICNM | B | IMPRECISE | "x_sic relaxes exponentially with G_A held over the step" | The G_A held is the one after this step's decay and before this step's release (the release unit is updated first; its reset comes later). The registered text also chooses the constants, get_SICparam() unless `params` is given, and the statement does not say so | Schedule: `Gliot_release_stateupdater` before `ecs_astro_to_neuron_sic_stateupdater`, resets last; line 2588 `dict(get_SICparam() if params is None else params)` | "... with G_A at its value after this step's decay and before this step's release; constants: get_SICparam() (params is None on the main path)" |
| R8 | GLT-NUM | B | IMPRECISE | "method='rk4' on (x_A, G_A), float32, step defaultclock.dt; the reset string is attached here" | The registered text also sets the group's constants: `get_Astroparam()` with no argument, so always the FM set, whatever the run's `--astro_set`. AST-NUM states its namespace | line 2279 `Params_astroGT = get_Astroparam()`, against line 2078 `get_Astroparam(oscillations)` | Add: "constants of get_Astroparam() at its default set (FM) as namespace, independent of oscillations; those used here are common to both sets" |
| R9 | AST-GAMMA | B | IMPRECISE | "zeta: maximal reduction by PKC (1)" | zeta multiplies C/(C + K_KC) inside the inactivation rate: it is the maximal relative INCREASE of that rate, which rises from Omega_N to at most (1 + zeta) Omega_N. The statement does not say what is reduced | line 2028 `Omega_N*(1 + zeta * C/(C + K_KC))`; dossier 04, section 2, below eq. A2: "accelerated up to (1 + zeta)-fold" | "zeta: maximal relative increase of the inactivation rate by calcium (PKC) (1)" |
| R10 | AST-GJLNK | A, B | IMPRECISE | "or built by astrocyte_connections when connections is True; no link when connections is None" | Both drivers pass a list, so the `connections is True` branch is not reached; it is registered without saying so, while CPL-SALNK leaves the same branch out. Any value that is neither True nor a list (a tuple, an array) also gives no link, silently | lines 2174-2185 `if connections is True:` / `elif isinstance(connections, list):`; sweep 1162, single run 1289; SPEC item 2 (unreached code is not registered) | Register only the list branch, as in CPL-SALNK; or add "(not reached: both drivers pass a list)" and "no link for any other value" |
| R11 | AST-EXO | A, B | IMPRECISE | Places: the block that builds the strings, and the splice `''' + exo_eqs + '''`; the statement names three strings | The splice of the third string, which declares I_bias, is in no place of the unit. The effect is limited to Full mode, which the statement does not say (REG-MIB and SWP-ARGEXO do). NOTE on reach: the first block runs at the defaults too and leaves empty strings, so item 2's sentence on "a null result" could also be read as `full`; `option:astro_exo_flux` fits the equation itself | line 2063 `''' + exo_par + '''`; lines 2011-2020 | Add the splice of line 2063 as a third place; add "Full mode only"; one clause in item 2 for a unit whose code runs at the defaults only to switch itself off |
| R12 | AIC-DTRGH, AIC-DCYC | B | IMPRECISE | AIC-DTRGH gives no condition for the search; AIC-DCYC: "cycle[k] = state(t0 + period * k/n_cycle) ... the returned state is cycle[0]" | Troughs are searched only if osc is true; the cycle exists only with two or more troughs, otherwise cycle and period are None. t0, period and the default n_cycle = 1000 are not defined in AIC-DCYC | lines 1780-1790 `if osc:` ... `if len(tr) >= 2:`; line 1697 `n_cycle=1000` | AIC-DTRGH: begin "if osc (AIC-DOSC):", end "fewer than two: period = cycle = None". AIC-DCYC: "with two or more troughs (t0, period from AIC-DTRGH), n_cycle = 1000 by default: ..." |
| R13 | AIC-JIT | B | IMPRECISE | "from numpy.random.default_rng(seed_astro)" | Unseeded when seed_astro is None (the default). AIC-PHASE and AIC-XAJIT state this case. It does not arise on the main path | lines 1796, 1801 `rng_ic = np.random.default_rng(seed_astro)` | Add "unseeded if seed_astro is None" |
| R14 | (none) | E | MISSING UNIT | No code. The neuron and synapse part registers the same operation as NEU-PDEF, SYN-PDEF and SYN-GSICD ("library values written to the per-neuron parameters (doubtful)") | The library writes its values to the per-astrocyte and per-release-unit parameters. Run in Full mode; run_args then overwrites them all | lines 2102-2110 `Astro.O_beta = Params_astroGT['O_beta']` (also O_3K, Omega_5P, I_bias with the flux, F, I_Theta, omega_I, O_N); lines 2304-2306 (C_Theta, U_A, G_T) | Register AST-PDEF-01 and GLT-PDEF-01 (`rule`, `full`), or retire the three units of the other part: one rule for both |
| R15 | AIC-JIT, AIC-PHASE, AIC-XAJIT, AST-POS | F | NOTE | "seed_astro" | Here it is the library argument, to which the drivers pass `net_seeds['seed_ic_astro']`. In RNG-TOPO and RNG-GATE `seed_astro` is another number, the topology seed | sweep 1160, 1169, 1187; single run 1287, 1297, 1417; `drivers.yaml`, RNG-TOPO | Add "(the library's argument; the drivers pass seed_ic_astro, RNG-NETS)" |
| R16 | AST-EVTH, GLT-XA, GLT-GA, GLT-THR, GLT-REL, CPL-SPILL, CPL-SICX, CPL-SICR, AIC-LINK | D | NOTE | Statements quote values: C_osc 0.2 umole, Omega_A 0.6 1/s, EC50_sic 3 mmole, 1700 uM, ... | The values are right today, but they live in get_Astroparam and get_SICparam, outside the units. A changed value is reported as RESIDUE and leaves code and statement in force, so the statement becomes false unseen | lines 588-676, 916-924; SPEC item 2 | Drop the values, or write "at registration" beside them |
| R17 | several | D, F | NOTE | (a) `mirrors` AST-EXO with AST-GJFLX. (b) AIC-QGAMA mirrors AST-GAMMA. (c) Area AIC, "Astrocyte initial conditions", holds AIC-GLREF, AIC-GA0, AIC-XAJIT. (d) `n`, `m`, `G` across statements | (a) Same function, different arguments; by that measure CPL-SICR and SYN-NMDAR (dr/dt = (x - r)/tau) would mirror too and do not. (b) `dGamma_A = 0.0` equals AST-GAMMA only at Gamma_A = 0 without glutamate. (c) These are initial values of the release units. (d) n: cooperativity (AST-GAMMA, AIC-DDRV) and cycle length (AIC-PHIDX); m: link count (CPL-MEDC) and mask (AIC-PHIDX); G: Gamma_A (AIC-DGAMA, AIC-DIP3) and gliotransmitter (CPL-SICX) | lines 1624, 2015, 2152, 2293-2314, 2593 | (a), (b) one sentence in item 6 on when units mirror. (c) add "and release-unit" to the AIC description. (d) len(cyc) in AIC-PHIDX; the others are defined where used |

## Found in the code (not faults of the register)
1. First-step crossing. The comment at lines 2295-2298 says the refractory
   state ends "at the first step for every C(0) below it". It does not when C
   crosses C_Theta within the first step (R5). The effect is one missed release
   for an astrocyte that starts within one step of the crossing: about dt over
   the period, 0.05 ms / 9.45 s = 5e-6 per linked astrocyte at the nominal point.
   The order behind it comes from Brian2's default sorting by object name.
   Renaming either group could change it.
2. Lines 2252, 2257 and 2313 describe the x_A jitter as "+-5%". The draw is
   one-sided, x_A(0) in (0.95, 1]. AIC-XAJIT states it correctly.
3. `Gliotransmission` ignores `--astro_set` (R8). Harmless today: Omega_A,
   Omega_e, rho_e, C_Theta, U_A and G_T are the same in both sets. It would
   matter if a set came to change one of them.
4. The comment "Maximal reduction of receptor affinity by PKC" (line 639) is
   the origin of R9; the equation accelerates the inactivation.
5. Already recorded in the project, seen again: PLC-delta inhibition uses
   K_delta and not kappa_delta (dossier 04, section 2); the exogenous flux is
   discontinuous at I = I_bias, where LSODA can stop advancing (SPEC Block 29).

## What was checked by running
Brian2 2.10.1, numpy target, small networks; scipy.
- The right-hand sides of the driven state (flux off and on) and of the
  quiescent state equal the registered statements at 200 random points each:
  largest difference 0 (driven) and 1.2e-15 (quiescent).
- The generated update code and schedule of the astrocyte, release and SIC
  groups were read (R5 to R7).
- The C++ text of CPL-MEDC, compiled alone with g++ on 250 links and 20
  astrocytes (odd and even counts, one astrocyte without links), equals
  numpy.median exactly; the cache holds at an unchanged t.
- AIC-JIT: 1e5 draws per array lie in [0.95, 1.05).
- `mirrors` are written on both sides for all 272 units of the four files.

## What was not checked, and why
- No compiled single run or sweep was made (the brief excludes long
  simulations). Reach was traced by reading. The order within a step was read
  on the runtime device, not from cpp_standalone code.
- Brian2 here is 2.10.1; the SPEC reports 2.11.0 for some of its tests. The
  default order was not compared between the two.
- The published sources behind the equations were not consulted: the review is
  register against code.
- Places, counts and fingerprints were not recomputed (the tool's check).
- Guards that only raise (index ranges, non-finite states, a failed
  integration, `_check_exo_flux`) were read and treated as not being units. The
  discard of a run they cause is KEEP-DISC.
