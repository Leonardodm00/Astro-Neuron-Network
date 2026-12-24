# Register review -- neuron_synapse -- 2026-12-24

Commit reviewed: 7be2688. `LIB` = `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`,
`REG` = `specs/register/units/neuron_synapse.yaml`. Line numbers are those of this commit.

## Verdict: HOLDS WITH CORRECTIONS -- no statement is wrong; five are imprecise, one `stated_in` points to a passage that does not speak of its unit, and one selection rule has no code.

## Counts

| | |
|---|---|
| units reviewed | 55 |
| OK (some with a NOTE) | 49 |
| IMPRECISE | 5 (NEU-INT, NEU-NOISE, NEU-VINIT, NEU-BIAS, SYN-NAR) |
| WRONG | 0 |
| NON-COMPLIANT | 1 (NEU-PDEF) |
| missing units | 1 (the release-branch selection) |
| findings | 14: 5 IMPRECISE (F1-F5), 1 NON-COMPLIANT (F6), 1 MISSING UNIT (F7), 7 NOTE (F8-F14) |
| reach traced | 55 (all `reach` values right) |
| units not judged | 0 |

Reach, how traced: `HPC_single_run.main` (2431) -> `build_and_run(topo, args, params)` (2493, `sic` left at None)
-> `Neuronal_Network` (1249); `HPC_main_sweep.main` (1807) -> `pool.map(_worker_entry_wrapped)` (2146) ->
`_worker_entry` (922) -> `Neuronal_Network` (1129, no `sic` argument). Both calls are unconditional and pass
`connections` as a list. The two `neuronal` units (SYN-U0N, SYN-ISYN) and the five `full` units (SYN-GAMMA,
SYN-U0A, SYN-ISYNF, SYN-ISIC, SYN-GSICD) follow from `if Simulated_network == 'Neuronal'` (LIB 1136/1203) and
`if sic` (LIB 1335/1349/1446). No unit of this part has `reach: option:...`.

Statements against the code, how checked: every unit was read against its lines, and `Neuronal_Network` was run
(Brian2 2.10.1, numpy target, 12 neurons, 0.6 s, both modes). An independent step-by-step re-implementation
written from the statements, restarted from the recorded state at each step and given the recorded noise and
quanta, reproduced every state variable to rounding (float64 for V, gA; float32 for the synapses) and all spikes
(58 and 830, 0 mismatches; 206 and 31 asynchronous quanta). It covers NEU-VM, HOLD, REFR, GA, THR, RESET, GAINC,
INT and SYN-XS through SYN-ISIC, PREORD, RASLOT and INT. For NEU-INT it needed the split of dV/dt into A and B,
which the statement does not give (F1). SYN-ISIC was run with an imposed constant `r_sic_tot`.

## Findings

| ID | unit | A/B/C/D/E/F | severity | what the register says | what the code does | evidence | proposed wording or fix |
|---|---|---|---|---|---|---|---|
| F1 | NEU-INT-01 | B, C | IMPRECISE | "For each variable y with dy/dt = A y + B ... A and B frozen at the values at t" | dV/dt is not of that form: `exp((V-VT)/DeltaT)` and the Mg factor depend on V. Which terms go in A decides the result of the step, and the statement does not say. Brian2 puts the whole exponential term in B and the synaptic conductances, Mg factor included, in A. | LIB 1068, 1342, 1401-1404; the generated code: `_BA_V = (... + DeltaT*gl*...*exp(V/DeltaT)*exp(-VT/DeltaT)/Cm ...)/(-g_nmda*r_nmda_tot.../(Cm+...) - gA/Cm - g_ampa*r_ampa_tot/Cm - gl/Cm)`. The inventory has this split (A_neuron_synapse.md, NEU-INT, note 11); it was not carried over. | Add: "For V: A = -[gl + gA + g_ampa r_ampa_tot + (g_nmda r_nmda_tot (+ g_sic r_sic_tot, Full)) / (1 + exp(-0.062 V/mV)/3.57)] / Cm; everything else, the exponential term included, is in B. V and gA are updated together from their values at t. dt = defaultclock.dt, set by the drivers (RUN-DT, SWP-DT)." |
| F2 | NEU-NOISE-01 | B | IMPRECISE | "randn() ~ N(0,1), one independent draw per neuron per step" | Generator and seed are not named. It is Brian2's generator, reseeded in the binary from `seed_run` before the run; in a single run without `--seed_run` it continues the stream of `seed_build`. | LIB 1073; HPC_single_run.py 1126, 1346-1347, 540-554 | Add: "Brian2's generator; seed: run level, RNG-RESEED (RNG-BUILD in a single run without --seed_run). Drawn in slot before_start." |
| F3 | NEU-VINIT-01 | B | IMPRECISE | "rand() ~ Uniform[0,1), per neuron, once at build" | Generator and seed are not named: Brian2's generator with `seed_build`. The draw is made in the binary, before the run, not while the library builds the group. | LIB 1419; HPC_single_run.py 1126, HPC_main_sweep.py 1018; RNG-BIAS says "made in the binary before the run" for the same kind of draw | "... once, in the binary before the run; Brian2's generator seeded with seed_build (RNG-BUILD, RNG-NET)." |
| F4 | NEU-BIAS-01 | B, F | IMPRECISE | "once per neuron at build; the bias current is I_inj bias_unit [A]" | On the main path this draw is never the one in the bias current: both drivers draw `bias_unit` again after the library returns. This draw only advances the generator. Generator and seed not named, as in F3. | LIB 1444; HPC_single_run.py 1265 and HPC_main_sweep.py 1146: `N.bias_unit = '(rand() - 0.5)'` | Add: "Brian2's generator, seed_build. Both drivers then overwrite it with a second draw (RNG-BIAS, SWP-BIAS), which is the one used; this one still advances the generator." |
| F5 | SYN-NAR-01 | B | IMPRECISE | "k ~ Binomial( floor(x_S/x0), uar dt ), one draw per synapse per step" | The sampler is the argument `Binomial_fun`, which the statement does not name; nor does it name the generator and seed, or that x_S and uar are the values at the start of the step (slot before_start, before the state update). `Binomial_fun` consumes no random number when floor(x_S/x0) = 0 or uar dt <= 0. | LIB 1157, 1222; HPC_single_run.py 1219-1235; schedule printed by Brian2: `Synapse_subexpression_update ... before_start` | "nar = k/dt, k = Binomial_fun(int(floor(x_S/x0)), uar dt), a draw from Binomial(floor(x_S/x0), uar dt) by RNG-BINOM / SWP-BINOM; x_S and uar at the start of the step (slot before_start); Brian2's generator, seed as NEU-NOISE; held over the step." |
| F6 | NEU-PDEF-01 | D | NON-COMPLIANT | `stated_in`: "05_parameters_and_campaign_settings.md section 4; 02_neuron_model.md section 2" | Section 4 of file 05 is "Fixed constants (not registry axes)": El, EA, VD, t_ref, gl_ref, E_ampa, E_nmda. None of the unit's 14 parameters is among them; all 14 are registry axes. File 02 section 2 does speak of the unit. | REG 267-273; file 05 line 82 and the paragraph below it; HPC_single_run.py 1376-1389 (the 14 set by run_args) | Drop the reference to file 05 section 4 and keep file 02 section 2. |
| F7 | (none) | E | MISSING UNIT | No unit states which release model is built. SYN-SICON registers the corresponding selection for the currents, its `if sic:` and `else:` included. | `Simulated_network == 'Neuronal'` selects SYN-U0N; any other string selects SYN-U0A and SYN-GAMMA. No check on the value: 'Astrocytic' also builds the astrocyte branch (run here), without the SIC. | LIB 1136 `if Simulated_network == 'Neuronal':`, LIB 1203 `else:`; both lines lie in the residue | New unit, for example `SYN-MODE-01`, kind rule, reach both: "Simulated_network == 'Neuronal': SYN-U0N, no Gamma_S; any other value: SYN-GAMMA and SYN-U0A. The other release equations are the same in both branches." |
| F8 | NEU-POS-01, NEU-PDEF-01, SYN-GSICD-01, SYN-PDEF-01 | B | NOTE | Values written, with no word that they do not reach a result | The drivers overwrite all of them, except n_ampa, n_nmda and Y_T of SYN-PDEF. The lines are stated correctly; a reader of SYN-GSICD ("= 40.6 nS for every neuron") would take the value as the one used. NET-XYLIB does say that the drivers overwrite its result. | Positions: HPC_single_run.py 1272-1273, HPC_main_sweep.py 1148-1149. Parameters: run_args, HPC_single_run.py 1361-1390, HPC_main_sweep.py 1242-1287 | One sentence in each: "overwritten on the main path by RUN-POS/SWP-POS", or "by run_args (REG-MNEU, REG-MSYN, REG-MSIC, SWP-ARG*)"; in SYN-PDEF: "except n_ampa, n_nmda, Y_T". |
| F9 | SYN-SUMA-01, SYN-SUMN-01 | C | NOTE | "r_ampa_tot of neuron i = sum of r_ampa over the synapses ..." | When the sum is taken is not said: slot `groups`, order -1, before both state updates. So it holds the open fractions at the start of the step, and the increments of a step reach the neuron in the next one. | Schedule printed by Brian2: `Synapse_summed_variable_r_ampa_tot_post ... groups, -1`; dossier 03 section 3 states it | Add: "taken at each step before the state updates of neurons and synapses (values at t)." |
| F10 | SYN-XINI-01, SYN-PDEF-01 | A | NOTE | "when len(S) > 0" | The condition is one line above the registered texts and in neither of them. A change of it would be reported as RESIDUE, not against these codes. | LIB 1527 `if len(S) > 0:` | Extend the text of SYN-XINI to start at `if len(S) > 0:`. The states that no line sets (usr, uar, Y_S, Y_A, r_ampa, x_r_nmda, r_nmda, Gamma_S) start at Brian2's 0: worth a sentence in SYN-XINI. |
| F11 | SYN-SICON-01 | B | NOTE | "sic must be None, True or False" | The test is by equality: 1, 0 and numpy booleans are accepted too (run here); 'x' raises. The statement also leaves out that the result decides SYN-GSICD. | LIB 1046 `elif sic not in (True, False):`; LIB 1446 | "sic must be None or equal to True or False (else ValueError)"; "... and whether SYN-GSICD is applied." |
| F12 | NEU-REFR-01 | B | NOTE | "timestep(t - lastspike) >= timestep(t_ref)", "t_ref ... (namespace value)" | `timestep` takes dt as second argument and returns the whole number of steps. t_ref is passed as a quantity when the group is built and written into the code as the literal 0.003; it is not read from the namespace at run time. | Generated code: `not_refractory = timestep(t - lastspike, dt) >= timestep(0.003, dt)` | "not_refractory = [ timestep(t - lastspike, dt) >= timestep(t_ref, dt) ], timestep(x, dt) = x in whole steps; t_ref = params_NN['t_ref'] = 3 ms, fixed when the group is built." |
| F13 | SYN-RAA-01, SYN-RAN-01, SYN-KAMPA-01, SYN-KNMDA-01, SYN-AHILL-01, SYN-ISYN-01, SYN-ISYNF-01 | D | NOTE | `mirrors`: KAMPA, KNMDA and AHILL name each other; the others have none | The field is applied unevenly. SYN-RAA and SYN-RAN are one relation with other constants, exactly as KAMPA and KNMDA are, and are not paired. CPL-SICX holds the same Hill function and is not named. ISYN and ISYNF both write I_ampa + I_nmda. In the same way `kind` is `coupling` for KAMPA/KNMDA and `rule` for the other increments of the same spike code (SYN-YSK, SYN-YAK); item 6 allows either. | LIB 1327-1328, 1480-1481, 1340, 1351; REG entries of these units; CPL-SICX in astrocyte_couplings.yaml | Pair SYN-RAA with SYN-RAN; decide whether CPL-SICX joins the Hill group and ISYN/ISYNF are paired, on both sides. |
| F14 | several | F | NOTE | One letter for several things: `k` is the number of quanta (SYN-NAR) and a link index (SYN-EDGE, SYN-BPOS); `H` has the AMPA constants in SYN-KAMPA and the NMDA ones in SYN-KNMDA; `y` is a position (NEU-POS) and any state variable (NEU-INT, SYN-INT) | -- (local symbols of the statements, each clear in its place) | REG, the statements named | Optional: H_ampa, H_nmda. |

E, completeness: F7 is the only gap. The other lines outside the units, in `Neuronal_Network` and
`async_hill_function`, are declarations, comments, input checks, the calls of the parameter tables, `I_cell`
(1078) and `H_ampa`, `H_nmda` (1298-1299), which are declared and read by nothing on the main path, and branches
not reached (`connections is True`, 1489-1505; `ics == 'rand'`, 1545-1549).

F, between units: no two statements contradict each other and no two units register the same lines.

D, otherwise: the code form, the areas, `kind`, `reach`, `label` (SIC_SCHEME and ASYNC_RECEPTOR_SCHEME exist, LIB
893 and 931) and `history` (commit 37fd747 exists and is the contract commit) are as items 6 and 7 say. The
`mirrors` of NEU-BIAS, SYN-INMDA and the Hill group name the same mathematics and are written on both sides.

## Found in the code (not faults of the register)

1. **The gA equation can go to the wrong limit in a corner of the registry box.** Brian2 generates
   `exp(-V/DeltaA)*exp(VA/DeltaA)` for `exp((VA-V)/DeltaA)`. The first factor overflows float64 when
   -V/DeltaA > 709.8; the target of gA is then 0, whatever VA is. Run here with DeltaA = 0.1 mV, VA = -72.5 mV,
   V = -71 mV, gbarA = 1 nS: gA goes to 0 instead of 1 nS (at V = -70 mV it is right). It takes DeltaA below
   about 0.103 mV and VA < V < -71 mV; the box has DeltaA from 0.1 and VA from -73 mV (HPC_main_sweep.py,
   `PARAM_BOUNDS` rows 31, 32). It does not concern a campaign that holds DeltaA at 5 mV.
2. **With x0 = 1/m (0.2, the library value and the nominal), a synapse has m quanta only until its first release.** x_S then
   approaches 1 but does not reach it, so floor(x_S/x0) stays at m - 1. In float32 it stops short: 30 s after
   x_S = 0.8, with Omega_d = 2 /s and no release, x_S = 0.999702 and floor(x_S/0.2) = 4 (run here). For an x0
   that is not 1/m the effect is absent once x_S has recovered above m x0, m = floor(1/x0).
3. **Two texts call the asynchronous depletion exact; it is not.** The comments at LIB 1141-1143 and 1205-1206,
   and dossier 03 section 1, say that x_S loses exactly x0 k per step. `exponential_euler` gives
   x0 k (1 - exp(-Omega_d dt))/(Omega_d dt): 0.99995 x0 k at Omega_d = 2 /s. The same factor for Y_S is 0.98760
   (Omega_c = 500 /s), which SPEC Block 26 (H1) states. The effect on x_S is negligible; the word is wrong.
4. **Amount and concentration.** Y_S, Y_A, Y_T, EC50 and G_A_syn are declared in mole and read as mole per litre.
   The dimensions agree inside the equations and the register says so (SYN-GAMMA, SYN-YS).

## What was not checked, and why

- The compiled binary (`cpp_standalone`): not built, to avoid long runs. The numerical comparison used the numpy
  target. The C++ and Cython bodies of `async_hill` and of `Binomial_fun` were read, not run; so were the reseeding
  in the binary and the overwriting by `run_args`.
- Whether the cluster's Brian2 generates the same `exponential_euler` code: only 2.10.1 was available here.
- The distribution of the asynchronous draw: `Binomial_fun` belongs to the drivers' units; the run used NumPy's
  binomial sampler in its place.
- That `H_ampa`, `H_nmda` read 0 inside the spike code (comment LIB 1320-1324): not tested; no unit rests on it.
- The literature behind the equations: outside this review. `stated_in` was checked only for whether the passage
  exists and speaks of the unit.
