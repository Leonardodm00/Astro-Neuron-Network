# Inventory: neuron model and synapse model (`get_Neuronparam`, `get_Synparam`, `ASYNC_RECEPTOR_SCHEME`, `async_hill_function`, `Neuronal_Network`)

Commit: 88de37e94536937e21a0a177d99029ddd454338b. Lines read: hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py 676-1527 (all). Lines not read: none; 886-917 (`SIC_SCHEME`, `get_SICparam`) were read but are left to the other scout.

Read outside the scope only to answer items 7 to 11: the group construction, `Binomial_fun` and run_args of HPC_single_run.py (998-1420) and HPC_main_sweep.py (965-1262); in the library `Synapse_to_astro`, `Astro_to_Syn`, `Astro_to_Neuron_SIC`, `get2D_rnd_coordinates`, `get_synapse_coordinates`; parts of `specs/SPEC.md` (section 2, Blocks 1, 11, 26) and the dossier files 01-04. Code blocks below were copied from the file by a script.

### How reach was checked

C1: `HPC_single_run.py` `build_and_run` (line 1188) and the worker of `HPC_main_sweep.py` (line 1089) both call `Neuronal_Network(..., ics=False, Simulated_network=mode, Decay_type="Double_exp", synapse_type="facilitating", connections=[S_i, S_j], ...)`; `--mode` has choices Full (default) and Neuronal in both; `Neuronal_Network` calls `get_Synparam` (1347), `get_Neuronparam` (1357), `async_hill_function` (1450). N and S enter the network in both modes. In addition the function was run here (Brian2 2.10.1, numpy target, 2-3 neurons, both modes) and the generated state-update code, the threshold and reset code, and the order of the objects within a step were printed; nothing was written to the checkout. The drivers use cpp_standalone, which was not compiled here.

Order within one step, as printed: noise and nar drawn (`before_start`); r_ampa_tot, r_nmda_tot summed (`groups`, -1); neuron state update, synapse state update (`groups`, 0); rule A (`after_groups`); threshold; on_pre (`synapses`); reset (`resets`). (Units: NEU-INT, SYN-INT, SYN-RASLOT, SYN-PREORD; the remaining order is Brian2's default and is chosen by no line here.)

Line references of one line that holds several units (1060, 1383) name the fragment.

## Summary table

| Stem | Name | File:lines | Symbol | Form | Reached | Existing label |
|---|---|---|---|---|---|---|
| NEU-VM | membrane potential equation (CAdEx) | ASD_fun_BD_cpp.py:1060 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| NEU-HOLD | refractory hold of V | ASD_fun_BD_cpp.py:1060 | `Neuronal_Network` | a line of a Brian2 equations string (the flag at its end) | Neuronal and Full | none |
| NEU-REFR | refractory period | ASD_fun_BD_cpp.py:1384 | `Neuronal_Network` | Python statements (argument of `NeuronGroup`) | Neuronal and Full | none |
| NEU-GA | adaptation conductance equation | ASD_fun_BD_cpp.py:1061 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| NEU-NOISE | membrane noise draw | ASD_fun_BD_cpp.py:1065 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression, constant over dt) | Neuronal and Full | none in this file; the drivers record RNG_SCHEME (HPC_single_run.py:513) |
| NEU-ICELL | intrinsic ionic current for the electrode model | ASD_fun_BD_cpp.py:1070 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression) | not called from the main path | none |
| NEU-BIAS | frozen per-neuron bias draw | ASD_fun_BD_cpp.py:1421 | `Neuronal_Network` | Python statements (Brian2 string expression) | Neuronal and Full | none |
| NEU-VSPAN | span of the initial potential | ASD_fun_BD_cpp.py:1367 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| NEU-VINIT | initial membrane potential draw | ASD_fun_BD_cpp.py:1399 | `Neuronal_Network` | Python statements (Brian2 string expression) | Neuronal and Full | none |
| NEU-GAINI | initial adaptation conductance | ASD_fun_BD_cpp.py:1400 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| NEU-THR | spike detection threshold | ASD_fun_BD_cpp.py:1383 | `Neuronal_Network` | a statement of a Brian2 code string (threshold) | Neuronal and Full | none |
| NEU-RESET | reset of V | ASD_fun_BD_cpp.py:1383 | `Neuronal_Network` | a statement of a Brian2 code string (reset) | Neuronal and Full | none |
| NEU-GAINC | spike-triggered adaptation increment | ASD_fun_BD_cpp.py:1383 | `Neuronal_Network` | a statement of a Brian2 code string (reset) | Neuronal and Full | none |
| NEU-INT | numerical scheme of the neuron group | ASD_fun_BD_cpp.py:1382, 1385 | `Neuronal_Network` | Python statements (arguments of `NeuronGroup`) | Neuronal and Full | none |
| NEU-POS | neuron positions | ASD_fun_BD_cpp.py:1431-1433 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| NEU-PDEF | library values written to the per-neuron parameters (doubtful) | ASD_fun_BD_cpp.py:1407-1420 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| SYN-XS | available glutamate resource | ASD_fun_BD_cpp.py:1138, 1203 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-USR | decay of the synchronous release probability | ASD_fun_BD_cpp.py:1141, 1206 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-RAR | asynchronous release rate of resource | ASD_fun_BD_cpp.py:1145, 1210 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression) | Neuronal and Full | none |
| SYN-NAR | asynchronous quanta draw | ASD_fun_BD_cpp.py:1146, 1211 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression, constant over dt) | Neuronal and Full | none |
| SYN-UAR | decay of the asynchronous release rate | ASD_fun_BD_cpp.py:1147, 1212 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-GAMMA | activated fraction of presynaptic receptors | ASD_fun_BD_cpp.py:1199 | `Neuronal_Network` | a line of a Brian2 equations string | Full only | none |
| SYN-U0N | release increment without astrocytes | ASD_fun_BD_cpp.py:1179 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal only | none |
| SYN-U0A | release increment modulated by the astrocyte | ASD_fun_BD_cpp.py:1247 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Full only | none |
| SYN-FACIL | facilitation at a presynaptic spike | ASD_fun_BD_cpp.py:1180, 1249 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-REL | synchronous release | ASD_fun_BD_cpp.py:1181, 1250 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-DEPL | depletion by synchronous release | ASD_fun_BD_cpp.py:1182, 1251 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-UARK | increment of the asynchronous rate at a spike | ASD_fun_BD_cpp.py:1183, 1252 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-YS | fast cleft glutamate: clearance and asynchronous source | ASD_fun_BD_cpp.py:1269 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-YA | slow spillover glutamate: clearance and asynchronous source | ASD_fun_BD_cpp.py:1270 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-YSK | synchronous release into the fast cleft pool | ASD_fun_BD_cpp.py:1273 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-YAK | synchronous release into the spillover pool | ASD_fun_BD_cpp.py:1274 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-HILL | Hill activation subexpressions (diagnostic) | ASD_fun_BD_cpp.py:1284-1285 | `Neuronal_Network` | a line of a Brian2 equations string (subexpressions) | not called from the main path | none |
| SYN-AMPA | AMPA open fraction decay | ASD_fun_BD_cpp.py:1288 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-NMDAX | NMDA reservoir decay | ASD_fun_BD_cpp.py:1292 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-NMDAR | NMDA open fraction | ASD_fun_BD_cpp.py:1293 | `Neuronal_Network` | a line of a Brian2 equations string | Neuronal and Full | none |
| SYN-SUMA | sum of AMPA open fractions on the neuron | ASD_fun_BD_cpp.py:1295 | `Neuronal_Network` | a line of a Brian2 equations string (summed variable) | Neuronal and Full | none |
| SYN-SUMN | sum of NMDA open fractions on the neuron | ASD_fun_BD_cpp.py:1296 | `Neuronal_Network` | a line of a Brian2 equations string (summed variable) | Neuronal and Full | none |
| SYN-KAMPA | AMPA increment at a presynaptic spike | ASD_fun_BD_cpp.py:1312 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-KNMDA | NMDA reservoir increment at a presynaptic spike | ASD_fun_BD_cpp.py:1313 | `Neuronal_Network` | a statement of a Brian2 code string (on_pre) | Neuronal and Full | none |
| SYN-PREORD | order and timing of the presynaptic-spike code | ASD_fun_BD_cpp.py:1177-1178, 1184-1185, 1245-1246, 1254-1255, 1272, 1275, 1311, 1314, 1439-1440 | `Neuronal_Network` | Python statements (assembly of the on_pre string) and arguments of `Synapses` | Neuronal and Full | none |
| SYN-AHILL | gated Hill function of rule A | ASD_fun_BD_cpp.py:929-971, 1450 | `async_hill_function`; `Neuronal_Network` | Python statements, a Cython snippet and a C++ snippet in strings | Neuronal and Full | ASYNC_RECEPTOR_SCHEME |
| SYN-RAA | rule A on AMPA | ASD_fun_BD_cpp.py:1452 | `Neuronal_Network` | a statement of a Brian2 code string (run_regularly) | Neuronal and Full | ASYNC_RECEPTOR_SCHEME |
| SYN-RAN | rule A on the NMDA reservoir | ASD_fun_BD_cpp.py:1453 | `Neuronal_Network` | a statement of a Brian2 code string (run_regularly) | Neuronal and Full | ASYNC_RECEPTOR_SCHEME |
| SYN-RASLOT | place of rule A within the step | ASD_fun_BD_cpp.py:1451, 1454 | `Neuronal_Network` | Python statements (arguments of `run_regularly`) | Neuronal and Full | ASYNC_RECEPTOR_SCHEME |
| SYN-ISYN | total synaptic current without the SIC | ASD_fun_BD_cpp.py:1334 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression) | Neuronal only | none |
| SYN-ISYNF | total synaptic current with the SIC | ASD_fun_BD_cpp.py:1323 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression) | Full only | SIC_SCHEME |
| SYN-IAMPA | AMPA current | ASD_fun_BD_cpp.py:1324, 1335 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression) | Neuronal and Full | none |
| SYN-INMDA | NMDA current with magnesium block | ASD_fun_BD_cpp.py:1325, 1336 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression) | Neuronal and Full | none |
| SYN-ISIC | slow inward current on the neuron | ASD_fun_BD_cpp.py:1326 | `Neuronal_Network` | a line of a Brian2 equations string (subexpression) | Full only | SIC_SCHEME |
| SYN-SICON | rule that turns the SIC on | ASD_fun_BD_cpp.py:1037-1044, 1318, 1332 | `Neuronal_Network` | Python statements | Neuronal and Full | SIC_SCHEME |
| SYN-GSICD | library value of the SIC conductance (doubtful) | ASD_fun_BD_cpp.py:1422-1423 | `Neuronal_Network` | Python statements | Full only | SIC_SCHEME |
| SYN-INT | numerical scheme of the synapse group | ASD_fun_BD_cpp.py:1438, 1441-1444 | `Neuronal_Network` | Python statements (arguments of `Synapses`) | Neuronal and Full | none |
| SYN-CONNP | random wiring inside the library | ASD_fun_BD_cpp.py:1466 | `Neuronal_Network` | Python statements | not called from the main path | none |
| SYN-BOUT | bouton placement inside the library | ASD_fun_BD_cpp.py:1468-1476 | `Neuronal_Network` | Python statements | not called from the main path | none |
| SYN-EDGE | link table neuron -> neuron | ASD_fun_BD_cpp.py:1478-1486 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| SYN-BPOS | bouton positions copied onto the synapses (doubtful) | ASD_fun_BD_cpp.py:1489-1491 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| SYN-XINI | initial resource | ASD_fun_BD_cpp.py:1498 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| SYN-PDEF | library values written to the per-synapse parameters (doubtful) | ASD_fun_BD_cpp.py:1504-1511 | `Neuronal_Network` | Python statements | Neuronal and Full | none |
| SYN-RINI | random initial synapse state | ASD_fun_BD_cpp.py:1515-1519 | `Neuronal_Network` | Python statements (Brian2 string expressions) | not called from the main path | none |

All files are `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`. Units: 60.

## Units

### NEU-VM -- membrane potential equation (CAdEx)

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1060
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1060:     dV/dt  = noise + (gl*(El-V) + gl*DeltaT*exp((V-VT)/DeltaT) + gA*(EA-V) + I_inj*bias_unit - I_syn)/Cm : volt (unless refractory)
```

- 6. As implemented: dV/dt = noise + [ gl (El - V) + gl DeltaT exp((V - VT)/DeltaT) + gA (EA - V) + I_inj bias_unit - I_syn ] / Cm. V [V]; noise [V/s]; gl, gA [S]; El, VT, DeltaT, EA [V]; I_inj [A]; bias_unit [1]; I_syn [A]; Cm [F]. noise is not divided by Cm here.
- 7. Stated in: `specs/SPEC.md` section 2, Block 1; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N1)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none for the terms; the content of I_syn depends on the mode (SYN-ISYN, SYN-ISYNF)
- 10. Existing label: none
- 11. Notes: The flag `(unless refractory)` on the same line is the separate unit NEU-HOLD. The line also carries three couplings by name: `+ I_inj*bias_unit` (draw in NEU-BIAS), `- I_syn` (synapses and SIC on the neuron), `+ gA*(EA-V)` (adaptation on V). They are terms of one line and were not split into units of their own. The leak + exponential + adaptation terms are written a second time in NEU-ICELL. gl, Cm, DeltaT, VT, I_inj are per-neuron variables; El, EA are namespace constants.

### NEU-HOLD -- refractory hold of V

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1060; fragment `(unless refractory)`
- 4. Form: a line of a Brian2 equations string (the flag at its end)
- 5. Code:

```
1060:     dV/dt  = noise + (gl*(El-V) + gl*DeltaT*exp((V-VT)/DeltaT) + gA*(EA-V) + I_inj*bias_unit - I_syn)/Cm : volt (unless refractory)
```

- 6. As implemented: dV/dt = 0 (V not written by the state updater) while the neuron is refractory, that is for t - t_lastspike < t_ref; with NEU-RESET, V = VR during that time. gA, the synapses and the noise draw continue.
- 7. Stated in: `specs/SPEC.md` section 2, Block 1; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N5)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: the flag is unconditional in this file; the launch scripts have the variable `REFRACTORY_CLAMP` (yes/no), which declares or checks this text but is not read by the Python code (see Switches)
- 10. Existing label: none
- 11. Notes: Fragment of line 1060: only `(unless refractory)`. Checked by running the function here: one neuron started at -30 mV spiked at step 0 and V equalled VR in 60 recorded steps (3 ms / 0.05 ms), then moved.

### NEU-REFR -- refractory period

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1384
- 4. Form: Python statements (argument of `NeuronGroup`)
- 5. Code:

```
1384:                     refractory=params_NN['t_ref'],
```

- 6. As implemented: not_refractory = [ timestep(t - lastspike) >= timestep(t_ref) ], t_ref = params_NN["t_ref"] = 3 ms (namespace value, line 694). A refractory neuron cannot spike.
- 7. Stated in: `specs/SPEC.md` section 2, Block 1; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N5)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: the value comes from `get_Neuronparam` and is not a sweep axis
- 10. Existing label: none
- 11. Notes: Brian2 adds `and not_refractory` to the threshold condition (seen in the generated code).

### NEU-GA -- adaptation conductance equation

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1061
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1061:     dgA/dt = (gbarA/(1 + exp((VA-V)/DeltaA)) - gA)/tauA                                     : siemens
```

- 6. As implemented: dgA/dt = [ gbarA / (1 + exp((VA - V)/DeltaA)) - gA ] / tauA. gA, gbarA [S]; VA, DeltaA [V]; tauA [s]. Not held during refractoriness.
- 7. Stated in: `specs/SPEC.md` section 2; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N2)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### NEU-NOISE -- membrane noise draw

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1065
- 4. Form: a line of a Brian2 equations string (subexpression, constant over dt)
- 5. Code:

```
1065:     noise = sigma*(2*gl_ref/Cm)**.5*randn()/sqrt(dt) : volt/second (constant over dt)
```

- 6. As implemented: noise_n = sigma sqrt(2 gl_ref / Cm) xi_n / sqrt(dt), xi_n ~ N(0,1), one independent draw per neuron per step, held over the step. sigma [V]; gl_ref [S] (namespace constant); Cm [F] (per neuron); noise [V/s].
- 7. Stated in: `specs/SPEC.md` section 2; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N3)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none; the generator stream is reseeded per run by the drivers (`install_run_seed`, SPEC Block 11; in HPC_single_run.py only when --seed_run is given)
- 10. Existing label: none in this file; the drivers record RNG_SCHEME (HPC_single_run.py:513)
- 11. Notes: Updated in slot `before_start`.

### NEU-ICELL -- intrinsic ionic current for the electrode model

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1070
- 4. Form: a line of a Brian2 equations string (subexpression)
- 5. Code:

```
1070:     I_cell = gl*(El-V) + gl*DeltaT*exp((V-VT)/DeltaT) + gA*(EA-V) : amp
```

- 6. As implemented: I_cell = gl (El - V) + gl DeltaT exp((V - VT)/DeltaT) + gA (EA - V) [A]
- 7. Stated in: `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 ("Not in the pipeline")
- 8. Reached: not called from the main path. Checked by: grep of `I_cell`: no occurrence in HPC_single_run.py or HPC_main_sweep.py; only reader is `Electrode_trace`, which they do not import
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Declared in both modes but evaluated only when read. Reader: `Electrode_trace` (line 2738). Repeats three terms of NEU-VM. The comment says it "excludes capacitive, I and I_syn"; the code also excludes the noise and the bias.

### NEU-BIAS -- frozen per-neuron bias draw

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1421
- 4. Form: Python statements (Brian2 string expression)
- 5. Code:

```
1421:     N.bias_unit = '(rand() - 0.5)'       # FROZEN unit pattern; standalone-runnable default
```

- 6. As implemented: bias_unit_i = U_i - 0.5, U_i ~ Uniform[0,1), once per neuron at build; the bias current is I_inj bias_unit_i [A] (term of NEU-VM).
- 7. Stated in: `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (initial conditions); `specs/SPEC.md` Block 11
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Executed, then overwritten by an identical statement in the drivers: HPC_single_run.py:1203 and HPC_main_sweep.py:1105. The values used are the drivers' draw; this draw still advances the generator. The parameter comment at line 711 still writes `N.I = (rand-0.5)*I_inj`, a variable that no longer exists.

### NEU-VSPAN -- span of the initial potential

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1367
- 4. Form: Python statements
- 5. Code:

```
1367:     params_NN['V0_span'] = params_NN['VT'] - params_NN['El']   # 7.2 mV at the GROUNDED op-point
```

- 6. As implemented: V0_span = VT_lib - El_lib [V], from the library values (-51.0 and -58.2 mV: 7.2 mV), not from the run's VT.
- 7. Stated in: `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (initial conditions); `specs/SPEC.md` Block 11
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The comment calls the result "a compile-time constant": a run that sets another VT through run_args keeps this span.

### NEU-VINIT -- initial membrane potential draw

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1399
- 4. Form: Python statements (Brian2 string expression)
- 5. Code:

```
1399:     N.V  = 'El + rand() * V0_span'   # uniform on [El, VT) = [-58.2, -51.0) mV at nominal
```

- 6. As implemented: V_i(0) = El + U_i V0_span, U_i ~ Uniform[0,1), per neuron, once at build.
- 7. Stated in: `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (initial conditions); `specs/SPEC.md` Block 11
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none (the argument `ics` does not act on V)
- 10. Existing label: none
- 11. Notes: Network-level draw: same in every run on one topology.

### NEU-GAINI -- initial adaptation conductance

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1400
- 4. Form: Python statements
- 5. Code:

```
1400:     N.gA = 0 * nS                    # adaptation deactivated (valid for the swept Δ_A > 0 regime)
```

- 6. As implemented: gA_i(0) = 0 nS
- 7. Stated in: `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (initial conditions)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### NEU-THR -- spike detection threshold

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1383; fragment `threshold='V > VD'`
- 4. Form: a statement of a Brian2 code string (threshold)
- 5. Code:

```
1383:                     threshold='V > VD', reset='V = VR; gA += delta_gA',
```

- 6. As implemented: spike if V > VD (and not refractory, NEU-REFR); VD = -40 mV (namespace constant).
- 7. Stated in: `specs/SPEC.md` section 2; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N4)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Fragment of line 1383. Evaluated after the state update and after rule A in the step.

### NEU-RESET -- reset of V

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1383; fragment `reset='V = VR; ...'`
- 4. Form: a statement of a Brian2 code string (reset)
- 5. Code:

```
1383:                     threshold='V > VD', reset='V = VR; gA += delta_gA',
```

- 6. As implemented: at a spike: V <- VR
- 7. Stated in: `specs/SPEC.md` section 2; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N4)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Fragment of line 1383. Executed in slot `resets`, after the presynaptic-spike code of the same step.

### NEU-GAINC -- spike-triggered adaptation increment

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1383; fragment `reset='...; gA += delta_gA'`
- 4. Form: a statement of a Brian2 code string (reset)
- 5. Code:

```
1383:                     threshold='V > VD', reset='V = VR; gA += delta_gA',
```

- 6. As implemented: at a spike: gA <- gA + delta_gA [S]
- 7. Stated in: `specs/SPEC.md` section 2; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N4)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Fragment of line 1383; second statement of the reset string.

### NEU-INT -- numerical scheme of the neuron group

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1382, 1385
- 4. Form: Python statements (arguments of `NeuronGroup`)
- 5. Code:

```
1382:     N = NeuronGroup(Nn, model=eqs_NN, name='Neuron', namespace=params_NN,
1385:                     method='exponential_euler', dtype=float64)
```

- 6. As implemented: method exponential_euler, state in float64. For each variable y with dy/dt = A y + B, y(t+dt) = -B/A + (y + B/A) exp(A dt), A and B frozen at the values at t.
- 7. Stated in: `docs/project/ANN_model_dossier/02_neuron_model.md` section 5
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Read from the generated code (Brian2 2.10.1): for V, A = -[gl + gA + g_ampa r_ampa_tot + (g_nmda r_nmda_tot (+ g_sic r_sic_tot)) / (1 + exp(-0.062 V/mV)/3.57)] / Cm; the exponential spike term is in B, so its V and the V of the Mg block are frozen at the start of the step. V and gA are updated from the same old values. dt is not chosen here: `defaultclock.dt = 0.05 ms` in HPC_single_run.py:1072 and HPC_main_sweep.py:985.

### NEU-POS -- neuron positions

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1431-1433
- 4. Form: Python statements
- 5. Code:

```
1431:     Coordinates = get2D_rnd_coordinates(N.N,params_NN['c_min'],params_NN['c_max'],seed_neu)
1432:     N.x = Coordinates[:,0]*um
1433:     N.y = Coordinates[:,1]*um
```

- 6. As implemented: x_i, y_i ~ Uniform(c_min, c_max) in um, independent, from `get2D_rnd_coordinates(Nn, c_min, c_max, seed_neu)`; c_min = 0, c_max = 1100 (library).
- 7. Stated in: not found for this statement (`docs/project/ANN_model_dossier/01_network_architecture.md` describes the topology pass)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: argument `seed_neu` (default None)
- 10. Existing label: none
- 11. Notes: Executed, then overwritten by the drivers with the topology's positions (HPC_single_run.py:1208-1209, HPC_main_sweep.py:1106-1107), so it does not reach a result there. The comment says "Position neurons on a grid"; the code draws uniform random positions. The formula of the draw is in another range (line 2933).

### NEU-PDEF -- library values written to the per-neuron parameters (doubtful)

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1407-1420
- 4. Form: Python statements
- 5. Code:

```
1407:     N.sigma    = params_NN['sigma']
1408:     N.Cm       = params_NN['Cm']
... (14 lines in all)
1420:     N.I_inj     = params_NN['I_inj']     # default per-neuron bias SCALE (shadowed by run_args)
```

- 6. As implemented: p_i = p_lib for every neuron i, p in {sigma, Cm, gl, gbarA, delta_gA, tauA, DeltaT, VT, VA, DeltaA, VR, g_ampa, g_nmda, I_inj}: homogeneous parameters.
- 7. Stated in: `docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md` section 4 and 02 section 2
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Grouped: one rule (copy the default). All 14 are overwritten per run by the drivers' run_args, so these values do not reach a result on the main path. VA, VR and I_inj defaults (-45 mV, -55 mV, 15 pA) differ from the registry nominal (-48, -58.2, 4.0).

### SYN-XS -- available glutamate resource

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1138, 1203
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1138:             dx_S/dt = Omega_d * (1 - x_S) -  r_Ar: 1 (clock-driven)
1203:             dx_S/dt = Omega_d *(1 - x_S) -  r_Ar: 1 (clock-driven)
```

- 6. As implemented: dx_S/dt = Omega_d (1 - x_S) - r_Ar. x_S [1]; Omega_d, r_Ar [1/s].
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S1)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation. The comment at lines 1127-1132 says the per-step decrement by x0*Binomial is exact; with `exponential_euler` the generated update removes x0 k (1 - exp(-Omega_d dt))/(Omega_d dt) (factor 0.99995 at Omega_d = 2 /s, dt = 0.05 ms). This is the coupling asynchronous release -> resource.

### SYN-USR -- decay of the synchronous release probability

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1141, 1206
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1141:             dusr/dt = -Omega_f_sr * usr : 1 (clock-driven)
1206:             dusr/dt = -Omega_f_sr * usr : 1 (clock-driven)
```

- 6. As implemented: dusr/dt = -Omega_f_sr usr. usr [1]; Omega_f_sr [1/s].
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S1)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation.

### SYN-RAR -- asynchronous release rate of resource

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1145, 1210
- 4. Form: a line of a Brian2 equations string (subexpression)
- 5. Code:

```
1145:             r_Ar = x0*nar : Hz
1210:             r_Ar = x0*nar : Hz
```

- 6. As implemented: r_Ar = x0 nar [1/s]
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S3)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation.

### SYN-NAR -- asynchronous quanta draw

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1146, 1211
- 4. Form: a line of a Brian2 equations string (subexpression, constant over dt)
- 5. Code:

```
1146:             nar = Binomial_fun(int(floor(x_S/x0)),uar*dt)/dt :Hz (constant over dt)
1211:             nar = Binomial_fun(int(floor(x_S/x0)),uar*dt)/dt :Hz (constant over dt)
```

- 6. As implemented: nar = k/dt [1/s], k ~ Binomial( floor(x_S/x0), uar dt ), one draw per synapse per step, held over the step.
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S3); `specs/SPEC.md` Blocks 26, 27
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation. The sampler `Binomial_fun` is an argument, defined twice in the drivers (HPC_single_run.py:1109-1180, HPC_main_sweep.py:1013-1083), outside this scope. Evaluated in slot `before_start` from x_S and uar at the start of the step.

### SYN-UAR -- decay of the asynchronous release rate

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1147, 1212
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1147:             duar/dt = -uar*Omega_f_ar :Hz (clock-driven)
1212:             duar/dt = -uar*Omega_f_ar :Hz (clock-driven)
```

- 6. As implemented: duar/dt = -uar Omega_f_ar. uar, Omega_f_ar [1/s].
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S1)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation.

### SYN-GAMMA -- activated fraction of presynaptic receptors

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1199
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1199:             dGamma_S/dt = O_G * G_A_syn * (1 - Gamma_S) - Omega_G * Gamma_S : 1 (clock-driven)
```

- 6. As implemented: dGamma_S/dt = O_G G_A_syn (1 - Gamma_S) - Omega_G Gamma_S. Gamma_S [1]; O_G [1/(mole s)]; G_A_syn [mole, read as a concentration]; Omega_G [1/s].
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 4 (S12)
- 8. Reached: Full only. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: present when `Simulated_network` is not "Neuronal"
- 10. Existing label: none
- 11. Notes: Coupling astrocyte -> synapse: G_A_syn (declared line 1216) is written by the summed variable of `Astro_to_Syn` (line 2436 on, another scope).

### SYN-U0N -- release increment without astrocytes

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1179
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1179:             U_0 =  U_0_sr
```

- 6. As implemented: U_0 = U_0_sr (local to the spike code) [1]
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S2)
- 8. Reached: Neuronal only. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network == "Neuronal"`
- 10. Existing label: none
- 11. Notes: alpha_syn, O_G and Omega_G are declared (and set by run_args) in this mode but read by nothing.

### SYN-U0A -- release increment modulated by the astrocyte

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1247
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1247:             U_0 =  (1 - Gamma_S) * U_0_sr + alpha_syn * Gamma_S
```

- 6. As implemented: U_0 = (1 - Gamma_S) U_0_sr + alpha_syn Gamma_S [1]
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S2) and section 4
- 8. Reached: Full only. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network` not "Neuronal"
- 10. Existing label: none
- 11. Notes: Coupling astrocyte -> release. Equals SYN-U0N at Gamma_S = 0.

### SYN-FACIL -- facilitation at a presynaptic spike

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1180, 1249
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1180:             usr += U_0 * (1 - usr)
1249:             usr += U_0 * (1 - usr)
```

- 6. As implemented: usr <- usr + U_0 (1 - usr)
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S2)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation.

### SYN-REL -- synchronous release

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1181, 1250
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1181:             r_Sr = usr * x_S # synchronously released synaptic neurotransmitter resources
1250:             r_Sr = usr * x_S # synchronously released synaptic neurotransmitter resources
```

- 6. As implemented: r_Sr = usr x_S [1], with usr after SYN-FACIL and x_S before SYN-DEPL
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S2)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation. Deterministic: no draw.

### SYN-DEPL -- depletion by synchronous release

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1182, 1251
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1182:             x_S -= r_Sr     
1251:             x_S -= r_Sr     
```

- 6. As implemented: x_S <- x_S - r_Sr
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S2)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation.

### SYN-UARK -- increment of the asynchronous rate at a spike

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1183, 1252
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1183:             uar += U_0_ar*(Umax-uar)
1252:             uar += U_0_ar*(Umax-uar)
```

- 6. As implemented: uar <- uar + U_0_ar (Umax - uar). U_0_ar [1]; Umax [1/s].
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S2)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Simulated_network`: Neuronal takes the first copy, any other value the second; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per mode; the two copies are the same equation.

### SYN-YS -- fast cleft glutamate: clearance and asynchronous source

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1269
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1269:                          dY_S/dt = -Omega_c * Y_S + rho * Y_T * r_Ar       : mole (clock-driven)
```

- 6. As implemented: dY_S/dt = -Omega_c Y_S + rho Y_T r_Ar. Y_S, Y_T [mole in the code, read as concentration]; Omega_c [1/s] = 500 /s; rho [1].
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 2 (S4); `specs/SPEC.md` Block 26 (H1)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Decay_type` is accepted and read by nothing (see Switches)
- 10. Existing label: none
- 11. Notes: The generated update adds rho Y_T x0 k (1 - exp(-Omega_c dt))/(Omega_c dt) in the release step (factor 0.98760). Asynchronous release source and clearance are one line.

### SYN-YA -- slow spillover glutamate: clearance and asynchronous source

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1270
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1270:                          dY_A/dt = -Omega_Aclear * Y_A + rho * Y_T * r_Ar  : mole (clock-driven)
```

- 6. As implemented: dY_A/dt = -Omega_Aclear Y_A + rho Y_T r_Ar. Omega_Aclear [1/s] = 33.3 /s.
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 2 (S5)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `Decay_type` is accepted and read by nothing (see Switches)
- 10. Existing label: none
- 11. Notes: Integrated in both modes; read only in Full mode, by the astrocyte median (`astro_median_function`, another scope). Factor on the asynchronous source 0.99917.

### SYN-YSK -- synchronous release into the fast cleft pool

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1273
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1273:             Y_S += rho * Y_T * r_Sr
```

- 6. As implemented: Y_S <- Y_S + rho Y_T r_Sr
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 2 (S4)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### SYN-YAK -- synchronous release into the spillover pool

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1274
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1274:             Y_A += rho * Y_T * r_Sr
```

- 6. As implemented: Y_A <- Y_A + rho Y_T r_Sr
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 2 (S5)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Read only in Full mode (coupling synapse -> astrocyte).

### SYN-HILL -- Hill activation subexpressions (diagnostic)

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1284-1285
- 4. Form: a line of a Brian2 equations string (subexpressions)
- 5. Code:

```
1284:                             H_ampa = (Y_S/EC50_ampa)**n_ampa / (1 + (Y_S/EC50_ampa)**n_ampa) : 1
1285:                             H_nmda = (Y_S/EC50_nmda)**n_nmda / (1 + (Y_S/EC50_nmda)**n_nmda) : 1
```

- 6. As implemented: H_R = (Y_S/EC50_R)^n_R / (1 + (Y_S/EC50_R)^n_R), R in {ampa, nmda} [1]
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S6)
- 8. Reached: not called from the main path. Checked by: grep of `H_ampa` and `H_nmda` in the drivers and this file: only the definition and comments
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Grouped: the same function for the two receptors. Declared in both modes, read by no equation or event. Same formula in SYN-KAMPA, SYN-KNMDA and SYN-AHILL. The comment at 1306-1310 says they evaluate to 0 inside on_pre in Brian2 2.10.1; not tested here.

### SYN-AMPA -- AMPA open fraction decay

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1288
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1288:                             dr_ampa/dt = -r_ampa/tau_decay_ampa : 1 (clock-driven)
```

- 6. As implemented: dr_ampa/dt = -r_ampa / tau_decay_ampa; tau_decay_ampa = 5 ms (namespace)
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S7)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### SYN-NMDAX -- NMDA reservoir decay

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1292
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1292:                             dx_r_nmda/dt = -x_r_nmda/tau_decay_nmda                : 1 (clock-driven)
```

- 6. As implemented: dx_r_nmda/dt = -x_r_nmda / tau_decay_nmda; tau_decay_nmda = 100 ms (namespace)
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S7)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### SYN-NMDAR -- NMDA open fraction

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1293
- 4. Form: a line of a Brian2 equations string
- 5. Code:

```
1293:                             dr_nmda/dt   = (x_r_nmda - r_nmda)/tau_rise_nmda       : 1 (clock-driven)
```

- 6. As implemented: dr_nmda/dt = (x_r_nmda - r_nmda) / tau_rise_nmda; tau_rise_nmda = 2 ms (namespace)
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S7)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: In the generated step x_r_nmda is frozen at its value at t.

### SYN-SUMA -- sum of AMPA open fractions on the neuron

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1295
- 4. Form: a line of a Brian2 equations string (summed variable)
- 5. Code:

```
1295:                             r_ampa_tot_post = r_ampa : 1 (summed)
```

- 6. As implemented: r_ampa_tot_i = sum over synapses s with post(s) = i of r_ampa_s [1]
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S9)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Coupling synapses -> neuron. Updated in slot `groups` at order -1, before both state updates: the sum in step n uses r_ampa left by step n-1.

### SYN-SUMN -- sum of NMDA open fractions on the neuron

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1296
- 4. Form: a line of a Brian2 equations string (summed variable)
- 5. Code:

```
1296:                             r_nmda_tot_post = r_nmda : 1 (summed)
```

- 6. As implemented: r_nmda_tot_i = sum over synapses s with post(s) = i of r_nmda_s [1]
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S9)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Coupling synapses -> neuron. Same timing as SYN-SUMA.

### SYN-KAMPA -- AMPA increment at a presynaptic spike

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1312
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1312:            r_ampa   += ((Y_S/EC50_ampa)**n_ampa/(1+(Y_S/EC50_ampa)**n_ampa)) * (1 - r_ampa)
```

- 6. As implemented: r_ampa <- r_ampa + H (1 - r_ampa), H = (Y_S/EC50_ampa)^n_ampa / (1 + (Y_S/EC50_ampa)^n_ampa), Y_S after SYN-YSK
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S8)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Coupling cleft -> receptor. The Hill term is written out; see Duplicates.

### SYN-KNMDA -- NMDA reservoir increment at a presynaptic spike

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1313
- 4. Form: a statement of a Brian2 code string (on_pre)
- 5. Code:

```
1313:            x_r_nmda += ((Y_S/EC50_nmda)**n_nmda/(1+(Y_S/EC50_nmda)**n_nmda)) * (1 - x_r_nmda)
```

- 6. As implemented: x_r_nmda <- x_r_nmda + H (1 - x_r_nmda), H = (Y_S/EC50_nmda)^n_nmda / (1 + (Y_S/EC50_nmda)^n_nmda), Y_S after SYN-YSK
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S8)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Coupling cleft -> receptor. See Duplicates.

### SYN-PREORD -- order and timing of the presynaptic-spike code

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1177-1178, 1184-1185, 1245-1246, 1254-1255, 1272, 1275, 1311, 1314, 1439-1440
- 4. Form: Python statements (assembly of the on_pre string) and arguments of `Synapses`
- 5. Code:

```
1177:         pre = '''
1178:         
1184:             '''
1185:         post = None
1245:         pre = '''
1246:         
1254:         '''
1255:         post = None
1272:     pre += '''
1275:             '''
1311:     pre += '''
1314:            '''
1439:                  on_pre=pre,
1440:                  on_post=post,
```

- 6. As implemented: on_pre = [U_0; usr; r_Sr; x_S; uar] then [Y_S; Y_A] then [r_ampa; x_r_nmda], in this order, at each spike of the presynaptic neuron, in the step of the spike (no delay argument); on_post = None.
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 1 (S2) and section 8; `specs/SPEC.md` Block 26
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Order of operations: receptor increments read Y_S after the release. No `delay` is given to `Synapses`; the parameter `D` (13.7 ms, "Synaptic delay", line 870) is read by nothing.

### SYN-AHILL -- gated Hill function of rule A

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `async_hill_function`; `Neuronal_Network`, lines 929-971, 1450
- 4. Form: Python statements, a Cython snippet and a C++ snippet in strings
- 5. Code:

```
929: def async_hill_function():
930:     """
... (44 lines in all)
948:         released = nq > 0.5
949:         out = np.zeros(nq.shape, dtype=np.float64)
950:         power = yr[released] ** n[released]
951:         out[released] = power / (1.0 + power)
958:     cdef double power
959:     if not (nq > 0.5):
960:         return 0.0
961:     power = yr ** n
962:     return power / (1.0 + power)
966:     if (!(nq > 0.5)) return 0.0;
967:     const double power = pow(yr, n);
968:     return power / (1.0 + power);
971:     return gate
1450:     S.namespace['async_hill'] = async_hill_function()
```

- 6. As implemented: async_hill(nq, yr, n) = 0 if not (nq > 0.5); yr^n / (1 + yr^n) otherwise. nq, yr, n [1].
- 7. Stated in: `specs/SPEC.md` Block 26
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: the implementation is chosen by the Brian2 target: C++ on the main path (cpp_standalone), Python or Cython on the runtime device
- 10. Existing label: ASYNC_RECEPTOR_SCHEME
- 11. Notes: Grouped: three implementations of one function that must agree, and the line that puts it into the namespace.

### SYN-RAA -- rule A on AMPA

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1452
- 4. Form: a statement of a Brian2 code string (run_regularly)
- 5. Code:

```
1452:         r_ampa   += async_hill(nar*dt, Y_S/EC50_ampa, n_ampa) * (1 - r_ampa)
```

- 6. As implemented: every step: r_ampa <- r_ampa + async_hill(nar dt, Y_S/EC50_ampa, n_ampa) (1 - r_ampa)
- 7. Stated in: `specs/SPEC.md` Block 26 (H2)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none: no switch in this file
- 10. Existing label: ASYNC_RECEPTOR_SCHEME
- 11. Notes: Coupling asynchronous release -> receptor. nar dt is the number of quanta; the increment does not depend on it beyond >= 1, except through Y_S.

### SYN-RAN -- rule A on the NMDA reservoir

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1453
- 4. Form: a statement of a Brian2 code string (run_regularly)
- 5. Code:

```
1453:         x_r_nmda += async_hill(nar*dt, Y_S/EC50_nmda, n_nmda) * (1 - x_r_nmda)
```

- 6. As implemented: every step: x_r_nmda <- x_r_nmda + async_hill(nar dt, Y_S/EC50_nmda, n_nmda) (1 - x_r_nmda)
- 7. Stated in: `specs/SPEC.md` Block 26 (H3)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none: no switch in this file
- 10. Existing label: ASYNC_RECEPTOR_SCHEME
- 11. Notes: Coupling asynchronous release -> receptor.

### SYN-RASLOT -- place of rule A within the step

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1451, 1454
- 4. Form: Python statements (arguments of `run_regularly`)
- 5. Code:

```
1451:     S.run_regularly('''
1454:         ''', when='after_groups', name='Synapse_async_receptors')
```

- 6. As implemented: slot after_groups, default clock (every step): after the state update of the synapses, before the threshold test and the presynaptic-spike code.
- 7. Stated in: `specs/SPEC.md` Block 26
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: ASYNC_RECEPTOR_SCHEME
- 11. Notes: Order seen by running the function: subexpressions (noise, nar), summed variables, state updates, rule A, threshold, on_pre, reset.

### SYN-ISYN -- total synaptic current without the SIC

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1334
- 4. Form: a line of a Brian2 equations string (subexpression)
- 5. Code:

```
1334:                             I_syn =  I_ampa + I_nmda: amp
```

- 6. As implemented: I_syn = I_ampa + I_nmda [A], inward negative
- 7. Stated in: `specs/SPEC.md` section 2; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N6)
- 8. Reached: Neuronal only. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `sic` false (default when `Simulated_network` is not "Full")
- 10. Existing label: none
- 11. Notes: Coupling synapses -> membrane (enters NEU-VM as - I_syn). Full mode with sic=False also takes this form (sic_demo.py only).

### SYN-ISYNF -- total synaptic current with the SIC

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1323
- 4. Form: a line of a Brian2 equations string (subexpression)
- 5. Code:

```
1323:                         I_syn =  I_ampa + I_nmda + I_sic : amp
```

- 6. As implemented: I_syn = I_ampa + I_nmda + I_sic [A], inward negative
- 7. Stated in: `specs/SPEC.md` section 2 and Block 12; `docs/project/ANN_model_dossier/02_neuron_model.md` section 1 (N6)
- 8. Reached: Full only. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `sic` true (default in Full mode)
- 10. Existing label: SIC_SCHEME
- 11. Notes: Coupling synapses and astrocytes -> membrane.

### SYN-IAMPA -- AMPA current

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1324, 1335
- 4. Form: a line of a Brian2 equations string (subexpression)
- 5. Code:

```
1324:                         I_ampa = g_ampa*(V-E_ampa)*(r_ampa_tot) : amp
1335:                             I_ampa = g_ampa*(V-E_ampa)*(r_ampa_tot) : amp
```

- 6. As implemented: I_ampa = g_ampa (V - E_ampa) r_ampa_tot [A]; g_ampa [S]; E_ampa = 0 mV
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S10)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `sic` selects which copy is used; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per value of `sic`.

### SYN-INMDA -- NMDA current with magnesium block

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1325, 1336
- 4. Form: a line of a Brian2 equations string (subexpression)
- 5. Code:

```
1325:                         I_nmda = g_nmda*(V-E_nmda)*(r_nmda_tot)/(1+exp(-0.062*V/mV)/3.57) : amp
1336:                             I_nmda = g_nmda*(V-E_nmda)*(r_nmda_tot)/(1+exp(-0.062*V/mV)/3.57) : amp
```

- 6. As implemented: I_nmda = g_nmda (V - E_nmda) r_nmda_tot / (1 + exp(-0.062 V/mV)/3.57) [A]; g_nmda [S]; E_nmda = 0 mV
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 3 (S11)
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `sic` selects which copy is used; the equation is the same
- 10. Existing label: none
- 11. Notes: Written twice, once per value of `sic`. The Mg block (constants 0.062 and 3.57 in the string) is part of the line and occurs a third time in SYN-ISIC.

### SYN-ISIC -- slow inward current on the neuron

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1326
- 4. Form: a line of a Brian2 equations string (subexpression)
- 5. Code:

```
1326:                         I_sic = g_sic*(V-E_nmda)*(r_sic_tot)/(1+exp(-0.062*V/mV)/3.57) : amp
```

- 6. As implemented: I_sic = g_sic (V - E_nmda) r_sic_tot / (1 + exp(-0.062 V/mV)/3.57) [A]; g_sic [S] per pair; r_sic_tot [1]
- 7. Stated in: `specs/SPEC.md` Block 12; `docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md` section 4 (A12)
- 8. Reached: Full only. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `sic` true
- 10. Existing label: SIC_SCHEME
- 11. Notes: Coupling astrocyte -> neuron. r_sic_tot (line 1329) is written by the summed variable of `Astro_to_Neuron_SIC` (another scope). An AREA of the SIC may suit it better.

### SYN-SICON -- rule that turns the SIC on

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1037-1044, 1318, 1332
- 4. Form: Python statements
- 5. Code:

```
1037:     if sic is None:
1038:         sic = (Simulated_network == 'Full')
... (10 lines in all)
1332:     else:
```

- 6. As implemented: sic = None -> (Simulated_network == "Full"); sic must be None, True or False; sic = True with any other network raises ValueError. The result selects SYN-ISYNF + SYN-ISIC or SYN-ISYN.
- 7. Stated in: `specs/SPEC.md` Block 12
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: argument `sic`, default None
- 10. Existing label: SIC_SCHEME
- 11. Notes: A selection rule, also listed under Switches. HPC_main_sweep.py never passes `sic`; HPC_single_run.py passes its own argument, None from main().

### SYN-GSICD -- library value of the SIC conductance (doubtful)

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1422-1423
- 4. Form: Python statements
- 5. Code:

```
1422:     if sic:
1423:         N.g_sic = get_SICparam()['g_sic']  # SPEC Block 12: default; registry axis 37 via run_args
```

- 6. As implemented: g_sic_i = get_SICparam()["g_sic"] = 40.6 nS for every neuron
- 7. Stated in: `specs/SPEC.md` Block 12
- 8. Reached: Full only. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `sic` true
- 10. Existing label: SIC_SCHEME
- 11. Notes: Overwritten per run by run_args (registry axis 37).

### SYN-INT -- numerical scheme of the synapse group

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1438, 1441-1444
- 4. Form: Python statements (arguments of `Synapses`)
- 5. Code:

```
1438:     S = Synapses(N, N, model=eqs_Syn,
1441:                  name='Synapse',
1442:                  namespace={**params_Syn, 'Binomial_fun': Binomial_fun},
1443:                  method='exponential_euler', dtype=float32,
1444:                  )
```

- 6. As implemented: method exponential_euler, all differential equations clock-driven, state in float32. y(t+dt) = -B/A + (y + B/A) exp(A dt), A and B frozen at t.
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 8
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: No clipping of any variable. Every right-hand side uses the values at t (updates are written at the end). x_S divides by Omega_d, Gamma_S by O_G G_A_syn + Omega_G: with Omega_d = 0 (Brian2's initial value, the library writes none) x_S became NaN on the numpy target here; run_args sets it on the main path. Time step: see NEU-INT.

### SYN-CONNP -- random wiring inside the library

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1466
- 4. Form: Python statements
- 5. Code:

```
1466:         S.connect(p=params_Syn['conn_prob'], condition='i != j')
```

- 6. As implemented: for each ordered pair (i, j), i != j: a synapse exists with probability conn_prob, independently.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md` section 3 (the rule, in the topology pass)
- 8. Reached: not called from the main path. Checked by: both drivers pass `connections=[S_i, S_j]`, a list (HPC_single_run.py:1198, HPC_main_sweep.py:1101)
- 9. Conditions: `connections is True`
- 10. Existing label: none
- 11. Notes: Same rule as the flat branch of `build_topology` in HPC_single_run.py.

### SYN-BOUT -- bouton placement inside the library

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1468-1476
- 4. Form: Python statements
- 5. Code:

```
1468:         Syn_coordinates = get_synapse_coordinates(
1469:             S, N,
... (9 lines in all)
1476:         S.y_syn = Syn_coordinates[:, 1] * um
```

- 6. As implemented: positions from `get_synapse_coordinates(S, N, Syn_prob, Radius_val, seed_syn)`: on the line from the postsynaptic to the presynaptic soma at a sampled distance; the formula is in another range (line 4340).
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md` section 4 (T1)
- 8. Reached: not called from the main path. Checked by: same as SYN-CONNP
- 9. Conditions: `connections is True`
- 10. Existing label: none
- 11. Notes: The placement is computed again, with a retry limit, in `build_topology` (per the dossier; not read here).

### SYN-EDGE -- link table neuron -> neuron

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1478-1486
- 4. Form: Python statements
- 5. Code:

```
1478:     elif isinstance(connections, list):
1479:         Source, Target = connections[0], connections[1]
... (9 lines in all)
1486:             S.connect(i=Source, j=Target)
```

- 6. As implemented: for each k: a synapse from neuron S_i[k] to neuron S_j[k]; none when the list is empty.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md` section 3
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `connections` is a list; other values (None) create no synapse and raise no error
- 10. Existing label: none
- 11. Notes: Coupling: decides which neuron acts on which. The comment at 1480-1484 says an empty list leaves an isolated-neuron network that runs; here, with Brian2 2.10.1 on the numpy runtime target, running such a network raised TypeError "does not do anything, since it has not created synapses with 'connect'". With the cpp_standalone device, the one the drivers use, the same network passed code generation without an error (not compiled or run).

### SYN-BPOS -- bouton positions copied onto the synapses (doubtful)

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1489-1491
- 4. Form: Python statements
- 5. Code:

```
1489:             if syn_positions is not None:
1490:                 S.x_syn = np.asarray(syn_positions[:, 0]) * um
1491:                 S.y_syn = np.asarray(syn_positions[:, 1]) * um
```

- 6. As implemented: x_syn_k = syn_positions[k,0] um, y_syn_k = syn_positions[k,1] um
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md` section 4
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `syn_positions` not None (default None)
- 10. Existing label: none
- 11. Notes: No equation in this scope reads x_syn, y_syn; on the list branch the astrocyte links come from the topology lists.

### SYN-XINI -- initial resource

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1498
- 4. Form: Python statements
- 5. Code:

```
1498:         S.x_S = 1.0
```

- 6. As implemented: x_S(0) = 1
- 7. Stated in: not found
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `len(S) > 0`
- 10. Existing label: none
- 11. Notes: All other synapse states (usr, uar, Y_S, Y_A, r_ampa, x_r_nmda, r_nmda, Gamma_S) are not written and start at Brian2's 0.

### SYN-PDEF -- library values written to the per-synapse parameters (doubtful)

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1504-1511
- 4. Form: Python statements
- 5. Code:

```
1504:         S.EC50_ampa = params_Syn['EC50_ampa']
1505:         S.EC50_nmda = params_Syn['EC50_nmda']
1506:         S.n_ampa    = params_Syn['n_ampa']
1507:         S.n_nmda    = params_Syn['n_nmda']
1508:         S.x0        = params_Syn['x0']
1509:         S.Y_T       = params_Syn['Y_T']
1510:         S.O_G       = params_Syn['O_G']
1511:         S.Omega_G   = params_Syn['Omega_G']
```

- 6. As implemented: p_s = p_lib for every synapse, p in {EC50_ampa, EC50_nmda, n_ampa, n_nmda, x0, Y_T, O_G, Omega_G}.
- 7. Stated in: `docs/project/ANN_model_dossier/03_synapse_model.md` section 5
- 8. Reached: Neuronal and Full. Checked by: call chain C1 (see "How reach was checked")
- 9. Conditions: `len(S) > 0`
- 10. Existing label: none
- 11. Notes: Grouped: one rule. n_ampa, n_nmda and Y_T are NOT in run_args, so these library values reach every result; the other five are overwritten per run. Omega_d, Omega_f_sr, Omega_f_ar, U_0_sr, U_0_ar, Umax, alpha_syn get no library value (0 until run_args).

### SYN-RINI -- random initial synapse state

- 3. Place: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `Neuronal_Network`, lines 1515-1519
- 4. Form: Python statements (Brian2 string expressions)
- 5. Code:

```
1515:         if ics == 'rand':
1516:             S.usr = 'rand()'                                          # was: S.u_S
1517:             S.x_S = 'rand()'
1518:             S.Y_S = '1.2 * rho * Y_T * rand()'                        # was: rho_c (typo)
1519:             S.Y_A = '1.2 * rho * Y_T * rand()'                        # slow spillover cleft var
```

- 6. As implemented: usr(0), x_S(0) ~ U[0,1); Y_S(0), Y_A(0) ~ 1.2 rho Y_T U[0,1), independent draws
- 7. Stated in: not found
- 8. Reached: not called from the main path. Checked by: both drivers pass `ics=False` (HPC_single_run.py:1191, HPC_main_sweep.py:1092)
- 9. Conditions: `ics == "rand"`; default False
- 10. Existing label: none
- 11. Notes: Grouped: one branch. Overwrites SYN-XINI when active.

## Parameter tables (no unit)

- `get_Neuronparam`, lines 680-725: neuron constants and defaults. Read as namespace constants by the equations: El, EA, VD, t_ref, gl_ref, E_ampa, E_nmda (they reach every result). c_min, c_max feed NEU-POS. The per-neuron ones are copied by NEU-PDEF. `area` is read by nothing (the comment says so).
- `get_Synparam`, lines 734-824 and 860-874: synapse constants and defaults. Read as namespace constants by the equations: Omega_c, Omega_Aclear, rho, tau_decay_ampa, tau_rise_nmda, tau_decay_nmda. Copied by SYN-PDEF: EC50_ampa, EC50_nmda, n_ampa, n_nmda, x0, Y_T, O_G, Omega_G. conn_prob feeds SYN-CONNP; Conn_syn_astro_cutoff and sigma_A are read by `Synapse_to_astro` (mode "distance"); slope and intercept by `Distance_based_connections` (line 360).
- Entries that no equation in this scope reads: E_Iper, G_sic, tau_sic_r, tau_sic, tau_ampa, taus_nmda, taux_nmda and their _std, alpha_nmda, tau_d, U, STF, tau_f, w, tau_rise_ampa, p0_conn, d0_conn, beta_conn, and the plasticity block Cpre, Cpost, Theta_d, Theta_p, gamma_d, gamma_p, W_0, tau_w, D, beta, b. The dossier (03, section 5) says the same of most of them.
- Values written as arithmetic, taken as values and not as formulas: E_Iper = 80/100, Omega_G = 0.5/(60 s), slope = 1/500.
- `ASYNC_RECEPTOR_SCHEME = 'ruleA-v1-2026-12-22'`, line 926: a label written into the records; it computes nothing. It labels SYN-AHILL, SYN-RAA, SYN-RAN, SYN-RASLOT.

## Switches

| Switch | Default | Values | Units touched |
|---|---|---|---|
| `Simulated_network` (argument; `--mode` in the drivers) | 'Neuronal' in the function, 'Full' in both drivers | 'Neuronal': SYN-U0N, no Gamma_S; any other value (no check; 'Astrocytic' is documented): SYN-GAMMA, SYN-U0A; exactly 'Full' also turns the SIC on by default | SYN-U0N, SYN-U0A, SYN-GAMMA, SYN-SICON; the copies used of SYN-XS, SYN-USR, SYN-RAR, SYN-NAR, SYN-UAR, SYN-FACIL, SYN-REL, SYN-DEPL, SYN-UARK |
| `sic` (argument) | None | None: on in Full, off otherwise; True: on (Full only, else ValueError); False: off | SYN-SICON, SYN-ISYN, SYN-ISYNF, SYN-ISIC, SYN-GSICD; the copies used of SYN-IAMPA, SYN-INMDA |
| `connections` (argument) | None | None: no synapse; True: SYN-CONNP + SYN-BOUT; list: SYN-EDGE (+ SYN-BPOS) | those |
| `syn_positions` (argument) | None | array: SYN-BPOS applied; None: positions stay 0 | SYN-BPOS |
| `ics` (argument) | False | 'rand': SYN-RINI; anything else: SYN-XINI alone | SYN-XINI, SYN-RINI |
| `conn_prob_` (argument) | None | written over `conn_prob`; None is written too (no fallback to 0.107) | SYN-CONNP |
| `Binomial_fun` (argument) | None -> ValueError | the caller chooses the sampler of the asynchronous draw | SYN-NAR |
| `seed_neu`, `seed_syn` (arguments) | None | seeds of the Python draws | NEU-POS, SYN-BOUT |
| `Decay_type` (argument) | 'Double_exp' | accepted, read by nothing: no effect (the docstring still describes it as "Extracellular glutamate decay kinetics") | none |
| `synapse_type` (argument) | 'neutral' in Neuronal_Network, 'depressing' in get_Synparam; the drivers pass 'facilitating' | three values accepted, their branches (829-851) add nothing, any other raises ValueError: no effect on a result | none |
| `**kwargs` of `get_Neuronparam`, `get_Synparam` | empty | overwrite any default; Neuronal_Network passes only conn_prob | all that read the tables |
| `REFRACTORY_CLAMP` (shell variable of the launch scripts, outside this scope) | no default: launch_LCDUP.sh and launch_replay.sh refuse to run without yes or no | yes/no: must agree with the state found in the library file, else the script stops; it states whether the library line 1060 ends with `(unless refractory)`; not read by this file or the two drivers | NEU-HOLD |

No switch turns rule A off in this file: it is unconditional.

## Duplicates

- Within `Neuronal_Network`, per mode: SYN-XS, SYN-USR, SYN-RAR, SYN-NAR, SYN-UAR, SYN-FACIL, SYN-REL, SYN-DEPL, SYN-UARK (two copies each, 1134-1184 and 1197-1254).
- Within `Neuronal_Network`, per `sic`: SYN-IAMPA (1324, 1335), SYN-INMDA (1325, 1336).
- Hill function: H_ampa, H_nmda (1284, 1285), the on_pre code (1312, 1313), async_hill in Python, Cython and C++ (950-951, 961-962, 967-968). SPEC Block 12 uses the same form for the SIC (another scope).
- Magnesium block 1/(1 + exp(-0.062 V/mV)/3.57): lines 1325, 1326, 1336.
- Leak + exponential + adaptation currents: lines 1060 and 1070.
- bias_unit draw: line 1421, HPC_single_run.py:1203, HPC_main_sweep.py:1105.
- Random wiring and bouton placement: SYN-CONNP, SYN-BOUT here and `build_topology` in HPC_single_run.py.
- Whole-file copies of the library: `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py` (older CAdEx copy; t_ref 5 ms per SPEC Block 1) and `hpc/ASD_fun_BD_cpp.py` (Hodgkin-Huxley neuron, the same release, cleft, Hill and rule A lines). The grep also finds top-level legacy versions (ASN_fun*.py and others). They were not compared line by line.
- NEU-VM and NEU-NOISE are repeated in test and check scripts: `LindaColloDUP/checks/check_rs_reset_adaptation.py`, `hpc/refractory_audit/clamp_cadex_copies.py`, `LindaColloDUP/apply_refractory_clamp.py`, `smoke_test_refractory_scan.py`.

## Not reached

- NEU-ICELL (declared, never read on the main path), SYN-HILL (declared, never read), SYN-CONNP, SYN-BOUT, SYN-RINI.
- Executed but without effect on a main-path result because the drivers overwrite them: NEU-BIAS, NEU-POS, NEU-PDEF, SYN-GSICD, five of the eight values of SYN-PDEF. NEU-BIAS still advances the random generator. SYN-YA and SYN-YAK are integrated in Neuronal mode and read by nothing there.

## Plumbing ranges

| Lines | What |
|---|---|
| 676-679, 721-731 | `get_Neuronparam`: definition, kwargs, return |
| 680-720 | parameter table (above) |
| 732-733, 825-858, 875-885 | `get_Synparam`: definition, empty `synapse_type` branches and their check, comments, kwargs, return |
| 734-824, 859-874 | parameter table (above) |
| 886-925 | the other scout (`SIC_SCHEME`, `get_SICparam`); 918-925 blank lines and rule A comments |
| 926-928 | the label ASYNC_RECEPTOR_SCHEME |
| 972-974 | marker, blank |
| 975-1036 | signature, docstring, check of Binomial_fun |
| 1045-1059, 1062-1064, 1066-1069, 1071 | comments, opening of the equations string |
| 1072-1092 | declarations of the per-neuron variables |
| 1093-1137, 1139-1140, 1142-1144 | comments, mode branch (1125, see Switches), opening of the string |
| 1148-1176 | declarations of the per-synapse variables (Neuronal), comments |
| 1186-1198, 1200-1202, 1204-1205, 1207-1209 | blank, mode branch (1192), comments |
| 1213-1244 | declarations of the per-synapse variables (Full; G_A_syn at 1216), comments |
| 1248, 1253 | blank lines inside the on_pre string |
| 1256-1268, 1271, 1276-1283, 1286-1287, 1289-1291, 1294 | comments, string delimiters |
| 1297-1310 | declarations of the Hill parameters, comments |
| 1315-1317, 1319-1322, 1327-1331, 1333, 1337-1346 | comments, string delimiters, declarations of r_ampa_tot, r_nmda_tot, r_sic_tot, g_sic |
| 1347-1366, 1368-1381 | calls of the parameter functions, comments, warning filter |
| 1386-1398, 1401-1406, 1424-1430, 1434-1437, 1445-1449 | comments, blank |
| 1455-1465, 1467, 1477, 1487-1488, 1492-1497, 1499-1503, 1512-1514, 1520-1527 | comments, branches, input check, return |

## Open questions

1. NEU-VM is one line holding five mechanisms (leak, spike initiation, adaptation, bias, synaptic current). One code for the line, or one per term? One was used, with the couplings named in its notes; SYN-ISYN and SYN-ISYNF carry the synapse-to-membrane coupling.
2. Lines written twice for two modes (nine release units, two current units) got ONE stem with two places. A change to one copy alone would then make one code stand for two forms; the register needs a rule (both places checked together, or two codes).
3. Lines 1060 and 1383 hold more than one unit: a check that works by line number or by line text needs fragments there.
4. SYN-ISIC, SYN-ISYNF, SYN-SICON and SYN-GSICD may belong to an AREA of the slow inward current, and SYN-GAMMA and SYN-U0A to the astrocyte coupling.
5. `n_ampa`, `n_nmda`, `Y_T` and the namespace constants reach every result as library VALUES with no unit under the brief. Whether values that are not registry axes need a code of their own is not decided here.
6. The empty edge list (comment at 1480-1484): it failed on the numpy runtime target here and passed code generation with cpp_standalone; the compiled binary was not built or run.
7. The effect of the generated-code form of `exponential_euler` was read in Brian2 2.10.1. Whether the cluster's version generates the same code could not be told.
8. The statement that `H_ampa`/`H_nmda` evaluate to 0 inside on_pre (comment 1306-1310) was not tested.
