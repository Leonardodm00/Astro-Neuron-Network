# Inventory: hpc/Phenomenological_finalv1/HPC_single_run.py
Commit: 88de37e94536937e21a0a177d99029ddd454338b. Lines read: 1-2458. Lines not read: none.

"Sweep" is `hpc/Phenomenological_finalv1/HPC_main_sweep.py`. "Library" is `ASD_fun_BD_cpp.py`, read only where this file calls it. "Dossier NN" is the file of that number in `docs/project/ANN_model_dossier/`. All line numbers are at the commit above. A code block longer than 8 lines shows the first two lines, the last line and the count.

## Summary table

| Stem | Name | File:lines | Symbol | Form | Reached | Existing label |
|---|---|---|---|---|---|---|
| REG-AXES | parameter registry: axis order and unit of each axis | HPC_single_run.py:60-100 | `PARAM_NAMES`, `PARAM_UNITS` | a table of data | Neuronal and Full | none |
| REG-GROUP | sweep groups: which axes are free | HPC_single_run.py:152-189 | `NEURON_PARAMS`, `FROZEN_PARAMS`, `SYNAPSE_PARAMS`, `ASTRO_PARAMS`, `EXO_FLUX_PARAMS`, `_grp_idx`, `SWEEP_GROUPS`, `resolve_sweep_group` | a table of data and Python statements | could not tell (partly): lists used by the sweep, groups neuron / neuron_synapse / all and `resolve_sweep_group` not reached | none |
| REG-CLI | parameter vector of a single run: options laid over the nominal vector | HPC_single_run.py:415-438 | `resolve_params` | Python statements | Neuronal and Full | none |
| REG-ASTRO | the two astrocyte-model options turned into library arguments | HPC_single_run.py:197-198, 213-218, 1040 | `ASTRO_SET_DEFAULT`, `ASTRO_EXO_FLUX_DEFAULT`, `astro_model_kwargs` | Python statements | Full only | none |
| REG-MSYN | registry vector to synapse parameters | HPC_single_run.py:1291-1303 | `build_and_run`, dict `run_args` | Python statements | Neuronal and Full | none |
| REG-MNEU | registry vector to neuron parameters | HPC_single_run.py:1304-1319 | `build_and_run`, dict `run_args` | Python statements | Neuronal and Full | none |
| REG-MAST | registry vector to astrocyte and gliotransmission parameters | HPC_single_run.py:1323-1335 | `build_and_run`, `run_args.update` | Python statements | Full only | none |
| REG-MIB | registry axis 23 to the exogenous IP3 set-point | HPC_single_run.py:1336-1337 | `build_and_run` | Python statements | Full only | none |
| REG-MSIC | registry axis 37 to the SIC conductance | HPC_single_run.py:1338-1339 | `build_and_run` | Python statements | Full only | none |
| RNG-NETS | network-level seeds from (seed_device, network key) | HPC_single_run.py:512, 515-516, 543-562 | `derive_network_seeds`, `_NETWORK_SEED_TAGS`, `SEED_MAX` | Python statements | Neuronal and Full | `RNG_SCHEME` (line 513, v2-2026-11-04) |
| RNG-BUILD | build seed of the network-level draws, with network key 0 | HPC_single_run.py:1069, 1071 | `build_and_run` | Python statements | Neuronal and Full | `RNG_SCHEME` |
| RNG-ICS | seeds passed to the library for the initial state | HPC_single_run.py:1196-1197, 1219, 1229, 1345 | `build_and_run`, call arguments | Python statements | Neuronal and Full | `RNG_SCHEME` |
| RNG-VALID | admissible range of the run seed | HPC_single_run.py:565-571, 1070 | `validate_run_seed` | Python statements | Neuronal and Full | `RNG_SCHEME` |
| RNG-RESEED | reseeding of every generator inside the binary | HPC_single_run.py:522-536 | `_RESEED_CPP` | a C++ snippet in a string | Neuronal and Full | `RNG_SCHEME` |
| RNG-INST | holder of the run seed and place of the reseed in main() | HPC_single_run.py:514, 574-598, 1276-1279 | `install_run_seed`, `RUN_SEED_HOLDER` | Python statements with a Brian2 equations string | Neuronal and Full | `RNG_SCHEME` |
| RNG-APPLY | run seed given to the run and checked after it | HPC_single_run.py:601-618, 1363-1364, 1366-1368 | `check_run_seed`; `build_and_run` | Python statements | Neuronal and Full | `RNG_SCHEME` |
| RNG-TOPO | generators of the topology draws | HPC_single_run.py:710-712 | `build_topology` | Python statements | Neuronal and Full | none |
| RNG-GATE | generator of the contact gate | HPC_single_run.py:902-907 | `build_topology` | Python statements | Full only | none |
| RNG-BINOM | Binomial sampler of asynchronous release (inversion of the CDF) | HPC_single_run.py:1109-1180 | `_binom_py`, `Binomial_fun` (Python, Cython and C++ implementations) | Python statements, a Cython snippet in a string and a C++ snippet in a string | Neuronal and Full | none |
| RNG-BIAS | per-neuron bias pattern | HPC_single_run.py:1203 | `build_and_run`, `N.bias_unit` | other: a Brian2 initial-value string executed before the run | Neuronal and Full | `RNG_SCHEME` |
| TOP-SIZEN | number of neurons from the areal density | HPC_single_run.py:476-479 | `resolve_population_from_density` | Python statements | Neuronal and Full | none |
| TOP-SIZEA | number of astrocytes from the areal density or the ratio | HPC_single_run.py:480-487 | `resolve_population_from_density` | Python statements | Full only | none |
| TOP-CALL | mode rule on the astrocyte number and arguments of the topology | HPC_single_run.py:2347-2349, 2356-2378 | `main` | Python statements | Neuronal and Full | none |
| TOP-PSRC | which bouton-distance table is used | HPC_single_run.py:2287-2310, 2318-2329 | `_syn_pdist_candidates`, `_find_syn_pdist_csv`, `_resolve_syn_pdist_csv` | Python statements | Neuronal and Full | none |
| TOP-NPOS | neuron positions | HPC_single_run.py:715 | `build_topology` | Python statements | Neuronal and Full | none |
| TOP-FLAT | distance-independent neuron-to-neuron wiring | HPC_single_run.py:722-728 | `build_topology` | Python statements | Neuronal and Full | none |
| TOP-WEIB | distance-dependent wiring: call of the library kernel | HPC_single_run.py:729-741 | `build_topology` -> `ASD_fun_BD_cpp.weibull_connections` | Python statements | Neuronal and Full | none |
| TOP-PDIST | normalised distribution of bouton distances | HPC_single_run.py:752-765 | `build_topology`, `_sample_distance` | Python statements | Neuronal and Full | none |
| TOP-BREJ | bouton distance: rejection within the pre-post segment | HPC_single_run.py:770, 789-798 | `build_topology` | Python statements | Neuronal and Full | none |
| TOP-BPOS | bouton position on the line between the somata | HPC_single_run.py:767-768, 772-777, 787, 800-803 | `build_topology` | Python statements | Neuronal and Full | none |
| TOP-BMID | bouton position for somata closer than the bias | HPC_single_run.py:771, 779-785 | `build_topology` | Python statements | Neuronal and Full | none |
| TOP-NEUR | Neuronal mode: no astrocyte object in the topology | HPC_single_run.py:810-824, 826 | `build_topology` | Python statements | Neuronal only | none |
| TOP-APOS | astrocyte positions | HPC_single_run.py:829 | `build_topology` | Python statements | Full only | none |
| TOP-GJVOR | gap-junction pairs, joint Voronoi rule: call | HPC_single_run.py:840-846 | `build_topology` -> `ASD_fun_BD_cpp.voronoi_astro_gj_pairs` | Python statements | Full only | none |
| TOP-GJDST | gap-junction pairs, distance rule | HPC_single_run.py:847-858 | `build_topology` | Python statements | Full only | none |
| TOP-SANEA | synapse-to-astrocyte link, nearest astrocyte: call | HPC_single_run.py:861-869 | `build_topology` -> `ASD_fun_BD_cpp.nearest_astro_for_synapse` | Python statements | Full only | none |
| TOP-SAGAU | synapse-to-astrocyte link, Gaussian acceptance | HPC_single_run.py:870-889 | `build_topology` | Python statements | Full only | none |
| TOP-GATE | astrocyte contact gate | HPC_single_run.py:702-705, 899-901, 908-910 | `build_topology` | Python statements | Full only | none |
| TOP-SIC | astrocyte-neuron pairs of the slow inward current: call | HPC_single_run.py:916-917 | `build_topology` -> `ASD_fun_BD_cpp.sic_pairs` | Python statements | Full only | `SIC_SCHEME` (library) |
| TOP-VPOLY | finite Voronoi polygons clipped to the arena | HPC_single_run.py:1579-1640, 1711-1756 | `_voronoi_finite_polygons_2d`, `_clip_polygon_to_rect`, `_inside`, `_intersect` | Python statements | Full only | none |
| RUN-DEV | simulator back end | HPC_single_run.py:1057-1060, 1065 | `build_and_run` | Python statements | Neuronal and Full | none |
| RUN-DT | time step | HPC_single_run.py:1072 | `build_and_run`, `defaultclock.dt` | Python statements | Neuronal and Full | none |
| RUN-TIME | duration, compilation and execution of the run | HPC_single_run.py:1182, 1284-1285, 1365 | `build_and_run` | Python statements | Neuronal and Full | none |
| RUN-NEUNT | neuron and synapse groups: library call | HPC_single_run.py:1188-1195, 1198-1202, 1204 | `build_and_run` -> `ASD_fun_BD_cpp.Neuronal_Network` | Python statements | Neuronal and Full | none |
| RUN-POS | positions of cells and boutons handed to the groups | HPC_single_run.py:1185, 1208-1209, 1225-1226 | `build_and_run` | Python statements | Neuronal and Full | none |
| RUN-ASTRO | astrocyte group and gap junctions: library call | HPC_single_run.py:1217-1218, 1220-1223 | `build_and_run` -> `ASD_fun_BD_cpp.Astrocyte_Group` | Python statements | Full only | none |
| RUN-GLIO | gliotransmitter release group: library call | HPC_single_run.py:1228 | `build_and_run` -> `ASD_fun_BD_cpp.Gliotransmission` | Python statements | Full only | none |
| RUN-STOA | coupling synapse to astrocyte: library call | HPC_single_run.py:1231-1234 | `build_and_run` -> `ASD_fun_BD_cpp.Synapse_to_astro` | Python statements | Full only | none |
| RUN-ATOS | coupling astrocyte to synapse: library call | HPC_single_run.py:1235 | `build_and_run` -> `ASD_fun_BD_cpp.Astro_to_Syn` | Python statements | Full only | none |
| RUN-SIC | coupling astrocyte to neuron, slow inward current: library call | HPC_single_run.py:1240-1244 | `build_and_run` -> `ASD_fun_BD_cpp.Astro_to_Neuron_SIC` | Python statements | Full only | `SIC_SCHEME` (library) |
| RUN-NET | objects of the network | HPC_single_run.py:1213, 1215, 1249-1250, 1252-1255 | `build_and_run` | Python statements | Neuronal and Full | none |
| RUN-ASTIC | initial state of the astrocytes for this run's parameters | HPC_single_run.py:1340-1344, 1346-1352 | `build_and_run` -> `ASD_fun_BD_cpp.astro_driven_ics` | Python statements | Full only | `ASTRO_IC_SCHEME` (library) |
| STA-MFRN | mean firing rate of the neurons | HPC_single_run.py:1494-1495, 2260-2261 | `plot_neuronal_raster`; `write_summary` | Python statements | Neuronal and Full | none |
| STA-MFRA | mean event rate of the astrocytes | HPC_single_run.py:1536-1537, 2262-2264 | `plot_astrocyte_raster`; `write_summary` | Python statements | Neuronal and Full | none |
| STA-TRACE | population rate in time bins | HPC_single_run.py:1458-1461 | `_add_rate_trace` | Python statements | Neuronal and Full | none |
| STA-PEFF | realised connection probability | HPC_single_run.py:934, 940-941, 2198, 2212-2215 | `_log_topology`; `write_summary` | Python statements | Neuronal and Full | none |
| STA-LINKS | kept links, and SIC pairs per neuron | HPC_single_run.py:935-936, 944-952, 2199-2200, 2216-2222 | `_log_topology`; `write_summary` | Python statements | Full only | none |
| STA-GJU | number of distinct gap-junction pairs | HPC_single_run.py:1774-1778 | `_count_undirected_pairs` | Python statements | Full only | none |
| REC-SPK | events recorded: neuronal spikes and astrocyte events | HPC_single_run.py:1211, 1246, 1376-1384 | `build_and_run`, `Spike_monitor_N`, `Spike_monitor_A` | Python statements | Neuronal and Full | none |
| REC-STATE | state variables recorded on request | HPC_single_run.py:1258-1273, 1401-1426 | `build_and_run`, `_harvest_record` | Python statements | not called from the main path | none |
| REC-RUN | fields returned by a run | HPC_single_run.py:1386-1398 | `build_and_run` | Python statements | Neuronal and Full | `SIC_SCHEME`, `ASTRO_IC_SCHEME`, `ASYNC_RECEPTOR_SCHEME` |
| REC-KAST | record key: astrocyte model | HPC_single_run.py:221-228 | `astro_model_record_keys` | Python statements | Full only | none |
| REC-KASY | record key: receptor rule of asynchronous release | HPC_single_run.py:955-966 | `async_receptor_record_keys` | Python statements | Neuronal and Full | `ASYNC_RECEPTOR_SCHEME` |
| REC-KSIC | record key: slow inward current | HPC_single_run.py:969-977 | `sic_record_keys` | Python statements | Full only | `SIC_SCHEME` |
| REC-KIC | record key: initial state of the astrocytes | HPC_single_run.py:980-986 | `astro_ic_record_keys` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| REC-NPZ | content of iter_0000000.npz | HPC_single_run.py:513, 2403-2430 | `main`, `RNG_SCHEME` | Python statements | Neuronal and Full | `RNG_SCHEME` |
| REC-TOPO | content of topology.npz | HPC_single_run.py:919-927, 989-994 | `build_topology`, `save_topology` | Python statements | Neuronal and Full | none |

Parameter table (no unit): `NOMINAL_PARAMS`, lines 104-143, the nominal value of each of the 38 axes. The defaults of the options are in `build_parser`, lines 231-412.

## Units

### REG-AXES -- parameter registry: axis order and unit of each axis

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `PARAM_NAMES`, `PARAM_UNITS`, 60-100
4. Form: a table of data
5. Code:

```
PARAM_NAMES = [
    'Sigma', 'gbarA',                            # 0-1   Neuron  (was Sigma, g_AHP)
    [...]
]
[40 non-blank lines]
```

6. As implemented: Axis k (k = 0..37) of the parameter vector is `PARAM_NAMES[k]` in the unit `PARAM_UNITS[k]`: 0 Sigma mV, 1 gbarA nS, 2 EC50_ampa mmole, 3 EC50_nmda mmole, 4 tauA ms, 5 U_0_ar 1, 6 U_max 1/ms, 7 U_0_sr 1, 8 Omega_f_sr 1/s, 9 Omega_f_ar 1/s, 10 Omega_d 1/s, 11 alpha_syn 1, 12 DeltaT mV, 13 VT mV, 14 g_ampa nS, 15 g_nmda nS, 16 delta_gA nS, 17 x0 1, 18 O_G 1/(uM s), 19 Omega_G 1/s, 20 O_beta uM/s, 21 O_3K uM/s, 22 Omega_5P 1/s, 23 I_bias uM, 24 F uM/s, 25 I_Theta uM, 26 omega_I uM, 27 C_Theta uM, 28 U_A 1, 29 G_T mM, 30 gL nS, 31 VA mV, 32 DeltaA mV, 33 VR mV, 34 I_inj pA, 35 Cm pF, 36 O_N 1/(uM s), 37 g_sic nS.
7. Stated in: dossier 05, section 2; `specs/SPEC.md` Blocks 8, 12 (axis 37), 29 (axes 23, 36)
8. Reached: Neuronal and Full. Checked: read by `main()` through `resolve_params`, `build_and_run`, `write_summary`; imported by `HPC_main_sweep.py` line 95
9. Conditions: none in this file; the sweep appends missing axes to a shorter registry (its guard, a no-op here).
10. Existing label: none
11. Notes: Listed as a unit because the order fixes the mapping used by REG-MSYN, REG-MNEU, REG-MAST, REG-MIB, REG-MSIC through literal indices `params[k]`. No bounds and no log flag exist in this file: `PARAM_BOUNDS` and `LOG_PARAMS` are in `HPC_main_sweep.py`. `PARAM_UNITS` is a label: the unit applied is the one written in the REG-M* units. Concentration labels `uM`, `mM` go with Brian2 amounts (`umole`, `mmole`) in the code. EC50 axes are labelled `mmole`, G_T `mM`; both are multiplied by `mmole`.

### REG-GROUP -- sweep groups: which axes are free

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `NEURON_PARAMS`, `FROZEN_PARAMS`, `SYNAPSE_PARAMS`, `ASTRO_PARAMS`, `EXO_FLUX_PARAMS`, `_grp_idx`, `SWEEP_GROUPS`, `resolve_sweep_group`, 152-189
4. Form: a table of data and Python statements
5. Code:

```
NEURON_PARAMS  = ['Sigma', 'gbarA', 'delta_gA', 'tauA',
                  'VA', 'DeltaA', 'VR', 'I_inj', 'Cm']        # 9 free CAdEx axes (Cm carries tau_m)
    [...]
    return sorted(SWEEP_GROUPS[name])
[31 non-blank lines]
```

6. As implemented: free(neuron) = 9 axes {Sigma, gbarA, delta_gA, tauA, VA, DeltaA, VR, I_inj, Cm}; free(synapse) = 14 axes; free(astro) = 11 axes; neuron_synapse and all are unions of these; {DeltaT, VT, gL} and {I_bias} belong to no group. The assertion requires the five lists to tile {0..37} exactly once.
7. Stated in: dossier 05, section 2; `specs/SPEC.md` Block 29 (I_bias)
8. Reached: could not tell (partly): lists used by the sweep, groups neuron / neuron_synapse / all and `resolve_sweep_group` not reached. Checked: grep: `HPC_single_run.main` never reads them (`EXO_FLUX_PARAMS` is read by `write_summary` line 2250 for a note). `HPC_main_sweep.py` imports `SWEEP_GROUPS`, reads only its `synapse` and `astro` entries (lines 160, 163), then redefines `SWEEP_GROUPS` (line 176) and `resolve_sweep_group` (line 186) and uses its own
9. Conditions: `--sweep_group` of the sweep; not an option of this file.
10. Existing label: none
11. Notes: Grouped because the assertion ties the lists together. The sweep has its own neuron list with the same names, and a further group `tripartite`. The comment at line 154 says "Bucket-A quartet" and the list has three axes. A comment in the sweep says the groups imported from this file still contain the three frozen axes in `NEURON_PARAMS`; they do not at this commit.

### REG-CLI -- parameter vector of a single run: options laid over the nominal vector

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `resolve_params`, 415-438
4. Form: Python statements
5. Code:

```
def resolve_params(args) -> np.ndarray:
    """Merge CLI-supplied values onto the nominal parameter vector."""
    [...]
    return p
[24 non-blank lines]
```

6. As implemented: p_k = value of the k-th option in `cli_values` if given, else NOMINAL_PARAMS[k], k = 0..29. p_k = NOMINAL_PARAMS[k] for k = 30..37 (no option exists). `--I_bias` with `--astro_exo_flux off` stops the program.
7. Stated in: `specs/SPEC.md` Block 29 (the refusal of `--I_bias`); the rest not found
8. Reached: Neuronal and Full. Checked: `main()` line 2342. Not used by the sweep, which draws its vectors itself
9. Conditions: the 30 options `--Sigma` ... `--G_T`, all default None; `--astro_exo_flux`.
10. Existing label: none
11. Notes: The options keep the names of an earlier model: `--g_AHP` sets axis 1 (gbarA, nS), `--Tau_Ca` axis 4 (tauA; the option says seconds, the value is used in ms by REG-MNEU), `--g_na` axis 12 (DeltaT, mV; the help says coefficient x mS cm^-2 x area), `--g_kd` axis 13 (VT, mV; same help), `--alpha_Ca` axis 16 (delta_gA, nS). Axes 30-37 (gL, VA, DeltaA, VR, I_inj, Cm, O_N, g_sic) cannot be set from the command line.

### REG-ASTRO -- the two astrocyte-model options turned into library arguments

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `ASTRO_SET_DEFAULT`, `ASTRO_EXO_FLUX_DEFAULT`, `astro_model_kwargs`, 197-198, 213-218, 1040
4. Form: Python statements
5. Code:

```
ASTRO_SET_DEFAULT = 'FM'           # 'FM' | 'AM'
ASTRO_EXO_FLUX_DEFAULT = 'off'     # 'off' | 'on'
    [...]
    astro_kw = astro_model_kwargs(args.astro_set, args.astro_exo_flux)
[9 non-blank lines]
```

6. As implemented: oscillations = astro_set in {FM, AM}; exo_flux = (astro_exo_flux == "on"). Passed to `Astrocyte_Group` and to `astro_driven_ics`.
7. Stated in: `specs/SPEC.md` Block 29
8. Reached: Full only. Checked: `build_and_run` line 1040, used at lines 1222, 1336, 1346; the sweep calls the same function (line 961). It is evaluated in Neuronal mode too, without effect
9. Conditions: `--astro_set` (default FM), `--astro_exo_flux` (default off).
10. Existing label: none
11. Notes: The defaults are written a second time in `ASD_fun_BD_cpp.py` lines 570-571 (there the flux default is False).

### REG-MSYN -- registry vector to synapse parameters

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, dict `run_args`, 1291-1303
4. Form: Python statements
5. Code:

```
        # ---- Synapse group (present in both Neuronal and Full) ----
        net['Synapse'].U_0_ar:     params[5],
    [...]
        net['Synapse'].Omega_G:    params[19] / second,
[13 non-blank lines]
```

6. As implemented: On group `Synapse`: U_0_ar = p5; Umax = p6 /ms; U_0_sr = p7; Omega_f_sr = p8 /s; Omega_f_ar = p9 /s; Omega_d = p10 /s; alpha_syn = p11; EC50_ampa = p2 mmole; EC50_nmda = p3 mmole; x0 = p17; O_G = p18 /umole/s; Omega_G = p19 /s.
7. Stated in: dossier 05, sections 1-2; dossier 03, section 5
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1191)
9. Conditions: none; applied in both modes (O_G, Omega_G, alpha_syn are set in Neuronal mode as well).
10. Existing label: none
11. Notes: Registry name U_max is the library variable Umax.

### REG-MNEU -- registry vector to neuron parameters

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, dict `run_args`, 1304-1319
4. Form: Python statements
5. Code:

```
        # ---- Neuron group: CAdEx intrinsic axes (present in both modes) ----
        net['Neuron'].sigma:       params[0]  * mV,
    [...]
    }
[16 non-blank lines]
```

6. As implemented: On group `Neuron`: sigma = p0 mV; gbarA = p1 nS; tauA = p4 ms; DeltaT = p12 mV; VT = p13 mV; delta_gA = p16 nS; gl = p30 nS; VA = p31 mV; DeltaA = p32 mV; VR = p33 mV; g_ampa = p14 nS; g_nmda = p15 nS; I_inj = p34 pA; Cm = p35 pF.
7. Stated in: dossier 05, sections 1-2; dossier 02, section 2
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1204)
9. Conditions: none.
10. Existing label: none
11. Notes: Registry names Sigma, gL are the library variables sigma, gl.

### REG-MAST -- registry vector to astrocyte and gliotransmission parameters

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, `run_args.update`, 1323-1335
4. Form: Python statements
5. Code:

```
    if args.mode == 'Full':
        run_args.update({
    [...]
        })
[13 non-blank lines]
```

6. As implemented: On `Astrocyte`: O_beta = p20 umole/s; O_3K = p21 umole/s; Omega_5P = p22 /s; F = p24 umole/s; I_Theta = p25 umole; omega_I = p26 umole; O_N = p36 /umole/s. On `Gliot_release`: C_Theta = p27 umole; U_A = p28; G_T = p29 mmole.
7. Stated in: dossier 05, sections 1-2; dossier 04, section 6
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1224)
9. Conditions: `--mode Full`.
10. Existing label: none
11. Notes: none

### REG-MIB -- registry axis 23 to the exogenous IP3 set-point

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1336-1337
4. Form: Python statements
5. Code:

```
        if astro_kw['exo_flux']:         # SPEC Block 29: axis 23, read only with the flux on
            run_args[net['Astrocyte'].I_bias] = params[23] * umole
```

6. As implemented: If the exogenous flux is on: Astrocyte.I_bias = p23 umole. Otherwise axis 23 is not passed.
7. Stated in: `specs/SPEC.md` Block 29
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1237)
9. Conditions: `--astro_exo_flux`, default off: not executed by default.
10. Existing label: none
11. Notes: none

### REG-MSIC -- registry axis 37 to the SIC conductance

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1338-1339
4. Form: Python statements
5. Code:

```
        if sic_on:                       # SPEC Block 12: the SIC conductance, axis 37
            run_args[net['Neuron'].g_sic] = params[37] * nS
```

6. As implemented: If the SIC is on: Neuron.g_sic = p37 nS.
7. Stated in: `specs/SPEC.md` Block 12
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1234)
9. Conditions: `sic_on` (true in Full mode unless `sic=False`).
10. Existing label: none
11. Notes: In the sweep the same assignment is unconditional in Full mode, inside its copy of REG-MAST.

### RNG-NETS -- network-level seeds from (seed_device, network key)

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `derive_network_seeds`, `_NETWORK_SEED_TAGS`, `SEED_MAX`, 512, 515-516, 543-562
4. Form: Python statements
5. Code:

```
SEED_MAX = 2**31 - 1               # every seed handled here lies in [0, SEED_MAX - 1]
_NETWORK_SEED_TAGS = (('seed_build', 1), ('seed_ic_neuron', 2),
    [...]
    return out
[22 non-blank lines]
```

6. As implemented: For tag g in {1: seed_build, 2: seed_ic_neuron, 3: seed_ic_synapse, 4: seed_ic_astro}: w = first uint32 word of SeedSequence([seed_device, network_key, g]); seed = 1 + (w mod (SEED_MAX - 1)), SEED_MAX = 2^31 - 1. Negative inputs are refused.
7. Stated in: `specs/SPEC.md` Block 11; dossier 00, section 6
8. Reached: Neuronal and Full. Checked: `build_and_run` line 1069; sweep: `_worker_entry` line 953 and `main` line 1966
9. Conditions: none.
10. Existing label: `RNG_SCHEME` (line 513, v2-2026-11-04)
11. Notes: seed_ic_neuron and seed_ic_synapse are passed to the library but change no result here (see RNG-ICS).

### RNG-BUILD -- build seed of the network-level draws, with network key 0

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1069, 1071
4. Form: Python statements
5. Code:

```
    net_seeds = derive_network_seeds(args.seed_device, 0)
    devices.device.seed(net_seeds['seed_build'])
```

6. As implemented: network_key = 0; Brian2 device seed = seed_build(seed_device, 0). It governs the draws made in the binary before the run: V(0) and bias_unit. Without a run seed it also governs the draws during the run.
7. Stated in: `specs/SPEC.md` Block 11
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 984)
9. Conditions: `--seed_device`, default 50.
10. Existing label: `RNG_SCHEME`
11. Notes: In the sweep network_key = topo_seed_base of the topology, so the two drivers differ in this argument.

### RNG-ICS -- seeds passed to the library for the initial state

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, call arguments, 1196-1197, 1219, 1229, 1345
4. Form: Python statements
5. Code:

```
        seed_neu=net_seeds['seed_ic_neuron'],
        seed_syn=net_seeds['seed_ic_synapse'],
            seed_astro=net_seeds['seed_ic_astro'],
                              ics='jitter', seed_astro=net_seeds['seed_ic_astro'])
                                      astro_ic_phases(args.Na, net_seeds['seed_ic_astro']),
```

6. As implemented: seed_neu = seed_ic_neuron and seed_syn = seed_ic_synapse to `Neuronal_Network`; seed_astro = seed_ic_astro to `Astrocyte_Group`, to `Gliotransmission(ics="jitter")` and to `astro_ic_phases`.
7. Stated in: `specs/SPEC.md` Blocks 11, 13
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1099); lines 1219, 1229, 1345 in Full mode only
9. Conditions: none.
10. Existing label: `RNG_SCHEME`
11. Notes: Read in the library at the call boundary: seed_neu seeds neuron positions, overwritten by RUN-POS; seed_syn is used only when `connections is True`, never here; seed_ic_astro seeds a jitter of I, C, h that RUN-ASTIC overrides when astro_ic is "driven"; `Gliotransmission` uses seed_astro + 1 (line 2225).

### RNG-VALID -- admissible range of the run seed

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `validate_run_seed`, 565-571, 1070
4. Form: Python statements
5. Code:

```
def validate_run_seed(seed_run):
    """seed_run as int, checked to fit the holder (int32): 0 <= seed < SEED_MAX."""
    s = int(seed_run)
    if s != seed_run or not 0 <= s < SEED_MAX:
        raise ValueError('seed_run must be an integer in [0, %d), got %r'
                         % (SEED_MAX, seed_run))
    return s
    seed_run = None if args.seed_run is None else validate_run_seed(args.seed_run)
```

6. As implemented: seed_run must be an integer with 0 <= seed_run < 2^31 - 1; otherwise ValueError. None is kept as None.
7. Stated in: `specs/SPEC.md` Block 11
8. Reached: Neuronal and Full. Checked: `build_and_run` line 1070; sweep line 954
9. Conditions: `--seed_run`, default None.
10. Existing label: `RNG_SCHEME`
11. Notes: none

### RNG-RESEED -- reseeding of every generator inside the binary

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_RESEED_CPP`, 522-536
4. Form: a C++ snippet in a string
5. Code:

```
_RESEED_CPP = '''
{{
    [...]
'''
[15 non-blank lines]
```

6. As implemented: s = run_seed[0]. If s < 0: print an error and return 97 from main(). Else, for each generator i = 0..n-1 of Brian2: seed(generator_i) = s + i; then run_seed_applied[0] = (int32) s.
7. Stated in: `specs/SPEC.md` Block 11
8. Reached: Neuronal and Full. Checked: inserted by `install_run_seed` (RNG-INST), called at line 1278 and by the sweep at line 1156
9. Conditions: in this file only if `--seed_run` is given; always in the sweep.
10. Existing label: `RNG_SCHEME`
11. Notes: none

### RNG-INST -- holder of the run seed and place of the reseed in main()

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `install_run_seed`, `RUN_SEED_HOLDER`, 514, 574-598, 1276-1279
4. Form: Python statements with a Brian2 equations string
5. Code:

```
RUN_SEED_HOLDER = 'Run_seed_holder'
def install_run_seed(device, NeuronGroup, name=RUN_SEED_HOLDER):
    [...]
        net.add(seed_holder)
[29 non-blank lines]
```

6. As implemented: A one-element NeuronGroup `Run_seed_holder` with run_seed : integer (constant) and run_seed_applied : integer, both -1 at build. Order in main(): initial values, then the run's parameters (`apply_run_args`), then RNG-RESEED, then the network run.
7. Stated in: `specs/SPEC.md` Block 11
8. Reached: Neuronal and Full. Checked: as RNG-RESEED
9. Conditions: `--seed_run` not None (default None: neither holder nor reseed). The sweep always installs it.
10. Existing label: `RNG_SCHEME`
11. Notes: The order is the numerical content: the network-level draws are made before the reseed, the run-level draws after it.

### RNG-APPLY -- run seed given to the run and checked after it

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `check_run_seed`; `build_and_run`, 601-618, 1363-1364, 1366-1368
4. Form: Python statements
5. Code:

```
def check_run_seed(net, seed_run, name=RUN_SEED_HOLDER):
    """After device.run(): the seed the binary applied must equal seed_run.
    [...]
        print(f'[pass 2] run seed {seed_run} applied (read back from the binary).')
[22 non-blank lines]
```

6. As implemented: run_args[run_seed] = seed_run; after the run, the value read from the binary's own output file must equal seed_run, else SeedNotAppliedError.
7. Stated in: `specs/SPEC.md` Block 11
8. Reached: Neuronal and Full. Checked: `build_and_run` line 1367; sweep line 1263
9. Conditions: `--seed_run` not None.
10. Existing label: `RNG_SCHEME`
11. Notes: Without `--seed_run` the run continues the stream of seed_build and the record holds seed_run = -1.

### RNG-TOPO -- generators of the topology draws

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 710-712
4. Form: Python statements
5. Code:

```
    rng_n = np.random.default_rng(seed_neuron)
    rng_s = np.random.default_rng(seed_synapse)
    rng_a = np.random.default_rng(seed_astro)
```

6. As implemented: rng_n = PCG64(seed_neuron), rng_s = PCG64(seed_synapse), rng_a = PCG64(seed_astro) (`numpy.random.default_rng`). rng_n: neuron positions. rng_s: flat wiring, then bouton distances, then (distance mode) synapse-astrocyte acceptances, in this order. rng_a: astrocyte positions.
7. Stated in: `specs/SPEC.md` Block 11 (states that these seeds stay raw)
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--seed_neuron` 39, `--seed_synapse` 35, `--seed_astro` 60.
10. Existing label: none
11. Notes: The sweep passes (topo_seed_base + option) mod (2^31 - 1) (line 1898 on). Under `--conn_rule weibull` the wiring is drawn by a separate generator with the same seed_synapse, so rng_s starts the bouton draws from the same initial state as the wiring draws.

### RNG-GATE -- generator of the contact gate

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 902-907
4. Form: Python statements
5. Code:

```
        if seed_stoa_gate is not None:
            rng_g = np.random.default_rng(int(seed_stoa_gate))
        else:
            # Deterministic but distinct from every other stream in this build.
            rng_g = np.random.default_rng([int(seed_astro),
                                           int(seed_synapse), 71])
```

6. As implemented: rng_g = PCG64(seed_stoa_gate) if given; else default_rng([seed_astro, seed_synapse, 71]).
7. Stated in: `specs/SPEC.md` Block 8
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--seed_stoa_gate`, default 71; reached only if stoa_gate_p < 1 and there is at least one viable link. The branch for None is not reached from either driver (both pass an integer).
10. Existing label: none
11. Notes: none

### RNG-BINOM -- Binomial sampler of asynchronous release (inversion of the CDF)

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_binom_py`, `Binomial_fun` (Python, Cython and C++ implementations), 1109-1180
4. Form: Python statements, a Cython snippet in a string and a C++ snippet in a string
5. Code:

```
    def _binom_py(n, p, _vectorisation_idx):
        n = int(n)
    [...]
    )
[71 non-blank lines]
```

6. As implemented: k ~ Binomial(n, p): returns 0 if n <= 0 or p <= 0 (no draw), n if p >= 1 (no draw). Otherwise q = 1 - p, r = p/q, pmf_0 = q^n, cdf_0 = pmf_0, one draw U ~ Uniform[0,1); while U > cdf and k < n: k <- k + 1, pmf <- pmf (n - k + 1)/k r, cdf <- cdf + pmf. The result is k (as double in C++ and Cython).
7. Stated in: dossier 03, section 1 (S3); `specs/SPEC.md` Block 26 (the draw)
8. Reached: Neuronal and Full. Checked: passed at line 1199 to `Neuronal_Network`, whose synapse equations use it (library lines 1146, 1211); `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1013)
9. Conditions: none; the device is cpp_standalone, so the C++ text is the one that runs.
10. Existing label: none
11. Notes: Three texts of one algorithm in this file, and three more in the sweep. The Python and C++ forms differ in how q^n is formed (`q ** n`; a loop of products). The comment says the loop has n = floor(x_S/x0) products: that is the argument passed by the library, not visible here.

### RNG-BIAS -- per-neuron bias pattern

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, `N.bias_unit`, 1203
4. Form: other: a Brian2 initial-value string executed before the run
5. Code:

```
    N.bias_unit = '(rand() - 0.5)'   # FROZEN per-neuron unit pattern; I_inj scale set via params
```

6. As implemented: bias_unit_i = U_i - 0.5, U_i ~ Uniform[0,1), one draw per neuron i, dimensionless, fixed for the run (network-level draw).
7. Stated in: dossier 02, section 1; `specs/SPEC.md` Block 11
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1105)
9. Conditions: none.
10. Existing label: `RNG_SCHEME`
11. Notes: The library makes the same assignment inside `Neuronal_Network` (line 1421); this line draws it again and the second set of draws is the one kept, after V(0) and the first set in the stream.

### TOP-SIZEN -- number of neurons from the areal density

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `resolve_population_from_density`, 476-479
4. Form: Python statements
5. Code:

```
    area_mm2 = (c_max / 1000.0) ** 2
    Nn_out, Na_out = int(Nn), int(Na)
    if density is not None and density > 0:
        Nn_out = max(1, int(round(density * area_mm2)))
```

6. As implemented: A = (c_max/1000)^2 mm^2 (c_max in um); if density > 0: Nn = max(1, round(density A)), density in neurons/mm^2; else Nn unchanged.
7. Stated in: dossier 01, section 2
8. Reached: Neuronal and Full. Checked: `main()` line 2347; sweep line 1778
9. Conditions: `--density`, default None (then `--Nn`, default 100).
10. Existing label: none
11. Notes: Python `round`: halves go to the even integer.

### TOP-SIZEA -- number of astrocytes from the areal density or the ratio

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `resolve_population_from_density`, 480-487
4. Form: Python statements
5. Code:

```
        if density_astro is not None and density_astro > 0:
            Na_out = max(0, int(round(density_astro * area_mm2)))
            astro_note = f"rho_astro={density_astro}/mm^2"
        elif Nn > 0:
            Na_out = max(0, int(round(Nn_out * (Na / Nn))))   # preserve Na:Nn ratio
            astro_note = f"Na:Nn ratio {Na}/{Nn} preserved"
        else:
            astro_note = "Na unchanged (incoming Nn==0)"
```

6. As implemented: If density > 0: Na = max(0, round(density_astro A)) when density_astro > 0; else Na = max(0, round(Nn_out Na_in/Nn_in)) when Nn_in > 0; else unchanged.
7. Stated in: dossier 01, section 2
8. Reached: Full only. Checked: as TOP-SIZEN; evaluated in Neuronal mode too, where Na is then replaced by 0 (TOP-CALL)
9. Conditions: `--density`, `--density_astro` (both default None); `--Na` default 43.
10. Existing label: none
11. Notes: `--density_astro` without `--density` has no effect.

### TOP-CALL -- mode rule on the astrocyte number and arguments of the topology

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `main`, 2347-2349, 2356-2378
4. Form: Python statements
5. Code:

```
    args.Nn, args.Na = resolve_population_from_density(
        args.Nn, args.Na, args.c_max,
    [...]
    )
[26 non-blank lines]
```

6. As implemented: Na passed to the topology = Na if mode is Full, else 0; every other argument is the option of the same name; the density rule is applied before.
7. Stated in: not found
8. Reached: Neuronal and Full. Checked: `main()`; the sweep has its own call (line 1906)
9. Conditions: `--mode`, default Full.
10. Existing label: none
11. Notes: Doubtful: mostly argument passing. Listed because the call fixes which value reaches which argument.

### TOP-PSRC -- which bouton-distance table is used

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_syn_pdist_candidates`, `_find_syn_pdist_csv`, `_resolve_syn_pdist_csv`, 2287-2310, 2318-2329
4. Form: Python statements
5. Code:

```
def _syn_pdist_candidates(args) -> list:
    """Ordered candidate paths for synapse_pdist.csv:
    [...]
    df = pd.read_csv(path)
[33 non-blank lines]
```

6. As implemented: The first existing file among: `--syn_pdist_csv`; lib_dir/synapse_pdist.csv; script_dir/synapse_pdist.csv. None: FileNotFoundError.
7. Stated in: not found (the file itself: `specs/SPEC.md` Block 8)
8. Reached: Neuronal and Full. Checked: `main()` line 2352; sweep line 1826
9. Conditions: `--syn_pdist_csv`, `--lib_dir` (both default None).
10. Existing label: none
11. Notes: Doubtful: file lookup, listed because it selects the distribution of TOP-PDIST. The path used is not written in the records of the single run. An explicit path that does not exist is passed over without a message and the next candidate is taken.

### TOP-NPOS -- neuron positions

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 715
4. Form: Python statements
5. Code:

```
    N_pos = rng_n.uniform(0.0, c_max, (Nn, 2))
```

6. As implemented: N_pos[i] = (x_i, y_i), each ~ Uniform[0, c_max) um, independent; drawn from rng_n as one (Nn, 2) array.
7. Stated in: dossier 01, section 2
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--c_max`, default 1100 um.
10. Existing label: none
11. Notes: The file header says "[0, c_max]^2"; the generator excludes c_max.

### TOP-FLAT -- distance-independent neuron-to-neuron wiring

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 722-728
4. Form: Python statements
5. Code:

```
    if conn_rule == 'flat':
        # Vectorised: draw a full Nn×Nn matrix, force the diagonal to fail.
        draw = rng_s.random((Nn, Nn))
        draw[np.arange(Nn), np.arange(Nn)] = 1.0
        S_i_arr, S_j_arr = np.where(draw < conn_prob)
        S_i = S_i_arr.astype(np.int32)
        S_j = S_j_arr.astype(np.int32)
```

6. As implemented: D_ij ~ Uniform[0,1), one Nn x Nn matrix; D_ii set to 1; synapse from i (pre) to j (post) iff D_ij < conn_prob. Pairs listed row by row.
7. Stated in: dossier 01, section 3
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--conn_rule flat` (default); `--conn_prob` 0.107 here, drawn per topology in the sweep.
10. Existing label: none
11. Notes: The diagonal draws are made and discarded, which matters for the stream of rng_s.

### TOP-WEIB -- distance-dependent wiring: call of the library kernel

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology` -> `ASD_fun_BD_cpp.weibull_connections`, 729-741
4. Form: Python statements
5. Code:

```
    elif conn_rule == 'weibull':
        # Distance-dependent stretched-exponential kernel
    [...]
        )
[13 non-blank lines]
```

6. As implemented: (S_i, S_j) = weibull_connections(N_pos, p0, d0, beta, c_max, seed = seed_synapse, periodic). The kernel p(d) = p0 exp(-(d/d0)^beta) is in the library.
7. Stated in: dossier 01, section 3
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906; only when the option is set
9. Conditions: `--conn_rule weibull` (not the default); `--p0_conn` 0.6, `--d0_conn` 100 um, `--beta_conn` 1, `--conn_periodic` off.
10. Existing label: none
11. Notes: See RNG-TOPO for the seed shared with rng_s.

### TOP-PDIST -- normalised distribution of bouton distances

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, `_sample_distance`, 752-765
4. Form: Python statements
5. Code:

```
    syn_prob   = np.asarray(syn_prob_csv['Syn_prob'].values,   dtype=np.float64)
    radius_val = np.asarray(syn_prob_csv['Radius_val'].values, dtype=np.float64)
    [...]
        return rng_s.choice(valid_radii, p=valid_probs)
[12 non-blank lines]
```

6. As implemented: P(r_m) = Syn_prob_m / sum_l Syn_prob_l over the rows of the table with P > 0; a distance r (um) is drawn from {r_m} with these probabilities by rng_s.choice. Sum <= 0 raises ValueError.
7. Stated in: dossier 01, section 4
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: the table chosen by TOP-PSRC.
10. Existing label: none
11. Notes: Comments and docstring call the table a "chi2(4) Sholl PDF"; dossier 01 section 4 reports that the stored table is not that profile. The library has the same rule in `sample_distance_from_soma` (line 4304), with a uniform fallback instead of the error.

### TOP-BREJ -- bouton distance: rejection within the pre-post segment

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 770, 789-798
4. Form: Python statements
5. Code:

```
    MAX_TRIES = 50
        # Rejection sample distance so that the bouton stays on the (pre, post)
    [...]
            n_fallback += 1
[11 non-blank lines]
```

6. As implemented: d = r + displ_bias, r from TOP-PDIST; redraw while d > |post - pre|, at most 50 draws in all (MAX_TRIES); if still too long, d = |post - pre|/2.
7. Stated in: dossier 01, section 4
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--displ_bias`, default 15 um.
10. Existing label: none
11. Notes: The library rule in `get_synapse_coordinates` (line 4340) has the same loop without a cap and without the fallback.

### TOP-BPOS -- bouton position on the line between the somata

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 767-768, 772-777, 787, 800-803
4. Form: Python statements
5. Code:

```
    S_x_syn = np.empty(n_syn, dtype=np.float64)
    S_y_syn = np.empty(n_syn, dtype=np.float64)
    [...]
        S_y_syn[k] = new_pos[1]
[12 non-blank lines]
```

6. As implemented: e = (post - pre)/|post - pre|; bouton = post - e d, in um: at distance d from the postsynaptic soma towards the presynaptic one. One bouton per synapse, in the order of the synapse list.
7. Stated in: dossier 01, section 4
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: none.
10. Existing label: none
11. Notes: The file header (line 14) says "Gaussian around post-soma, sigma = bouton_sigma"; no such rule or name is in the code.

### TOP-BMID -- bouton position for somata closer than the bias

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 771, 779-785
4. Form: Python statements
5. Code:

```
    n_fallback = 0
        # Degenerate case (two neurons at identical position): skip rejection
        # sampling and fall back to midpoint placement.
        if vec_length <= displ_bias:
            S_x_syn[k] = 0.5 * (pre_pos[0] + post_pos[0])
            S_y_syn[k] = 0.5 * (pre_pos[1] + post_pos[1])
            n_fallback += 1
            continue
```

6. As implemented: If |post - pre| <= displ_bias: bouton = (pre + post)/2, with no random draw.
7. Stated in: dossier 01, section 4
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--displ_bias`, default 15 um.
10. Existing label: none
11. Notes: The comment calls this the case of "two neurons at identical position"; the condition is a distance up to displ_bias.

### TOP-NEUR -- Neuronal mode: no astrocyte object in the topology

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 810-824, 826
4. Form: Python statements
5. Code:

```
    if mode == 'Neuronal':
        # Astrocyte groups are not needed — return empty arrays.
    [...]
        return topo
[16 non-blank lines]
```

6. As implemented: If mode is Neuronal: astrocyte positions, gap junctions, synapse-astrocyte links and SIC pairs are empty; the function returns before any astrocyte draw.
7. Stated in: dossier 01, section 1
8. Reached: Neuronal only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--mode Neuronal`.
10. Existing label: none
11. Notes: The topology_mode option is not validated in this branch.

### TOP-APOS -- astrocyte positions

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 829
4. Form: Python statements
5. Code:

```
    A_pos = rng_a.uniform(0.0, c_max, (Na, 2))
```

6. As implemented: A_pos[a] = (x_a, y_a), each ~ Uniform[0, c_max) um, independent, from rng_a.
7. Stated in: dossier 01, section 2
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--c_max`; `--Na`.
10. Existing label: none
11. Notes: none

### TOP-GJVOR -- gap-junction pairs, joint Voronoi rule: call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology` -> `ASD_fun_BD_cpp.voronoi_astro_gj_pairs`, 840-846
4. Form: Python statements
5. Code:

```
    if topology_mode == 'wallach':
        # Joint Voronoi (≡ Delaunay) over neurons ∪ astrocytes; keep only
        # astrocyte–astrocyte edges; soft cap at `gj_max_dist` µm.
        # Wallach et al. 2014, Fig. 2; De Pittà & Berry 2019, ch. 7, eq. (7.9).
        from ASD_fun_BD_cpp import voronoi_astro_gj_pairs
        GJ_i, GJ_j = voronoi_astro_gj_pairs(N_pos, A_pos,
                                            gj_max_dist=gj_max_dist)
```

6. As implemented: (GJ_i, GJ_j) = voronoi_astro_gj_pairs(N_pos, A_pos, gj_max_dist): the rule is in the library; pairs come in both directions.
7. Stated in: dossier 01, section 6
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--topology_mode wallach` (default); `--gj_max_dist` 150 um.
10. Existing label: none
11. Notes: The file header describes only the other rule (KDTree radius).

### TOP-GJDST -- gap-junction pairs, distance rule

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 847-858
4. Form: Python statements
5. Code:

```
    else:
        # Legacy KDTree radius rule — every pair within `gj_dist` µm.
    [...]
            GJ_j = np.array([], dtype=np.int32)
[12 non-blank lines]
```

6. As implemented: Astrocytes a, b (a < b) are coupled in both directions iff |A_a - A_b| <= gj_dist (KDTree query_pairs).
7. Stated in: dossier 01, section 6 (named as the replaced rule)
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906; only when the option is set
9. Conditions: `--topology_mode distance` (not the default); `--gj_dist` 200 um.
10. Existing label: none
11. Notes: none

### TOP-SANEA -- synapse-to-astrocyte link, nearest astrocyte: call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology` -> `ASD_fun_BD_cpp.nearest_astro_for_synapse`, 861-869
4. Form: Python statements
5. Code:

```
    bouton_pos = np.column_stack([S_x_syn, S_y_syn])    # (n_syn, 2)
    if topology_mode == 'wallach':
        # Each bouton → nearest astrocyte within `stoa_cutoff`. By
        # construction every synapse appears at most once in StoA_i.
        from ASD_fun_BD_cpp import nearest_astro_for_synapse
        StoA_i, StoA_j = nearest_astro_for_synapse(
            bouton_pos, A_pos, stoa_cutoff=stoa_cutoff
        )
```

6. As implemented: (StoA_i, StoA_j) = nearest_astro_for_synapse(bouton positions, A_pos, stoa_cutoff): the rule is in the library; at most one astrocyte per synapse.
7. Stated in: dossier 01, section 5
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--topology_mode wallach` (default); `--stoa_cutoff` 70 um.
10. Existing label: none
11. Notes: Line 861 (bouton array) is shared with TOP-SAGAU.

### TOP-SAGAU -- synapse-to-astrocyte link, Gaussian acceptance

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 870-889
4. Form: Python statements
5. Code:

```
    else:
        # Legacy per-astrocyte Gaussian acceptance — a synapse may end up
    [...]
        StoA_j = np.array(StoA_j_list, dtype=np.int32)
[18 non-blank lines]
```

6. As implemented: For each astrocyte a and each bouton s with d = |b_s - A_a| <= stoa_cutoff: link accepted iff U < exp(-d^2/(2 stoa_sigma^2)), U ~ Uniform[0,1) from rng_s. A synapse may have several astrocytes.
7. Stated in: not found in the dossier as a rule in use
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906; only when the option is set
9. Conditions: `--topology_mode distance` (not the default); `--stoa_cutoff` 70 um, `--stoa_sigma` 200 um.
10. Existing label: none
11. Notes: none

### TOP-GATE -- astrocyte contact gate

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, 702-705, 899-901, 908-910
4. Form: Python statements
5. Code:

```
    if not (0.0 <= float(stoa_gate_p) <= 1.0):
        raise ValueError(
    [...]
        StoA_j = StoA_j[keep]
[10 non-blank lines]
```

6. As implemented: Each viable link (s, a) is kept iff U < stoa_gate_p, U ~ Uniform[0,1) from rng_g, independently. stoa_gate_p >= 1: no draw, all kept. Values outside [0,1] are refused. The list before the gate is stored as StoA_viable.
7. Stated in: `specs/SPEC.md` Block 8; dossier 01, section 5
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: `--stoa_gate_p`, default 1.0 (off) here; drawn per topology in the sweep when its lower edge is below its upper edge.
10. Existing label: none
11. Notes: The kept list feeds both directions of coupling (RUN-STOA, RUN-ATOS) and the linked mask of RUN-ASTIC.

### TOP-SIC -- astrocyte-neuron pairs of the slow inward current: call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology` -> `ASD_fun_BD_cpp.sic_pairs`, 916-917
4. Form: Python statements
5. Code:

```
    from ASD_fun_BD_cpp import sic_pairs
    SIC_i, SIC_j = sic_pairs(N_pos, A_pos, max_dist=np.inf)   # no cap (author, 2026-11-04)
```

6. As implemented: (SIC_i, SIC_j) = sic_pairs(N_pos, A_pos, max_dist = infinity): SIC_i astrocyte, SIC_j neuron. No draw, no cap, not thinned by the gate, in both topology modes. The rule is in the library.
7. Stated in: `specs/SPEC.md` Block 12; dossier 01, section 7
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906
9. Conditions: none.
10. Existing label: `SIC_SCHEME` (library)
11. Notes: none

### TOP-VPOLY -- finite Voronoi polygons clipped to the arena

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_voronoi_finite_polygons_2d`, `_clip_polygon_to_rect`, `_inside`, `_intersect`, 1579-1640, 1711-1756
4. Form: Python statements
5. Code:

```
def _voronoi_finite_polygons_2d(vor, radius=None):
    """
    [...]
    return (x, y)
[90 non-blank lines]
```

6. As implemented: Infinite Voronoi regions are closed by extending each open ridge along the bisector, away from the mean of the points, by `radius` um; vertices are ordered by angle about their mean; the polygon is clipped to [0, c_max]^2 (Sutherland-Hodgman).
7. Stated in: not found
8. Reached: Full only. Checked: `main()` -> `plot_spatial_layout`, `plot_3d_layered_topology` -> the two drawing helpers; the sweep calls `plot_spatial_layout` (line 1938)
9. Conditions: none.
10. Existing label: none
11. Notes: Doubtful: used for figures only, no saved number depends on it.

### RUN-DEV -- simulator back end

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1057-1060, 1065
4. Form: Python statements
5. Code:

```
    set_device('cpp_standalone', build_on_run=False)
    device = get_device()
    device.reinit()
    device.activate(build_on_run=False)
    start_scope()
```

6. As implemented: Brian2 device cpp_standalone, build_on_run = False, reinitialised; new scope. No Brian2 preference is set in this file.
7. Stated in: dossier 00, section 5
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 22)
9. Conditions: none.
10. Existing label: none
11. Notes: Grouped: these statements always go together. The sweep also gives a build directory.

### RUN-DT -- time step

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, `defaultclock.dt`, 1072
4. Form: Python statements
5. Code:

```
    defaultclock.dt = 0.05 * ms
```

6. As implemented: dt = 0.05 ms for every object without a clock of its own.
7. Stated in: dossier 00, section 5; `specs/SPEC.md` Block 26 (states dt)
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 985)
9. Conditions: none: written in the code, not an option.
10. Existing label: none
11. Notes: Written separately in the sweep. The integration methods and the data types are set in the library, not here.

### RUN-TIME -- duration, compilation and execution of the run

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1182, 1284-1285, 1365
4. Form: Python statements
5. Code:

```
    simtime = args.simtime * second
    net.run(simtime)
    device.build(run=False, directory=None)
    device.run(run_args=run_args)
```

6. As implemented: T = simtime seconds; the network is run once from t = 0 to T; build without running, then one execution of the binary with the parameters of `run_args`. No transient is removed.
7. Stated in: dossier 00, section 5
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1161)
9. Conditions: `--simtime`, default 180 s.
10. Existing label: none
11. Notes: The sweep executes one binary once per parameter vector.

### RUN-NEUNT -- neuron and synapse groups: library call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run` -> `ASD_fun_BD_cpp.Neuronal_Network`, 1188-1195, 1198-1202, 1204
4. Form: Python statements
5. Code:

```
    N, S = Neuronal_Network(
        args.Nn,
    [...]
    sic_on = 'r_sic_tot' in N.variables
[14 non-blank lines]
```

6. As implemented: Neuronal_Network(Nn, Syn_pdist=None, ics=False, Simulated_network=mode, Decay_type="Double_exp", synapse_type="facilitating", conn_prob_=conn_prob, connections=[S_i, S_j], Binomial_fun, syn_positions, sic). The pairs of the topology decide who acts on whom (S_i pre, S_j post). sic_on = the neuron group has the variable r_sic_tot.
7. Stated in: dossier 01, section 1; dossiers 02 and 03 for the content of the groups
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1089)
9. Conditions: `--mode`; `sic` argument of `build_and_run` (None: on in Full mode; False: off).
10. Existing label: none
11. Notes: These fixed arguments select forms inside the library: Decay_type (glutamate decay), synapse_type (parameter set), ics. conn_prob_ is passed and has no effect with explicit pairs. The sweep does not pass `sic` (library default None: the same as here from `main`).

### RUN-POS -- positions of cells and boutons handed to the groups

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1185, 1208-1209, 1225-1226
4. Form: Python statements
5. Code:

```
    syn_positions = np.column_stack([topo['S_x_syn'], topo['S_y_syn']])
    N.x = topo['N_pos'][:, 0] * um
    N.y = topo['N_pos'][:, 1] * um
        Astro.x_astro = topo['A_pos'][:, 0] * um
        Astro.y_astro = topo['A_pos'][:, 1] * um
```

6. As implemented: (x, y) of neurons, astrocytes and synapses = topology positions x 1 um, replacing the positions drawn by the library.
7. Stated in: `specs/SPEC.md` Block 11 (states the override)
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1106); lines 1225-1226 in Full mode
9. Conditions: none.
10. Existing label: none
11. Notes: No statement of this file reads them back; whether a library equation does was not checked (library scope).

### RUN-ASTRO -- astrocyte group and gap junctions: library call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run` -> `ASD_fun_BD_cpp.Astrocyte_Group`, 1217-1218, 1220-1223
4. Form: Python statements
5. Code:

```
        Astro, GJ = Astrocyte_Group(
            args.Na, 'Full',
            ics='steady',
            connections=[topo['GJ_i'], topo['GJ_j']],
            **astro_kw,                      # calcium set, exogenous flux: Block 29
        )
```

6. As implemented: Astrocyte_Group(Na, "Full", ics="steady", connections=[GJ_i, GJ_j], oscillations, exo_flux). The gap-junction pairs decide which astrocytes exchange flux.
7. Stated in: dossier 04, section 2; `specs/SPEC.md` Block 29
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1113)
9. Conditions: `--mode Full`; `--astro_set`, `--astro_exo_flux`.
10. Existing label: none
11. Notes: none

### RUN-GLIO -- gliotransmitter release group: library call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run` -> `ASD_fun_BD_cpp.Gliotransmission`, 1228
4. Form: Python statements
5. Code:

```
        GT = Gliotransmission(args.Na, Astro,
```

6. As implemented: Gliotransmission(Na, Astro, ics="jitter", seed_astro): one release unit per astrocyte, driven by the astrocyte group; ics="jitter" selects the perturbed initial reserve.
7. Stated in: dossier 04, sections 3 and 5
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1123)
9. Conditions: `--mode Full`.
10. Existing label: none
11. Notes: none

### RUN-STOA -- coupling synapse to astrocyte: library call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run` -> `ASD_fun_BD_cpp.Synapse_to_astro`, 1231-1234
4. Form: Python statements
5. Code:

```
        StoA, Connections_list = Synapse_to_astro(
            S, Astro,
            connections=[topo['StoA_i'], topo['StoA_j']],
        )
```

6. As implemented: Synapse_to_astro(S, Astro, connections=[StoA_i, StoA_j]) with the gated links; returns the link list used by the reverse direction.
7. Stated in: dossier 04, section 2; `specs/SPEC.md` Block 10
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1126)
9. Conditions: `--mode Full`.
10. Existing label: none
11. Notes: The rule that combines several synapses (median) is in the library.

### RUN-ATOS -- coupling astrocyte to synapse: library call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run` -> `ASD_fun_BD_cpp.Astro_to_Syn`, 1235
4. Form: Python statements
5. Code:

```
        AtoS = Astro_to_Syn(GT, S, connections=Connections_list)
```

6. As implemented: Astro_to_Syn(GT, S, connections=Connections_list): the same links in the other direction (gliotransmitter of astrocyte a to synapse s).
7. Stated in: dossier 04, section 1; dossier 03, section 4
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1130)
9. Conditions: `--mode Full`.
10. Existing label: none
11. Notes: none

### RUN-SIC -- coupling astrocyte to neuron, slow inward current: library call

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run` -> `ASD_fun_BD_cpp.Astro_to_Neuron_SIC`, 1240-1244
4. Form: Python statements
5. Code:

```
        if sic_on:
            SIC = Astro_to_Neuron_SIC(GT, N, connections=[topo['SIC_i'], topo['SIC_j']])
            n_sic_pairs = int(len(topo['SIC_i']))   # from the pair list, not len(SIC) (standalone)
        else:
            SIC, n_sic_pairs = None, 0
```

6. As implemented: If sic_on: Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j]) and n_sic_pairs = number of pairs; else no object and n_sic_pairs = 0.
7. Stated in: `specs/SPEC.md` Block 12; dossier 04, section 4
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1134)
9. Conditions: `sic_on`: `sic=None` (what `main` passes) on, `sic=False` off.
10. Existing label: `SIC_SCHEME` (library)
11. Notes: The sweep builds it unconditionally in Full mode.

### RUN-NET -- objects of the network

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1213, 1215, 1249-1250, 1252-1255
4. Form: Python statements
5. Code:

```
    net = Network()
    if args.mode == 'Full':
        net.add([N, S, Astro, GJ, GT, StoA, AtoS] + ([SIC] if SIC is not None else [])
                + [SpikesN, SpikesA])
    else:   # Neuronal
        SpikesA = None
        n_sic_pairs = 0
        net.add([N, S, SpikesN])
```

6. As implemented: Full: {N, S, Astro, GJ, GT, StoA, AtoS, SIC (if on), two spike monitors}. Neuronal: {N, S, neuron spike monitor}. The order of updates within a step is Brian2's default schedule with the slots given in the library; none is set here.
7. Stated in: dossier 01, section 1; dossier 00, section 5
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1145)
9. Conditions: `--mode`.
10. Existing label: none
11. Notes: A comment says the object order is the same as in the sweep; the lists agree.

### RUN-ASTIC -- initial state of the astrocytes for this run's parameters

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run` -> `ASD_fun_BD_cpp.astro_driven_ics`, 1340-1344, 1346-1352
4. Form: Python statements
5. Code:

```
        if astro_ic == 'driven':         # SPEC Block 13: the driven initial state
            linked = np.zeros(args.Na, dtype=bool)
    [...]
            })
[12 non-blank lines]
```

6. As implemented: linked_a = (astrocyte a appears in StoA_j after the gate). a_par = the axes named in ASTRO_IC_PARAMS, natural units. (Gamma_A, I, C, h)_a(0) = astro_driven_ics(a_par, linked, phases, calcium set, flux), I and C in umole; given to the binary through run_args and so replacing the state set at build.
7. Stated in: `specs/SPEC.md` Block 13; dossier 04, section 5
8. Reached: Full only. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1254)
9. Conditions: `astro_ic`: "driven" (default, what `main` uses) or "quiescent" (the state set at build is kept).
10. Existing label: `ASTRO_IC_SCHEME` (library)
11. Notes: The reference glutamate drive is the library default (no argument passed). The sweep computes the linked mask and the phases once per topology and the state once per run.

### STA-MFRN -- mean firing rate of the neurons

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `plot_neuronal_raster`; `write_summary`, 1494-1495, 2260-2261
4. Form: Python statements
5. Code:

```
    n_spk   = len(spk_N_t)
    mean_fr = n_spk / (simtime_s * max(Nn, 1))
        f'    Neuronal spikes   : {len(spk_N_t):,}',
        f'    Mean neuron FR    : {len(spk_N_t) / (args.simtime * max(Nn, 1)):.4f} Hz',
```

6. As implemented: r = K/(T max(Nn, 1)) in Hz: K = number of neuronal spikes, T = simtime (s).
7. Stated in: dossier 06, section 2 (R1, for the sweep)
8. Reached: Neuronal and Full. Checked: `main()` lines 2434, 2449. The sweep does not call these functions and has its own estimate in the sidecar
9. Conditions: none.
10. Existing label: none
11. Notes: Written twice in this file. It reaches a figure label and run_summary.txt, not the npz.

### STA-MFRA -- mean event rate of the astrocytes

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `plot_astrocyte_raster`; `write_summary`, 1536-1537, 2262-2264
4. Form: Python statements
5. Code:

```
    n_ev   = len(spk_A_t)
    mean_r = n_ev / (simtime_s * max(Na, 1))
        f'    Astro events      : {len(spk_A_t):,}',
        f'    Mean astro rate   : '
        f'{len(spk_A_t) / (args.simtime * max(Na, 1)):.6f} Hz',
```

6. As implemented: r = K_A/(T max(Na, 1)) in Hz: K_A = number of astrocyte events.
7. Stated in: not found
8. Reached: Neuronal and Full. Checked: `main()` lines 2441 (Full mode), 2449 (both modes)
9. Conditions: none.
10. Existing label: none
11. Notes: Written twice. In Neuronal mode the summary still prints it, with K_A = 0 and Na the option value.

### STA-TRACE -- population rate in time bins

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_add_rate_trace`, 1458-1461
4. Form: Python statements
5. Code:

```
    bins   = np.arange(0.0, simtime_s + bin_s, bin_s)
    counts, _ = np.histogram(spk_t, bins=bins)
    rate   = counts / (bin_s * max(n_units, 1))
    t_c    = 0.5 * (bins[:-1] + bins[1:])
```

6. As implemented: Bins of width w from 0 to T: rate_b = count_b/(w max(n, 1)) Hz, at the bin centre; w = 1 s for neurons, 5 s for astrocytes (set at the calls, lines 1486, 1528).
7. Stated in: not found
8. Reached: Neuronal and Full. Checked: `main()` -> `plot_neuronal_raster` / `plot_astrocyte_raster`; not in the sweep
9. Conditions: drawn only if there is at least one spike.
10. Existing label: none
11. Notes: Doubtful: figure only. The edges come from np.arange(0, T + w, w), so the last bin can extend past T and its rate is still divided by w.

### STA-PEFF -- realised connection probability

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_log_topology`; `write_summary`, 934, 940-941, 2198, 2212-2215
4. Form: Python statements
5. Code:

```
    n_syn  = len(topo['S_i'])
    print(f'         {Nn} neurons     {n_syn} synapses '
          f'(p_actual = {n_syn / max(Nn*(Nn-1), 1):.4f})')
    n_syn  = len(topo['S_i'])
        f'    Synapses          : {n_syn}  '
        f'(p_eff = {n_syn / max(args.Nn*(args.Nn-1), 1):.4f}, '
        + (f'target = {args.conn_prob:.4f})' if args.conn_rule == 'flat'
           else 'rule = weibull)'),
```

6. As implemented: p_eff = n_syn/max(Nn (Nn - 1), 1).
7. Stated in: not found
8. Reached: Neuronal and Full. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906; `write_summary` line 2449
9. Conditions: none.
10. Existing label: none
11. Notes: Written twice here and once in the sweep (`p_eff_actual`, line 1986).

### STA-LINKS -- kept links, and SIC pairs per neuron

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_log_topology`; `write_summary`, 935-936, 944-952, 2199-2200, 2216-2222
4. Form: Python statements
5. Code:

```
    n_gj   = len(topo['GJ_i'])
    n_stoa = len(topo['StoA_i'])
    [...]
           if float(args.stoa_gate_p) < 1.0 else ''),
[20 non-blank lines]
```

6. As implemented: Counts of gap-junction entries (both directions counted), kept and viable StoA links, SIC pairs; SIC pairs per neuron = n_sic/max(Nn, 1).
7. Stated in: `specs/SPEC.md` Blocks 8, 12 (counts)
8. Reached: Full only. Checked: `main()` line 2356 -> `build_topology`; `HPC_main_sweep.py` imports the same function (line 90) and calls it at line 1906; `write_summary` line 2449
9. Conditions: none.
10. Existing label: none
11. Notes: Doubtful: counts for messages and the text summary. "Gap junctions" in the summary counts each pair twice, unlike STA-GJU.

### STA-GJU -- number of distinct gap-junction pairs

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `_count_undirected_pairs`, 1774-1778
4. Form: Python statements
5. Code:

```
def _count_undirected_pairs(I, J):
    seen = set()
    for i, j in zip(I, J):
        seen.add((int(min(i, j)), int(max(i, j))))
    return len(seen)
```

6. As implemented: Number of distinct unordered pairs {i, j} in (GJ_i, GJ_j).
7. Stated in: not found
8. Reached: Full only. Checked: `_topology_summary_str` in the titles of the figures, both drivers
9. Conditions: none.
10. Existing label: none
11. Notes: Doubtful: figure titles only. The same count is written inline at lines 1911-1922 and 2066-2078.

### REC-SPK -- events recorded: neuronal spikes and astrocyte events

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, `Spike_monitor_N`, `Spike_monitor_A`, 1211, 1246, 1376-1384
4. Form: Python statements
5. Code:

```
    SpikesN = SpikeMonitor(N, name='Spike_monitor_N')
        SpikesA = SpikeMonitor(Astro, name='Spike_monitor_A')
    [...]
        spk_A_i = np.array([], dtype=np.int32)
[10 non-blank lines]
```

6. As implemented: All threshold crossings of the groups Neuron and Astrocyte: times in s as float32, indices as int32. Neuronal mode: empty astrocyte arrays.
7. Stated in: dossier 06, section 1
8. Reached: Neuronal and Full. Checked: `main()` line 2399 -> `build_and_run`. `HPC_main_sweep.py` does not call `build_and_run`: `_worker_entry` has its own copy (line 1109)
9. Conditions: `--mode`.
10. Existing label: none
11. Notes: float32 seconds: the rounding of the times grows with t. The sweep refuses runs with non-finite spike times; this file has no such check.

### REC-STATE -- state variables recorded on request

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, `_harvest_record`, 1258-1273, 1401-1426
4. Form: Python statements
5. Code:

```
    if record is not None:
        rec_idx = np.asarray(record.get('neurons', []), dtype=np.int32)
    [...]
    return out
[42 non-blank lines]
```

6. As implemented: Every dt_ms: V (mV), and I_sic (pA), r_sic_tot if the SIC is on, of chosen neurons; every all_dt_ms: I_sic, r_sic_tot of all neurons, C of all astrocytes and G_A of all release units (uM); times and indices of all releases.
7. Stated in: `specs/SPEC.md` Block 12
8. Reached: not called from the main path. Checked: `main()` calls `build_and_run` without `record`; grep: used by `sic_demo.py` line 134 and smoke tests
9. Conditions: `record` argument, default None.
10. Existing label: none
11. Notes: none

### REC-RUN -- fields returned by a run

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_and_run`, 1386-1398
4. Form: Python statements
5. Code:

```
    return dict(
        spk_N_t=spk_N_t, spk_N_i=spk_N_i,
    [...]
    )
[13 non-blank lines]
```

6. As implemented: seed_run_applied = -1 if no run seed, else seed_run; astro_ic label = ASTRO_IC_SCHEME if driven, else "quiescent"; scheme labels are those of the imported library.
7. Stated in: `specs/SPEC.md` Blocks 11, 12, 13, 27
8. Reached: Neuronal and Full. Checked: `main()` line 2399
9. Conditions: `astro_ic`, `sic`, `record`.
10. Existing label: `SIC_SCHEME`, `ASTRO_IC_SCHEME`, `ASYNC_RECEPTOR_SCHEME`
11. Notes: sic_scheme is filled also when the SIC is off; sic_on is returned and is not written by `main`.

### REC-KAST -- record key: astrocyte model

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `astro_model_record_keys`, 221-228
4. Form: Python statements
5. Code:

```
def astro_model_record_keys(mode, astro_set, astro_exo_flux):
    """The astrocyte-model keys of a run's records (SPEC Block 29):
    {'astro_set': 'FM'|'AM', 'astro_exo_flux': 'off'|'on'} in Full mode, {}
    (absent) under Neuronal. A Full-mode record without them comes from a run
    before Block 29: AM, with the flux."""
    if mode == 'Full':
        return {'astro_set': str(astro_set), 'astro_exo_flux': str(astro_exo_flux)}
    return {}
```

6. As implemented: Full: {astro_set, astro_exo_flux}; Neuronal: no key.
7. Stated in: `specs/SPEC.md` Block 29
8. Reached: Full only. Checked: `main()` lines 2418-2429; the sweep imports the same function (npz, json sidecar)
9. Conditions: `--mode`.
10. Existing label: none
11. Notes: A Full record without the keys is read as AM with the flux.

### REC-KASY -- record key: receptor rule of asynchronous release

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `async_receptor_record_keys`, 955-966
4. Form: Python statements
5. Code:

```
def async_receptor_record_keys(scheme):
    """Receptor-rule key of a run's records (SPEC Block 27), as a dict:
    [...]
    return {'async_receptor_scheme': str(scheme)}
[12 non-blank lines]
```

6. As implemented: {async_receptor_scheme: label}; an empty label is refused.
7. Stated in: `specs/SPEC.md` Block 27
8. Reached: Neuronal and Full. Checked: `main()` lines 2418-2429; the sweep imports the same function (npz, json sidecar); also `build_and_run` line 1396
9. Conditions: none.
10. Existing label: `ASYNC_RECEPTOR_SCHEME`
11. Notes: none

### REC-KSIC -- record key: slow inward current

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `sic_record_keys`, 969-977
4. Form: Python statements
5. Code:

```
def sic_record_keys(mode, n_sic_pairs, sic_scheme):
    """Slow-inward-current keys of a run's records (SPEC Block 12), as a dict.
    [...]
    return {}
[9 non-blank lines]
```

6. As implemented: Full: {sic_scheme, n_sic_pairs}; Neuronal: no key.
7. Stated in: `specs/SPEC.md` Block 12
8. Reached: Full only. Checked: `main()` lines 2418-2429; the sweep imports the same function (npz, json sidecar)
9. Conditions: `--mode`.
10. Existing label: `SIC_SCHEME`
11. Notes: none

### REC-KIC -- record key: initial state of the astrocytes

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `astro_ic_record_keys`, 980-986
4. Form: Python statements
5. Code:

```
def astro_ic_record_keys(mode, astro_ic_scheme):
    """The astrocyte-initial-state key of a run's records (SPEC Block 13):
    {'astro_ic': scheme} in Full mode, {} (absent) under Neuronal. A Full-mode
    record without it started from the quiescent state."""
    if mode == 'Full':
        return {'astro_ic': str(astro_ic_scheme)}
    return {}
```

6. As implemented: Full: {astro_ic: label}; Neuronal: no key.
7. Stated in: `specs/SPEC.md` Block 13
8. Reached: Full only. Checked: `main()` lines 2418-2429; the sweep imports the same function (npz, json sidecar)
9. Conditions: `--mode`.
10. Existing label: `ASTRO_IC_SCHEME`
11. Notes: none

### REC-NPZ -- content of iter_0000000.npz

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `main`, `RNG_SCHEME`, 513, 2403-2430
4. Form: Python statements
5. Code:

```
RNG_SCHEME = 'v2-2026-11-04'       # recorded with every run (Block 11)
    npz_path = os.path.join(args.out_dir, 'iter_0000000.npz')
    [...]
    )
[29 non-blank lines]
```

6. As implemented: params (38 values, natural units), spk_N_t, spk_N_i, spk_A_t, spk_A_i, seed_run (-1: no reseed), seed_build, seed_ic_astro, seed_device, rng_scheme, and the four groups of keys above.
7. Stated in: `specs/SPEC.md` Block 11 (records)
8. Reached: Neuronal and Full. Checked: `main()`; the sweep writes its own set (line 1382)
9. Conditions: none.
10. Existing label: `RNG_SCHEME`
11. Notes: Not in this file's npz: simtime, dt, Nn, Na, mode, topology options, stoa_gate_p, seed_neuron, seed_synapse, seed_astro, seed_stoa_gate, seed_ic_neuron, seed_ic_synapse. run_summary.txt has simtime, mode, Nn, Na, conn_rule and its parameters, stoa_gate_p (if < 1) and the option seeds, but not topology_mode, gj_max_dist or seed_stoa_gate.

### REC-TOPO -- content of topology.npz

3. File, symbol, lines: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `build_topology`, `save_topology`, 919-927, 989-994
4. Form: Python statements
5. Code:

```
    topo = dict(
        N_pos=N_pos,
    [...]
    return path
[15 non-blank lines]
```

6. As implemented: N_pos, A_pos (um), S_i, S_j, S_x_syn, S_y_syn, GJ_i, GJ_j, StoA_i, StoA_j (after the gate), StoA_viable_i, StoA_viable_j (before it), SIC_i, SIC_j.
7. Stated in: dossier 01, section 10; `specs/SPEC.md` Blocks 8, 12
8. Reached: Neuronal and Full. Checked: `main()` line 2380; sweep line 1937
9. Conditions: none.
10. Existing label: none
11. Notes: none

## Switches

| Switch | Default | What each value does | Units |
|---|---|---|---|
| `--mode` | Full | Full: neurons, synapses, astrocytes and their links. Neuronal: neurons and synapses only | TOP-NEUR, TOP-CALL, RUN-NEUNT, RUN-NET, all Full-only units, REC-K* |
| `--astro_set` | FM | FM or AM: calcium parameter set of the astrocytes (values in the library) | REG-ASTRO, RUN-ASTRO, RUN-ASTIC, REC-KAST |
| `--astro_exo_flux` | off | on: the exogenous IP3 flux is in the astrocyte equations and axis 23 is passed. off: neither; `--I_bias` is refused | REG-ASTRO, REG-CLI, REG-MIB, RUN-ASTRO, RUN-ASTIC, REC-KAST |
| `--conn_rule` | flat | flat: TOP-FLAT. weibull: TOP-WEIB | TOP-FLAT, TOP-WEIB, RNG-TOPO |
| `--conn_periodic` | off | on: minimum-image distances in the weibull kernel (library) | TOP-WEIB |
| `--topology_mode` | wallach | wallach: TOP-GJVOR and TOP-SANEA. distance: TOP-GJDST and TOP-SAGAU | those four |
| `--stoa_gate_p` | 1.0 | below 1: links thinned at random. 1: no draw | TOP-GATE, RNG-GATE |
| `seed_stoa_gate` (option, default 71; argument of `build_topology`, default None) | 71 | an integer: its own generator. None: seed made from seed_astro and seed_synapse (not reached) | RNG-GATE |
| `--density`, `--density_astro` | None | given: cell numbers from areal densities. None: `--Nn`, `--Na`; density alone keeps the ratio Na:Nn | TOP-SIZEN, TOP-SIZEA |
| `--syn_pdist_csv`, `--lib_dir` | None | which table of bouton distances. `--lib_dir` is also put on the import path at line 1078, just before the library is imported in `build_and_run`. In Full mode or with `--conn_rule weibull`, `build_topology` has already imported `ASD_fun_BD_cpp` by then (lines 737, 844, 866, 916) from the path in force before that, so the later import returns that module and `--lib_dir` does not change it | TOP-PSRC, TOP-PDIST, every RUN unit that calls the library |
| `--seed_run` | None | given: binary reseeded before the run, and checked. None: the run continues the stream of the build seed | RNG-VALID, RNG-INST, RNG-RESEED, RNG-APPLY |
| `sic` (argument of `build_and_run`) | None | None: SIC on in Full mode. False: off. Not on the command line; False is used by `sic_demo.py` and tests | RUN-NEUNT, RUN-SIC, REG-MSIC |
| `astro_ic` (argument of `build_and_run`) | driven | driven: RUN-ASTIC. quiescent: the state set at build by the library is kept. Not on the command line; quiescent is used by tests | RUN-ASTIC, REC-RUN |
| `record` (argument of `build_and_run`) | None | a dict adds state monitors. Changes what is recorded | REC-STATE |
| Fixed arguments of library calls: `Decay_type="Double_exp"`, `synapse_type="facilitating"`, `ics=False` (neurons), `ics="steady"` (astrocytes), `ics="jitter"` (release) | as written | select one of several forms inside the library; not options here | RUN-NEUNT, RUN-ASTRO, RUN-GLIO |

No environment variable is read by this file. `REFRACTORY_CLAMP` does not occur in it, and it has no branch that accepts a library without `ASYNC_RECEPTOR_SCHEME`: the import at lines 1079-1086 fails without it.

## Duplicates

- RNG-BINOM: three texts here (Python, Cython, C++, lines 1109-1180) and three in the sweep (from line 1013). A further C++ text in `smoke_test_async_receptors.py` line 137. Older copies in other folders were found by grep and not compared.
- REG-MSYN, REG-MNEU, REG-MAST, REG-MIB, REG-MSIC: a second copy in the sweep, `_worker_entry` (from line 1191). Compared line by line: same indices and units.
- RUN-DEV, RUN-DT, RUN-TIME, RUN-NEUNT, RUN-POS, RUN-ASTRO, RUN-GLIO, RUN-STOA, RUN-ATOS, RUN-SIC, RUN-NET, RUN-ASTIC, RNG-BUILD, RNG-ICS, RNG-BIAS, REC-SPK: a second copy in the sweep, `_worker_entry`. Differences seen: network key; run seed always installed; `sic` not passed; SIC built without the test on `sic_on`; build directory.
- RNG-BIAS: also in the library, line 1421.
- TOP-PDIST, TOP-BREJ, TOP-BPOS: a second form in the library, `sample_distance_from_soma` and `get_synapse_coordinates` (lines 4304, 4340); differences in the notes of these units.
- REG-GROUP: the sweep redefines the groups (line 176) and `resolve_sweep_group`.
- REG-ASTRO: the two defaults are also in the library.
- STA-MFRN, STA-MFRA, STA-PEFF, STA-GJU: written two or three times in this file (lines in the units).
- Copies of the whole file, not read: `hpc/Phenomenological_finalv1/Giulia/HPC_single_run.py`, `hpc/Multiple Sweeps/HPC_single_run.py`, `hpc/Single Test Run/HPC_single_run.py`, `hpc/Single Test Run/TEST TIME/HPC_single_run_test.py`.

## Not reached

- REC-STATE: `main` passes no `record`.
- In REG-GROUP: the groups `neuron`, `neuron_synapse`, `all` and `resolve_sweep_group` of this file (redefined by the sweep, unused by the single run).
- In RNG-GATE: the branch for `seed_stoa_gate` None.
- In RUN-SIC, RUN-ASTIC: the branches `sic=False`, `astro_ic="quiescent"`.
- In RNG-BINOM: the Python and Cython texts are not what the cpp_standalone device runs.
- Reached only when a non-default option is given: TOP-WEIB, TOP-GJDST, TOP-SAGAU, TOP-GATE (its draw) and RNG-GATE, REG-MIB; in the single run also RNG-RESEED, RNG-INST, RNG-APPLY.

## Plumbing ranges

| Lines | What |
|---|---|
| 1-59 | header, imports |
| 101-103 | comment |
| 104-143 | parameter table `NOMINAL_PARAMS` (nominal value of each axis; no unit) |
| 144-151 | comments |
| 190-196 | comments |
| 199-212 | argument parsing |
| 219-220 | blank |
| 229-414 | argument parsing (defaults of the options; quoted under the units and Switches) |
| 439-475 | comments, docstring, signature |
| 488-511 | message, return, comments |
| 517-521 | comments |
| 537-542 | exception class |
| 563-564 | blank |
| 572-573 | blank |
| 599-600 | blank |
| 619-701 | comments, signature, docstring, import |
| 706-709 | message, timer |
| 713-714 | comment |
| 716-721 | comments |
| 742-751 | error for an unknown rule, count, comments |
| 766 | blank |
| 769 | blank |
| 778 | blank |
| 786 | blank |
| 788 | blank |
| 799 | blank |
| 804-809 | message (count of midpoint fallbacks, not recorded) |
| 825 | message |
| 827-828 | comment |
| 830-839 | error for an unknown topology_mode |
| 859-860 | comment |
| 890-898 | comments |
| 911-915 | comments |
| 918 | blank |
| 928-933 | message, return |
| 937-939 | counts and message |
| 942-943 | message |
| 953-954 | blank |
| 967-968 | blank |
| 978-979 | blank |
| 987-988 | blank |
| 995-1039 | comments, signature, docstring |
| 1041-1056 | argument checks, imports |
| 1061-1064 | logging |
| 1066-1068 | comments |
| 1073-1108 | message, library import, comments |
| 1181 | blank |
| 1183-1184 | comment |
| 1186-1187 | comment |
| 1205-1207 | comments |
| 1210 | blank |
| 1212 | blank |
| 1214 | blank |
| 1216 | comment |
| 1224 | comment |
| 1227 | blank |
| 1230 | blank |
| 1236-1239 | comments |
| 1245 | blank |
| 1247-1248 | comment |
| 1251 | blank |
| 1256-1257 | comment |
| 1274-1275 | comment |
| 1280-1283 | message, timer |
| 1286-1290 | timer, message, opening of the dict |
| 1320-1322 | comments |
| 1353-1362 | message, timer, comments |
| 1369-1375 | wall-clock ratio, message |
| 1385 | blank |
| 1399-1400 | blank |
| 1427-1457 | colours, axis style |
| 1462-1493 | plotting |
| 1496-1535 | plotting |
| 1538-1578 | plotting, colours |
| 1641-1710 | plotting (Voronoi overlay) |
| 1757-1773 | text for figure titles |
| 1779-2197 | plotting of the topology |
| 2201-2211 | text summary |
| 2223-2259 | text summary |
| 2265-2286 | text summary, file writing |
| 2311-2317 | docstring |
| 2330-2346 | column check, argument parsing, output directory |
| 2350-2355 | comments, table loading call, timer |
| 2379-2402 | timer, saving, plots, call of build_and_run |
| 2431-2458 | plots, summary, entry point |

The partition was checked by script: every non-blank line is in exactly one unit or one plumbing range.

## Open questions

1. The assembly, the parameter mapping, the time step and the Binomial sampler exist twice, here and in the sweep. One code for both texts, or one code per text?
2. RNG-BINOM has three texts in three languages. One code, or one per text? I listed one because they are registered as one function.
3. Calls of the library that decide a pathway (TOP-WEIB, TOP-GJVOR, TOP-SANEA, TOP-SIC, RUN-*) overlap in meaning with the units of the library scouts. They are kept here as "who is connected, with which arguments"; whether each needs its own code is to be decided when the parts are merged.
4. Doubtful units: TOP-CALL, TOP-PSRC, TOP-VPOLY, STA-TRACE, STA-LINKS, STA-GJU.
5. Not checked: whether `seed()` of Brian2's C++ generator also clears a stored normal deviate. If it did not, the first membrane-noise draw after the reseed could depend on what was drawn before. This is in Brian2's source, which is not installed here.
6. The mapping writes `umole` and `mmole` (amounts) for axes labelled uM and mM. I recorded the units as written; the convention was not traced through the library.
7. `--lib_dir` acts on the model library only in Neuronal mode with flat wiring (see Switches; read from the order of the imports, not run). Is that known?
8. The table `synapse_pdist.csv` decides the bouton distances and is data outside this file. Does it get an identification of its own?
