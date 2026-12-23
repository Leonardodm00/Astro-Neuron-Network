# Inventory: hpc/Phenomenological_finalv1/HPC_main_sweep.py (whole file)

Commit: 88de37e94536937e21a0a177d99029ddd454338b. Lines read: 1-2147. Lines not read: none.

Line numbers in the code blocks are added; the text after them is verbatim. v_k is component k of the parameter vector in natural units, theta_k the same in the inference coordinate. "Reached" was checked by following the calls from `main()`; no simulation was run. Every line of the file belongs to exactly one unit, parameter table or plumbing range (checked by a script). Not covered: the inside of the functions imported from `HPC_single_run.py` and `ASD_fun_BD_cpp.py`.

## Summary table

| Stem | Name | File:lines | Symbol | Form | Reached | Existing label |
|---|---|---|---|---|---|---|
| REG-REPAIR | Repair of a short registry imported from HPC_single_run | HPC_main_sweep.py:115-138 | module level, executed at import | Python statements | Neuronal and Full | none |
| REG-GROUP | Sweep groups (which axes are free) and their look-up | HPC_main_sweep.py:149-190 | module level, executed at import; _grp(), resolve_sweep_group() | Python statements | Neuronal and Full | none |
| PRI-LOGAX | Rule that decides which axes are log-sampled | HPC_main_sweep.py:509-513, 606-609 | module level, executed at import; LOG_PARAMS | Python statements | Neuronal and Full | none |
| PRI-THBOX | Prior box in theta coordinates | HPC_main_sweep.py:614-629 | LOG_BASE, _compute_param_bounds_theta(), PARAM_BOUNDS_THETA | Python statements | Neuronal and Full | LOG_BASE = 'natural' (recorded as log_transform) |
| PRI-TONAT | Transform theta to natural units | HPC_main_sweep.py:632-639, 671-673, 2001-2003 | theta_to_natural(); import-time assert; main() | Python statements | Neuronal and Full | none |
| PRI-TOTHET | Transform natural units to theta | HPC_main_sweep.py:642-649 | natural_to_theta() | Python statements | Neuronal and Full | none |
| PRI-DRAW | Draw of the parameter vectors | HPC_main_sweep.py:652-658, 1998-2000 | sample_theta(); main() | Python statements | Neuronal and Full | none |
| PRI-SHIM | Deprecated natural-unit draw | HPC_main_sweep.py:661-666 | sample_param_vector() | Python statements | not called from the main path | none |
| PRI-FREEZE | Freezing of the axes outside the sweep group | HPC_main_sweep.py:1766-1768, 2011-2013 | main() | Python statements | Neuronal and Full | none |
| PRI-KERDRW | Draw of the distance-kernel parameters | HPC_main_sweep.py:567-568, 1878-1883 | sample_kernel_vector(); main() | Python statements | Neuronal and Full | none |
| PRI-KERBOX | Overrides of the kernel box | HPC_main_sweep.py:575-589, 1833 | _apply_kernel_overrides(); main() | Python statements | Neuronal and Full | none |
| PRI-CONNP | Draw of the connection probability | HPC_main_sweep.py:1866-1870 | main() | Python statements | Neuronal and Full | none |
| PRI-GATEP | Draw of the astrocyte contact gate | HPC_main_sweep.py:1890-1896 | main() | Python statements | Neuronal and Full | none |
| RNG-MASTER | Master seed and master generator | HPC_main_sweep.py:1700-1708, 1774, 1829 | _resolve_seed_master(); main() | Python statements | Neuronal and Full | none |
| RNG-TOPO | Seed root of a topology | HPC_main_sweep.py:1897 | main() | Python statements | Neuronal and Full | none |
| RNG-TOPOFF | Seeds of the topology builder | HPC_main_sweep.py:1898-1901 | main() | Python statements | Neuronal and Full | none |
| RNG-NET | Network-level seeds of the worker | HPC_main_sweep.py:949-953, 984 | _worker_entry() | Python statements | Neuronal and Full | RNG_SCHEME (imported) |
| RNG-RUN | Draw and validation of the run seeds | HPC_main_sweep.py:954-957, 2015 | main(); _worker_entry() | Python statements | Neuronal and Full | RNG_SCHEME |
| RNG-APPLY | Application of the run seed inside the binary | HPC_main_sweep.py:1156-1157, 1246 | _worker_entry() | Python statements | Neuronal and Full | RNG_SCHEME, RUN_SEED_HOLDER |
| SWP-NWORK | Number of workers and simulations per topology | HPC_main_sweep.py:1686-1697, 1773, 1844 | _resolve_n_workers(); main() | Python statements | Neuronal and Full | none |
| SWP-POP | Population sizes from the density | HPC_main_sweep.py:1778-1780 | main() | Python statements | Neuronal and Full | none |
| SWP-TOPO | Build of one topology | HPC_main_sweep.py:1826, 1906-1929 | main() | Python statements | Neuronal and Full | none |
| SWP-CHUNK | Assignment of runs to workers | HPC_main_sweep.py:2033-2036, 2049-2053 | main() | Python statements | Neuronal and Full | none |
| SWP-DEVICE | Brian2 standalone device, one build per worker and topology | HPC_main_sweep.py:972-975, 980, 1161-1162 | _worker_entry() | Python statements | Neuronal and Full | none |
| SWP-DT | Time step | HPC_main_sweep.py:985 | _worker_entry() | Python statements | Neuronal and Full | none |
| SWP-BINOM | Binomial sampler of the asynchronous release (three implementations) | HPC_main_sweep.py:1013-1083 | _worker_entry(); _binom_py, Binomial_fun | Python statements / Cython snippet in a string / C++ snippet in a string | Neuronal and Full | none |
| SWP-NEUR | Call that builds neurons and synapses | HPC_main_sweep.py:1089-1104 | _worker_entry() | Python statements | Neuronal and Full | ASYNC_RECEPTOR_SCHEME (imported, recorded) |
| SWP-BIAS | Per-neuron bias pattern | HPC_main_sweep.py:1105 | _worker_entry() | a Brian2 code string (initial-value expression) | Neuronal and Full | none |
| SWP-POS | Positions taken from the topology | HPC_main_sweep.py:1086, 1106-1107, 1120-1121 | _worker_entry() | Python statements | Neuronal and Full | none |
| SWP-ASTMOD | Choice of the astrocyte model and build of the astrocytes | HPC_main_sweep.py:959-961, 1113-1119 | _worker_entry() | Python statements | Full only | none |
| SWP-GLIO | Build of the gliotransmitter release units | HPC_main_sweep.py:1123-1124 | _worker_entry() | Python statements | Full only | none |
| SWP-STOA | Coupling synapse to astrocyte: link table | HPC_main_sweep.py:1126-1129 | _worker_entry() | Python statements | Full only | none |
| SWP-ATOS | Coupling astrocyte to synapse: link table | HPC_main_sweep.py:1130 | _worker_entry() | Python statements | Full only | none |
| SWP-SIC | Coupling astrocyte to neuron: slow-inward-current pairs | HPC_main_sweep.py:1134-1135 | _worker_entry() | Python statements | Full only | SIC_SCHEME |
| SWP-LINKED | Linked astrocytes and their phases | HPC_main_sweep.py:1140-1142 | _worker_entry() | Python statements | Full only | ASTRO_IC_SCHEME |
| SWP-NET | Objects of the network | HPC_main_sweep.py:1109-1110, 1112, 1144-1149 | _worker_entry() | Python statements | Neuronal and Full | none |
| SWP-ARGNEU | Mapping parameter vector to neuron and synapse variables | HPC_main_sweep.py:1186-1218 | _worker_entry() | Python statements | Neuronal and Full | none |
| SWP-ARGAST | Mapping parameter vector to astrocyte, release and SIC variables | HPC_main_sweep.py:1222-1235 | _worker_entry() | Python statements | Full only | none |
| SWP-ARGEXO | Set-point of the exogenous IP3 flux | HPC_main_sweep.py:1236-1237 | _worker_entry() | Python statements | Full only, and not at the defaults (needs --astro_exo_flux on) | none |
| SWP-ASTIC | Initial state of the astrocytes per run | HPC_main_sweep.py:1249-1260 | _worker_entry() | Python statements | Full only | ASTRO_IC_SCHEME |
| SWP-RUN | Simulated duration and execution of a run | HPC_main_sweep.py:1085, 1262 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-SPIKES | Spike trains taken from a run | HPC_main_sweep.py:1267-1274 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-NSPK | Numbers of spikes and events | HPC_main_sweep.py:1480-1481 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-RATE | Mean firing rate | HPC_main_sweep.py:1424, 1482 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-NRATE | Rate of each neuron | HPC_main_sweep.py:1434-1437 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-RATECV | Dispersion of the rates across neurons | HPC_main_sweep.py:1438 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-ACTIVE | Fraction of active neurons | HPC_main_sweep.py:1439 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-ISICV | Mean variability of the inter-spike intervals | HPC_main_sweep.py:1441-1450 | _worker_entry() | Python statements | Neuronal and Full | none |
| STA-ASTRO | Mean astrocyte event rate | HPC_main_sweep.py:1425, 1486-1489 | _worker_entry() | Python statements | Neuronal and Full (None under Neuronal) | none |
| STA-TOPO | Counts and realised connection density of the topology | HPC_main_sweep.py:1947, 1978-1986 | main() | Python statements | Neuronal and Full | none |
| KEEP-NONFIN | Discard of runs with non-finite spike times | HPC_main_sweep.py:1280-1289 | _worker_entry() | Python statements | Neuronal and Full | none |
| KEEP-SEED | Refusal of a run whose seed was not applied, and stop of the sweep | HPC_main_sweep.py:1263, 1332-1348, 2107-2108, 2134-2139 | _worker_entry(); main() | Python statements | Neuronal and Full | RNG_SCHEME |
| KEEP-DISC | Discard of a failed run | HPC_main_sweep.py:1291-1326, 1371 | _worker_entry() | Python statements | Neuronal and Full | none |
| KEEP-ABORT | Abandonment of a chunk after consecutive failures | HPC_main_sweep.py:1181-1182, 1354-1370, 1374 | _worker_entry() | Python statements | Neuronal and Full | none |
| KEEP-CRASH | Loss of a chunk when the worker itself fails | HPC_main_sweep.py:1521-1531 | _worker_entry_wrapped() | Python statements | Neuronal and Full | none |
| KEEP-TOPO | Skipping of a topology that fails to build | HPC_main_sweep.py:1930-1934 | main() | Python statements | Neuronal and Full | none |
| KEEP-MIXAST | Refusal of a campaign folder with another astrocyte model | HPC_main_sweep.py:721-754, 1785 | _job_astro_model(), refuse_mixed_astro_models(); main() | Python statements | Neuronal and Full (returns at once under Neuronal) | none |
| KEEP-OLDMAN | Refusal to rebuild the manifest of an older Full task | HPC_main_sweep.py:836-840 | rebuild_manifest() | Python statements | Neuronal and Full | none |
| REC-CONN | Connectivity keys written with a run | HPC_main_sweep.py:229-232, 246-252 | CONN_AXES_BY_RULE, conn_record_keys() | Python statements | Neuronal and Full | none |
| REC-GATE | Contact-gate key written with a run | HPC_main_sweep.py:263-265 | stoa_gate_record_keys() | Python statements | Neuronal and Full | none |
| REC-AXES | Declaration of swept, consumed, fixed and inert axes | HPC_main_sweep.py:281-410 | build_axis_declaration() | Python statements | Neuronal and Full | schema_version 1 |
| REC-NPZ | Content of a run file (npz) | HPC_main_sweep.py:1378-1421 | _worker_entry() | Python statements | Neuronal and Full | RNG_SCHEME, SIC_SCHEME, ASTRO_IC_SCHEME, ASYNC_RECEPTOR_SCHEME are written here |
| REC-SIDE | Content of the run sidecar (json) | HPC_main_sweep.py:1452-1479, 1483-1485, 1490-1495 | _worker_entry() | Python statements | Neuronal and Full | as REC-NPZ |
| REC-MANIF | Content of the manifest | HPC_main_sweep.py:822-835, 841-885 | rebuild_manifest() | Python statements | Neuronal and Full | manifest_version = 7 |

## Units

### REG-REPAIR -- Repair of a short registry imported from HPC_single_run

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, module level, executed at import, lines 115-138
4. Form: Python statements
5. Lines:

```python
115: PARAM_NAMES    = list(PARAM_NAMES)
116: PARAM_UNITS    = list(PARAM_UNITS)
     ... (24 lines)
138:     "registry must be 38-D (names/units/nominal); check HPC_single_run.py"
```

6. Rule: PARAM_NAMES, PARAM_UNITS, NOMINAL_PARAMS := copies of those of HPC_single_run. If a name is missing it is appended with unit and nominal: I_inj (pA, 4.0; at the same time nominal[12] := 2.0 mV, nominal[13] := -51.0 mV, nominal[30] := 1.15 nS), Cm (pF, 17.25), O_N (1/(uM*s), 0.003), g_sic (nS, 40.6). Then assert that the three have length 38.
7. Stated in: SPEC Blocks 8, 12 (stale-registry repair)
8. Reached: Neuronal and Full. How checked: module level, executed at import; with the current HPC_single_run.py all four names are present, so only the copies and the assert take effect
9. Conditions: each repair only when its name is absent from the imported registry
10. Existing label: none
11. Notes: Repeats names, units and nominals that HPC_single_run.py 60-143 defines. The comment at 109-113 speaks of a "35-D" registry with "frozen nominals VT=-48, gL=0.9"; the code asserts 38 and holds VT -51.0, gL 1.15 (both in the repair branch and in the box).

### REG-GROUP -- Sweep groups (which axes are free) and their look-up

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, module level, executed at import; _grp(), resolve_sweep_group(), lines 149-190
4. Form: Python statements
5. Lines:

```python
149: _FROZEN = {'DeltaT', 'VT', 'gL'}
150: _idx    = {name: i for i, name in enumerate(PARAM_NAMES)}
     ... (42 lines)
190:     return sorted(SWEEP_GROUPS[name])
```

6. Rule: F = {DeltaT, VT, gL}. neuron = {Sigma, gbarA, delta_gA, tauA, VA, DeltaA, VR, I_inj, Cm} (literal list); synapse = imported group 'synapse' minus F; astro = imported group 'astro' minus F; neuron_synapse = neuron U synapse; tripartite = neuron U synapse U (astro minus {I_Theta, omega_I}); all = neuron U synapse U astro. Each is the sorted list of indices; sizes 9, 14, 11, 23, 32, 34 (read off the lists). An unknown group name raises ValueError. The free set is A = group(--sweep_group); I_bias (23) is in no group.
7. Stated in: SPEC Blocks 8, 29; docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2
8. Reached: Neuronal and Full. How checked: resolve_sweep_group called in main() 1766
9. Conditions: --sweep_group, default 'all'
10. Existing label: none
11. Notes: A second definition of SWEEP_GROUPS and resolve_sweep_group of HPC_single_run.py (152-190), which it overrides here; 'tripartite' exists only here. The neuron list and the frozen set are written again as literals; synapse and astro follow the imported lists. Help text of --sweep_group (1654) says 'neuron' has 10 axes; the code has 9.

### PRI-LOGAX -- Rule that decides which axes are log-sampled

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, module level, executed at import; LOG_PARAMS, lines 509-513, 606-609
4. Form: Python statements
5. Lines:

```python
509: LOG_PARAMS = {
510:     int(k) for k in range(N_DIMS)
     ... (5 lines)
513: }
606: for _k in LOG_PARAMS:
607:     assert PARAM_BOUNDS[_k, 0] > 0.0, (
     ... (4 lines)
609:         f"{PARAM_BOUNDS[_k, 0]}; cannot log-transform.")
```

6. Rule: axis k is log iff lo_k > 0 and hi_k > 0 and log10(hi_k/lo_k) >= 1.0 (bounds in natural units). Lines 606-609 assert lo_k > 0 for the selected axes. With the boxes of this commit: 28 log axes; linear are 0 Sigma, 12, 13, 23 I_bias, 28 U_A, 30, 31 VA, 33 VR, 34 I_inj, 35 Cm.
7. Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2; SPEC Block 18 (rule restated)
8. Reached: Neuronal and Full. How checked: module level, executed at import; used by the theta transforms and the axis declaration
9. Conditions: follows the boxes: editing a row can flip an axis. Two overrides are commented out (596, 603). LindaColloDUP campaign copies are patched with LOG_PARAMS.discard(0) (SPEC Block 18), not this file
10. Existing label: none
11. Notes: 28 counted by evaluating the rule on the parsed table. Axes that span exactly one decade (U_max, alpha_syn, x0, I_Theta) depend on the comparison >= 1.0 in floating point; they evaluate as log here.

### PRI-THBOX -- Prior box in theta coordinates

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, LOG_BASE, _compute_param_bounds_theta(), PARAM_BOUNDS_THETA, lines 614-629
4. Form: Python statements
5. Lines:

```python
614: LOG_BASE = 'natural'
615: 
     ... (16 lines)
629: PARAM_BOUNDS_THETA = _compute_param_bounds_theta()
```

6. Rule: [lo_k, hi_k]_theta = [ln lo_k, ln hi_k] on log axes; = [lo_k, hi_k] on the others. LOG_BASE = 'natural' is a label written to the manifest; the code calls np.log regardless of it.
7. Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2 ("Inference coordinate")
8. Reached: Neuronal and Full. How checked: module level, executed at import; read by sample_theta
9. Conditions: none
10. Existing label: LOG_BASE = 'natural' (recorded as log_transform)
11. Notes: none

### PRI-TONAT -- Transform theta to natural units

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, theta_to_natural(); import-time assert; main(), lines 632-639, 671-673, 2001-2003
4. Form: Python statements
5. Lines:

```python
632: def theta_to_natural(theta: np.ndarray) -> np.ndarray:
633:     """Invert the theta parametrisation to NATURAL units for the simulator:
     ... (8 lines)
639:     return nat
671: assert np.allclose(theta_to_natural(PARAM_BOUNDS_THETA[:, 0]), PARAM_BOUNDS[:, 0]) \
672:    and np.allclose(theta_to_natural(PARAM_BOUNDS_THETA[:, 1]), PARAM_BOUNDS[:, 1]), \
673:     "theta<->natural inversion is inconsistent with PARAM_BOUNDS"
2001:         param_matrix = np.array(
2002:             [theta_to_natural(th) for th in theta_matrix]
2003:         )
```

6. Rule: v_k = exp(theta_k) on log axes, v_k = theta_k on the others (v_k in the unit of the registry). Applied to every drawn row. The assert at import checks v(theta box) = PARAM_BOUNDS at both edges (np.allclose).
7. Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2 ("Inference coordinate")
8. Reached: Neuronal and Full. How checked: main() 2001-2003
9. Conditions: none
10. Existing label: none
11. Notes: none

### PRI-TOTHET -- Transform natural units to theta

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, natural_to_theta(), lines 642-649
4. Form: Python statements
5. Lines:

```python
642: def natural_to_theta(nat: np.ndarray) -> np.ndarray:
643:     """Inverse of theta_to_natural: theta = ln(value) on log-axes, identity on
644:     linear axes. Used to freeze inactive sweep-group axes at NOMINAL_PARAMS in a
645:     coordinate consistent with the stored theta SBI label."""
646:     th = np.asarray(nat, dtype=np.float64).copy()
647:     for k in LOG_PARAMS:
648:         th[k] = np.log(th[k])
649:     return th
```

6. Rule: theta_k = ln v_k on log axes, theta_k = v_k on the others.
7. Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2
8. Reached: Neuronal and Full. How checked: main() 1768, on NOMINAL_PARAMS
9. Conditions: none
10. Existing label: none
11. Notes: Inverse of PRI-TONAT.

### PRI-DRAW -- Draw of the parameter vectors

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, sample_theta(); main(), lines 652-658, 1998-2000
4. Form: Python statements
5. Lines:

```python
652: def sample_theta(rng: np.random.Generator) -> np.ndarray:
653:     """Draw a single 30-D vector in theta (inference) coordinates: uniform in
     ... (7 lines)
658:     return rng.uniform(PARAM_BOUNDS_THETA[:, 0], PARAM_BOUNDS_THETA[:, 1])
1998:         theta_matrix = np.array(
1999:             [sample_theta(master_rng) for _ in range(sims_per_topo)]
2000:         )
```

6. Rule: theta_k ~ Uniform[lo_k, hi_k)_theta, independent over k = 0..37 and over the rows; log-uniform in natural units on log axes. Rows per topology = sims_per_topo. ALL 38 axes are drawn, the frozen ones included (point boxes and inactive axes also use the stream), then PRI-FREEZE overwrites the inactive ones.
7. Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2
8. Reached: Neuronal and Full. How checked: main() 1998-2000, generator master_rng (RNG-MASTER)
9. Conditions: none
10. Existing label: none
11. Notes: Docstring says "30-D vector"; the code draws 38.

### PRI-SHIM -- Deprecated natural-unit draw

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, sample_param_vector(), lines 661-666
4. Form: Python statements
5. Lines:

```python
661: def sample_param_vector(rng: np.random.Generator) -> np.ndarray:
662:     """DEPRECATED backward-compat shim. Returns a NATURAL-unit draw, equal in
663:     distribution to the legacy sampler (log-uniform is base-independent). New
664:     code should use sample_theta() + theta_to_natural() so the theta label can
665:     be stored alongside the natural-unit vector."""
666:     return theta_to_natural(sample_theta(rng))
```

6. Rule: returns theta_to_natural(sample_theta(rng)).
7. Stated in: not found
8. Reached: not called from the main path. How checked: grep over the checkout for sample_param_vector: in *.py only definitions (this file and three older copies)
9. Conditions: none
10. Existing label: none
11. Notes: none

### PRI-FREEZE -- Freezing of the axes outside the sweep group

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1766-1768, 2011-2013
4. Form: Python statements
5. Lines:

```python
1766:     active_idx    = resolve_sweep_group(args.sweep_group)
1767:     inactive_idx  = sorted(set(range(N_DIMS)) - set(active_idx))
1768:     nominal_theta = natural_to_theta(np.asarray(NOMINAL_PARAMS, dtype=np.float64))
2011:         if inactive_idx:
2012:             param_matrix[:, inactive_idx] = NOMINAL_PARAMS[inactive_idx]
2013:             theta_matrix[:, inactive_idx] = nominal_theta[inactive_idx]
```

6. Rule: I = {0..37} minus A. For k in I and every row: v_k := NOMINAL_PARAMS[k], theta_k := natural_to_theta(NOMINAL_PARAMS)[k]. Axes in A keep their draw.
7. Stated in: SPEC Block 4 (campaign freeze list, a patch), Block 8; docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: --sweep_group (default all)
10. Existing label: none
11. Notes: There is NO `_apply_freeze` and no --freeze option in this file. They are inserted into campaign copies by apply_freeze_patch.py (in LindaColloDUP/, GiuliaGate/, LindaColloDUP_Full/): `active_idx = _apply_freeze(args.freeze, active_idx)` after line 1766; NAME=VALUE overwrites NOMINAL_PARAMS and removes the axis from A. The patches are outside this scope. The nominal I_inj (4.0 pA) lies outside its own box [4.5, 7.5] pA.

### PRI-KERDRW -- Draw of the distance-kernel parameters

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, sample_kernel_vector(); main(), lines 567-568, 1878-1883
4. Form: Python statements
5. Lines:

```python
567:     b = KERNEL_BOUNDS if bounds is None else bounds
568:     return rng.uniform(b[:, 0], b[:, 1])
1878:         if args.conn_rule == 'weibull':
1879:             p0_k, d0_k, beta_k = (
1880:                 float(v) for v in sample_kernel_vector(master_rng, kernel_bounds)
1881:             )
1882:         else:
1883:             p0_k = d0_k = beta_k = float('nan')   # recorded, but unused for wiring
```

6. Rule: (p0_conn [-], d0_conn [um], beta_conn [-]) ~ independent Uniform[lo_j, hi_j), one draw per topology; under conn_rule flat all three := NaN and nothing is drawn.
7. Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 3 (named as not used by the campaigns)
8. Reached: Neuronal and Full. How checked: main() 1878-1883
9. Conditions: --conn_rule weibull (default flat)
10. Existing label: none
11. Notes: Kernel formula p(d) = p0*exp(-(d/d0)**beta) appears here only in comments (518) and help (1581); it is computed in build_topology.

### PRI-KERBOX -- Overrides of the kernel box

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _apply_kernel_overrides(); main(), lines 575-589, 1833
4. Form: Python statements
5. Lines:

```python
575:     b = KERNEL_BOUNDS.copy()
576:     for row, (lo_attr, hi_attr) in enumerate(
     ... (15 lines)
589:     return b
1833:     kernel_bounds = _apply_kernel_overrides(args)
```

6. Rule: box := copy of KERNEL_BOUNDS; each of --p0_lo/_hi, --d0_lo/_hi, --beta_lo/_hi that is not None replaces its edge; lo > hi raises ValueError.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: main() 1833 (computed in every run, used only under weibull)
9. Conditions: six options, default None
10. Existing label: none
11. Notes: build_axis_declaration (335-339) records KERNEL_BOUNDS, not the overridden box: with an override, the recorded low/high of the three axes differ from the box drawn from. launch flags themselves are in job_args.json.

### PRI-CONNP -- Draw of the connection probability

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1866-1870
4. Form: Python statements
5. Lines:

```python
1866:         if args.conn_rule == 'flat':
1867:             conn_prob   = float(master_rng.uniform(args.conn_prob_lo,
1868:                                                    args.conn_prob_hi))
1869:         else:
1870:             conn_prob   = CONN_PROB_LIBRARY_DEFAULT     # never read; see above
```

6. Rule: flat: conn_prob ~ Uniform[conn_prob_lo, conn_prob_hi), one per topology, first draw of the topology from master_rng. weibull: conn_prob := CONN_PROB_LIBRARY_DEFAULT = 0.107, no draw.
7. Stated in: SPEC Block 8; docs/project/ANN_model_dossier/01_network_architecture.md section 3
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: --conn_rule (default flat); --conn_prob_lo 0.1, --conn_prob_hi 0.6
10. Existing label: none
11. Notes: lo > hi or bounds outside [0,1] are not checked here. 0.107 is copied from get_Synparam (ASD_fun_BD_cpp.py:794), kept in step by hand (comment 225).

### PRI-GATEP -- Draw of the astrocyte contact gate

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1890-1896
4. Form: Python statements
5. Lines:

```python
1890:         if args.mode == 'Full' and float(args.stoa_gate_lo) < float(args.stoa_gate_hi):
1891:             stoa_gate_p_k = float(master_rng.uniform(args.stoa_gate_lo,
1892:                                                      args.stoa_gate_hi))
1893:         elif args.mode == 'Full':
1894:             stoa_gate_p_k = float(args.stoa_gate_lo)    # fixed (lo == hi)
1895:         else:
1896:             stoa_gate_p_k = 1.0                         # never read; see decl.
```

6. Rule: Full and lo < hi: stoa_gate_p ~ Uniform[stoa_gate_lo, stoa_gate_hi), one per topology. Full and otherwise: stoa_gate_p := stoa_gate_lo, no draw. Neuronal: := 1.0, no draw.
7. Stated in: SPEC Block 8; docs/project/ANN_model_dossier/01_network_architecture.md section 5
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: --mode; --stoa_gate_lo, --stoa_gate_hi, default 1.0 each (gate off)
10. Existing label: none
11. Notes: The check 0 <= lo <= hi <= 1 is in REC-AXES (359-363), which runs before the loop. The gate itself (the Bernoulli keep per link) is in build_topology.

### RNG-MASTER -- Master seed and master generator

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _resolve_seed_master(); main(), lines 1700-1708, 1774, 1829
4. Form: Python statements
5. Lines:

```python
1700: def _resolve_seed_master(args) -> int:
1701:     if args.seed_master is not None:
     ... (9 lines)
1708:     return int.from_bytes(os.urandom(4), 'little') % (2**31 - 1)
1774:     seed_master = _resolve_seed_master(args)
1829:     master_rng = np.random.default_rng(seed_master)
```

6. Rule: seed_master = --seed_master if given; else, if the head h of PBS_JOBID (before the first '.') is all digits, (h * 1000003) mod (2^31 - 1); else 4 bytes of os.urandom (little endian) mod (2^31 - 1). master_rng = numpy default_rng(seed_master).
7. Stated in: SPEC Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, 01_network_architecture.md section 9 (parent side, in part)
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: --seed_master (default None), PBS_JOBID
10. Existing label: none
11. Notes: ORDER OF DRAWS from this one stream, per topology: conn_prob (flat) or the three kernel values (weibull); stoa_gate_p (Full, lo<hi); topo_seed_base; the 38 x sims_per_topo theta values; sims_per_topo run seeds. So the number of workers and of vectors per worker, the rule and the gate all shift the later topologies. When a topology fails to build (KEEP-TOPO), its theta and run-seed draws are not made, so the later topologies shift too. The help text says "Default: derived from PBS_JOBID"; the os.urandom fallback is not in the help.

### RNG-TOPO -- Seed root of a topology

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1897
4. Form: Python statements
5. Lines:

```python
1897:         topo_seed_base  = int(master_rng.integers(0, 2**31 - 1))
```

6. Rule: topo_seed_base ~ integer uniform on {0, ..., 2^31 - 2}, from master_rng, one per topology.
7. Stated in: SPEC Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, 01_network_architecture.md section 9
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: none
10. Existing label: none
11. Notes: none

### RNG-TOPOFF -- Seeds of the topology builder

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1898-1901
4. Form: Python statements
5. Lines:

```python
1898:         seed_neuron_k   = (topo_seed_base + args.seed_neuron)  % (2**31 - 1)
1899:         seed_synapse_k  = (topo_seed_base + args.seed_synapse) % (2**31 - 1)
1900:         seed_astro_k    = (topo_seed_base + args.seed_astro)   % (2**31 - 1)
1901:         seed_gate_k     = (topo_seed_base + args.seed_stoa_gate) % (2**31 - 1)
```

6. Rule: s_x = (topo_seed_base + offset_x) mod (2^31 - 1), offsets seed_neuron 39, seed_synapse 35, seed_astro 60, seed_stoa_gate 71 (defaults).
7. Stated in: SPEC Blocks 8, 11
8. Reached: Neuronal and Full. How checked: main(), passed to build_topology
9. Conditions: --seed_neuron 39, --seed_synapse 35, --seed_astro 60, --seed_stoa_gate 71
10. Existing label: none
11. Notes: In HPC_single_run.main the raw CLI integers are passed without a base. cli_dict (2027-2029) also carries the three raw offsets to the worker; the worker reads none of them (grep of cli[...]).

### RNG-NET -- Network-level seeds of the worker

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 949-953, 984
4. Form: Python statements
5. Lines:

```python
949:     if 'topo_seed_base' not in pack:
950:         raise KeyError("pack has no 'topo_seed_base': the network-level seeds "
951:                        "cannot be derived (SPEC Block 11)")
952:     topo_seed_base = int(pack['topo_seed_base'])
953:     net_seeds      = derive_network_seeds(cli['seed_device'], topo_seed_base)
984:     devices.device.seed(net_seeds['seed_build'])
```

6. Rule: {seed_build, seed_ic_neuron, seed_ic_synapse, seed_ic_astro} = derive_network_seeds(seed_device, topo_seed_base) (formula in HPC_single_run); Brian2 device.seed(seed_build) before any group exists. A pack without topo_seed_base raises KeyError.
7. Stated in: SPEC Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, 01_network_architecture.md section 9
8. Reached: Neuronal and Full. How checked: worker; also derived again for the topology record (1965-1966)
9. Conditions: --seed_device, default 50
10. Existing label: RNG_SCHEME (imported)
11. Notes: Governs V(0), bias_unit in the binary and the numpy astrocyte draws. HPC_single_run.build_and_run does the same with key 0.

### RNG-RUN -- Draw and validation of the run seeds

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(); _worker_entry(), lines 954-957, 2015
4. Form: Python statements
5. Lines:

```python
954:     seed_runs      = [validate_run_seed(s) for s in seed_runs]
955:     if len(seed_runs) != len(params_list):
956:         raise ValueError('pack has %d seed_runs for %d parameter vectors'
957:                          % (len(seed_runs), len(params_list)))
2015:         seed_runs = master_rng.integers(0, 2**31 - 1, size=sims_per_topo)
```

6. Rule: seed_run_s ~ integer uniform on {0, ..., 2^31 - 2}, sims_per_topo of them, from master_rng after the theta rows. The worker validates each (validate_run_seed) and requires as many seeds as vectors, else ValueError.
7. Stated in: SPEC Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, 01_network_architecture.md section 9
8. Reached: Neuronal and Full. How checked: main() 2015; worker 954-957
9. Conditions: none
10. Existing label: RNG_SCHEME
11. Notes: none

### RNG-APPLY -- Application of the run seed inside the binary

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1156-1157, 1246
4. Form: Python statements
5. Lines:

```python
1156:     SeedHolder = install_run_seed(device, NeuronGroup)
1157:     net.add(SeedHolder)
1246:         run_args[net[RUN_SEED_HOLDER].run_seed] = int(seed_run)
```

6. Rule: holder group installed after the last initial value and before net.run(); for each run run_args[Run_seed_holder.run_seed] := seed_run. The reseed code is in HPC_single_run.install_run_seed.
7. Stated in: SPEC Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, 01_network_architecture.md section 9
8. Reached: Neuronal and Full. How checked: worker, every run
9. Conditions: none
10. Existing label: RNG_SCHEME, RUN_SEED_HOLDER
11. Notes: In the single run the holder is installed only when --seed_run is given; here always.

### SWP-NWORK -- Number of workers and simulations per topology

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _resolve_n_workers(); main(), lines 1686-1697, 1773, 1844
4. Form: Python statements
5. Lines:

```python
1686: def _resolve_n_workers(args) -> int:
1687:     if args.n_workers is not None and args.n_workers > 0:
     ... (12 lines)
1697:     return int(os.cpu_count() or 1)
1773:     n_workers   = _resolve_n_workers(args)
1844:     sims_per_topo = n_workers * args.n_params_per_worker
```

6. Rule: n_workers = --n_workers if > 0; else the first positive integer among PBS_NCPUS, PBS_NP, OMP_NUM_THREADS; else os.cpu_count() or 1. sims_per_topo = n_workers * n_params_per_worker.
7. Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 9 (runs per topology)
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: --n_workers (None), --n_params_per_worker (1), environment
10. Existing label: none
11. Notes: Not only plumbing: it fixes how many vectors share a topology and shifts the random stream. The help (1560) omits PBS_NP.

### SWP-POP -- Population sizes from the density

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1778-1780
4. Form: Python statements
5. Lines:

```python
1778:     args.Nn, args.Na = resolve_population_from_density(
1779:         args.Nn, args.Na, args.c_max,
1780:         density=args.density, density_astro=args.density_astro)
```

6. Rule: (Nn, Na) := resolve_population_from_density(Nn, Na, c_max, density, density_astro) (formula in HPC_single_run); unchanged if --density is None.
7. Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 2
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: --density None, --density_astro None, --Nn 100, --Na 43, --c_max 1100 um
10. Existing label: none
11. Notes: Call only. Same call in HPC_single_run.main.

### SWP-TOPO -- Build of one topology

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1826, 1906-1929
4. Form: Python statements
5. Lines:

```python
1826:     syn_prob_csv = _resolve_syn_pdist_csv(args)
1906:             topo = build_topology(
1907:                 Nn=args.Nn,
     ... (24 lines)
1929:             )
```

6. Rule: topo = build_topology(...) with this topology's conn_prob or kernel, gate probability and four seeds; Na := 0 in mode Neuronal; the bouton PDF table comes from _resolve_syn_pdist_csv.
7. Stated in: SPEC Block 8; docs/project/ANN_model_dossier/01_network_architecture.md
8. Reached: Neuronal and Full. How checked: main(), once per topology in the parent
9. Conditions: --mode, --conn_rule, --conn_periodic (off), --topology_mode (wallach), --displ_bias 15 um, --gj_dist 200, --gj_max_dist 150, --stoa_cutoff 70, --stoa_sigma 200 um
10. Existing label: none
11. Notes: Call only; every rule of the geometry is in HPC_single_run.build_topology.

### SWP-CHUNK -- Assignment of runs to workers

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 2033-2036, 2049-2053
4. Form: Python statements
5. Lines:

```python
2033:         for w in range(n_workers):
2034:             chunk_idxs = list(range(w, sims_per_topo, n_workers))
     ... (4 lines)
2036:                 continue
2049:                 'params_list':  [param_matrix[i] for i in chunk_idxs],
2050:                 'theta_list':   [theta_matrix[i] for i in chunk_idxs],
     ... (5 lines)
2053:                 'topo_seed_base': int(topo_seed_base),   # SPEC Block 11
```

6. Rule: worker w gets the row indices {w, w + n_workers, w + 2 n_workers, ...} < sims_per_topo, with their theta, params and seed_run; iter_idx is the row index within the topology.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: none
10. Existing label: none
11. Notes: Grouped: the index rule and the arrays it picks. Decides which runs share a binary and the order in it, which matters for KEEP-ABORT.

### SWP-DEVICE -- Brian2 standalone device, one build per worker and topology

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 972-975, 980, 1161-1162
4. Form: Python statements
5. Lines:

```python
972:     set_device('cpp_standalone', build_on_run=False, directory=worker_scratch)
973:     device = get_device()
974:     device.reinit()
975:     device.activate(build_on_run=False)
980:     start_scope()
1161:     net.run(simtime)
1162:     device.build(run=False, directory=None)
```

6. Rule: device cpp_standalone, build_on_run=False, reinit, activate; start_scope; after all objects are added: net.run(simtime) then device.build(run=False), once; all runs of the chunk reuse the binary.
7. Stated in: docs/project/ANN_model_dossier/00_README_index.md section 5
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: none
10. Existing label: none
11. Notes: Same sequence in HPC_single_run.build_and_run (1057-1065 and 1284-1285), there without an explicit directory. No thread count or compiler preference is set in this file.

### SWP-DT -- Time step

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 985
4. Form: Python statements
5. Lines:

```python
985:     defaultclock.dt = 0.05 * ms
```

6. Rule: dt = 0.05 ms, the default clock of every object.
7. Stated in: docs/project/ANN_model_dossier/00_README_index.md section 5
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: none
10. Existing label: none
11. Notes: Hard-coded; same literal at HPC_single_run.py:1072. The integration methods are chosen in ASD_fun_BD_cpp.py, not here.

### SWP-BINOM -- Binomial sampler of the asynchronous release (three implementations)

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(); _binom_py, Binomial_fun, lines 1013-1083
4. Form: Python statements | Cython snippet in a string | C++ snippet in a string
5. Lines:

```python
1013:     def _binom_py(n, p, _vectorisation_idx):
1014:         n = int(n)
     ... (71 lines)
1083:     )
```

6. Rule: k ~ Binomial(n, p) by inversion with one uniform. n <= 0 or p <= 0: 0. p >= 1: n. Else q = 1-p, r = p/q, pmf_0 = q^n, cdf_0 = pmf_0, U = rand(); while U > cdf and k < n: k += 1, pmf := pmf*((n-k+1)/k)*r (new k), cdf := cdf + pmf; return k. Python: n = int(n), pmf_0 = q**n, U from np.random.rand. Cython and C++: argument n is a C int (truncation), pmf_0 by a loop of n products, U from Brian2's rand.
7. Stated in: SPEC Blocks 8, 27 and section 8; docs/project/ANN_model_dossier/03_synapse_model.md section 1
8. Reached: Neuronal and Full. How checked: passed to Neuronal_Network, which calls it in the synapse equations; the C++ version is the one compiled under cpp_standalone (the other two are not reached there)
9. Conditions: implementation selected by the Brian2 code-generation target (cpp here)
10. Existing label: none
11. Notes: Grouped: three forms of one algorithm that must change together (or give each a sub-entry). Written a second time in HPC_single_run.py 1109-1181. The comment (1001) states pmf_{k+1} = pmf_k (n-k)/(k+1) p/(1-p), the same recurrence with a shifted index. No clipping when rounding leaves cdf < U at k = n: k stops at n.

### SWP-NEUR -- Call that builds neurons and synapses

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1089-1104
4. Form: Python statements
5. Lines:

```python
1089:     N, S = Neuronal_Network(
1090:         cli['Nn'],
     ... (16 lines)
1104:     )
```

6. Rule: N, S = Neuronal_Network(Nn, ics=False, Simulated_network=mode, Decay_type='Double_exp', synapse_type='facilitating', conn_prob_=conn_prob, network seeds, explicit edge list (S_i, S_j), Binomial_fun, bouton positions).
7. Stated in: SPEC Blocks 8, 11, 26
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: --mode; the options Decay_type and synapse_type select equation forms inside the library and are fixed here
10. Existing label: ASYNC_RECEPTOR_SCHEME (imported, recorded)
11. Notes: Same call in HPC_single_run.build_and_run 1188-1202, there with the extra argument sic=sic (None by default).

### SWP-BIAS -- Per-neuron bias pattern

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1105
4. Form: a Brian2 code string (initial-value expression)
5. Lines:

```python
1105:     N.bias_unit = '(rand() - 0.5)'   # FROZEN per-neuron unit pattern; I_inj scale set via run_args
```

6. Rule: bias_unit_i = U_i - 0.5, U_i ~ Uniform[0,1), one per neuron, drawn in the binary before the run from seed_build; dimensionless. The current is I_inj*bias_unit in the library's equation.
7. Stated in: SPEC Block 11; docs/project/ANN_model_dossier/02_neuron_model.md section 2
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: none
10. Existing label: none
11. Notes: THREE places: ASD_fun_BD_cpp.Neuronal_Network sets the same expression as a default (executed first, then overwritten by this second draw, so the binary draws it twice), HPC_single_run.py:1203 and here.

### SWP-POS -- Positions taken from the topology

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1086, 1106-1107, 1120-1121
4. Form: Python statements
5. Lines:

```python
1086:     syn_positions = np.column_stack([topo['S_x_syn'], topo['S_y_syn']])
1106:     N.x = topo['N_pos'][:, 0] * um
1107:     N.y = topo['N_pos'][:, 1] * um
1120:         Astro.x_astro = topo['A_pos'][:, 0] * um
1121:         Astro.y_astro = topo['A_pos'][:, 1] * um
```

6. Rule: bouton positions = columns (S_x_syn, S_y_syn); N.x, N.y = N_pos*um; Astro.x_astro, y_astro = A_pos*um. They overwrite the positions the library draws.
7. Stated in: SPEC Block 11
8. Reached: Neuronal and Full. How checked: worker; astrocyte lines in Full only
9. Conditions: none
10. Existing label: none
11. Notes: Same in HPC_single_run.build_and_run. Whether any run-time equation reads positions was not checked (library scope).

### SWP-ASTMOD -- Choice of the astrocyte model and build of the astrocytes

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 959-961, 1113-1119
4. Form: Python statements
5. Lines:

```python
959:     astro_set      = cli.get('astro_set', ASTRO_SET_DEFAULT)
960:     astro_exo_flux = cli.get('astro_exo_flux', ASTRO_EXO_FLUX_DEFAULT)
961:     astro_kw       = astro_model_kwargs(astro_set, astro_exo_flux)
1113:         Astro, GJ = Astrocyte_Group(
1114:             cli['Na'], 'Full',
     ... (7 lines)
1119:         )
```

6. Rule: astro_kw = {oscillations: astro_set, exo_flux: (astro_exo_flux == 'on')}; Astro, GJ = Astrocyte_Group(Na, 'Full', seed_ic_astro, ics='steady', connections=(GJ_i, GJ_j), **astro_kw).
7. Stated in: SPEC Block 29
8. Reached: Full only. How checked: worker, branch 1112; lines 959-961 run in both modes without effect under Neuronal
9. Conditions: --astro_set 'FM' (FM|AM), --astro_exo_flux 'off' (off|on); --mode
10. Existing label: none
11. Notes: ics='steady' is then overridden per run by SWP-ASTIC for Gamma_A, I, C, h.

### SWP-GLIO -- Build of the gliotransmitter release units

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1123-1124
4. Form: Python statements
5. Lines:

```python
1123:         GT = Gliotransmission(cli['Na'], Astro,
1124:                               ics='jitter', seed_astro=net_seeds['seed_ic_astro'])
```

6. Rule: GT = Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro).
7. Stated in: SPEC Block 11
8. Reached: Full only. How checked: worker, branch 1112
9. Conditions: --mode
10. Existing label: none
11. Notes: none

### SWP-STOA -- Coupling synapse to astrocyte: link table

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1126-1129
4. Form: Python statements
5. Lines:

```python
1126:         StoA, Connections_list = Synapse_to_astro(
1127:             S, Astro,
1128:             connections=[topo['StoA_i'], topo['StoA_j']],
1129:         )
```

6. Rule: links (synapse StoA_i[m] -> astrocyte StoA_j[m]) from the topology, after the contact gate; StoA, Connections_list = Synapse_to_astro(S, Astro, ...).
7. Stated in: SPEC Blocks 8, 10
8. Reached: Full only. How checked: worker, branch 1112
9. Conditions: --mode; gate
10. Existing label: none
11. Notes: Coupling. The rule of the drive is in the library.

### SWP-ATOS -- Coupling astrocyte to synapse: link table

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1130
4. Form: Python statements
5. Lines:

```python
1130:         AtoS = Astro_to_Syn(GT, S, connections=Connections_list)
```

6. Rule: AtoS = Astro_to_Syn(GT, S, connections=Connections_list): the same link list returned by Synapse_to_astro, used for the opposite direction.
7. Stated in: SPEC Block 8
8. Reached: Full only. How checked: worker, branch 1112
9. Conditions: --mode; gate
10. Existing label: none
11. Notes: Coupling. So the gate closes both directions together.

### SWP-SIC -- Coupling astrocyte to neuron: slow-inward-current pairs

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1134-1135
4. Form: Python statements
5. Lines:

```python
1134:         SIC = Astro_to_Neuron_SIC(GT, N, connections=[topo['SIC_i'], topo['SIC_j']])
1135:         n_sic_pairs = int(len(topo['SIC_i']))   # from the pair list, not len(SIC) (standalone)
```

6. Rule: SIC = Astro_to_Neuron_SIC(GT, N, connections=(SIC_i, SIC_j)); n_sic_pairs = len(SIC_i).
7. Stated in: SPEC Block 12
8. Reached: Full only. How checked: worker, branch 1112
9. Conditions: --mode; no switch to turn it off here
10. Existing label: SIC_SCHEME
11. Notes: The single run can omit it (build_and_run(sic=False)); the sweep cannot.

### SWP-LINKED -- Linked astrocytes and their phases

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1140-1142
4. Form: Python statements
5. Lines:

```python
1140:         astro_linked = np.zeros(int(cli['Na']), dtype=bool)
1141:         astro_linked[np.unique(np.asarray(topo['StoA_j'], dtype=np.int64))] = True
1142:         astro_phases = astro_ic_phases(int(cli['Na']), net_seeds['seed_ic_astro'])
```

6. Rule: linked_a = 1 if a is in unique(StoA_j), else 0 (after the gate); phases = astro_ic_phases(Na, seed_ic_astro).
7. Stated in: SPEC Block 13
8. Reached: Full only. How checked: worker, branch 1112
9. Conditions: --mode
10. Existing label: ASTRO_IC_SCHEME
11. Notes: Same in HPC_single_run.py 1341-1346, there computed per call.

### SWP-NET -- Objects of the network

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1109-1110, 1112, 1144-1149
4. Form: Python statements
5. Lines:

```python
1109:     SpikesN = SpikeMonitor(N, name='Spike_monitor_N')
1110:     net = Network()
1112:     if cli['mode'] == 'Full':
1144:         SpikesA = SpikeMonitor(Astro, name='Spike_monitor_A')
1145:         net.add([N, S, Astro, GJ, GT, StoA, AtoS, SIC, SpikesN, SpikesA])
     ... (6 lines)
1149:         net.add([N, S, SpikesN])
```

6. Rule: Full: N, S, Astro, GJ, GT, StoA, AtoS, SIC and the spike monitors of N and Astro; Neuronal: N, S and the spike monitor of N. (The seed holder is added by RNG-APPLY.)
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: --mode, default 'Full'
10. Existing label: none
11. Notes: No schedule is set in this file; the order of operations within a step comes from when/order in the library and Brian2 defaults. Whether the order in net.add matters was not checked (brian2 is not installed here).

### SWP-ARGNEU -- Mapping parameter vector to neuron and synapse variables

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1186-1218
4. Form: Python statements
5. Lines:

```python
1186:         params = np.asarray(params, dtype=np.float64)   # NATURAL units (run_args)
1187:         theta  = np.asarray(theta,  dtype=np.float64)   # inference label (stored)
     ... (33 lines)
1218:         }
```

6. Rule: Synapse: U_0_ar=v5; Umax=v6/ms; U_0_sr=v7; Omega_f_sr=v8/s; Omega_f_ar=v9/s; Omega_d=v10/s; alpha_syn=v11; EC50_ampa=v2 mmole; EC50_nmda=v3 mmole; x0=v17; O_G=v18/(umole s); Omega_G=v19/s. Neuron: sigma=v0 mV; gbarA=v1 nS; tauA=v4 ms; DeltaT=v12 mV; VT=v13 mV; delta_gA=v16 nS; gl=v30 nS; VA=v31 mV; DeltaA=v32 mV; VR=v33 mV; g_ampa=v14 nS; g_nmda=v15 nS; I_inj=v34 pA; Cm=v35 pF. One value for all elements of the group.
7. Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2
8. Reached: Neuronal and Full. How checked: worker, every run
9. Conditions: none
10. Existing label: none
11. Notes: Indices are literal integers, not looked up by name. Same table in HPC_single_run.py 1290-1319. alpha_syn, O_G and Omega_G are written in both modes; under Neuronal no equation reads them (see REC-AXES). Molar quantities are carried as mmole/umole (amount), not concentration units.

### SWP-ARGAST -- Mapping parameter vector to astrocyte, release and SIC variables

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1222-1235
4. Form: Python statements
5. Lines:

```python
1222:         if cli['mode'] == 'Full':
1223:             run_args.update({
     ... (14 lines)
1235:             })
```

6. Rule: Astrocyte: O_beta=v20 umole/s; O_3K=v21 umole/s; Omega_5P=v22/s; F=v24 umole/s; I_Theta=v25 umole; omega_I=v26 umole; O_N=v36/(umole s). Gliot_release: C_Theta=v27 umole; U_A=v28; G_T=v29 mmole. Neuron: g_sic=v37 nS.
7. Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2; SPEC Block 12
8. Reached: Full only. How checked: worker, branch 1222
9. Conditions: --mode
10. Existing label: none
11. Notes: Same table in HPC_single_run.py 1324-1339; there g_sic is set only when the SIC is on.

### SWP-ARGEXO -- Set-point of the exogenous IP3 flux

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1236-1237
4. Form: Python statements
5. Lines:

```python
1236:             if astro_kw['exo_flux']:     # SPEC Block 29: axis 23, read only with the flux on
1237:                 run_args[net['Astrocyte'].I_bias] = params[23] * umole
```

6. Rule: Astrocyte.I_bias = v23 umole, only with the flux on.
7. Stated in: SPEC Block 29
8. Reached: Full only, and not at the defaults (needs --astro_exo_flux on). How checked: worker, branch 1236
9. Conditions: --astro_exo_flux, default 'off'
10. Existing label: none
11. Notes: v23 is always the nominal 0.8 uM: I_bias is in no sweep group. Same at HPC_single_run.py:1336-1337.

### SWP-ASTIC -- Initial state of the astrocytes per run

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1249-1260
4. Form: Python statements
5. Lines:

```python
1249:             if cli['mode'] == 'Full':
1250:                 # SPEC Block 13: every astrocyte starts from the driven state
     ... (12 lines)
1260:                 })
```

6. Rule: par = {name: v[name] for name in ASTRO_IC_PARAMS}; (Gamma_A, I, C, h)(0) = astro_driven_ics(par, linked, phases, **astro_kw), I and C in umole, set through run_args.
7. Stated in: SPEC Block 13
8. Reached: Full only. How checked: worker, branch 1249, inside the try block: a failure discards the run
9. Conditions: --mode
10. Existing label: ASTRO_IC_SCHEME
11. Notes: Same in HPC_single_run.py 1340-1352, where astro_ic='quiescent' can switch it off; no such option here.

### SWP-RUN -- Simulated duration and execution of a run

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1085, 1262
4. Form: Python statements
5. Lines:

```python
1085:     simtime = cli['simtime'] * second
1262:             device.run(run_args=run_args)
```

6. Rule: simtime = --simtime * second; device.run(run_args) starts the binary from the build-time state with this run's values. No part of the run is discarded.
7. Stated in: docs/project/ANN_model_dossier/00_README_index.md section 5
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: --simtime, default 180 s
10. Existing label: none
11. Notes: none

### STA-SPIKES -- Spike trains taken from a run

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1267-1274
4. Form: Python statements
5. Lines:

```python
1267:             spk_N_t = np.asarray(net['Spike_monitor_N'].t / second, dtype=np.float32)
1268:             spk_N_i = np.asarray(net['Spike_monitor_N'].i,          dtype=np.int32)
1269:             if SpikesA is not None:
1270:                 spk_A_t = np.asarray(net['Spike_monitor_A'].t / second, dtype=np.float32)
1271:                 spk_A_i = np.asarray(net['Spike_monitor_A'].i,          dtype=np.int32)
1272:             else:
1273:                 spk_A_t = np.array([], dtype=np.float32)
1274:                 spk_A_i = np.array([], dtype=np.int32)
```

6. Rule: spk_N_t = t/second as float32, spk_N_i as int32; the same for astrocyte events in Full; empty arrays under Neuronal.
7. Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md section 1
8. Reached: Neuronal and Full. How checked: worker, every run
9. Conditions: --mode
10. Existing label: none
11. Notes: float32 rounding of times precedes every statistic below and the finiteness check. Same at HPC_single_run.py 1376-1384.

### STA-NSPK -- Numbers of spikes and events

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1480-1481
4. Form: Python statements
5. Lines:

```python
1480:             'n_neuronal_spikes':  int(len(spk_N_t)),
1481:             'n_astrocyte_events': int(len(spk_A_t)),
```

6. Rule: n_neuronal_spikes = K_N; n_astrocyte_events = K_A.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker, sidecar
9. Conditions: none
10. Existing label: none
11. Notes: none

### STA-RATE -- Mean firing rate

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1424, 1482
4. Form: Python statements
5. Lines:

```python
1424:         Nn = int(cli['Nn'])
1482:             'mean_FR_Hz':         float(len(spk_N_t) / (cli['simtime'] * max(Nn, 1))),
```

6. Rule: mean_FR_Hz = K_N / (T * max(Nn, 1)), T = simtime in s, all neurons, silent ones included.
7. Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md section 2 (R1)
8. Reached: Neuronal and Full. How checked: worker, sidecar
9. Conditions: none
10. Existing label: none
11. Notes: Equal to _mu_rate of STA-NRATE by another formula.

### STA-NRATE -- Rate of each neuron

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1434-1437
4. Form: Python statements
5. Lines:

```python
1434:         _T_sim   = float(cli['simtime'])
1435:         _counts  = np.bincount(spk_N_i, minlength=Nn).astype(np.float64)   # per-neuron, incl. zeros
1436:         _rates   = _counts / _T_sim                                        # Hz per neuron
1437:         _mu_rate = float(_rates.mean())
```

6. Rule: K_i = number of spikes of neuron i, i = 0..Nn-1, zeros included; r_i = K_i / T [Hz]; mu = mean_i r_i.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: none
10. Existing label: none
11. Notes: none

### STA-RATECV -- Dispersion of the rates across neurons

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1438
4. Form: Python statements
5. Lines:

```python
1438:         _across_cell_rate_cv = float(_rates.std() / _mu_rate) if _mu_rate > 0 else 0.0
```

6. Rule: across_cell_rate_cv = std_i(r_i) / mu, population std (ddof 0); 0.0 if mu = 0.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker, sidecar
9. Conditions: none
10. Existing label: none
11. Notes: SAME NAME, OTHER FORMULA in burst_metrics.py (148-156, 479): std with ddof 1 there, ddof 0 here; NaN there, 0.0 here, when the mean rate is 0.

### STA-ACTIVE -- Fraction of active neurons

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1439
4. Form: Python statements
5. Lines:

```python
1439:         _frac_active         = float((_rates > 0.1).mean())
```

6. Rule: frac_active = (1/Nn) * #{i : r_i > 0.1 Hz}, strict inequality.
7. Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md section 2 (R1); SPEC Block 14
8. Reached: Neuronal and Full. How checked: worker, sidecar
9. Conditions: none
10. Existing label: none
11. Notes: Threshold 0.1 Hz hard-coded. SAME NAME, OTHER FORMULA in burst_metrics.py (478, 480): there a neuron is active when it has at least one spike.

### STA-ISICV -- Mean variability of the inter-spike intervals

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1441-1450
4. Form: Python statements
5. Lines:

```python
1441:         _isi_cvs = []
1442:         _order   = np.argsort(spk_N_i, kind='stable')
     ... (10 lines)
1450:         _mean_isi_cv = float(np.mean(_isi_cvs)) if _isi_cvs else 0.0
```

6. Rule: for each neuron with >= 3 spikes: d = differences of its sorted times, CV = std(d)/mean(d) (ddof 0), kept if mean(d) > 0; mean_isi_cv = mean of the kept CVs, 0.0 if none.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker, sidecar
9. Conditions: none
10. Existing label: none
11. Notes: Computed on float32 times. The minimum of 3 spikes is hard-coded.

### STA-ASTRO -- Mean astrocyte event rate

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1425, 1486-1489
4. Form: Python statements
5. Lines:

```python
1425:         Na = int(cli['Na']) if cli['mode'] == 'Full' else 0
1486:             'mean_astro_rate_Hz': (
1487:                 float(len(spk_A_t) / (cli['simtime'] * max(Na, 1)))
1488:                 if cli['mode'] == 'Full' and Na > 0 else None
1489:             ),
```

6. Rule: mean_astro_rate_Hz = K_A / (T * max(Na, 1)) in Full with Na > 0; None otherwise. Na := 0 under Neuronal.
7. Stated in: not found
8. Reached: Neuronal and Full (None under Neuronal). How checked: worker, sidecar
9. Conditions: --mode
10. Existing label: none
11. Notes: none

### STA-TOPO -- Counts and realised connection density of the topology

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1947, 1978-1986
4. Form: Python statements
5. Lines:

```python
1947:         Na_eff = int(args.Na) if args.mode == 'Full' else 0
1978:             'n_synapses':        int(len(topo['S_i'])),
1979:             'n_gj_links':        int(len(topo['GJ_i'])),
     ... (9 lines)
1986:             'p_eff_actual':      float(len(topo['S_i']) / max(args.Nn * (args.Nn - 1), 1)),
```

6. Rule: numbers of synapses, gap-junction links, kept and viable StoA links, SIC pairs (Full only); p_eff_actual = n_synapses / max(Nn*(Nn-1), 1).
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: main(), topology_meta.json
9. Conditions: --mode for n_sic_pairs
10. Existing label: none
11. Notes: p_eff is also written in HPC_single_run.write_summary (line 2213). n_stoa_viable falls back to the kept count if the key is absent.

### KEEP-NONFIN -- Discard of runs with non-finite spike times

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1280-1289
4. Form: Python statements
5. Lines:

```python
1280:             if len(spk_N_t) and not np.isfinite(spk_N_t).all():
1281:                 bad = int((~np.isfinite(spk_N_t)).sum())
     ... (10 lines)
1289:                 )
```

6. Rule: if any neuron or astrocyte event time is NaN or infinite: FloatingPointError, run discarded.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: none
10. Existing label: none
11. Notes: Tests spike TIMES only; a NaN state that yields no spike is not detected by this test. The single run has no such test. The comment (1276) calls it the signature of overflow or underflow.

### KEEP-SEED -- Refusal of a run whose seed was not applied, and stop of the sweep

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(); main(), lines 1263, 1332-1348, 2107-2108, 2134-2139
4. Form: Python statements
5. Lines:

```python
1263:             check_run_seed(net, seed_run)     # raises SeedNotAppliedError
1332:             if isinstance(e, SeedNotAppliedError):
1333:                 summaries.append({
     ... (17 lines)
1348:                          'aborted_early': True}] + summaries
2107:                     if r.get('seed_failure'):
2108:                         n_seed_fail += 1
2134:         if n_seed_fail:
2135:             print(f'[main] FATAL: {n_seed_fail} worker(s) of topo_{topo_idx:05d} '
     ... (6 lines)
2139:             sys.exit(3)
```

6. Rule: after each run check_run_seed(net, seed_run); a mismatch raises SeedNotAppliedError: the run is discarded, the worker returns (rest of its chunk not run), and the parent, after its report and the manifest, exits with code 3.
7. Stated in: SPEC Block 11
8. Reached: Neuronal and Full. How checked: worker and main()
9. Conditions: none
10. Existing label: RNG_SCHEME
11. Notes: none

### KEEP-DISC -- Discard of a failed run

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1291-1326, 1371
4. Form: Python statements
5. Lines:

```python
1291:         except Exception as e:
1292:             # ───── Discard: do NOT write iter_*.npz or iter_*.json ─────────
     ... (36 lines)
1326:             })
1371:             continue
```

6. Rule: any exception in the try block (1248-1289: initial state, run, seed check, harvest, finiteness) => no npz and no json; one record in _failures.jsonl; the loop goes on with the next vector.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: none
10. Existing label: none
11. Notes: A finite but very high spike count is kept. Building run_args (1189-1246) lies outside the try block: an error there is a worker crash (KEEP-CRASH).

### KEEP-ABORT -- Abandonment of a chunk after consecutive failures

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1181-1182, 1354-1370, 1374
4. Form: Python statements
5. Lines:

```python
1181:     n_consecutive_failures = 0
1182:     MAX_CONSECUTIVE_FAILURES = 5    # bail out if the binary appears broken
1354:             if n_consecutive_failures >= MAX_CONSECUTIVE_FAILURES:
1355:                 summaries.append({
     ... (17 lines)
1370:                          'aborted_early': True}] + summaries
1374:         n_consecutive_failures = 0
```

6. Rule: c := c + 1 at each discarded run (1293), c := 0 at each success; if c >= 5 the worker returns: its remaining vectors are never run.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: worker
9. Conditions: effective only with --n_params_per_worker > 5 (default 1)
10. Existing label: none
11. Notes: The vectors not run leave no line in _failures.jsonl.

### KEEP-CRASH -- Loss of a chunk when the worker itself fails

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry_wrapped(), lines 1521-1531
4. Form: Python statements
5. Lines:

```python
1521:     try:
1522:         return _worker_entry(pack)
     ... (11 lines)
1531:         }]
```

6. Rule: any exception outside KEEP-DISC (build, compilation, saving) ends the chunk; a failure record goes to the parent, which prints it; runs already saved stay on disk.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: main() 2078
9. Conditions: none
10. Existing label: none
11. Notes: none

### KEEP-TOPO -- Skipping of a topology that fails to build

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, main(), lines 1930-1934
4. Form: Python statements
5. Lines:

```python
1930:         except Exception as e:
1931:             print(f'[main] topo_{topo_idx:05d}: FAILED to build topology '
1932:                   f'(conn_rule={args.conn_rule}): {e}', flush=True)
1933:             traceback.print_exc()
1934:             continue
```

6. Rule: any exception of build_topology: message, next topo_idx; the empty topology folder stays.
7. Stated in: not found
8. Reached: Neuronal and Full. How checked: main()
9. Conditions: none
10. Existing label: none
11. Notes: Shifts the random stream of the later topologies (see RNG-MASTER).

### KEEP-MIXAST -- Refusal of a campaign folder with another astrocyte model

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _job_astro_model(), refuse_mixed_astro_models(); main(), lines 721-754, 1785
4. Form: Python statements
5. Lines:

```python
721: def _job_astro_model(job_args):
722:     """The astrocyte model of a task from its job_args.json (a dict): None for a
     ... (34 lines)
754:     return n
1785:     refuse_mixed_astro_models(args.out_dir, args.mode, args.astro_set, args.astro_exo_flux)
```

6. Rule: Full only, and only if the folder is named sweep_*_task*: for each job_args.json of sweep_*_task*/ in the parent folder, (astro_set, astro_exo_flux), ('AM','on') if the keys are absent, None if not Full; a pair different from this task's stops the program. Unreadable files are skipped.
7. Stated in: SPEC Block 29
8. Reached: Neuronal and Full (returns at once under Neuronal). How checked: main() 1785
9. Conditions: --mode, --astro_set, --astro_exo_flux, name of --out_dir
10. Existing label: none
11. Notes: none

### KEEP-OLDMAN -- Refusal to rebuild the manifest of an older Full task

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, rebuild_manifest(), lines 836-840
4. Form: Python statements
5. Lines:

```python
836:         if _jd.get('mode') == 'Full' and 'astro_set' not in _jd:
837:             raise SystemExit(
838:                 f'ERROR: {root} is a Full-mode task of before 2026-12-22 (no astro_set in its job_args.json): '
839:                 f'this code would stamp its manifest with today\'s astrocyte model and O_N box. Its manifest.json '
840:                 f'is left as it is; rebuild it only with the pipeline copy that ran it (SPEC Block 29).')
```

6. Rule: job_args.json with mode Full and without astro_set: SystemExit, manifest left as it is.
7. Stated in: SPEC Block 29
8. Reached: Neuronal and Full. How checked: main() 1759, 2081, 2129, 2143; within a sweep of this code the key is always present
9. Conditions: none
10. Existing label: none
11. Notes: none

### REC-CONN -- Connectivity keys written with a run

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, CONN_AXES_BY_RULE, conn_record_keys(), lines 229-232, 246-252
4. Form: Python statements
5. Lines:

```python
229: CONN_AXES_BY_RULE = {
230:     'flat':    ('conn_prob',),
     ... (4 lines)
232: }
246:     if conn_rule == 'flat':
247:         return {'conn_prob': float(conn_prob)}
     ... (7 lines)
252:     raise ValueError(f"unknown conn_rule {conn_rule!r}; expected 'flat' or 'weibull'")
```

6. Rule: flat: {conn_prob}; weibull: {p0_conn, d0_conn, beta_conn}; other: ValueError. Keys not in use are absent.
7. Stated in: SPEC Block 8 (tests only, smoke_test_param_recording)
8. Reached: Neuronal and Full. How checked: worker 1300, 1391, 1458; main() 1956; declaration 325
9. Conditions: --conn_rule
10. Existing label: none
11. Notes: none

### REC-GATE -- Contact-gate key written with a run

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, stoa_gate_record_keys(), lines 263-265
4. Form: Python statements
5. Lines:

```python
263:     if mode == 'Full':
264:         return {'stoa_gate_p': float(stoa_gate_p)}
265:     return {}
```

6. Rule: Full: {stoa_gate_p}; otherwise {}.
7. Stated in: SPEC Block 8
8. Reached: Neuronal and Full. How checked: worker 1302, 1395, 1460; main() 1958
9. Conditions: --mode
10. Existing label: none
11. Notes: none

### REC-AXES -- Declaration of swept, consumed, fixed and inert axes

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, build_axis_declaration(), lines 281-410
4. Form: Python statements
5. Lines:

```python
281:     active_names = [PARAM_NAMES[i] for i in sorted(active_idx)]
282:     inactive_idx = sorted(set(range(N_DIMS)) - set(active_idx))
     ... (130 lines)
410:     }
```

6. Rule: swept = free registry axes (box in natural units, log flag) + conn_prob or the three kernel parameters + stoa_gate_p (Full, lo < hi). fixed = inactive axes at NOMINAL_PARAMS, + stoa_gate_p when not swept, conn_periodic, conn_prob = 0.107 under weibull. inert = astrocyte axes swept while mode is not Full, I_bias when the flux is off (Full), the parameters of the other connectivity rule, the gate under Neuronal, conn_periodic under flat. consumed = the others that are read. Raises ValueError unless 0 <= stoa_gate_lo <= stoa_gate_hi <= 1.
7. Stated in: SPEC Blocks 4, 8, 29
8. Reached: Neuronal and Full. How checked: main() 1789 and 1809
9. Conditions: --mode, --conn_rule, --sweep_group, gate options, astrocyte-model options
10. Existing label: schema_version 1
11. Notes: Under weibull it records KERNEL_BOUNDS, not the overridden box (see PRI-KERBOX). Under Neuronal with the default group "all" the astrocyte axes are swept and stored in theta although nothing reads them (declared inert). Under Neuronal, alpha_syn, O_G and Omega_G are not in the inert list and are declared consumed when swept, but in ASD_fun_BD_cpp.py the Neuronal synapse branch only declares them (1166-1170); the statements that read them (1199, 1247) are in the other branch. Comment 286 says 36-D registry.

### REC-NPZ -- Content of a run file (npz)

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1378-1421
4. Form: Python statements
5. Lines:

```python
1378:         seed_run_saved = int(seed_run)
1379: 
     ... (44 lines)
1421:         )
```

6. Rule: params (natural), theta (label), conn_rule, conn_periodic, connectivity keys, gate key, topo_idx, seed_run, noise_mode 'fresh', seed_verified True, topo_seed_base, the four network seeds, rng_scheme, astrocyte-model keys, SIC keys, astro_ic, async_receptor_scheme, spk_N_t, spk_N_i, spk_A_t, spk_A_i.
7. Stated in: SPEC Blocks 11, 12, 13, 27, 29; docs/project/ANN_model_dossier/06_virtual_MEA_readout.md section 1
8. Reached: Neuronal and Full. How checked: worker, only runs kept
9. Conditions: none
10. Existing label: RNG_SCHEME, SIC_SCHEME, ASTRO_IC_SCHEME, ASYNC_RECEPTOR_SCHEME are written here
11. Notes: Doubtful as a unit: it fixes the inference label (theta) and the scheme labels but computes nothing. HPC_single_run.main writes a different, smaller set of keys. noise_mode is set at 1167; seed_verified is a literal True, justified by KEEP-SEED.

### REC-SIDE -- Content of the run sidecar (json)

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, _worker_entry(), lines 1452-1479, 1483-1485, 1490-1495
4. Form: Python statements
5. Lines:

```python
1452:         sidecar = {
1453:             'topo_idx':           int(topo_idx),
     ... (28 lines)
1479:             **async_receptor_record_keys(ASYNC_RECEPTOR_SCHEME),   # Block 27
1483:             'across_cell_rate_cv': _across_cell_rate_cv,   # discriminating feature for I_inj
1484:             'frac_active':         _frac_active,
1485:             'mean_isi_cv':         _mean_isi_cv,           # discriminating feature for Sigma
1490:             't_compile_s':        float(t_compile),
1491:             't_run_s':            float(t_run),
     ... (6 lines)
1495:         _atomic_write_json(json_path, sidecar)
```

6. Rule: the same provenance as REC-NPZ, params, theta, param_names, the statistics STA-*, compile and run time, relative path of the npz.
7. Stated in: SPEC Block 11
8. Reached: Neuronal and Full. How checked: worker, only runs kept
9. Conditions: none
10. Existing label: as REC-NPZ
11. Notes: Doubtful as a unit (no computation). Written after the npz, so a run killed in between has an npz and no json and is absent from the manifest.

### REC-MANIF -- Content of the manifest

3. Place: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, rebuild_manifest(), lines 822-835, 841-885
4. Form: Python statements
5. Lines:

```python
822:     # Surface sweep-group provenance (which axes varied) from job_args.json.
823:     sweep_group      = 'all'
     ... (14 lines)
835:         # manifest is rebuilt only by the code that ran it.
841:         try:
842:             sweep_group    = _jd.get('_sweep_group', sweep_group)
     ... (45 lines)
885:     return manifest
```

6. Rule: manifest_version 7, registry (names, units, boxes natural and theta, log axes) OF THIS CODE, sweep group, active indices and axis declaration from job_args.json (defaults 'all' and all 38 indices if absent), all sidecars and failure records.
7. Stated in: SPEC Block 29 (version 7)
8. Reached: Neuronal and Full. How checked: main() 1759, 2081, 2129, 2143
9. Conditions: none
10. Existing label: manifest_version = 7
11. Notes: Doubtful as a unit. The boxes written are those of the code that rebuilds, not necessarily of the code that ran. Under weibull the kernel box appears only through the declaration.

## Parameter tables (not units)

- 226: CONN_PROB_LIBRARY_DEFAULT = 0.107
- 420-476: PARAM_BOUNDS, 38 x 2, the default prior box (natural units), with the shape assert
- 547-552: KERNEL_BOUNDS and KERNEL_NAMES: p0 [0.1, 1.0], d0 [60, 300] um, beta [1, 2]

Comments that disagree with the tables:
- The comment above PARAM_BOUNDS says "30-D box" and "35 parameters"; the array has 38 rows (asserted).
- The comment above KERNEL_BOUNDS (527-546) describes a box trimmed for convergence (beta from 0.8, d0 up to 40 um, p0 in [0.05, 1.0]); the array holds p0 [0.1, 1.0], d0 [60, 300] um, beta [1, 2], and its row comment still says "SHORT range".
- PARAM_NAMES, PARAM_UNITS and the nominals are in HPC_single_run.py 60-143. The index, name and unit in each row comment of PARAM_BOUNDS agree with them (parsed and compared, 38 of 38; notation of units aside). Only I_inj has its nominal (4.0 pA) outside its box [4.5, 7.5].

## Switches

| Option or constant | Default | What each value does | Units |
|---|---|---|---|
| --mode | Full | Full: with astrocytes, release, SIC; Neuronal: neurons and synapses only | SWP-*, STA-ASTRO, PRI-GATEP, REC-* |
| --sweep_group | all | which axes are free: neuron, synapse, astro, neuron_synapse, tripartite, all | REG-GROUP, PRI-FREEZE |
| --conn_rule | flat | flat: one probability; weibull: distance kernel | PRI-CONNP, PRI-KERDRW, SWP-TOPO, REC-CONN |
| --conn_periodic | off | minimum-image distances for the kernel (inside build_topology) | SWP-TOPO |
| --topology_mode | wallach | wallach (Voronoi) or distance: astrocyte links (inside build_topology) | SWP-TOPO |
| --stoa_gate_lo, --stoa_gate_hi | 1.0, 1.0 | lo < hi: drawn; lo == hi < 1: fixed gate; 1.0: off | PRI-GATEP, SWP-TOPO |
| --astro_set | FM | calcium set FM or AM | SWP-ASTMOD, SWP-ASTIC |
| --astro_exo_flux | off | exogenous IP3 flux off or on | SWP-ASTMOD, SWP-ARGEXO, SWP-ASTIC |
| --density, --density_astro | None | population sizes derived from densities | SWP-POP |
| --p0_lo ... --beta_hi | None | replace edges of the kernel box | PRI-KERBOX |
| --seed_master / PBS_JOBID | None | source of the master seed: option, job number, or os.urandom | RNG-MASTER |
| --n_workers / PBS_NCPUS, PBS_NP, OMP_NUM_THREADS | None | runs per topology and the random stream | SWP-NWORK, RNG-MASTER |
| --lib_dir | folder of the script | which copy of ASD_fun_BD_cpp.py is run (and, through _resolve_syn_pdist_csv, probably which synapse_pdist.csv; not read) | all SWP units |
| --syn_pdist_csv | None | explicit bouton table | SWP-TOPO |
| Decay_type='Double_exp', synapse_type='facilitating', ics=False / 'steady' / 'jitter' | fixed in the calls | select forms inside the library; no option here changes them | SWP-NEUR, SWP-ASTMOD, SWP-GLIO |
| LOG_PARAMS overrides, lines 596 and 603 | commented out | would make named axes linear | PRI-LOGAX |
| LOG_BASE | 'natural' | label only; changing it does not change the code path | PRI-THBOX |
| --rebuild_manifest_only | off | no simulation, manifest only | REC-MANIF, KEEP-OLDMAN |

`REFRACTORY_CLAMP` does not appear in this file.

## Duplicates

Repeated in `HPC_single_run.py` (same folder):

- Registry repair values (REG-REPAIR) repeat its names, units and nominals.
- SWEEP_GROUPS and resolve_sweep_group (REG-GROUP): second definition, shadows the import.
- Binomial sampler (SWP-BINOM): 1109-1181, all three implementations; the text from 1109 to 1181 is identical apart from white space (compared by script); the comments above it differ.
- Device set-up and build (SWP-DEVICE), dt = 0.05 ms (SWP-DT), bias_unit (SWP-BIAS), positions, all group-building calls, the run_args table (SWP-ARGNEU, -ARGAST, -ARGEXO), the driven initial state (SWP-LINKED, SWP-ASTIC), the spike harvest (STA-SPIKES): build_and_run 1040-1390.
- Differences between the two copies: the single run has sic and astro_ic arguments, optional state monitors, an optional run seed and network key 0; it has no finiteness check and none of the sidecar statistics.

Elsewhere:

- bias_unit also in ASD_fun_BD_cpp.Neuronal_Network; 0.107 also in get_Synparam (794).
- across_cell_rate_cv and frac_active also in burst_metrics.py (469-481), under the same names with DIFFERENT formulas (ddof 1 against 0; at least one spike against more than 0.1 Hz); a further copy of the statistics in smoke_test_cadex.py (about 125-139). plot_topology_rasters.py and campaign_report.py read or recompute them (not read in detail).
- mean_FR_Hz and the mean of STA-NRATE are the same quantity by two formulas, inside this file.
- Older copies of this whole driver: Giulia/HPC_main_sweep.py, Burst Tests/HPC_main_sweep.py, hpc/Multiple Sweeps/HPC_main_sweep.py. Not compared.

## Not reached

- PRI-SHIM (sample_param_vector): no caller.
- The four repair branches of REG-REPAIR: dead with the current HPC_single_run.py.
- The Python and Cython forms in SWP-BINOM: not used by a cpp_standalone build.
- SWP-ARGEXO: only with --astro_exo_flux on. PRI-KERDRW draw: only with --conn_rule weibull.

## Plumbing ranges

- 1-114: header, imports, comments
- 139-148: comments
- 191-225: comments (why inert values are not recorded)
- 227-228: comment
- 233-245: docstring
- 253-262: docstring
- 266-280: docstring
- 411-419: comments
- 477-508: comments
- 514-546: comments
- 553-566: docstring
- 569-574: docstring
- 590-605: comments; optional overrides commented out
- 610-613: comments
- 630-631: blank
- 640-641: blank
- 650-651: blank
- 659-660: blank
- 667-670: comments
- 674-720: atomic JSON writing; failure log (truncates traceback and message to 1500 characters above 4000 bytes)
- 755-821: manifest: walk over folders, reading of sidecars and failure lines
- 886-948: docstring; unpacking of the pack
- 958: comment
- 962-971: scratch folder, Brian2 import
- 976-979: log suppression
- 981-983: comments
- 986-1012: library import (lib_dir selects WHICH library is run), comments
- 1084: blank
- 1087-1088: comments
- 1108: blank
- 1111: blank
- 1122: blank
- 1125: blank
- 1131-1133: comments
- 1136-1139: comments
- 1143: blank
- 1150-1155: comments
- 1158-1160: timer
- 1163-1180: timer, noise_mode label, message
- 1183-1185: loop header
- 1219-1221: comments
- 1238-1245: comments
- 1247-1248: try
- 1261: timer
- 1264-1266: timer
- 1275-1279: comments
- 1290: blank
- 1327-1331: comments
- 1349-1353: comments
- 1372-1373: comments
- 1375-1377: comments
- 1422-1423: comments
- 1426-1433: comments
- 1440: comment
- 1451: blank
- 1496-1520: summaries returned to the parent
- 1532-1685: command-line parser (defaults listed under Switches and in the units)
- 1698-1699: blank
- 1709-1765: banner; parsing; rebuild-only mode
- 1769-1772: message
- 1775-1777: comments
- 1781-1784: banner
- 1786-1825: declaration printed; job_args.json written (declaration, seeds, groups); scratch root
- 1827-1828: comment
- 1830-1832: comments
- 1834-1843: message; spawn context
- 1845-1865: loop header, topology folder, comments
- 1871-1877: comments
- 1884-1889: comments
- 1902-1905: timer, try
- 1935-1946: timer, saving and plotting of the topology
- 1948-1977: topology_meta.json: settings and seeds, no computation
- 1987-1997: writing of the metadata, comments
- 2004-2010: comments
- 2014: blank
- 2016-2032: settings dictionary for the workers
- 2037-2048: pack fields
- 2054-2106: pool, report
- 2109-2133: report, manifest rebuild
- 2140-2147: end

## Open questions

1. `_apply_freeze`, named in the scope, is not in this file: apply_freeze_patch.py inserts it into campaign copies. Which inventory gives it a code? The same holds for the patches that change boxes and LOG_PARAMS in those copies.
2. Should the order of the draws from master_rng (written in the notes of RNG-MASTER) have a code of its own? It decides every topology and vector, but its lines belong to PRI and RNG units.
3. Should units written twice (here and in HPC_single_run.py) share one code with two places, or have two codes? Largest cases: SWP-BINOM, SWP-ARGNEU, SWP-ARGAST, SWP-BIAS, SWP-DT.
4. Do the record units REC-NPZ, REC-SIDE and REC-MANIF deserve codes? They compute nothing, but fix the inference label and the scheme labels. Marked doubtful.
5. PARAM_BOUNDS and KERNEL_BOUNDS are listed as tables without a code, as the brief asks; a change of a box changes the prior and can flip an axis between linear and log through PRI-LOGAX.
6. Does the order of objects in net.add affect the result? Not checked: brian2 is not installed here.
7. Under Neuronal, alpha_syn, O_G and Omega_G are declared consumed although the library reads them only in the Full branch (grep and reading of 1124-1186, 1199, 1247). Recorded, not judged; the scout of the library should confirm.
