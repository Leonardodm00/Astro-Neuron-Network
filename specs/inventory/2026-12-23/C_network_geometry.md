# Inventory: ASD_fun_BD_cpp.py, network construction, geometry, electrode model, analysis functions
Commit: 88de37e94536937e21a0a177d99029ddd454338b. Lines read: 1-559 and 2515-4396 (all). Lines not read: none in scope.

File of every unit: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`. "Library" below means this file.

How "reached" was checked: (1) grep of every function name of the scope in the two drivers and in the library; (2) a static call graph from both drivers through the library; (3) reading the call sites and their arguments. The sweep driver has no direct call: it goes through `HPC_single_run.build_topology`, which it imports (`HPC_main_sweep.py`:89-90, 1906). No simulation was run (Brian2 is not installed here).

Four functions of the scope determine the network on the main path: `weibull_connections` (not by default), `voronoi_astro_gj_pairs`, `sic_pairs`, `nearest_astro_for_synapse`. `get2D_rnd_coordinates` is executed but its result is overwritten. The default neuron-to-neuron rule, the positions and the bouton placement that are used are in `HPC_single_run.build_topology`, outside this scope.

## Summary table

| Stem | Name | File:lines | Symbol | Form | Reached | Existing label |
|---|---|---|---|---|---|---|
| NET-LINPR | linear distance-dependent connection probability | ASD_fun_BD_cpp.py:378-391 | `Distance_based_connections` | Python statements | not called | none |
| NET-LINDR | Bernoulli draw of the linear rule, autapses removed | ASD_fun_BD_cpp.py:376, 393-403 | `Distance_based_connections` | Python statements | not called | none |
| NET-WBDIST | pair distance for the Weibull rule | ASD_fun_BD_cpp.py:454-456, 461-462, 466 | `weibull_connections` | Python statements | Neuronal and Full (weibull only) | none |
| NET-WBWRAP | minimum-image wrap on the flat torus | ASD_fun_BD_cpp.py:463-465 | `weibull_connections` | Python statements | Neuronal and Full (weibull only) | none |
| NET-WBKERN | Weibull (stretched-exponential) connection probability | ASD_fun_BD_cpp.py:467 | `weibull_connections` | Python statements | Neuronal and Full (weibull only) | none |
| NET-WBAUT | no autapses in the Weibull rule | ASD_fun_BD_cpp.py:468-470 | `weibull_connections` | Python statements | Neuronal and Full (weibull only) | none |
| NET-WBDRAW | Bernoulli draw of the Weibull rule and the edge list | ASD_fun_BD_cpp.py:453, 458-460, 471-478 | `weibull_connections` | Python statements | Neuronal and Full (weibull only) | none |
| NET-ADJLST | adjacency matrix to source and target lists | ASD_fun_BD_cpp.py:522-552 | `unfold_ADJ` | Python statements | not called | none |
| NET-XYLIB | uniform random positions, library version | ASD_fun_BD_cpp.py:2943-2950 | `get2D_rnd_coordinates` | Python statements | Neuronal and Full (result overwritten) | none |
| NET-GJVOR | gap-junction candidates: astrocyte pairs adjacent in the joint tessellation | ASD_fun_BD_cpp.py:3000-3001, 3009, 3011-3012, 3018-3034 | `voronoi_astro_gj_pairs` | Python statements | Full only | none |
| NET-GJCAP | distance cap on the gap junctions | ASD_fun_BD_cpp.py:3035-3037 | `voronoi_astro_gj_pairs` | Python statements | Full only | none |
| NET-GJBID | each gap junction in both directions | ASD_fun_BD_cpp.py:3038-3046 | `voronoi_astro_gj_pairs` | Python statements | Full only | none |
| NET-GJDEG | degenerate point sets give no gap junctions | ASD_fun_BD_cpp.py:3003-3005, 3013-3016 | `voronoi_astro_gj_pairs` | Python statements | Full only | none |
| NET-SICVOR | slow-inward-current pairs: astrocyte and neuron adjacent in the joint tessellation | ASD_fun_BD_cpp.py:3076-3082, 3085, 3093-3094, 3101-3106, 3110-3111 | `sic_pairs` | Python statements | Full only | SIC_SCHEME |
| NET-SICCAP | distance cap on the SIC pairs | ASD_fun_BD_cpp.py:3083-3084, 3107-3109 | `sic_pairs` | Python statements | Full only | SIC_SCHEME |
| NET-SICTWO | two cells only: one neuron and one astrocyte | ASD_fun_BD_cpp.py:3086-3092 | `sic_pairs` | Python statements | Full only | SIC_SCHEME |
| NET-SICDEG | degenerate point sets raise | ASD_fun_BD_cpp.py:3095-3100 | `sic_pairs` | Python statements | Full only | SIC_SCHEME |
| NET-STANN | each synapse to its nearest astrocyte | ASD_fun_BD_cpp.py:3145-3152 | `nearest_astro_for_synapse` | Python statements | Full only | none |
| NET-STCUT | cutoff on the synapse-astrocyte distance | ASD_fun_BD_cpp.py:3154-3158 | `nearest_astro_for_synapse` | Python statements | Full only | none |
| GEO-NORMRG | linear rescaling to a range, midpoint if degenerate | ASD_fun_BD_cpp.py:496-508 | `normalize_to_range` | Python statements | not called | none |
| GEO-GRID | rectangular grid of points | ASD_fun_BD_cpp.py:2529-2539 | `generate_grid_points` | Python statements | not called | none |
| GEO-GRID12 | 12-electrode layout | ASD_fun_BD_cpp.py:2888-2903 | `Get_12grid` | Python statements | not called | none |
| GEO-RECSIT | 16 recording sites per electrode | ASD_fun_BD_cpp.py:2911-2930 | `Recording_sites` | Python statements | not called | none |
| GEO-MAPRNG | linear map between two ranges | ASD_fun_BD_cpp.py:4136-4144 | `map_range` | Python statements | not called (output used as a table) | none |
| GEO-BRDIAM | dendrite diameter by distance | ASD_fun_BD_cpp.py:4186-4194 | `get_dendrite_prob` | Python statements | not called (output used as a table) | none |
| GEO-DENDLN | dendritic length profile (scaled chi-squared) | ASD_fun_BD_cpp.py:4197-4223 | `get_dendrite_prob` | Python statements | not called (output used as a table) | none |
| GEO-DENLEN | dendritic length inside a shell | ASD_fun_BD_cpp.py:4231-4236 | `get_dendrite_prob` | Python statements | not called (output used as a table) | none |
| GEO-SHELLV | volume of a spherical shell | ASD_fun_BD_cpp.py:4240 | `get_dendrite_prob` | Python statements | not called (output used as a table) | none |
| GEO-DENDV | dendritic volume in a shell | ASD_fun_BD_cpp.py:4243 | `get_dendrite_prob` | Python statements | not called (output used as a table) | none |
| GEO-FILL | filled fraction of a shell | ASD_fun_BD_cpp.py:4245-4247 | `get_dendrite_prob` | Python statements | not called (output used as a table) | none |
| GEO-SHTAB | table of the shell fractions against radius | ASD_fun_BD_cpp.py:4280-4302 | `generate_dendritic_arbour` | Python statements | not called (output used as a table) | none |
| GEO-BDIST | bouton distance drawn from the table | ASD_fun_BD_cpp.py:4325-4337 | `sample_distance_from_soma` | Python statements | not called | none |
| GEO-BAXIS | unit vector from presynaptic to postsynaptic soma | ASD_fun_BD_cpp.py:4378-4383 | `get_synapse_coordinates` | Python statements | not called | none |
| GEO-BREJ | offset and rejection of the bouton distance | ASD_fun_BD_cpp.py:4371, 4387-4389 | `get_synapse_coordinates` | Python statements | not called | none |
| GEO-BPOS | position of the bouton | ASD_fun_BD_cpp.py:4391-4395 | `get_synapse_coordinates` | Python statements | not called | none |
| MEA-NBR | which neurons a recording site sees | ASD_fun_BD_cpp.py:2545-2552, 2712-2715 | `Electrode_recording, Electrode_trace` | Python statements | not called | none |
| MEA-FIELD | choice between far and near model | ASD_fun_BD_cpp.py:2722-2724, 2732 | `Electrode_trace` | Python statements | not called | none |
| MEA-FAR | far neurons: membrane potential over distance squared | ASD_fun_BD_cpp.py:2728-2730 | `Electrode_trace` | Python statements | not called | none |
| MEA-NEAR | near neurons: monopole from the cell current | ASD_fun_BD_cpp.py:2737-2744 | `Electrode_trace` | Python statements | not called | none |
| MEA-SITSUM | sum over neurons at a site | ASD_fun_BD_cpp.py:2718-2719, 2753-2759 | `Electrode_trace` | Python statements | not called | none |
| MEA-MEAN | mean over the sites of an electrode | ASD_fun_BD_cpp.py:2762-2769 | `Electrode_trace` | Python statements | not called | none |
| MEA-NOISE | white recording noise | ASD_fun_BD_cpp.py:2771-2775 | `Electrode_trace` | Python statements | not called | none |
| MEA-VDIFF | increment of the membrane potential | ASD_fun_BD_cpp.py:2791-2795 | `Voltage_trace` | Python statements | not called | none |
| MEA-VCONV | electrode-membrane filter, forward Euler | ASD_fun_BD_cpp.py:2789, 2798-2807 | `Voltage_trace` | Python statements | not called | none |
| MEA-TFPAR | transfer-function parameters | ASD_fun_BD_cpp.py:2868-2872 | `TF_params` | Python statements | not called | none |
| ANL-BPF | mean removal and band-pass filter | ASD_fun_BD_cpp.py:3181-3183, 3191-3195 | `get_Raster` | Python statements | not called | none |
| ANL-SPKTH | spike threshold | ASD_fun_BD_cpp.py:3196 | `get_Raster` | Python statements | not called | none |
| ANL-SPKPK | spike detection and raster | ASD_fun_BD_cpp.py:3197-3208, 3261-3270 | `get_Raster` | Python statements | not called | none |
| ANL-ZSCORE | standardisation | ASD_fun_BD_cpp.py:3431-3435 | `Standardization` | Python statements | not called | none |
| ANL-BINW | bin width in samples | ASD_fun_BD_cpp.py:3460 | `Get_IFR` | Python statements | not called | none |
| ANL-NBPK | detection of the network-burst peaks | ASD_fun_BD_cpp.py:3475-3487 | `Get_IFR` | Python statements | not called | none |
| ANL-NBIFR | spike counts around each burst peak | ASD_fun_BD_cpp.py:3463-3473, 3489-3515 | `Get_IFR` | Python statements | not called | none |
| ANL-IFR | spike counts per bin, whole recording | ASD_fun_BD_cpp.py:3517-3536 | `Get_IFR` | Python statements | not called | none |
| ANL-GLACT | global activity, sliding rectangular window | ASD_fun_BD_cpp.py:3556-3586 | `Rect_window` | Python statements | not called | none |
| ANL-PCANB | principal components of the concatenated bursts | ASD_fun_BD_cpp.py:3607-3617, 3635-3636 | `get_PCA` | Python statements | not called | none |
| ANL-PCAMN | mean burst trajectory | ASD_fun_BD_cpp.py:3619-3633 | `get_PCA` | Python statements | not called | none |
| ANL-PCA | principal components of the whole recording | ASD_fun_BD_cpp.py:3666-3679 | `get_PCA` | Python statements | not called | none |
| ANL-SMSIG | width of the smoothing kernel in bins | ASD_fun_BD_cpp.py:3729 | `Smoothed_IFR` | Python statements | not called | none |
| ANL-SMNB | Gaussian smoothing of each burst window | ASD_fun_BD_cpp.py:3758-3777 | `Smoothed_IFR` | Python statements | not called | none |
| ANL-SMIFR | Gaussian smoothing of the whole recording | ASD_fun_BD_cpp.py:3803-3806, 3817-3821, 3828-3833 | `Smoothed_IFR` | Python statements | not called | none |
| ANL-SMCUM | Gaussian smoothing of the global activity | ASD_fun_BD_cpp.py:3843-3863 | `get_Smoothed_Cumulative` | Python statements | not called | none |
| ANL-BURTH | burst threshold | ASD_fun_BD_cpp.py:3883 | `calculate_mean_burst_duration` | Python statements | not called | none |
| ANL-BURDUR | burst durations | ASD_fun_BD_cpp.py:3880-3882, 3884-3905 | `calculate_mean_burst_duration` | Python statements | not called | none |
| ANL-MBD | mean burst duration | ASD_fun_BD_cpp.py:3928-3930 | `calculate_mean_burst_duration` | Python statements | not called | none |
| ANL-CHSPL | spike times per channel | ASD_fun_BD_cpp.py:3964-3980 | `Neuronal_traces_simulation` | Python statements | not called | none |
| ANL-TRPCA | sequence of steps, type PCA | ASD_fun_BD_cpp.py:4045-4063 | `Neuronal_traces_simulation` | Python statements | not called | none |
| ANL-TRCUM | sequence of steps, type Cumulative | ASD_fun_BD_cpp.py:4066-4079, 4116 | `Neuronal_traces_simulation` | Python statements | not called | none |
| ANL-NORMPK | normalisation to the peak | ASD_fun_BD_cpp.py:4091-4096 | `Neuronal_traces_simulation` | Python statements | not called | none |

## Units

### NET-LINPR -- linear distance-dependent connection probability

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Distance_based_connections`, 378-391
- 4. Form: Python statements
- 5. Code (lines 388-391):

```python
    distances = np.sqrt(x_diff**2 + y_diff**2)
    # Calculate probabilities for all connections simultaneously
    probabilities = -distances * params_Syn['slope'] + params_Syn['intercept']
```

- 6. As implemented: d_ij = sqrt((x_i - x_j)^2 + (y_i - y_j)^2) [um]; P_ij = -slope * d_ij + intercept, slope [1/um] = `params_Syn['slope']`, intercept [1] = `params_Syn['intercept']`. P is not clipped to [0, 1].
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Docstring (lines 364-369) also says it is not wired in.

### NET-LINDR -- Bernoulli draw of the linear rule, autapses removed

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Distance_based_connections`, 376, 393-403
- 4. Form: Python statements
- 5. Code (lines 376, 394, 398-401):

```python
    rng = np.random.default_rng(sed)
    random_matrix = rng.random((Nn, Nn))
    ADJ = (random_matrix < probabilities).astype(int)
    # Remove self-connections by setting the diagonal to zero
    np.fill_diagonal(ADJ, 0)
```

- 6. As implemented: u_ij ~ U[0,1), generator `default_rng(sed)`; ADJ_ij = 1 if u_ij < P_ij else 0; ADJ_ii = 0. Row i = presynaptic, column j = postsynaptic.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### NET-WBDIST -- pair distance for the Weibull rule

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `weibull_connections`, 454-456, 461-462, 466
- 4. Form: Python statements
- 5. Code (lines 461-462, 466):

```python
        dx = px[r0:r1][:, None] - px[None, :]          # (B, Nn) row-pre/col-post
        dy = py[r0:r1][:, None] - py[None, :]
        d = np.sqrt(dx * dx + dy * dy)
```

- 6. As implemented: dx_ij = x_i - x_j, dy_ij = y_i - y_j; d_ij = sqrt(dx^2 + dy^2) [um], after the optional wrap NET-WBWRAP.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 3 (names the rule); SPEC: not found
- 8. Reached: **Neuronal and Full, only with `--conn_rule weibull`** (default `flat`: not executed). Chain: `HPC_main_sweep.py`:1906 or `HPC_single_run.py`:2356 -> `build_topology` (`HPC_single_run.py`:737-741) -> `weibull_connections`.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### NET-WBWRAP -- minimum-image wrap on the flat torus

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `weibull_connections`, 463-465
- 4. Form: Python statements
- 5. Code (lines 463-465):

```python
        if periodic:                                   # minimum-image wrap
            dx -= c_max * np.round(dx / c_max)
            dy -= c_max * np.round(dy / c_max)
```

- 6. As implemented: if periodic: dx <- dx - c_max * round(dx / c_max), the same for dy; c_max [um] side of the patch; round = numpy half-to-even.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 3 ("optionally with periodic boundaries")
- 8. Reached: **Neuronal and Full, only with `--conn_rule weibull`** (default `flat`: not executed). Chain: `HPC_main_sweep.py`:1906 or `HPC_single_run.py`:2356 -> `build_topology` (`HPC_single_run.py`:737-741) -> `weibull_connections`.
- 9. Conditions: argument `periodic`, from `--conn_periodic` (default False), read only under weibull.
- 10. Existing label: none
- 11. Notes: none

### NET-WBKERN -- Weibull (stretched-exponential) connection probability

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `weibull_connections`, 467
- 4. Form: Python statements
- 5. Code (lines 467):

```python
        P = p0 * np.exp(-((d / d0) ** beta))           # <= 1 since p0 <= 1
```

- 6. As implemented: P_ij = p0 * exp(-(d_ij / d0)^beta); p0 [1], d0 [um], beta [1].
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 3
- 8. Reached: **Neuronal and Full, only with `--conn_rule weibull`** (default `flat`: not executed). Chain: `HPC_main_sweep.py`:1906 or `HPC_single_run.py`:2356 -> `build_topology` (`HPC_single_run.py`:737-741) -> `weibull_connections`.
- 9. Conditions: `--conn_rule` (default flat). p0, d0, beta: `--p0_conn/--d0_conn/--beta_conn` in the single run; drawn per topology in the sweep.
- 10. Existing label: none
- 11. Notes: The same kernel is written again in `hpc/Degree Convergence/indegree_convergence_generate.py`:146 (without p0). No check that p0 <= 1 (only a comment).

### NET-WBAUT -- no autapses in the Weibull rule

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `weibull_connections`, 468-470
- 4. Form: Python statements
- 5. Code (lines 468-470):

```python
        # Forbid autapses: zero the (global) diagonal entries in this row block.
        local_rows = np.arange(r1 - r0)
        P[local_rows, np.arange(r0, r1)] = 0.0
```

- 6. As implemented: P_ii = 0.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 3 (for the flat rule)
- 8. Reached: **Neuronal and Full, only with `--conn_rule weibull`** (default `flat`: not executed). Chain: `HPC_main_sweep.py`:1906 or `HPC_single_run.py`:2356 -> `build_topology` (`HPC_single_run.py`:737-741) -> `weibull_connections`.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### NET-WBDRAW -- Bernoulli draw of the Weibull rule and the edge list

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `weibull_connections`, 453, 458-460, 471-478
- 4. Form: Python statements
- 5. Code (lines 453, 471-472):

```python
    rng = np.random.default_rng(seed)
        hit = rng.random(P.shape) < P
        bi, bj = np.where(hit)
```

- 6. As implemented: u_ij ~ U[0,1) from `default_rng(seed)`; synapse i -> j iff u_ij < P_ij. Output: S_i = i (row, pre), S_j = j (column, post), int32, ordered by i then j.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 3
- 8. Reached: **Neuronal and Full, only with `--conn_rule weibull`** (default `flat`: not executed). Chain: `HPC_main_sweep.py`:1906 or `HPC_single_run.py`:2356 -> `build_topology` (`HPC_single_run.py`:737-741) -> `weibull_connections`.
- 9. Conditions: `chunk` (default 2048, never set by the callers): rows per block.
- 10. Existing label: none for the rule; the seed `seed_synapse` belongs to the build streams
- 11. Notes: Checked by running the function: chunk = 7 and chunk = 2048 give the same edges for the same seed (90 cells). The generator is created again from `seed_synapse`, so `rng_s` in `build_topology` is not consumed under weibull (comment at `HPC_single_run.py`:732-736).

### NET-ADJLST -- adjacency matrix to source and target lists

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `unfold_ADJ`, 522-552
- 4. Form: Python statements
- 5. Code (lines 536-539, 542-546, 552):

```python
        Post_idx = np.where( ADJ[pre,:] != 0 )[0]
        if Post_idx.size == 0: # Empty array....no post units
            continue
        source_num = np.full(len(Post_idx), pre)
        # Update variables 
        Source.append(source_num)
        Target.append(Post_idx)
    return np.concatenate(Source), np.concatenate(Target)
```

- 6. As implemented: For each row i, targets {j : ADJ_ij != 0}; Source = i repeated, Target = j, concatenated in row order. Raises (np.concatenate of an empty list) if ADJ has no nonzero entry.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Doubtful: a change of format rather than a rule.

### NET-XYLIB -- uniform random positions, library version

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get2D_rnd_coordinates`, 2943-2950
- 4. Form: Python statements
- 5. Code (lines 2943-2950):

```python
    import random
    random.seed(sed)
    coordinates = []
    for _ in range(N):
        x = random.uniform(c_min, c_max)  # Generates a float between c_min (inclusive) and c_max (exclusive)
        y = random.uniform(c_min, c_max)
        coordinates.append((x, y))
    return np.array(coordinates)
```

- 6. As implemented: x_k, y_k ~ U[c_min, c_max] [um], drawn alternately x, y from Python's global `random` after `random.seed(sed)`.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 2 (uniform positions; the code cited there is `build_topology`)
- 8. Reached: **Neuronal and Full: executed, but its result is overwritten.** Called by `Neuronal_Network` (line 1431, c_min 0, c_max 1100 from the parameter table, seed `seed_ic_neuron`) and, in Full, by `Astrocyte_Group` (line 2067, seed `seed_ic_astro`). Both drivers then set N.x, N.y (`HPC_single_run.py`:1208-1209, `HPC_main_sweep.py`:1106-1107) and x_astro, y_astro (1225-1226, 1120-1121) from the topology. With index lists as `connections`, no position is read in between.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The positions that count are drawn in `build_topology` (`HPC_single_run.py`:715 and 829, numpy generators): a second form of the same rule. It reseeds the global `random`; on the main path nothing else uses that generator (the other use, library line 2146, is in mode Astrocytic). Overwriting is stated in SPEC section on Block 11 (lines 1549-1551).

### NET-GJVOR -- gap-junction candidates: astrocyte pairs adjacent in the joint tessellation

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `voronoi_astro_gj_pairs`, 3000-3001, 3009, 3011-3012, 3018-3034
- 4. Form: Python statements
- 5. Code (lines 3009, 3012, 3023-3025, 3031-3032):

```python
    points = np.vstack([N_pos, A_pos])
        tri = Delaunay(points)
        edge_set.add((min(a, b), max(a, b)))
        edge_set.add((min(b, c), max(b, c)))
        edge_set.add((min(a, c), max(a, c)))
        if gi < Nn or gj < Nn:
            continue                          # at least one endpoint is a neuron
```

- 6. As implemented: Points = neurons (0..Nn-1) then astrocytes (Nn..Nn+Na-1). E = edges of the Delaunay triangulation of all points (3 per triangle, duplicates removed). Candidates: edges of E with both ends astrocytes. COUPLING: this list decides which astrocytes exchange IP3 through the `Gap_junctions` synapses.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 6
- 8. Reached: **Full only**, with `--topology_mode wallach` (the default). Chain: driver -> `build_topology` (`HPC_single_run.py`:844-846) -> `voronoi_astro_gj_pairs`. In mode Neuronal `build_topology` returns before (line 826). The second call site, `astrocyte_connections` (library line 1852), runs only with `connections is True`; both drivers pass index lists.
- 9. Conditions: `--topology_mode` (wallach | distance; default wallach). Under distance `build_topology` uses a radius rule instead (`HPC_single_run.py`:849-858).
- 10. Existing label: none
- 11. Notes: The edges are walked in the order of a Python set, not sorted (NET-SICVOR sorts). NET-SICVOR computes the same edge set by another code.

### NET-GJCAP -- distance cap on the gap junctions

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `voronoi_astro_gj_pairs`, 3035-3037
- 4. Form: Python statements
- 5. Code (lines 3035-3037):

```python
        d = float(np.hypot(A_pos[ai, 0] - A_pos[aj, 0],
                           A_pos[ai, 1] - A_pos[aj, 1]))
        if d <= gj_max_dist:
```

- 6. As implemented: d_ab = hypot(x_a - x_b, y_a - y_b) [um]; keep iff d_ab <= gj_max_dist.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 6
- 8. Reached: **Full only**, with `--topology_mode wallach` (the default). Chain: driver -> `build_topology` (`HPC_single_run.py`:844-846) -> `voronoi_astro_gj_pairs`. In mode Neuronal `build_topology` returns before (line 826). The second call site, `astrocyte_connections` (library line 1852), runs only with `connections is True`; both drivers pass index lists.
- 9. Conditions: `gj_max_dist` from `--gj_max_dist`, default 150 um; inf disables it.
- 10. Existing label: none
- 11. Notes: The docstring (line 2980) attributes 150 um to Lallouette et al. 2014; the dossier (01 section 6; 08 section 3) records that the paper does not state it.

### NET-GJBID -- each gap junction in both directions

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `voronoi_astro_gj_pairs`, 3038-3046
- 4. Form: Python statements
- 5. Code (lines 3039-3040):

```python
            src.append(ai); tgt.append(aj)
            src.append(aj); tgt.append(ai)
```

- 6. As implemented: For each kept {a, b}: emit (a, b) and (b, a).
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 6
- 8. Reached: **Full only**, with `--topology_mode wallach` (the default). Chain: driver -> `build_topology` (`HPC_single_run.py`:844-846) -> `voronoi_astro_gj_pairs`. In mode Neuronal `build_topology` returns before (line 826). The second call site, `astrocyte_connections` (library line 1852), runs only with `connections is True`; both drivers pass index lists.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### NET-GJDEG -- degenerate point sets give no gap junctions

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `voronoi_astro_gj_pairs`, 3003-3005, 3013-3016
- 4. Form: Python statements
- 5. Code (lines 3004-3005, 3013-3016):

```python
    if Na < 2 or (Nn + Na) < 3:
        return (np.array([], dtype=np.int32), np.array([], dtype=np.int32))
    except Exception:
        # Falls back to empty GJ network if the point set is degenerate
        # (e.g. all collinear). Caller is responsible for noticing.
        return (np.array([], dtype=np.int32), np.array([], dtype=np.int32))
```

- 6. As implemented: If Na < 2 or Nn + Na < 3, or if Delaunay raises any exception: empty pair list, without a warning.
- 7. Stated in: not found
- 8. Reached: **Full only**, with `--topology_mode wallach` (the default). Chain: driver -> `build_topology` (`HPC_single_run.py`:844-846) -> `voronoi_astro_gj_pairs`. In mode Neuronal `build_topology` returns before (line 826). The second call site, `astrocyte_connections` (library line 1852), runs only with `connections is True`; both drivers pass index lists.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Opposite to NET-SICDEG, which raises. In `build_topology` `sic_pairs` runs afterwards on the same points, so such a set still raises there.

### NET-SICVOR -- slow-inward-current pairs: astrocyte and neuron adjacent in the joint tessellation

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `sic_pairs`, 3076-3082, 3085, 3093-3094, 3101-3106, 3110-3111
- 4. Form: Python statements
- 5. Code (lines 3085, 3094, 3101-3102, 3104-3106, 3110):

```python
    points = np.vstack([N_pos, A_pos])
        tri = Delaunay(points)
    s = np.sort(tri.simplices, axis=1)
    edges = np.unique(np.vstack([s[:, [0, 1]], s[:, [1, 2]], s[:, [0, 2]]]), axis=0)
    cross = (edges[:, 0] < Nn) & (edges[:, 1] >= Nn)
    neu = edges[cross, 0]
    ast = edges[cross, 1] - Nn
    order = np.lexsort((neu, ast))
```

- 6. As implemented: E = unique edges (low, high) of the Delaunay triangulation of {neurons, astrocytes}; pairs = edges with low < Nn <= high; neuron i = low, astrocyte a = high - Nn. Sorted by (a, i). Empty if Nn = 0 or Na = 0. COUPLING: this list decides which astrocyte drives the extrasynaptic receptors of which neuron.
- 7. Stated in: SPEC Block 12; `docs/project/ANN_model_dossier/01_network_architecture.md`, section 7
- 8. Reached: **Full only**, in both topology modes. Chain: driver -> `build_topology` (`HPC_single_run.py`:916-917, `max_dist=np.inf`) -> `sic_pairs`. In mode Neuronal `build_topology` returns at line 826 with empty pairs.
- 9. Conditions: mode Full; not selected by `topology_mode`.
- 10. Existing label: `SIC_SCHEME` = sic-v1-2026-11-04 (line 888; its comment says "which SIC model produced it"; it does not name the pair rule)
- 11. Notes: Same edge set as NET-GJVOR, other code.

### NET-SICCAP -- distance cap on the SIC pairs

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `sic_pairs`, 3083-3084, 3107-3109
- 4. Form: Python statements
- 5. Code (lines 3083-3084, 3107-3109):

```python
    if float(max_dist) < 0.0 or np.isnan(max_dist):
        raise ValueError('sic_pairs: max_dist must be >= 0, got %r' % (max_dist,))
    d = np.hypot(A_pos[ast, 0] - N_pos[neu, 0], A_pos[ast, 1] - N_pos[neu, 1])
    keep = d <= max_dist
    neu, ast = neu[keep], ast[keep]
```

- 6. As implemented: d = hypot(p_a - p_i) [um]; keep iff d <= max_dist; ValueError if max_dist < 0 or NaN.
- 7. Stated in: SPEC Block 12 (no cap: d_max = infinity)
- 8. Reached: **Full only**, in both topology modes. Chain: driver -> `build_topology` (`HPC_single_run.py`:916-917, `max_dist=np.inf`) -> `sic_pairs`. In mode Neuronal `build_topology` returns at line 826 with empty pairs. With inf the test keeps every pair.
- 9. Conditions: `max_dist`, default inf; `build_topology` passes inf explicitly; no command-line option.
- 10. Existing label: `SIC_SCHEME` (as above)
- 11. Notes: none

### NET-SICTWO -- two cells only: one neuron and one astrocyte

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `sic_pairs`, 3086-3092
- 4. Form: Python statements
- 5. Code (lines 3086-3092):

```python
    if Nn + Na == 2:
        # two cells: their Voronoi cells share the perpendicular bisector
        if np.array_equal(N_pos[0], A_pos[0]):
            raise ValueError('sic_pairs: a neuron and an astrocyte at the same position')
        d = float(np.hypot(*(A_pos[0] - N_pos[0])))
        return ((np.array([0], dtype=np.int32), np.array([0], dtype=np.int32))
                if d <= max_dist else empty)
```

- 6. As implemented: If Nn + Na = 2: the pair (0, 0) iff d <= max_dist; ValueError if the two positions are equal.
- 7. Stated in: SPEC Block 12: this case not found
- 8. Reached: **Full only**, in both topology modes. Chain: driver -> `build_topology` (`HPC_single_run.py`:916-917, `max_dist=np.inf`) -> `sic_pairs`. In mode Neuronal `build_topology` returns at line 826 with empty pairs. Reached only with Nn = Na = 1.
- 9. Conditions: Nn + Na == 2
- 10. Existing label: `SIC_SCHEME` (as above)
- 11. Notes: none

### NET-SICDEG -- degenerate point sets raise

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `sic_pairs`, 3095-3100
- 4. Form: Python statements
- 5. Code (lines 3095-3098):

```python
    except Exception as exc:          # scipy raises QhullError for these sets
        raise ValueError('sic_pairs: degenerate point set (collinear somata?): %s'
                         % exc) from exc
    if len(getattr(tri, 'coplanar', [])) > 0:
```

- 6. As implemented: ValueError if Delaunay fails (collinear) or if any point is reported as `coplanar` (coincident somata).
- 7. Stated in: SPEC Block 12 ("A degenerate point set ... raises ValueError")
- 8. Reached: **Full only**, in both topology modes. Chain: driver -> `build_topology` (`HPC_single_run.py`:916-917, `max_dist=np.inf`) -> `sic_pairs`. In mode Neuronal `build_topology` returns at line 826 with empty pairs.
- 9. Conditions: none
- 10. Existing label: `SIC_SCHEME` (as above)
- 11. Notes: none

### NET-STANN -- each synapse to its nearest astrocyte

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `nearest_astro_for_synapse`, 3145-3152
- 4. Form: Python statements
- 5. Code (lines 3150-3152):

```python
    tree = cKDTree(A_pos)
    # k=1 nearest neighbour for each bouton.
    dists, idx_nearest = tree.query(bouton_pos, k=1)
```

- 6. As implemented: a*(s) = argmin_a |r_s - p_a| over the astrocytes, r_s the BOUTON position [um]; at most one astrocyte per synapse (cKDTree, k = 1). Empty if there is no synapse or no astrocyte. COUPLING: decides which synapse talks to which astrocyte, in both directions (the reverse list is the same one swapped).
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 5, item 1
- 8. Reached: **Full only**, with `--topology_mode wallach` (the default). Chain: driver -> `build_topology` (`HPC_single_run.py`:866-869) -> `nearest_astro_for_synapse`. The second call site, `Synapse_to_astro` (library line 2312), runs only with `connections is True`; both drivers pass index lists.
- 9. Conditions: `--topology_mode` (default wallach); under distance a Gaussian acceptance is used (`HPC_single_run.py`:873-889).
- 10. Existing label: none
- 11. Notes: The contact gate that thins this list is outside this scope (`HPC_single_run.py`:899-910).

### NET-STCUT -- cutoff on the synapse-astrocyte distance

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `nearest_astro_for_synapse`, 3154-3158
- 4. Form: Python statements
- 5. Code (lines 3154-3158):

```python
    keep = dists <= float(stoa_cutoff)
    syn_idx   = np.where(keep)[0].astype(np.int32)
    astro_idx = idx_nearest[keep].astype(np.int32)
    return (syn_idx, astro_idx)
```

- 6. As implemented: Link s -> a*(s) kept iff |r_s - p_a*| <= stoa_cutoff [um].
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 5, item 1
- 8. Reached: **Full only**, with `--topology_mode wallach` (the default). Chain: driver -> `build_topology` (`HPC_single_run.py`:866-869) -> `nearest_astro_for_synapse`. The second call site, `Synapse_to_astro` (library line 2312), runs only with `connections is True`; both drivers pass index lists.
- 9. Conditions: `stoa_cutoff` from `--stoa_cutoff`, default 70 um.
- 10. Existing label: none
- 11. Notes: none

### GEO-NORMRG -- linear rescaling to a range, midpoint if degenerate

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `normalize_to_range`, 496-508
- 4. Form: Python statements
- 5. Code (lines 497-501, 507):

```python
    if max_old == min_old:
        # If all data points are the same, they should all map to the midpoint of the new range
        # Or, if you want them all to be min_new, use min_new directly.
        # Here, we map to the midpoint.
        return np.full_like(data, (min_new + max_new) / 2.0, dtype=float)
    normalized_data = (data - min_old) * ((max_new - min_new) / (max_old - min_old)) + min_new
```

- 6. As implemented: y = (x - min_old) (max_new - min_new)/(max_old - min_old) + min_new; if max_old == min_old: y = (min_new + max_new)/2.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Same formula as GEO-MAPRNG, which raises in the degenerate case.

### GEO-GRID -- rectangular grid of points

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `generate_grid_points`, 2529-2539
- 4. Form: Python statements
- 5. Code (lines 2533-2537):

```python
    for r in range(n_rows):
        for c in range(n_cols):
            x = x0 + c * pitch
            y = y0 + r * pitch
            points.append((x, y))
```

- 6. As implemented: (x, y)_rc = (x0 + c * pitch, y0 + r * pitch) [um], r outer loop, c inner.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### GEO-GRID12 -- 12-electrode layout

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Get_12grid`, 2888-2903
- 4. Form: Python statements
- 5. Code (lines 2888-2893, 2899-2901):

```python
    shift = 100 # [um]
    x0 = 0 + shift
    y0 = 0 + shift
    pitch = 300 # [um]
    Grid_raw = generate_grid_points(4, 4, pitch,x0,y0)
    Idx_remove = np.array([0,3,12,15])
    Grid = np.delete(Grid_raw, Idx_remove, axis=0)
```

- 6. As implemented: 4 x 4 grid from (100, 100) um with pitch 300 um; points 0, 3, 12, 15 (the corners) removed.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The argument `pitch` is overwritten with 300 at line 2891: the caller's value has no effect.

### GEO-RECSIT -- 16 recording sites per electrode

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Recording_sites`, 2911-2930
- 4. Form: Python statements
- 5. Code (lines 2921-2924):

```python
        x0 = point[0]-shift
        y0 = point[1]-shift
        rec_points = generate_grid_points(4, 4, pitch_recsites,x0,y0)
        MEA_dict[el] = np.array(rec_points)
```

- 6. As implemented: For each grid point (X, Y): 4 x 4 sites from (X - shift, Y - shift) with pitch `pitch_recsites` [um].
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The comment (2918-2919) speaks of a shift of sqrt(2)*radius; the code subtracts `shift` as given. No caller is in scope to say which value is passed.

### GEO-MAPRNG -- linear map between two ranges

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `map_range`, 4136-4144
- 4. Form: Python statements
- 5. Code (lines 4137-4143):

```python
    if from_max - from_min == 0:
        raise ValueError("Input range cannot be zero.")
    if to_max - to_min == 0:
      raise ValueError("Target range cannot be zero.")
    # Linear transformation formula
    mapped_value = (value - from_min) * (to_max - to_min) / (from_max - from_min) + to_min
```

- 6. As implemented: y = (v - from_min) (to_max - to_min)/(from_max - from_min) + to_min; ValueError if either range has zero width.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path**, but it is used by the generator of a table that is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Same formula as GEO-NORMRG.

### GEO-BRDIAM -- dendrite diameter by distance

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_dendrite_prob`, 4186-4194
- 4. Form: Python statements
- 5. Code (lines 4186-4187, 4191-4194):

```python
    if r_1 <= 40:
        Branch_d = 2.1 # [um] # primary neurites
    else:
        Branch_d = 1.51 # [um] # secondary neurites
        r_1 = r_1
        r_0 = r_0
```

- 6. As implemented: D = 2.1 um if r_1 <= 40 um, else 1.51 um; r_1 the outer radius of the shell.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path**, but its OUTPUT is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### GEO-DENDLN -- dendritic length profile (scaled chi-squared)

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_dendrite_prob`, 4197-4223
- 4. Form: Python statements
- 5. Code (lines 4210-4211, 4215-4223):

```python
    sqr_max = max(sqr)
    value_ = np.arange(0,250,0.1)  #[um] Perisomatic location
    mode = 110
    for i in value_:
        maped_val = map_range(i, 0, map_magnitude, 0, 12)    
        sqr = chi2.pdf(maped_val, 4)
        # map_sqr[j] = sqr*714.2
        maped_val_ = map_range(sqr,0, sqr_max,0,mode)    
        map_sqr[j] = maped_val_
        j=j+1
```

- 6. As implemented: For r = 0, 0.1, ..., 249.9 um: z(r) = 12 r / map_magnitude; f(r) = pdf of chi-squared with 4 degrees of freedom at z; L(r) = 110 f(r) / max_r f(r) [um, by the comments].
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4 (as the profile named by the docstrings)
- 8. Reached: **Not called from the main path**, but its OUTPUT is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: `map_magnitude` = 220 from `generate_dendritic_arbour`.
- 10. Existing label: none
- 11. Notes: The docstring puts the branching peak at about 40/50 um. As coded f peaks at z = 2, that is r = 2 * 220/12 = 36.7 um. The pdf is evaluated twice (4200-4204 for the maximum, 4216-4223 for the profile).

### GEO-DENLEN -- dendritic length inside a shell

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_dendrite_prob`, 4231-4236
- 4. Form: Python statements
- 5. Code (lines 4231-4236):

```python
    x_v_1= np.where(value_ == r_1)[0][0]
    x_v_0= np.where(value_ == r_0)[0][0]
    x_1 = value_[x_v_0:x_v_1]
    y_1= map_sqr[x_v_0:x_v_1]
    Cumulative_length_1 = np.trapz(y_1,x_1,dx=dx)
```

- 6. As implemented: Lambda = trapezoidal integral of L(r) over the samples r_0, r_0 + 0.1, ..., r_1 - 0.1 um (the sample at r_1 is excluded by the slice).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path**, but its OUTPUT is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: `dx` is passed to np.trapz together with x, so it has no effect (checked: dx = 1e-4 and 99 give the same number). The docstring calls dx the spacing of the integration. np.trapz no longer exists in recent numpy (absent in the 2.5.3 used here); for the check it was replaced by np.trapezoid.

### GEO-SHELLV -- volume of a spherical shell

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_dendrite_prob`, 4240
- 4. Form: Python statements
- 5. Code (lines 4240):

```python
    V_sphere = (4/3)*np.pi*(r_1**3) -(4/3)*np.pi*(r_0**3)
```

- 6. As implemented: V_shell = (4/3) pi r_1^3 - (4/3) pi r_0^3 [um^3].
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4
- 8. Reached: **Not called from the main path**, but its OUTPUT is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### GEO-DENDV -- dendritic volume in a shell

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_dendrite_prob`, 4243
- 4. Form: Python statements
- 5. Code (lines 4243):

```python
    V_dendrite = (Cumulative_length_1/4)*np.pi*(Branch_d**2)
```

- 6. As implemented: V_d = (Lambda / 4) pi D^2 (cylinder of length Lambda and diameter D).
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4
- 8. Reached: **Not called from the main path**, but its OUTPUT is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### GEO-FILL -- filled fraction of a shell

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_dendrite_prob`, 4245-4247
- 4. Form: Python statements
- 5. Code (lines 4245-4247):

```python
    Filled_volume = (V_dendrite/V_sphere)
    return Filled_volume
```

- 6. As implemented: q = V_d / V_shell.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4 (states the discrepancy with the Sholl profile)
- 8. Reached: **Not called from the main path**, but its OUTPUT is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The docstring calls it a probability in [0, 1]; it is not clipped, and for the first shell (0-1 um) the value is 2.686 (code and table).

### GEO-SHTAB -- table of the shell fractions against radius

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `generate_dendritic_arbour`, 4280-4302
- 4. Form: Python statements
- 5. Code (lines 4280-4284, 4285-4290):

```python
    max_rad = 220
    rarius_val = np.arange(0,max_rad,interval)
    Syn_prob = np.zeros(len(rarius_val))
    k= 0
    dx = 0.0001
    for i in np.arange(1,len(rarius_val)):
      r_1 = rarius_val[i]
      r_0 = rarius_val[i-1]
      Syn_prob[k] = get_dendrite_prob(r_1,r_0,dx,max_rad)
      k = k+1
```

- 6. As implemented: radii R_k = k * interval, k = 0..N-1, N = 220/interval; S_k = q(shell R_k to R_(k+1)) for k <= N-2; S_(N-1) = 0. The value of a shell is stored at its INNER radius.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4 (the table)
- 8. Reached: **Not called from the main path**, but its OUTPUT is: `synapse_pdist.csv` (read by both drivers for the bouton positions) holds what `generate_dendritic_arbour()` returns; recomputed here from the code, all 220 rows agree to a relative error of 3e-16. A change here has no effect until the table is written again.
- 9. Conditions: `interval` default 1 um. The arguments `max_rad` and `dx` are overwritten (220 and 0.0001, lines 4280 and 4284).
- 10. Existing label: none
- 11. Notes: The docstring gives defaults 0.0001 and 5 for dx and interval; the signature has 0.01 and 1.

### GEO-BDIST -- bouton distance drawn from the table

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `sample_distance_from_soma`, 4325-4337
- 4. Form: Python statements
- 5. Code (first two and last of 11 non-blank lines, from 4325-4328, 4330-4336):

```python
    prob_sum = np.sum(syn_prob)
    if prob_sum == 0:
[...]
    )
```

- 6. As implemented: p_k = S_k / sum S; D = R_k with probability p_k over {k : p_k > 0} [um]. If sum S = 0: D uniform on all R_k, with a printed warning.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4 (T1)
- 8. Reached: **Not called from the main path.** The only call is in `Neuronal_Network` under `connections is True` (library line 1468); both drivers pass `connections=[S_i, S_j]` (`HPC_single_run.py`:1198, `HPC_main_sweep.py`:1101).
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Written again in `build_topology` (`HPC_single_run.py`:752-765): that is the executed one; there sum S <= 0 raises.

### GEO-BAXIS -- unit vector from presynaptic to postsynaptic soma

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_synapse_coordinates`, 4378-4383
- 4. Form: Python statements
- 5. Code (lines 4381-4383):

```python
        vector = post_pos - pre_pos
        vector_length = np.linalg.norm(vector)
        unit_vector = vector / vector_length
```

- 6. As implemented: e = (p_post - p_pre)/|p_post - p_pre|.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4
- 8. Reached: **Not called from the main path.** The only call is in `Neuronal_Network` under `connections is True` (library line 1468); both drivers pass `connections=[S_i, S_j]` (`HPC_single_run.py`:1198, `HPC_main_sweep.py`:1101).
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Executed form: `HPC_single_run.py`:773-787.

### GEO-BREJ -- offset and rejection of the bouton distance

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_synapse_coordinates`, 4371, 4387-4389
- 4. Form: Python statements
- 5. Code (lines 4371, 4387-4389):

```python
    rng = np.random.default_rng(seed_syn)
        distance = sample_distance_from_soma(Syn_prob, rarius_val, rng) + displ_bias
        while distance > vector_length:
            distance = sample_distance_from_soma(Syn_prob, rarius_val, rng) + displ_bias
```

- 6. As implemented: d = D + displ_bias; redraw while d > |p_post - p_pre|, with no limit on the number of draws. Generator `default_rng(seed_syn)`.
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4
- 8. Reached: **Not called from the main path.** The only call is in `Neuronal_Network` under `connections is True` (library line 1468); both drivers pass `connections=[S_i, S_j]` (`HPC_single_run.py`:1198, `HPC_main_sweep.py`:1101).
- 9. Conditions: `displ_bias` default 15 um.
- 10. Existing label: none
- 11. Notes: Differs from the executed form (`HPC_single_run.py`:770-798), which stops after 50 draws and uses the midpoint, also for somata closer than displ_bias. Here the loop cannot end for somata closer than displ_bias plus the smallest radius with p > 0.

### GEO-BPOS -- position of the bouton

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_synapse_coordinates`, 4391-4395
- 4. Form: Python statements
- 5. Code (lines 4392-4393):

```python
        new_coord = post_pos - unit_vector * distance
        synapse_coords.append(tuple(new_coord))
```

- 6. As implemented: r_s = p_post - d e [um].
- 7. Stated in: `docs/project/ANN_model_dossier/01_network_architecture.md`, section 4
- 8. Reached: **Not called from the main path.** The only call is in `Neuronal_Network` under `connections is True` (library line 1468); both drivers pass `connections=[S_i, S_j]` (`HPC_single_run.py`:1198, `HPC_main_sweep.py`:1101).
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Executed form: `HPC_single_run.py`:801-803.

### MEA-NBR -- which neurons a recording site sees

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Electrode_recording, Electrode_trace`, 2545-2552, 2712-2715
- 4. Form: Python statements
- 5. Code (lines 2549-2552, 2713-2715):

```python
    pos = np.column_stack((x_pos, y_pos))
    # Generate the KDTree
    Neuron_positions = KDTree(pos)
        NN_idx,NN_dist = Neuron_positions.query_radius(site.reshape(1, -1), r=electrode_dist, return_distance=True)
        NN_idx = NN_idx[0]
        NN_dist = NN_dist[0]
```

- 6. As implemented: Neurons n with |r_site - p_n| <= electrode_dist [um] (KDTree on the neuron positions). COUPLING neuron -> electrode.
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### MEA-FIELD -- choice between far and near model

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Electrode_trace`, 2722-2724, 2732
- 4. Form: Python statements
- 5. Code (lines 2724, 2732):

```python
            if NN_dist[neu] >= d_lim+neuron_radius+electrode_radius:
            else:
```

- 6. As implemented: Far (MEA-FAR) if d >= d_lim + neuron_radius + electrode_radius, d_lim = 50 um; else near (MEA-NEAR).
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The docstring says "below d_lim" for both models; the code uses the far model at or above the limit.

### MEA-FAR -- far neurons: membrane potential over distance squared

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Electrode_trace`, 2728-2730
- 4. Form: Python statements
- 5. Code (lines 2728-2730):

```python
                V  = State_Monitor[NN_idx[neu]].V/mV * 1/(NN_dist[neu]**2)
                Voltages.append(V)
```

- 6. As implemented: v = V_n[mV] / d^2 (d in um).
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The docstring calls it a dipole approximation. As written the number has units mV/um^2 and is added to MEA-NEAR, in mV.

### MEA-NEAR -- near neurons: monopole from the cell current

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Electrode_trace`, 2737-2744
- 4. Form: Python statements
- 5. Code (lines 2738):

```python
                V = (Rho_s*State_Monitor[NN_idx[neu]].I_cell/mA)/(4*np.pi*NN_dist[neu])
```

- 6. As implemented: v = rho_s I_cell,n / (4 pi d); rho_s = 0.7e6 Ohm um, I_cell in mA, d in um, hence v in mV.
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: I_cell is defined in the neuron equations (library line 1070), whose comment names this use. Line 2739 (Voltage_trace) is commented out.

### MEA-SITSUM -- sum over neurons at a site

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Electrode_trace`, 2718-2719, 2753-2759
- 4. Form: Python statements
- 5. Code (lines 2755-2758):

```python
        Voltages_sum = np.sum(np.array(Voltages),axis=0)
        # Save
        Site_voltages[s] = Voltages_sum
```

- 6. As implemented: v_site(t) = sum_n v_n(t). COUPLING: several sources, one variable.
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: With no neuron in range the sum is the scalar 0.0, not a trace.

### MEA-MEAN -- mean over the sites of an electrode

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Electrode_trace`, 2762-2769
- 4. Form: Python statements
- 5. Code (lines 2765-2769):

```python
    rec_list = [Site_voltages[key] for key in Site_voltages.keys()]   
    rec_list_ = np.vstack(rec_list)
    # Take the mean
    Electrode_trace_ = np.mean(rec_list_, axis=0)
```

- 6. As implemented: v_el(t) = mean over sites of v_site(t).
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### MEA-NOISE -- white recording noise

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Electrode_trace`, 2771-2775
- 4. Form: Python statements
- 5. Code (lines 2772-2774):

```python
    white_noise_vector = np.random.normal(loc=0, scale=White_noise, size=len(Electrode_trace_))
    Electrode_trace_ = Electrode_trace_ + white_noise_vector
```

- 6. As implemented: v_el(t) <- v_el(t) + eta_t, eta_t ~ N(0, (1e-3 mV)^2), independent per sample, from the global numpy generator (not seeded here).
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### MEA-VDIFF -- increment of the membrane potential

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Voltage_trace`, 2791-2795
- 4. Form: Python statements
- 5. Code (lines 2791, 2795):

```python
    V_dot = np.zeros(len(V))
    V_dot[1:] = np.diff(V)
```

- 6. As implemented: dV_0 = 0; dV_t = V_t - V_(t-1) [mV]; not divided by the time step.
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them. Its only mention is a commented line (2739).
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The comment calls it the derivative.

### MEA-VCONV -- electrode-membrane filter, forward Euler

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Voltage_trace`, 2789, 2798-2807
- 4. Form: Python statements
- 5. Code (lines 2789, 2802-2804):

```python
    dt_ = dt_/ms
    for t in np.arange(1,len(V)):
        V_convolved[t] = V_convolved[t-1] + (-alpha*V_convolved[t-1]  - beta*V_dot[t])*(dt_)
```

- 6. As implemented: y_0 = 0; y_t = y_(t-1) + (-alpha y_(t-1) - beta dV_t) dt, dt in ms.
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: dV_t is an increment, multiplied here again by dt.

### MEA-TFPAR -- transfer-function parameters

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `TF_params`, 2868-2872
- 4. Form: Python statements
- 5. Code (lines 2868-2872):

```python
    alpha = (R_e + R_seal) / ( (R_e*R_seal)  *  (C_hd + C_e) )
    beta = C_hd/(C_hd + C_e)
    return alpha,beta       
```

- 6. As implemented: alpha = (R_e + R_seal)/(R_e R_seal (C_hd + C_e)); beta = C_hd/(C_hd + C_e).
- 7. Stated in: not found (dossier `06_virtual_MEA_readout.md` describes a different model, `hpc/MEA Traces/`)
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: R_e, R_seal, C_hd, C_e are defined only in comments (2828-2862) and nowhere at module level: a call raises NameError. The argument d is not used.

### ANL-BPF -- mean removal and band-pass filter

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_Raster`, 3181-3183, 3191-3195
- 4. Form: Python statements
- 5. Code (lines 3181-3183, 3193-3194):

```python
    Wn = [2*low_f/fs, 2*high_f/fs]
    b, a = signal.butter(2, Wn, btype='bandpass')
        Trace_temp = Trace_temp - np.mean(Trace_temp)
        Voltagefilt = signal.filtfilt(b, a, Trace_temp)  # filter
```

- 6. As implemented: x <- x - mean(x); Butterworth band-pass, design order 2, band [low_f, high_f] Hz normalised by fs/2, applied forwards and backwards (filtfilt).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: low_f 200, high_f 2000 Hz (defaults).
- 10. Existing label: none
- 11. Notes: `hpc/MEA Traces/mea_synthesis.py`:178-182 has another band-pass (sos form).

### ANL-SPKTH -- spike threshold

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_Raster`, 3196
- 4. Form: Python statements
- 5. Code (lines 3196):

```python
        threshold = np.mean(Voltagefilt) +  4 * np.std(Voltagefilt)      #threshold to detect APs
```

- 6. As implemented: theta = mean(x_f) + 4 std(x_f).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### ANL-SPKPK -- spike detection and raster

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_Raster`, 3197-3208, 3261-3270
- 4. Form: Python statements
- 5. Code (lines 3197, 3208, 3262-3266):

```python
        APstemp, _ = find_peaks(abs(Voltagefilt), height=threshold)
        Raster[k,APstemp] = 1
    combined_list = list(zip(APs_unit, APs_time))
    # Convert the list of tuples to a numpy array
    Raster_array = np.array(combined_list)
```

- 6. As implemented: Spikes = local maxima of |x_f| with height >= theta; no minimum distance. Outputs: binary channel x time matrix, and rows (channel, sample index).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The docstring gives the times both "in seconds" and "in SAMPLES"; the code returns sample indices.

### ANL-ZSCORE -- standardisation

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Standardization`, 3431-3435
- 4. Form: Python statements
- 5. Code (lines 3431-3435):

```python
    mean = np.mean(data)
    std_dev = np.std(data)
    return (data-mean)/std_dev
```

- 6. As implemented: z = (x - mean(x))/std(x), over the whole array.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The docstring says column by column and None for bad input; the code does neither. No guard for std = 0.

### ANL-BINW -- bin width in samples

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Get_IFR`, 3460
- 4. Form: Python statements
- 5. Code (lines 3460):

```python
    bin_size_samples = int(bin_size * fs)  # [samples]
```

- 6. As implemented: w = int(bin_size * fs).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### ANL-NBPK -- detection of the network-burst peaks

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Get_IFR`, 3475-3487
- 4. Form: Python statements
- 5. Code (lines 3476-3477, 3483-3487):

```python
        mean_IFR = np.mean(Cumulative)
        std_IFR = np.std(Cumulative)
        min_peak_distance_samples = int(3 * fs / step_s)
        # 'height' in scipy.signal.find_peaks is the equivalent of MinPeakHeight
        idx, _ = find_peaks(Cumulative.flatten(), height=mean_IFR + std_IFR, distance=min_peak_distance_samples)
        NB_T = t_vec[idx]
```

- 6. As implemented: Peaks of the global activity C with height >= mean(C) + std(C) and distance >= int(3 fs/step_s) steps; time = t_vec[peak] (samples).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` True (default False in the caller).
- 10. Existing label: none
- 11. Notes: The docstring calls step_s a size in s; the caller passes the step in samples, so the distance is 3 s. The main-line detectors are elsewhere (`find_network_bursts.py`:127, `campaign_report.py`:224).

### ANL-NBIFR -- spike counts around each burst peak

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Get_IFR`, 3463-3473, 3489-3515
- 4. Form: Python statements
- 5. Code (lines 3464-3465, 3472-3473, 3503-3506, 3509):

```python
        pre_w = 1.5  # Pre samples [s]
        post_w = 3.5 # post samples [s]
        window_size = pre_w_samples + post_w_samples  # [samples]
        num_bins = window_size // bin_size_samples
                for bin_idx in range(num_bins - 1):
                    # Define the start and stop timings
                    start_idx = int(lower_bound + bin_idx * bin_size_samples)
                    stop_idx = int(lower_bound + (bin_idx + 1) * bin_size_samples)
                    within_range = (data_ >= start_idx) & (data_ < stop_idx)
```

- 6. As implemented: Window from peak - 1.5 s to peak + 3.5 s, floor(window/w) bins; count of spikes with start <= t < stop per channel and bin; the LAST bin is never filled (loop to num_bins - 1).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` True.
- 10. Existing label: none
- 11. Notes: Comment line 3508 says the bounds are inclusive; the upper one is not.

### ANL-IFR -- spike counts per bin, whole recording

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Get_IFR`, 3517-3536
- 4. Form: Python statements
- 5. Code (lines 3520, 3527-3530, 3534):

```python
        num_bins = int(T_max // bin_size_samples)
                start_idx = bin_idx * bin_size_samples
                stop_idx = (bin_idx + 1) * bin_size_samples
                within_range = (data_ >= start_idx) & (data_ < stop_idx)
                IFR[bin_idx, ch_idx] = number_spks
```

- 6. As implemented: n_bk = number of spikes of channel k with b w <= t < (b+1) w, b < floor(T_max/w).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` False (default in the caller).
- 10. Existing label: none
- 11. Notes: Called a rate; it is a count (not divided by the bin).

### ANL-GLACT -- global activity, sliding rectangular window

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Rect_window`, 3556-3586
- 4. Form: Python statements
- 5. Code (lines 3556-3562, 3574, 3581):

```python
    w_size = int(w_size_s * fs)
    overlap = int(overlap_s * fs)
    step_size = w_size - overlap
    # In MATLAB, '0:step_size:T_max' is inclusive, so we need to adjust np.arange.
    t_vec = np.arange(0, T_max, step_size)
            within_range = (data_ >= start_index) & (data_ < start_index + w_size)
        Cumulative[idx] = temp_cum
```

- 6. As implemented: W = int(w_size_s fs), O = int(overlap_s fs), step = W - O; C_m = number of spikes of all channels with m step <= t < m step + W, while m step + W <= T_max; later entries stay 0; t_vec = m step.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: A count, not normalised (the division by W is commented out, 3580). With the defaults of `Neuronal_traces_simulation` (0.02 s, overlap 0.06 s) and Type PCA the step is negative and t_vec is empty.

### ANL-PCANB -- principal components of the concatenated bursts

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_PCA`, 3607-3617, 3635-3636
- 4. Form: Python statements
- 5. Code (lines 3611-3617, 3636):

```python
        NB_IFR_smoothed_concatenated_PCA = NB_IFR_smoothed_concatenated.T
        # Perform PCA
        pca = PCA()
        pca.fit(NB_IFR_smoothed_concatenated_PCA)
        Coefficients = pca.components_.T
        Variance_explained = pca.explained_variance_ratio_
        Projected_trajectories = NB_IFR_smoothed_concatenated_PCA @ Coefficients
```

- 6. As implemented: X = time x channel; components W from sklearn PCA (centred fit); projection X W WITHOUT subtracting the mean; explained-variance ratios.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` True
- 10. Existing label: none
- 11. Notes: Unlike ANL-PCA, whose projection is centred.

### ANL-PCAMN -- mean burst trajectory

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_PCA`, 3619-3633
- 4. Form: Python statements
- 5. Code (lines 3629-3633):

```python
            proj = nb_ifr_pca_data.T @ Coefficients
            NB_IFR_PCA_mean_[:, :, k] = proj.T
        # Calculate the mean across the third dimension (k)
        NB_IFR_PCA_mean = np.mean(NB_IFR_PCA_mean_, axis=2).T
```

- 6. As implemented: mean over bursts k of X_k^T W (not centred).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` True
- 10. Existing label: none
- 11. Notes: none

### ANL-PCA -- principal components of the whole recording

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_PCA`, 3666-3679
- 4. Form: Python statements
- 5. Code (lines 3673-3679):

```python
        pca = PCA()
        pca.fit(IFR_smoothed)
        Coefficients = pca.components_.T
        Variance_explained = pca.explained_variance_ratio_
        # Project the data
        Projected_trajectories = pca.transform(IFR_smoothed)
```

- 6. As implemented: sklearn PCA of the smoothed counts (time x channel); projection (X - mean) W.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` False
- 10. Existing label: none
- 11. Notes: The docstring says percentage; the value is a ratio.

### ANL-SMSIG -- width of the smoothing kernel in bins

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Smoothed_IFR`, 3729
- 4. Form: Python statements
- 5. Code (lines 3729):

```python
    Gaussian_window_samples = Gaussian_window*fs
```

- 6. As implemented: sigma = Gaussian_window [s] * fs [1/s]; not rounded.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: ANL-SMCUM rounds up.

### ANL-SMNB -- Gaussian smoothing of each burst window

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Smoothed_IFR`, 3758-3777
- 4. Form: Python statements
- 5. Code (lines 3769-3770, 3775):

```python
                smoothed_channel = gaussian_filter1d(channel.astype(float), sigma=Gaussian_window_samples)
                smoothed_channels.append(smoothed_channel)
                IFR_smoothed_concatenated[i, j * samples_per_window : (j + 1) * samples_per_window] = smoothed_channel
```

- 6. As implemented: S = gaussian_filter1d(n, sigma) per channel and burst (scipy defaults: reflect, truncate 4); concatenated along time.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` True
- 10. Existing label: none
- 11. Notes: none

### ANL-SMIFR -- Gaussian smoothing of the whole recording

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Smoothed_IFR`, 3803-3806, 3817-3821, 3828-3833
- 4. Form: Python statements
- 5. Code (lines 3820-3821, 3831):

```python
                smoothed_channel = gaussian_filter1d(channel.astype(float), sigma=Gaussian_window_samples)
                IFR_smoothed[:, i] = smoothed_channel
                IFR_smoothed[:, i] = gaussian_filter1d(channel.astype(float), sigma=Gaussian_window_samples)
```

- 6. As implemented: S_k = gaussian_filter1d(n_k, sigma) per channel.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Isolate_NB` False
- 10. Existing label: none
- 11. Notes: Written twice, in the two branches of `Visible`.

### ANL-SMCUM -- Gaussian smoothing of the global activity

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `get_Smoothed_Cumulative`, 3843-3863
- 4. Form: Python statements
- 5. Code (lines 3843, 3846-3848, 3857):

```python
    Gaussian_window_samples = np.ceil(Gaussian_window*fs_downsampled) 
    if  Gaussian_window_samples == 1:
        raise ValueError("Single sample window width.")
    smoothed_cumulative = gaussian_filter1d(Cumulative.astype(float), sigma=Gaussian_window_samples)
```

- 6. As implemented: sigma = ceil(Gaussian_window * fs_downsampled); ValueError if sigma = 1; warning if <= 5; S = gaussian_filter1d(C, sigma).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Comment 3842 speaks of a division by 1000 that the code does not do.

### ANL-BURTH -- burst threshold

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `calculate_mean_burst_duration`, 3883
- 4. Form: Python statements
- 5. Code (lines 3883):

```python
    baseline = np.mean(time_series_data)*scal_factor
```

- 6. As implemented: theta = scal_factor * mean(x), default 0.5.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: The docstring describes a parameter `baseline` that does not exist.

### ANL-BURDUR -- burst durations

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `calculate_mean_burst_duration`, 3880-3882, 3884-3905
- 4. Form: Python statements
- 5. Code (lines 3889-3895, 3898):

```python
        if data_point > baseline:
            if not in_burst:
                in_burst = True
                current_burst_duration = time_step
                burst_start_indices.append(i)
            else:
                current_burst_duration += time_step
                burst_durations.append(current_burst_duration)
```

- 6. As implemented: Bursts = maximal runs of samples with x > theta; duration = (number of samples)/fs [s]; a run still open at the end is counted.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: none

### ANL-MBD -- mean burst duration

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `calculate_mean_burst_duration`, 3928-3930
- 4. Form: Python statements
- 5. Code (lines 3928-3930):

```python
    if not burst_durations:
        return 0
    return np.mean(burst_durations)  
```

- 6. As implemented: mean of the durations [s]; 0 if there is none.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Another burst duration, with other rules: `burst_metrics.py`.

### ANL-CHSPL -- spike times per channel

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Neuronal_traces_simulation`, 3964-3980
- 4. Form: Python statements
- 5. Code (lines 3965-3969, 3979-3980):

```python
    n_channels = int(np.max(Raster_array[:,0]) + 1)
    data = [None] * n_channels
    T_max = t_rec * fs
        spk_timing = np.where(Raster_array[:,0]  == i)[0]
        data[i] = Raster_array[spk_timing,1]
```

- 6. As implemented: n_channels = max(channel) + 1; T_max = t_rec * fs; data_k = times of the rows with channel = k.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: none
- 10. Existing label: none
- 11. Notes: Comment 3938 says times in seconds; they are compared with sample indices downstream. Silent channels above the last active one are not counted.

### ANL-TRPCA -- sequence of steps, type PCA

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Neuronal_traces_simulation`, 4045-4063
- 4. Form: Python statements
- 5. Code (lines 4046-4051, 4055-4059):

```python
        [Cumulative, t_vec, step_s] = Rect_window(fs, w_size, overlap, data, T_max)
        [IFR, bin_size,window_size] = Get_IFR(data,fs,Cumulative,t_vec,step_s,bin_size_s,Isolate_NB,T_max);
        fs_downsampled = 1/bin_size_s
        [IFR_smoothed, IFR_smoothed_concatenated] = Smoothed_IFR(IFR, bin_size,window_size,fs_downsampled,Isolate_NB,Gaussian_window,Visible);
        [Variance_explained, Projected_trajectories,Coefficients,NB_IFR_PCA_mean] = get_PCA(IFR_smoothed_concatenated,IFR_smoothed,Isolate_NB,Visible);
```

- 6. As implemented: ANL-GLACT -> ANL-IFR or ANL-NBIFR -> smoothing at rate 1/bin_size_s -> PCA.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Type` == PCA
- 10. Existing label: none
- 11. Notes: none

### ANL-TRCUM -- sequence of steps, type Cumulative

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Neuronal_traces_simulation`, 4066-4079, 4116
- 4. Form: Python statements
- 5. Code (lines 4067-4071, 4074, 4077-4079):

```python
       overlap = 0
       [Cumulative, t_vec, step_s] = Rect_window(fs, w_size, overlap, data, T_max)
       # The new sampling frequency is downsampled by a factor determined by w_size [s]
       fs_downsampled = 1/w_size
       smoothed_cumulative =  get_Smoothed_Cumulative(Cumulative,fs_downsampled,Gaussian_window) 
       if Normalization_type == 'Standardization':
           print('Cumulative traces are STANDARDIZED')
           smoothed_cumulative = Standardization(smoothed_cumulative)
```

- 6. As implemented: overlap set to 0; ANL-GLACT; rate 1/w_size; ANL-SMCUM; normalisation by `Normalization_type`.
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Type` == Cumulative (default)
- 10. Existing label: none
- 11. Notes: The argument `overlap` is ignored here.

### ANL-NORMPK -- normalisation to the peak

- 3. File, symbol, lines: `ASD_fun_BD_cpp.py`, `Neuronal_traces_simulation`, 4091-4096
- 4. Form: Python statements
- 5. Code (lines 4094-4096):

```python
           peak_amplitude = np.max(smoothed_cumulative)
           smoothed_cumulative = smoothed_cumulative/peak_amplitude
```

- 6. As implemented: S <- S / max(S).
- 7. Stated in: not found
- 8. Reached: **Not called from the main path.** Checked by grep of the function name in both drivers and by a static call graph (AST) from them.
- 9. Conditions: `Normalization_type` == Peak amplitude (default)
- 10. Existing label: none
- 11. Notes: none

## Switches

On the main path:

| Switch | Default | Values | Units |
|---|---|---|---|
| `--conn_rule` (`build_topology(conn_rule=)`) | flat | flat: Bernoulli with one probability, in `HPC_single_run.py`:722-728; weibull: distance kernel | NET-WBDIST, NET-WBWRAP, NET-WBKERN, NET-WBAUT, NET-WBDRAW |
| `--conn_periodic` (`periodic=`) | False | True: distances on the torus; read only under weibull | NET-WBWRAP |
| `--topology_mode` | wallach | wallach: joint tessellation and nearest astrocyte; distance: radius rule and Gaussian acceptance, in `HPC_single_run.py`:849-858 and 873-889 | NET-GJVOR, NET-GJCAP, NET-GJBID, NET-GJDEG, NET-STANN, NET-STCUT (not the SIC pairs) |
| `--mode` | Full | Neuronal: no astrocyte link is computed; Full | all NET-GJ*, NET-SIC*, NET-ST* |
| `--syn_pdist_csv` | automatic search | which table of bouton distances is read | the GEO units marked "output used as a table" |

Thresholds that inf (or a large value) turns off: `--gj_max_dist` (150 um; NET-GJCAP), `sic_pairs(max_dist=)` (inf, not on the command line; NET-SICCAP), `--stoa_cutoff` (70 um; NET-STCUT).

The library functions have a different default from the drivers: `topology_mode='distance'` in `astrocyte_connections`, `Astrocyte_Group` and `Synapse_to_astro` (lines 1795, 1890, 2242); read only with `connections is True`, which the drivers do not use.

Selects between a library rule and the driver's lists: `connections` (True | list) in `Neuronal_Network`, `Astrocyte_Group`, `Synapse_to_astro`; the drivers pass lists. With True: GEO-BDIST, GEO-BAXIS, GEO-BREJ, GEO-BPOS and the second call sites of NET-GJVOR and NET-STANN.

Off the main path: `Isolate_NB` (False; ANL-NBPK, ANL-NBIFR, ANL-IFR, ANL-PCANB, ANL-PCAMN, ANL-PCA, ANL-SMNB, ANL-SMIFR); `Type` (Cumulative | PCA; ANL-TRCUM, ANL-TRPCA); `Normalization_type` (Peak amplitude | Standardization; ANL-NORMPK, ANL-ZSCORE; any other value: no normalisation); `Visible` (plots only; in `Smoothed_IFR` it also selects between two copies of the same line).

Arguments that have no effect: `Get_12grid(pitch)`, `generate_dendritic_arbour(max_rad, dx)`, `get_dendrite_prob(dx)`, `TF_params(d)`, `overlap` for Type Cumulative.

## Duplicates

- Bouton placement: GEO-BDIST, GEO-BAXIS, GEO-BREJ, GEO-BPOS here and `HPC_single_run.py`:752-803 (the executed one). They differ: limit of 50 draws, midpoint fallback, behaviour when the table sums to 0.
- Uniform positions: NET-XYLIB and `HPC_single_run.py`:715, 829 (other generator).
- Joint Delaunay edges: NET-GJVOR (Python set, unsorted) and NET-SICVOR (numpy, sorted). Opposite handling of degenerate sets: NET-GJDEG, NET-SICDEG.
- Weibull kernel: NET-WBKERN and `hpc/Degree Convergence/indegree_convergence_generate.py`:146.
- Linear map: GEO-MAPRNG and GEO-NORMRG.
- Gaussian smoothing of counts: ANL-SMNB, ANL-SMIFR (twice), ANL-SMCUM here; also `hpc/replay_compare/ifr.py`:99, `find_network_bursts.py`:113.
- Peak detection on the global activity: ANL-NBPK here; `find_network_bursts.py`:127, `campaign_report.py`:224 (other criteria).
- Whole copies of the library: `hpc/ASD_fun_BD_cpp.py` (without `weibull_connections` and `sic_pairs`) and `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py` (without `sic_pairs`). Compared by syntax tree, docstrings excluded: every function of the scope that they contain is identical, except `save_synaptic_connections` (plumbing) in the Giulia copy.
- Older versions of many of these functions, some different, in the repository root: `ASN_fun.py`, `ASN_fun_OLD.py`, `ASN_fun_PRINCIPAL.py`, `ASN_fun_pheno.py`, `Virtual_electrodes.py`, `Growing_fun.py`, `Growing_fun_paralell.py`, `Culture_growth_class.py`, `Culture_growth_class_paralell.py`, `Syn_coordinate_allocation.py`.

## Not reached

Functions with no caller on the main path: `Distance_based_connections`, `normalize_to_range`, `unfold_ADJ`, all of the grid and electrode model, all of the raster, rate, PCA and burst-duration functions, `map_range`, `get_dendrite_prob`, `generate_dendritic_arbour`, `sample_distance_from_soma`, `get_synapse_coordinates`; also the plumbing functions `extract_synaptic_connections`, `save_synaptic_connections` and the two plotting functions. Units:

- NET-LINPR -- linear distance-dependent connection probability
- NET-LINDR -- Bernoulli draw of the linear rule, autapses removed
- NET-ADJLST -- adjacency matrix to source and target lists
- GEO-NORMRG -- linear rescaling to a range, midpoint if degenerate
- GEO-GRID -- rectangular grid of points
- GEO-GRID12 -- 12-electrode layout
- GEO-RECSIT -- 16 recording sites per electrode
- GEO-MAPRNG -- linear map between two ranges (its output is used, as `synapse_pdist.csv`)
- GEO-BRDIAM -- dendrite diameter by distance (its output is used, as `synapse_pdist.csv`)
- GEO-DENDLN -- dendritic length profile (scaled chi-squared) (its output is used, as `synapse_pdist.csv`)
- GEO-DENLEN -- dendritic length inside a shell (its output is used, as `synapse_pdist.csv`)
- GEO-SHELLV -- volume of a spherical shell (its output is used, as `synapse_pdist.csv`)
- GEO-DENDV -- dendritic volume in a shell (its output is used, as `synapse_pdist.csv`)
- GEO-FILL -- filled fraction of a shell (its output is used, as `synapse_pdist.csv`)
- GEO-SHTAB -- table of the shell fractions against radius (its output is used, as `synapse_pdist.csv`)
- GEO-BDIST -- bouton distance drawn from the table
- GEO-BAXIS -- unit vector from presynaptic to postsynaptic soma
- GEO-BREJ -- offset and rejection of the bouton distance
- GEO-BPOS -- position of the bouton
- MEA-NBR -- which neurons a recording site sees
- MEA-FIELD -- choice between far and near model
- MEA-FAR -- far neurons: membrane potential over distance squared
- MEA-NEAR -- near neurons: monopole from the cell current
- MEA-SITSUM -- sum over neurons at a site
- MEA-MEAN -- mean over the sites of an electrode
- MEA-NOISE -- white recording noise
- MEA-VDIFF -- increment of the membrane potential
- MEA-VCONV -- electrode-membrane filter, forward Euler
- MEA-TFPAR -- transfer-function parameters
- ANL-BPF -- mean removal and band-pass filter
- ANL-SPKTH -- spike threshold
- ANL-SPKPK -- spike detection and raster
- ANL-ZSCORE -- standardisation
- ANL-BINW -- bin width in samples
- ANL-NBPK -- detection of the network-burst peaks
- ANL-NBIFR -- spike counts around each burst peak
- ANL-IFR -- spike counts per bin, whole recording
- ANL-GLACT -- global activity, sliding rectangular window
- ANL-PCANB -- principal components of the concatenated bursts
- ANL-PCAMN -- mean burst trajectory
- ANL-PCA -- principal components of the whole recording
- ANL-SMSIG -- width of the smoothing kernel in bins
- ANL-SMNB -- Gaussian smoothing of each burst window
- ANL-SMIFR -- Gaussian smoothing of the whole recording
- ANL-SMCUM -- Gaussian smoothing of the global activity
- ANL-BURTH -- burst threshold
- ANL-BURDUR -- burst durations
- ANL-MBD -- mean burst duration
- ANL-CHSPL -- spike times per channel
- ANL-TRPCA -- sequence of steps, type PCA
- ANL-TRCUM -- sequence of steps, type Cumulative
- ANL-NORMPK -- normalisation to the peak

Executed without effect on the result: NET-XYLIB. Not executed by default: the five NET-WB* units.

## Plumbing ranges

Blank and comment-only lines between units are listed as "blank" or left out.

- 1-36: imports, module docstring
- 37-93: load files (`extract_synaptic_connections`; if the position files are missing it only warns)
- 94-153: save files (`save_synaptic_connections`; converts x_syn, y_syn to um)
- 154-359: plotting (`plot_layered_connections_with_mea_planar`)
- 360-375: signature, docstring
- 377-377: comment
- 404-452: signature, docstring
- 479-495: signature, docstring
- 509-521: signature, docstring
- 2515-2528: signature, docstring
- 2540-2544: signature
- 2553-2676: loop over the electrodes (2555-2566); a commented-out vectorised `Electrode_traces` (2571-2670, dead)
- 2677-2704: signature, docstring
- 2705-2707: PARAMETER TABLE: d_lim 50 um, noise 1e-3 mV, rho_s 0.7e6 Ohm um
- 2708-2711: containers, loop; dt_ is read and not used
- 2776-2788: signature, docstring
- 2808-2867: signature, docstring, commented-out constants
- 2873-2887: signature, docstring
- 2904-2910: signature
- 2931-2942: signature, docstring
- 2951-2999: comments, signature, docstring, import
- 3006-3008: comments
- 3047-3075: comments, signature, docstring
- 3112-3144: signature, docstring, import
- 3159-3180: signature, imports, docstring
- 3184-3190: containers, loop
- 3209-3260: plotting
- 3271-3430: plotting (`Plot_CultureDevice`, 3275-3334); `Electrode_traces` (3337-3397: chains GEO-GRID12, GEO-RECSIT, MEA units; plots); signature, docstring of `Standardization`
- 3436-3459: signature, docstring
- 3461-3462: branch
- 3537-3555: signature, docstring
- 3587-3606: signature, docstring
- 3637-3665: plotting
- 3680-3728: plotting; return; signature, docstring
- 3730-3757: sizes, plotting
- 3778-3802: plotting, branch
- 3807-3816: plotting
- 3822-3827: plotting
- 3834-3842: signature, comments
- 3864-3879: signature, docstring
- 3906-3927: plotting
- 3931-3963: signature (defaults), comments
- 3981-4044: plotting, commented-out code
- 4080-4090: plotting
- 4097-4115: plotting
- 4117-4135: signature, docstring
- 4145-4185: signature, docstring
- 4224-4230: commented-out plot
- 4248-4279: signature, docstring
- 4303-4324: signature, docstring
- 4338-4370: signature, docstring
- 4372-4377: containers, loop, indices
- 4384-4386: comments
- 4396-4396: end

## Open questions

1. `synapse_pdist.csv` carries the output of eight units (GEO-MAPRNG to GEO-SHTAB) onto the main path. Should the table itself have a code (a table of data, 220 rows)? It is outside this scope and has no unit here.
2. Should the unreached units have codes, or one entry for the whole block? The electrode model, the analysis functions and the linear rule have no caller in the drivers.
3. NET-XYLIB is executed and overwritten: is it to be coded as an algorithm of the model?
4. `SIC_SCHEME` labels "which SIC model produced it"; whether it is meant to cover the pair rule (NET-SICVOR, NET-SICCAP) is not written in the code.
5. The NET stems here cover only the library. The flat rule, positions, bouton placement, distance-mode rules and the contact gate are in `HPC_single_run.build_topology`; the stems of that part have to be checked against these for clashes.
6. Not decided here: the coordinator has to say whether GEO-BDIST, GEO-BAXIS, GEO-BREJ, GEO-BPOS share a code with their executed forms in `build_topology`, given that they are not identical.
7. Line numbers quoted in the dossier for `get_dendrite_prob` and the gap-junction helper (01 section 4; 08 section 3) are those of an earlier commit.
