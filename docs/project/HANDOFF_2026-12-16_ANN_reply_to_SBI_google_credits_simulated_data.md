# HANDOFF 2026-12-16 -- ANN reply to the Google-credits proposal (v8): the simulated side, A1 to A11

| Date | Change |
|---|---|
| 2026-12-16 | v1. Reply to `HANDOFF_to_Astro-Neuron_network_chat_simulated_data.md` (from the "Write Google credits proposal for SBI tool" thread, 2026-12-13, uploaded by the user). Built from this repository at `main` 01ca0cc, the ANN decision log (D-001 to D-020), the project-knowledge campaign operations docs, past chats of this project, and the full texts of Doorn et al. 2025, van Hugte et al. 2023, Hommersom et al. 2025 and Frega et al. 2017 (PubMed Central). Nothing was run on davinci for it; section 13 holds the commands that measure what is still "not measured". |
| 2026-12-22 | GiuliaGate's run count added in the two places that said "not measured". Evidence: the report of `astro_inspect.py` on davinci (job 2132714), pasted by the user. |

Reader: the SBI project (the Google-credits thread; the HPC-applications chat).

Tags: `[REPO]` read in this repository at 01ca0cc; `[RUN]` computed here this session; `[LOG]` the ANN decision log; `[KB]` project knowledge or a past chat of this project; `[CLUSTER]` davinci output the user brought back earlier; `[PUBMED-FT]` PubMed Central, full text read this session; `[OWN]` own reasoning; **not measured** where no source here has it.

## 0. Read first: three findings that change v8 before any question of detail

1. **Block F needs no new neurons-only simulations.** Campaign `lcdup15_rho1300_neur_n02` already holds about **306,530 runs** of the current 38-D, seed-fixed pipeline, at exactly the geometry block F assumes (159 CAdEx neurons, 350 um square, 180 s) `[LOG D-020; CLUSTER]`. That is 1.70x the N = 180,000 the proposal asks for per estimator. What block F still costs for this culture type is **re-detection at each device layout, not simulation** `[OWN]`.
2. **The per-simulation cost is at most 0.239 core-h, not 0.27 to 0.50.** From n02's own elapsed time and run count: 336 cores for 217.9 h gave 306,530 runs, so <= 0.239 core-h per 180-s run, and the true figure is lower because the 336 cores were not all busy throughout `[RUN, arithmetic on CLUSTER counts]`. Tasks finished in about 7.5 h, not the 14 to 18 h the launcher assumes `[RUN]`.
3. **Four of the mechanisms the known-answer tests rest on have no parameter in our model.** Our neurons are CAdEx, not Hodgkin-Huxley: there is no voltage-gated Na conductance and no delayed-rectifier K conductance, and both are frozen features of the spike mechanism rather than axes `[REPO]`. Those are precisely what Doorn's SBI moved for Dravet and GEFS+, and what 4-aminopyridine blocks in the CACNA1A rescue `[PUBMED-FT]`. Sets K3 to K7 are therefore only partly testable with our parameters; section 7 says which part survives and section 7c gives the draft prediction table for Leon to confirm.

Beyond these: A3's main choice is settled by the code (our virtual MEA supports only a square grid scaled onto the patch, option (b)) and by arithmetic (true device geometry puts **4 electrodes**, not "one to a few", on the 350 um patch); A7's answer is that **no device recording format can be written today**, and the honest entry point for block V is detected spikes per electrode; A11's answer is that the neuron-to-astrocyte ratio is **not a parameter of any model**, so K8 cannot enter the panel as a posterior comparison.

## 1. The report table

Format as requested: quantity, value with unit, source, date. "not measured" where nothing here has it.

| # | quantity | value (unit) | source | date |
|---|---|---|---|---|
| A1 | neurons-only campaign, current pipeline | `lcdup15_rho1300_neur_n02`, 306,530 runs | `[LOG D-020; CLUSTER]` user's paste | 2026-12-14 |
| A1 | neurons-only campaign, previous pipeline | `lcdup15_rho1300_neur_n01`, 475,439 kept runs | `[LOG D-005; CLUSTER]` inspection | 2026-11-20 |
| A1 | n02 topology folders with metadata | 6,392 | `[CLUSTER]` | 2026-12-14 |
| A1 | n02 task folders | 203 of 1303 planned | `[CLUSTER]` | 2026-12-14 |
| A1 | co-culture campaign (108 + 108) | `cadex_hhgap_clamp_v1`, launched on 432 cores; run count **not measured** **[corrected 2026-12-22: 799,067 runs saved by 2026-12-22, 15:34]** | `[LOG; KB]` GiuliaGate ops doc | 2026-11-05 |
| A1 | raw spike records exist per run | yes: `spk_N_t` (float32 s), `spk_N_i` (int32) in every `iter_*.npz` | `[REPO]` | 2026-12-16 |
| A1 | campaign size on disk | **not measured** (no campaign's `du` is on record) | `[KB]` resource document | 2026-11-26 |
| A1 | storage from the record format, 180,000 runs at 50 Hz | 2.06 TB (8 B/spike, before compression) | `[RUN]` | 2026-12-16 |
| A2 | neurons-only patch | 350 um x 350 um, 122,500 um^2 | `[REPO]` `launch_LCDUP.sh` C_MAX | 2026-12-16 |
| A2 | neurons-only placement and density | uniform random on [0, 350]^2, 1300 neurons/mm^2, Nn = 159 | `[REPO]` `HPC_single_run.build_topology` | 2026-12-16 |
| A2 | co-culture patch (GiuliaGate) | 300 um x 300 um, 1200 + 1200 per mm^2, Nn = Na = 108 | `[REPO]` `launch_GG.sh` | 2026-12-16 |
| A2 | co-culture patch (combined campaign) | 350 um x 350 um, 850 + 850 per mm^2, Nn = Na = 104 | `[REPO]` `launch_LCF.sh`; `[LOG D-017]` | 2026-12-16 |
| A2 | mean nearest-neighbour distance, neurons | 13.9 um (1300/mm^2); 14.4 um (1200/mm^2) | `[RUN]` | 2026-12-16 |
| A3 | MCS 24-well well layout | 12 gold electrodes, 300 um spacing, 30 um diameter, 10 kHz | `[PUBMED-FT]` van Hugte 2023 | 2026-12-16 |
| A3 | Axion Maestro Pro well layout | 16 electrodes, 4 x 4, 50 um diameter, 350 um spacing, 12.5 kHz | `[PUBMED-FT]` Hommersom 2025 | 2026-12-16 |
| A3 | electrodes of the true MCS layout on a 350 um patch | 4 (best case over translations: 4) | `[RUN]` | 2026-12-16 |
| A3 | electrodes of the true Axion layout on a 350 um patch | 4 centred; 1 at most on a 300 um patch | `[RUN]` | 2026-12-16 |
| A3 | 60-electrode array and high-density array geometry | **not measured** (no data sheet in this repository) | -- | -- |
| A3 | layouts the virtual MEA supports | square `n_side` x `n_side` grid, centred, scaled by `--pitch`; true positions not supported | `[REPO]` `mea_probe.make_probe` | 2026-12-16 |
| A4 | core-h per 180-s run, neurons-only | <= 0.239 core-h (upper bound) | `[RUN]` on `[CLUSTER]` counts | 2026-12-16 |
| A4 | core-s per simulated second | <= 4.78 | `[RUN]` | 2026-12-16 |
| A4 | wall time per task (32 topologies x 48 runs) | about 7.5 h | `[RUN]` | 2026-12-16 |
| A4 | compile time per network | **not measured** for this model (every sidecar records `t_compile_s`; section 13 command 2) | `[REPO]` | -- |
| A4 | peak memory per run | **not measured** | -- | -- |
| A4 | cost of a 600-s run | **not measured**; run time is expected to scale with simulated time plus one compile | `[OWN]` | -- |
| A5 | parameter registry | 38 axes, `PARAM_NAMES` / `PARAM_BOUNDS` / `LOG_PARAMS`; section 6 table | `[REPO]` `HPC_main_sweep.py` | 2026-12-16 |
| A5 | free axes, neurons-only n02 | 13 + conn_prob | `[REPO]`; `[LOG D-016]` | 2026-12-16 |
| A5 | free axes, co-culture GiuliaGate | 16 + conn_prob + stoa_gate_p = 18 | `[REPO]` `prior_config.tsv` | 2026-12-16 |
| A5 | mechanisms with no parameter | Na conductance; delayed-rectifier K conductance; N:A ratio | `[REPO; OWN]` | 2026-12-16 |
| A6 | Doorn's cultures | Ngn2 excitatory neurons, 1:1 with E18 **rat** astrocytes | `[PUBMED-FT]` van Hugte 2023; Frega 2017 | 2026-12-16 |
| A6 | Doorn's own model | 100 Hodgkin-Huxley neurons, **no astrocytes** | `[PUBMED-FT]` Doorn 2025 | 2026-12-16 |
| A7 | device recording formats the simulator can write | none (no MCS HDF5, no Axion, no HD format) | `[REPO]` | 2026-12-16 |
| A7 | what the virtual MEA does write | detected spikes per electrode (`det_ch`, `det_t`, `det_amp`); raw float32 traces only for iteration 0 with `--save_traces_first` | `[REPO]` | 2026-12-16 |
| A7 | cost per culture per layout | **not measured** (section 13 command 4) | -- | -- |
| A9 | transient discarded by the simulator | none: the record starts at t = 0 and the sidecar's `mean_FR_Hz` covers the whole 180 s | `[REPO]` | 2026-12-16 |
| A9 | transient discarded downstream | range check `t_skip` = 2.0 s; replay figures `t_skip_s` = 0 by default | `[REPO]`; `[LOG D-007]` | 2026-12-16 |
| A10 | running from a list of parameter vectors | supported: `replay_sets.py` (SPEC Block 15), chained by `simulate_windows.sh` (Block 19) | `[REPO]` | 2026-12-16 |
| A10 | largest list run so far | 5,880 runs, 8 chunk campaigns (synaptic sweep) | `[LOG D-019]`; `[CLUSTER]` | 2026-12-05 |
| A10 | file-count and quota limits on davinci | **not measured** (section 13 command 5) | -- | -- |
| A11 | parameter for the N:A ratio | none in any registry; set at launch by `DENSITY` / `DENSITY_ASTRO` | `[REPO]` | 2026-12-16 |
| A11 | device of Giulia's cohort | **not measured** (not in this repository or in project knowledge) | -- | -- |

## 2. A1 -- Campaign versions

### (a) Neurons only

Two campaigns exist, and they are **not** poolable `[LOG D-020; REPO]`.

| | `lcdup15_rho1300_neur_n01` | `lcdup15_rho1300_neur_n02` |
|---|---|---|
| runs | 475,439 kept (476,005 index rows) `[CLUSTER]` | 306,530 sidecars `[CLUSTER]` |
| code | `main` f216b00, patched (37-D) | `main` f2e4ca6, patched (38-D) |
| vector length | 37 | 38 (`g_sic` appended, inert in Neuronal mode) |
| per-run seed | **defective**: never reached the binary; every run replayed the build stream | fixed (SPEC Block 11); `seed_verified` True per run |
| simulations per topology | 192 (cfd) or 48 (cpu) | 48 (intel) |
| box | n01 box | six axes widened (D-016) |
| state | stopped 2026-11-19 | stopped 2026-12-14 (D-020) |

Overlap of the two priors: 12.5 % of n02's prior mass lies inside n01's box on all thirteen axes; 84.5 % of n01's lies inside n02's `[LOG; KB handoff of 2026-12-12]`. **Use n02 alone for block F.** It is the campaign whose simulations can be reproduced from their recorded seeds, and 306,530 runs already exceed the 180,000 the proposal budgets.

LindDUP's neuron-only campaign is `lcdup15_rho1300_neur_n01`/`n02`; the handoff's phrase "LindDUP's neuron-only campaign" is these.

**Raw spike records exist for every run** and are what re-detection at a new layout needs: `iter_<NNNNN>.npz` holds `spk_N_t` (float32, seconds from 0) and `spk_N_i` (int32, 0 to 158), and the topology folder holds `N_pos` (159 x 2, um) `[REPO]`. So re-detecting n02 at a new device layout costs only the virtual MEA, with no re-simulation `[OWN]`.

The activity floor: no floor was applied at simulation time. What n01 looked like, from its own sidecars `[CLUSTER, the inspection of 2026-11-20]`: silent (frac_active < 0.1) 1.26 %, active (<= 20 Hz) 52.07 %, high (20 to 300 Hz) 46.40 %, saturated (>= 300 Hz) 0.27 %; median mean-rate 17.8 Hz, interquartile 5.5 to 46.9 Hz, 95th percentile 190 Hz, highest 321.2 Hz. n02's shares are **not measured**; its box is wider at both ends, so expect more silent runs (the strip Sigma in [1, 1.5) mV adds them) `[LOG D-009, Why]`.

### (b) Neurons with astrocytes

| campaign | geometry | free axes | state |
|---|---|---|---|
| `cadex_hhgap_clamp_v1` (GiuliaGate) | 300 um, 108 + 108, 1200 + 1200 per mm^2 | 16 + conn_prob + stoa_gate_p = 18 | launched 2026-11-05 on 432 cores; progress **not measured** **[corrected 2026-12-22: 799,067 of the 1,000,000 target by 2026-12-22, 15:34]** |
| `lcdup15_rho1700_full_f01` | 350 um, 104 + 104, 850 + 850 per mm^2 | 22 + conn_prob + stoa_gate_p | launched 2026-12-05; still running as far as is known here (D-020 stopped n02 only) |

The proposal's "108 + 108 cells, d_theta = 18" is GiuliaGate exactly. **Worth a decision before block F starts** `[OWN]`: the combined campaign shares LindaColloDUP's 350 um patch and its fixed neuron values, so a co-culture estimator built on it reads the same geometry as the neurons-only estimator, and the two posteriors become comparable axis by axis. GiuliaGate's 300 um patch at a different density does not have that property. Against it: 22 free axes rather than 18, and its own run count is unknown.

Section 13 command 1 gives both counts, the per-campaign disk size and the file counts.

## 3. A2 -- Patch geometry

| | neurons only | GiuliaGate | combined campaign |
|---|---|---|---|
| patch | 350 um x 350 um | 300 um x 300 um | 350 um x 350 um |
| area | 122,500 um^2 | 90,000 um^2 | 122,500 um^2 |
| neurons | 159 at 1300/mm^2 | 108 at 1200/mm^2 | 104 at 850/mm^2 |
| astrocytes | none | 108 at 1200/mm^2 | 104 at 850/mm^2 |

**Placement is random, not a grid** `[REPO, `HPC_single_run.build_topology`]`: `N_pos = rng.uniform(0.0, c_max, (Nn, 2))`, and astrocytes are drawn the same way, independently, on the same square. Both coordinates are uniform on [0, c_max), so the patch is the full square with no margin.

So the proposal's guess is right: the neurons-only patch is **350 um x 350 um**, and 159 neurons at 1300 per mm^2 is where that number comes from `[RUN, arithmetic]`. The co-culture patch is 300 um (GiuliaGate) or 350 um (the combined campaign).

Mean nearest-neighbour distance between neurons, for the layout rule of section 3.2: 13.9 um at 1300/mm^2, 14.4 um at 1200/mm^2 `[RUN]`.

## 4. A3 -- Device layouts on the patch

### What the code supports

`mea_probe.make_probe` builds **one shape only**: an `n_side` x `n_side` square grid of square electrodes, centred on the culture, with centre-to-centre `pitch` and side `edge`, each electrode's signal the mean over an `n_sub` x `n_sub` tiling of its face `[REPO]`. Electrode positions are computed from `c_max`, not read from a file. **There is no way to pass true electrode coordinates**, and the README states the grid is "not validated beyond 3" `[REPO]`.

So **option (a) is not supported today and option (b) is what the pipeline does**. Doorn et al. do exactly the same: their model places 100 neurons on a grid with virtual electrodes in the 12-electrode topology, and they omitted the Axion's four corner electrodes to mimic the MCS topology `[PUBMED-FT]`.

### What true geometry would give

If true positions were supported, on a patch centred in the well `[RUN]`:

| device | pitch | full extent | on the 350 um patch | on the 300 um patch |
|---|---|---|---|---|
| MCS 24-well (4 x 4 minus corners = 12) | 300 um | 900 um | **4** (best case 4) | 4 |
| Axion Maestro 48-well (4 x 4 = 16) | 350 um | 1050 um | **4** | 0 centred, 1 at best |
| 60-electrode array at 200 um | 200 um | 1400 um | 4 | 4 |
| 60-electrode array at 100 um | 100 um | 700 um | 16 | 16 |
| high-density array at 42 um | 42 um | 2016 um | 81 | 49 |
| high-density array at 17.5 um | 17.5 um | 840 um | 441 | 289 |

General rule: a square grid of pitch p puts at most (floor(L/p) + 1)^2 electrodes on a patch of side L `[RUN]`.

**Correction to v8:** the multiwell plate gives **4** electrodes on the patch, not "probably one to a few". Four is enough for a 2 x 2 readout, which the pipeline already supports (`--n_side 2`, used in an earlier configuration) `[REPO, HPC_Repository_Hierarchy.md]`. The pitches of the 60-electrode and high-density arrays are **not measured**: the rows above sweep plausible values; the experimental side's data sheets settle them.

### Recommendation

Take **option (b), the scaled grid**, for every device, as v8 assumes and as Doorn does, with the electrode count and the electrode area taken from the real device and the pitch scaled to the patch `[OWN]`. Reasons: it is what the code does; it keeps the number of channels (the thing the features are built on) equal to the device's; and at true geometry a 350 um patch sees only 4 of a 12-electrode well, so three quarters of the real channels would carry no simulated signal at all and the feature vector would not be comparable.

Two settings must still come from the device rather than the default `[OWN]`:
- **electrode area.** The preset uses a 25 um square. A 30 um disc (MCS) has the area of a 26.59 um square; a 50 um disc (Axion) that of a 44.31 um square. `--edge 26.59` is already used elsewhere in the repository.
- **sampling rate and noise.** The preset's `--fs 10110.09` Hz is a value the user specified when the pipeline was written, not a device figure `[REPO, THEORY.md]`. MCS recorded at 10 kHz and Axion at 12.5 kHz `[PUBMED-FT]`. The noise level is set indirectly by `--target_noise_uv` (default 5 uV rms post-filter) and `--snr_ref` (15 at 30 um); the real per-device uV rms is **not measured**.

### Do the Axion wells without corners match the MCS layout?

Same topology, different physics `[PUBMED-FT; OWN]`: both are 4 x 4 minus corners = 12 channels, but pitch 350 vs 300 um (+17 %), electrode diameter 50 vs 30 um (2.8x the area, so a lower noise floor and a wider catchment), and 12.5 vs 10 kHz. Doorn treated the two as interchangeable after dropping the corners `[PUBMED-FT]`.

Under option (b) the pitch difference disappears by construction, since the grid is scaled onto the patch either way. What remains is electrode area, noise and sampling rate. **One estimator can read both only if those three are set per device and the features are insensitive to them, or if both are rendered with the same three values** `[OWN]`. The cheap test, before any estimator is trained: re-detect the same 500 n02 runs twice, once at each device's area/noise/fs, and compare the feature vectors. Section 13 command 4 is the timing version of that run.

## 5. A4 -- Cost per simulation

**Measured bound, neurons-only, 180 s** `[RUN, arithmetic on CLUSTER counts]`:

| quantity | value |
|---|---|
| elapsed, launch to stop | 217.9 h (9.08 days), 2026-12-05 09:17:05 UTC to 2026-12-14 11:09 UTC |
| cores at once | 336 (7 intel tasks x 48) |
| runs | 306,530 |
| **core-h per run** | **<= 0.239** |
| core-s per simulated second | <= 4.78 |
| runs per task | 1,510 of 1,536 planned |
| wall per task | about 7.5 h |

This is an upper bound: it charges every one of the 336 cores for the whole span, including the ramp-up, the gaps between waves and the ramp-down. It replaces v8's assumed 0.27 to 0.50 core-h per 180 s.

At this bound the v8 lines become `[RUN]`:

| line | runs | core-h at <= 0.239 core-h per 180 s |
|---|---|---|
| block F, one campaign re-detected (N = 180,000) | 180,000 | <= 42,986 (but see section 0: n02 already exists) |
| PPC draws | 24,000 | <= 5,731 |
| reference pairs | 2,000 | <= 478 |
| block V, 720 cultures x 600 s | 720 | <= 573 |

**The compile.** With `--n_params_per_worker 1`, each worker compiles its network once and then runs exactly one parameter vector, so **every simulation carries one compile** `[REPO, `_worker_entry`]`. v8's allowance of 0.05 core-h (180 s) per posterior draw for compilation is therefore charged on the right unit, but the figure itself is **not measured** for this model. Every sidecar records `t_compile_s` and `t_run_s`; section 13 command 2 reads both from 2,000 sidecars of n02 in seconds, which settles the unit cost, the compile allowance and the 600/180 scaling at once.

**Peak memory is not measured.** The campaign jobs request no `mem=`, and a process of this size was estimated at a few hundred MB against 768 GB to 1.5 TB per node `[KB, resource document]`; that estimate was never checked on davinci.

**Storage.** From the record format (float32 time + int32 index = 8 B per spike, before compression) `[RUN]`:

| mean rate | per run | per 180,000 runs |
|---|---|---|
| 5 Hz | 1.14 MB | 0.21 TB |
| 18 Hz (n01's median) | 4.12 MB | 0.74 TB |
| 50 Hz | 11.45 MB | 2.06 TB |

v8's 3.46 TB for 180,000 runs at 50 Hz is about 1.7x what the format gives; where the extra factor comes from is not stated in the handoff. The honest figure is a measurement, not arithmetic: no campaign's `du` is on record `[KB]`, and section 13 command 1 takes it.

## 6. A5 -- Parameters and mechanisms

### The registry

38 axes in `PARAM_NAMES` order; `PARAM_BOUNDS` gives the box in natural units; an axis is log when both bounds are positive and span at least a decade, and then theta_j = ln(v_j / u_j); the linear axes carry theta_j = v_j / u_j `[REPO]`. The free set differs per campaign.

**Neurons-only n02, 13 free axes** (+ conn_prob, drawn per topology, not a theta column) `[REPO; LOG D-016]`:

| idx | axis | unit | box | scale | meaning |
|---|---|---|---|---|---|
| 0 | Sigma | mV | [1, 15] | lin | amplitude of the diffusion noise on V; the stationary SD of V at rest equals Sigma |
| 1 | gbarA | nS | [0.01, 10] | log | maximal **subthreshold** adaptation conductance |
| 4 | tauA | ms | [3, 20000] | log | adaptation time constant |
| 5 | U_0_ar | 1 | [1e-4, 0.05] | log | asynchronous release: per-spike increment of the release rate towards U_max |
| 6 | U_max | 1/ms | [0.1, 1] | log | asynchronous release: ceiling of the per-vesicle release rate |
| 7 | U_0_sr | 1 | [0.01, 0.7] | log | **synchronous release probability** (the U of short-term depression) |
| 8 | Omega_f_sr | 1/s | [0.1, 4.5] | log | facilitation decay rate, synchronous branch |
| 9 | Omega_f_ar | 1/s | [0.1, 4.5] | log | decay rate of the asynchronous release rate |
| 10 | Omega_d | 1/s | [0.02, 4.5] | log | **recovery rate of the vesicle pool**; tau_D = 1/Omega_d |
| 14 | g_ampa | nS | [0.01, 10] | log | AMPA conductance |
| 15 | g_nmda | nS | [0.01, 30] | log | NMDA conductance |
| 16 | delta_gA | nS | [0.005, 30] | log | **post-spike adaptation increment** (spike-triggered adaptation) |
| 17 | x0 | 1 | [0.05, 0.5] | log | quantal vesicle size, fraction of the pool per release |
| -- | conn_prob | 1 | U[0.01, 0.4] | lin | flat rule: each ordered pair wired with this probability, one draw per topology |

Fixed in both neurons-only campaigns: Cm 17.25 pF, I_inj 4.0 pA, VA -48 mV, DeltaA 5 mV, VR -58.2 mV, EC50_ampa 8.6, EC50_nmda 3.0, DeltaT 2 mV, VT -51 mV, gL 1.15 nS, El -58.2 mV, EA -70 mV, VD -40 mV, t_ref 3 ms `[REPO]`. Note that I_inj = 4.0 pA lies **outside** its registry box [4.5, 7.5] pA: do not test stored rows against the registry's full box `[LOG]`.

**Co-culture GiuliaGate, 16 free axes** (+ conn_prob + stoa_gate_p = 18): Sigma [2, 10] mV lin; U_0_sr [0.01, 0.7]; Omega_f_sr, Omega_d [0.1, 4.5] 1/s; alpha_syn [0.1, 1]; g_ampa, g_nmda [0.05, 10] nS; x0 [0.05, 0.5]; O_G [0.1, 10] 1/(uM s); Omega_G [0.001, 0.1] 1/s; I_bias [0.3, 1] uM lin; F [0.1, 10] uM/s; U_A [0.1, 0.9] lin; G_T [50, 1000] mM; O_N [1e-4, 1] 1/(uM s); g_sic [4, 400] nS `[REPO, `prior_config.tsv`]`. Its neuron axes are fixed at the registry nominals, so **gbarA, tauA, delta_gA, U_0_ar, U_max and Omega_f_ar are not inferred there** -- the combined campaign frees them (22 axes) `[REPO; LOG D-017]`.

### The mechanism map

| mechanism (as the proposal names it) | our parameter | note |
|---|---|---|
| voltage-gated Na conductance (excitability) | **none** | CAdEx has no Na channel. Spike initiation is the exponential term gl*DeltaT*exp((V - VT)/DeltaT); DeltaT (2 mV) and VT (-51 mV) are frozen in every campaign `[REPO]` |
| voltage-gated K conductance (AP repolarisation; 4-aminopyridine's target) | **none** | CAdEx has no delayed rectifier. A spike is detected at VD = -40 mV and V is reset to VR and held for t_ref = 3 ms; VR is fixed at -58.2 mV and t_ref at 3 ms `[REPO]` |
| slow AHP / spike-triggered adaptation (calcium-activated K; the SK modulator's target) | **delta_gA** (increment per spike), with **tauA** (decay) and **gbarA** (subthreshold part) | one adaptation conductance gA, reversal EA = -70 mV, serves both the subthreshold (gbarA, VA, DeltaA) and spike-triggered (delta_gA) roles `[REPO]` |
| AMPA conductance | **g_ampa** | per-neuron conductance; the receptor is a Hill function of cleft glutamate, EC50_ampa 8.6, n 1.4, both fixed |
| NMDA conductance (MK-801's target) | **g_nmda** | two-state rise/decay with the Jahr-Stevens Mg block; EC50_nmda 3.0, n 1.9, fixed |
| short-term depression, release fraction U | **U_0_sr** | on each spike usr += U_0_sr (1 - usr); the released fraction is usr * x_S |
| short-term depression, recovery tau_D (Dynasore slows it) | **Omega_d**, with tau_D = 1/Omega_d | dx_S/dt = Omega_d (1 - x_S) - r_Ar `[REPO]`. **Dynasore raises tau_D, so it lowers Omega_d** |
| connection probability | **conn_prob** | per topology, not a theta column; stored in the npz, the sidecar and `topology_meta.json` |
| asynchronous release | **U_0_ar**, **U_max**, **Omega_f_ar**, with **x0** | uar += U_0_ar (U_max - uar) per spike, decays at Omega_f_ar; vesicles of size x0 released binomially at rate uar |
| membrane noise | **Sigma** | noise = Sigma (2 gl_ref/Cm)^(1/2) randn()/sqrt(dt), gl_ref fixed at 1.15 nS so the noise does not co-vary with gl |
| neuron-to-astrocyte ratio | **none** | set at launch by `DENSITY` and `DENSITY_ASTRO`, constant within a campaign (section 12) |

### Our boxes against Doorn's

| mechanism | ours (n02) | Doorn 2025 Table 1 |
|---|---|---|
| membrane noise | Sigma [1, 15] mV, linear | noise [1.5, 7] mV |
| AMPA conductance | g_ampa [0.01, 10] nS | g_AMPA [0.05, 1] nS |
| NMDA conductance | g_nmda [0.01, 30] nS | g_NMDA [0, 1] nS |
| connection probability | conn_prob U[0.01, 0.4] | Conn% [0.1, 0.6] |
| STD release fraction | U_0_sr [0.01, 0.7] | U (STD) [0.005, 0.3] |
| STD recovery | Omega_d [0.02, 4.5] 1/s, i.e. tau_D [222, 50000] ms | tau_D [150, 1200] ms |
| asynchronous release | U_0_ar [1e-4, 0.05] | U asyn [0, 0.005] |
| spike-triggered adaptation | delta_gA [0.005, 30] nS | g_AHP [0.5, 10] nS |
| adaptation time constant | tauA [3, 20000] ms | tau_AHP 6 s, fixed |
| Na conductance | none | g_Na [0.5, 2] x 50 mS/cm^2 |
| K conductance | none | g_K [0.1, 10] x 5 mS/cm^2 |

`[RUN, arithmetic; PUBMED-FT for Doorn's column]`. Doorn's tau_D box covers 31 % of our log range for that axis, at its fast end; our conductance boxes are 10 to 30 times wider than Doorn's at the top. Neither is wrong -- the two models scale conductances differently (their g_L, from 0.3 mS/cm^2 x 300 um^2, is 0.9 nS against our 1.15 nS, so the scales are in fact comparable, and our ceilings are the wider choice) `[OWN, arithmetic]`.

## 7. A5 continued -- the known-answer predictions (block R), draft for Leon

### What Doorn's SBI actually found

All from the full text `[PUBMED-FT]`:

| set | drug or line | what their SBI moved |
|---|---|---|
| Dynasore (10 uM) | endocytosis inhibitor | **tau_D up in every network** (the one consistent change); U up and connectivity down in most |
| MK-801 (1 uM) | NMDA-receptor blocker | **nothing consistent**; noise and connectivity shifted down in some networks only; the inferred baseline g_NMDA was already near zero |
| Dravet (SCN1A) | patient line | noise down, g_Na down, g_K down, U (STD) up, g_NMDA up, tau_D up; the Na change more pronounced than in GEFS+ |
| GEFS+ (SCN1A) | patient line | noise down, g_Na down, g_K down, U (STD) up, connectivity down, asynchronous release up |
| CACNA1A+/- | CRISPR isogenic | noise down, g_AMPA down, connectivity down; g_K down in one batch of three only |

### Our draft predictions

Direction in **our** parameters, for Leon to confirm or correct before any posterior is computed. "no axis" means the mechanism has no counterpart and the set cannot test it.

| set | condition | our prediction | confidence |
|---|---|---|---|
| K1 | Dynasore | **Omega_d down** (tau_D up), **U_0_sr up**, conn_prob down | high: the mechanism is a direct one-to-one map, and the synaptic sweep showed Omega_d is the strongest single axis in our model (rate changed in 93 % of vectors, median fold 9.9 over [0.1, 4.5]) `[LOG D-019]` |
| K2 | MK-801 | **g_nmda down**, everything else unchanged -- but expect **no significant shift**, as in Doorn | low, by design: this set is the negative control. If our posteriors do move consistently, that is a finding about our features, not about MK-801 |
| K3 | Dravet (SCN1A) | **Sigma down**, **U_0_sr up**, **Omega_d down**, **g_nmda up**; Na and K: **no axis** | partial: two of the five changes Doorn reports cannot be represented |
| K4 | GEFS+ (SCN1A) | **Sigma down**, **U_0_sr up**, **conn_prob down**, **U_0_ar up**; Na and K: **no axis** | partial, as K3 |
| K5 | CACNA1A+/- | **Sigma down**, **g_ampa down**, **conn_prob down** | high: all three have axes. Doorn's K change was significant in one batch of three, and we have no K axis anyway |
| K6 | CACNA1A+/- + 4-aminopyridine (20 uM) | Kv block: **no axis**. The nearest readable consequence is a longer spike and a smaller AHP, which in CAdEx can only appear as **delta_gA down** | low: a reinterpretation, not a mapping. Say so in the proposal |
| K7 | CACNA1A+/- + NS309 (25 uM) | SK positive modulator: **delta_gA up** and/or **tauA up** | medium: SK channels are calcium-activated K, which is what gA stands for, so this one does map onto our adaptation conductance |

Drug names, concentrations and the rescue result come from Hommersom et al. 2025 `[PUBMED-FT]`: 20 uM 4-aminopyridine and 25 uM NS309, each for 15 min, partly rescued the CACNA1A+/- network phenotype, and RNA sequencing found KCNN1 (SK1) among the downregulated potassium channels, which is the stated reason for trying an SK modulator.

**What this means for the proposal** `[OWN]`. K1 and K5 are clean tests: every mechanism they move has an axis. K2 is a negative control. K3, K4, K6 and K7 test only the part of the phenotype our model can express, and the proposal should say so rather than let a reader assume seven equal tests. That is not a weakness of the plan -- it is the honest statement of what a CAdEx model can be asked -- but it must be written before the posteriors are computed, which is what block R's "predictions committed in advance" is for.

## 8. A6 -- Which model reads Doorn's cultures

**The cultures do contain astrocytes, 1:1 with the neurons** `[PUBMED-FT]`: van Hugte et al. state that hiPSCs were differentiated to glutamatergic neurons by Ngn2 overexpression and cultured in a 1:1 ratio with E18 rodent astrocytes; the Frega protocol that both cite says the astrocyte number should roughly equal the neuron number, and that the neurons depend on them to mature and form functional synapses.

Three facts weigh against reading them with our co-culture model as the primary estimator `[PUBMED-FT; OWN]`:

1. The astrocytes are **rat, healthy and not patient-derived**. Doorn states plainly that mechanisms related to astrocyte dysfunction cannot be inferred from these cultures, because the astrocytes are not patient-specific; they treat that as a limitation of the experimental system, not of the model.
2. Doorn's own validated model has **no astrocytes at all**, and it reproduced the MEA phenotypes of all five conditions. Adding 18 astrocyte-coupled parameters to explain data a 10-parameter neuron-only model already explains widens every marginal without adding evidence.
3. Our co-culture campaigns fix the neuron axes at their nominals (GiuliaGate) or run a different geometry (both), so a co-culture posterior is not directly comparable with a neurons-only one unless the combined campaign is used (section 2b).

**Recommendation:** read K1 to K7 with the **neurons-only** estimator as primary, and with the co-culture estimator as a declared secondary comparison whose purpose is to ask whether the astrocyte axes absorb any of the phenotype `[OWN]`. v8 reads them with both, which is right; what should change is that one of the two is named primary in advance, and that the co-culture reading is framed as the gliotransmission question rather than as a second opinion on the disease mechanism.

## 9. A7 -- Recordings from the simulator

**No device recording format can be written today** `[REPO]`. The virtual MEA ends at an npz:

| what | written | where |
|---|---|---|
| detected spikes per electrode | always | `det_ch` (int32), `det_t` (float32 s), `det_amp` (float32 uV) |
| per-channel noise estimate | always | `sigma` (9,) float32 uV |
| electrode positions | always | `electrode_centers` (9, 2) float32 um |
| raw voltage per electrode | **only with `--save_traces_first`, and only for iteration 0 of each topology** | `traces` (9, T) float32, uV |
| MCS HDF5, Axion, HD array format | never | -- |

The README says plainly why raw traces are not kept: at campaign scale they are the dominant storage cost `[REPO]`.

**Where in silico cultures can enter the real-data branch:** at **detected spikes per electrode**. That is also where the real branch itself starts -- the channel-subset extractor reads a folder of `ptrain_<idx>.mat` peak trains, not raw voltage, both in this repository's copy `[REPO, `hpc/Electrode Traces Extractor/Tests/run_channel_subset_extraction.py`]` and in the SBI-side exporter, which recomputes the partition from the same raw `ptrain_<k>.mat` files `[LOG D-012]`. So "the whole real-data branch" in block V means the extraction, partition, windowing and feature steps that run on peak trains, which **is** the branch the real recordings take `[OWN]`. The part not exercised is the device's own filtering and spike detection, which the virtual MEA performs itself with its own settings (300 to 3000 Hz band-pass, threshold 5 x robust sigma, 2 ms dead time) rather than the device's (van Hugte: 100 to 3500 Hz, 4.5 SD; Doorn: 100 to 3500 Hz 5th-order Butterworth, 4 x RMS; Hommersom: 6 SD adaptive) `[REPO; PUBMED-FT]`.

**This is the detection-alignment gap the project has carried since D-001** `[LOG]`. If block V is to show that the tool meets a known answer on the path real recordings take, that alignment is part of block V, not a separate concern. Writing raw traces in a device format would close it completely but needs new code (a writer per format) and the storage the README avoids; aligning the detector's band, threshold rule and dead time with each device is the cheap version and should be the proposal's commitment `[OWN]`.

**Cost per culture per layout is not measured.** v8 allows 0.25 core-h per culture and layout. Section 13 command 4 times it on 10 real runs.

## 10. A8 -- The in silico culture design

v8's design is sensible for our models with four changes `[OWN]`. Every number below is a proposal for Leon, not a measurement.

**Control point.** Not the registry nominal: it sits outside the campaign's own box on I_inj and was never tuned to these cultures. Take instead the **median of the n02 posterior for a control well** once the first estimator exists; until then, take the median of the 56 replayed LindDUP control vectors, which are the only vectors fitted to real wells of this culture `[LOG D-006]`.

**The eight mechanism scenarios**, mirroring K1 to K7 in our parameters (directions from section 7):

| scenario | axis or axes moved | direction |
|---|---|---|
| S1 slowed vesicle recovery (Dynasore) | Omega_d | down |
| S2 stronger depression | U_0_sr | up |
| S3 NMDA block (MK-801) | g_nmda | down |
| S4 AMPA loss (CACNA1A) | g_ampa | down |
| S5 fewer synapses | conn_prob | down |
| S6 weaker noise | Sigma | down |
| S7 stronger adaptation (SK modulator) | delta_gA | up, with tauA up |
| S8 more asynchronous release (GEFS+) | U_0_ar | up |

**Effect sizes.** v8's 10 % to 30 % of the prior range on one to three parameters is too small on the log axes and about right on Sigma `[OWN]`. On a log axis, 20 % of the prior range is a factor of (hi/lo)^0.2, which for Omega_d [0.02, 4.5] is 2.98x and for g_nmda [0.01, 30] is 3.95x -- those are large, biologically interesting shifts. On Sigma, linear, 20 % is 2.8 mV, also large. So keep the 10 % to 30 % rule but **state it in the inference coordinate** and report the resulting physical factor per scenario, so a reader knows a "20 % shift" means a threefold change in tau_D.

**Nuisance parameter for the two-plate split.** Use **conn_prob**, not a model axis: it is drawn per network, it is the one quantity that differs between platings in a way nobody controls, and it is already recorded per topology `[OWN]`. A plate-to-plate shift of conn_prob from 0.10 to 0.15 is within the box and changes the rate by a measurable amount.

**Well-to-well spread.** 2 % of each prior range per well is fine; add that the **network realisation** must be redrawn per well, which v8 already says, because that is the larger source of well-to-well variation in our model (one topology per vector is exactly what the replay could not separate) `[LOG D-006, Implies]`.

**Treated wells reusing the disease networks** is right and cheap: the replay chain already supports it, since each row carries its base vector's `seed_master`, so every level of a vector runs on that vector's own topology `[REPO, `synaptic_sweep_sets.py`; LOG D-015]`.

## 11. A9 -- Transient and window

**The simulator discards nothing** `[REPO]`. `spk_N_t` starts at t = 0, the record covers the whole 180 s, and the sidecar's `mean_FR_Hz` = n_spikes / (simtime x Nn) and `frac_active` are computed over the whole 180 s. The same holds for a 600-s run: nothing in the worker depends on the length.

What the model does instead is suppress the transient at the source: V(0) is drawn uniformly on [El, VT) rather than pinned at El, which the code's own comment says shrinks the onset transient to a settling period under 1 s `[REPO]`. In Full mode SPEC Block 13 additionally starts every astrocyte at its driven state, which removes the onset gliotransmitter release `[REPO]`.

Downstream, three different conventions are in use `[REPO; LOG]`:

| consumer | leading span discarded |
|---|---|
| range check (`range_analysis.py`) | 2.0 s |
| replay figures (`make_replay_figures.py`) | 0 s by default (D-007); `--t_skip` available |
| campaign inspection, sidecar statistics | 0 s (whole 180 s) |

Observed transients in this geometry `[CLUSTER, read in the replay and pilot chats]`: a synchronous event in the first second of several replayed runs, and in the Omega_d pilot peaks only in the onset transient.

**Recommendation for v8's 600/180 scaling** `[OWN]`: discard a fixed 2 s from every window, 180 s and 600 s alike, and use the same 2 s on the recordings. Then the cost scaling is (600 + c)/(180 + c) where c is the compile time, not 600/180: with the compile measured (section 13 command 2) that correction is exact. If the compile is 10 to 30 s, 600-s runs cost 3.2 to 3.3 times a 180-s run rather than 3.33.

## 12. A10 and A11

### A10 -- Runs from parameter lists at scale

**Supported, and already used at 5,880 runs** `[REPO; LOG D-015, D-019]`. `replay_sets.py` (SPEC Block 15) takes a CSV of parameter vectors, runs each as a one-point sweep with every axis frozen at the row's value and `conn_prob_lo = conn_prob_hi`, and `simulate_windows.sh` (Block 19) chains it to the virtual MEA and the figures as two PBS jobs. Output has the campaign layout, so `aggregate_sweep.py` and the virtual MEA read it unchanged.

Limits to plan around `[REPO; OWN]`:

- **One PBS job, one node.** The driver runs `--jobs NCPUS/N_SEEDS` vectors at a time inside a single job. 24,000 PPC draws will not fit one 12-hour job: the synaptic sweep split 5,880 runs into **8 chunk campaigns**, and that is the pattern to follow. At <= 0.239 core-h per run, 24,000 draws are <= 5,731 core-h, so on 336 cores about 17 h of wall time, which is 2 to 3 chunks of 12 h or one longer job per chunk.
- **One task folder per vector.** 24,000 vectors give 24,000 `sweep_replay_task<kkkk>/` folders, each with `job_args.json`, `manifest.json`, a log, and a `topo_00000/` holding the topology plus one npz and one json per seed. That is roughly 24,000 x 7 files for a 2-seed run, before the virtual MEA adds one npz each. **File count, not bytes, is the binding limit** `[KB, resource document]`, and no quota is on record: section 13 command 5 reads it.
- **The seed ledger** allocates a disjoint span per launch against every campaign folder under `~/ANN`, so chunks must be launched through the launcher, not by hand `[REPO]`.
- **No manual steps** once the CSV exists; the plan refuses a file whose columns, scales or units do not check out, within the tolerances of D-008.

### A11 -- Giulia's cohort

**No model has a parameter for the neuron-to-astrocyte ratio** `[REPO]`. It is a launch setting: `DENSITY` and `DENSITY_ASTRO` are passed to the worker with `qsub -v` and are constant for a whole campaign. GiuliaGate is 1:1 by construction (1200 + 1200 per mm^2), and the combined campaign is 1:1 at 850 + 850. No registry axis, no `_axis_declaration` entry, nothing in the npz records a ratio other than Nn and Na themselves.

So **K8 cannot enter the panel as a posterior comparison**: there is no marginal to shift. Two routes if the 70:30 and 50:50 cohort is to be used at all `[OWN]`:
- treat the ratio as a *fixed* property and train one estimator per ratio, comparing the posteriors of the shared axes between them -- this is a new campaign per ratio, not a new axis, and is expensive;
- or make the ratio an axis, which means letting Na vary per topology, a change to the launcher and the worker that nothing in the current code supports.

The device Giulia's cohort was recorded on is **not measured** here: it is in neither this repository nor project knowledge. D-001 names the control A50 group as n = 7 MEAs from the Electrophysiology table of Main_V1 `[LOG]`, which is the place to look.

## 13. Commands (davinci, read-only; from the pipeline folder, `brian_final` active)

```bash
cd ~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1 && conda activate brian_final
```

`[RUN]` Commands 1, 2 and 3 were run here on a fake campaign tree in the real layout (3 tasks, 2 topologies each, 6 sidecars per topology, with `job_args.json`, `_axis_declaration`, `topology_meta.json` and npz carrying `params` (38,), `seed_verified` and `rng_scheme`). Each printed what this section says it prints. Commands 4, 5 and 6 are syntax-checked only: they need davinci.

**1. Campaign inventory, counts and disk (A1, A4 storage).** `du` on a 300,000-run campaign takes minutes on a shared filesystem; run this in a job if the login node is busy.

```bash
for d in LindaColloDUP/campaign_lcdup15_rho1300_neur_n01 LindaColloDUP/campaign_lcdup15_rho1300_neur_n02 GiuliaGate/campaign_cadex_hhgap_clamp_v1 LindaColloDUP_Full/campaign_lcdup15_rho1700_full_f01; do [ -d "$d" ] || { echo "== $d  ABSENT"; continue; }; echo "== $d"; echo "  sidecars   $(find "$d" -name 'iter_*.json' | wc -l)"; echo "  topologies $(find "$d" -name 'topology_meta.json' | wc -l)"; echo "  tasks      $(ls -d "$d"/sweep_* 2>/dev/null | wc -l)"; echo "  files      $(find "$d" -type f | wc -l)"; du -sh "$d"; done
```

**2. Cost per run, compile and the 600/180 scaling, from the sidecars (A4, A9).** Reads 2,000 sidecars; seconds.

```bash
python -c "
import glob,json,random,statistics as S
C='LindaColloDUP/campaign_lcdup15_rho1300_neur_n02'
F=glob.glob(C+'/sweep_*/topo_*/iter_*.json'); random.seed(0); F=random.sample(F,min(2000,len(F)))
D=[json.load(open(f)) for f in F]
r=[d['t_run_s'] for d in D if 't_run_s' in d]; c=[d['t_compile_s'] for d in D if 't_compile_s' in d]
fr=[d['mean_FR_Hz'] for d in D if 'mean_FR_Hz' in d]
q=lambda x,p: S.quantiles(x,n=100)[p-1]
print('sidecars read', len(D))
print('t_run_s      median %.1f  p5 %.1f  p95 %.1f  mean %.1f' % (S.median(r),q(r,5),q(r,95),S.fmean(r)))
print('t_compile_s  median %.1f  p5 %.1f  p95 %.1f  mean %.1f' % (S.median(c),q(c,5),q(c,95),S.fmean(c)))
print('core-h per 180-s run (run+compile), mean: %.4f' % ((S.fmean(r)+S.fmean(c))/3600))
print('600-s scaling factor (600*k+compile)/(180*k+compile), k=mean run per sim-s: %.3f'
      % ((600*S.fmean(r)/180+S.fmean(c))/(S.fmean(r)+S.fmean(c))))
print('mean_FR_Hz   median %.1f  p95 %.1f' % (S.median(fr),q(fr,95)))
"
```

**3. Boxes, axis declaration and seed verification of n02 (A1, A5).** Confirms the 13 free names, the launched box and that every sampled run applied its seed; it opens about 12 npz, one per 17th task.

```bash
python -c "
import glob,json,numpy as np
C='LindaColloDUP/campaign_lcdup15_rho1300_neur_n02'
A=[json.load(open(f)) for f in sorted(glob.glob(C+'/sweep_*/job_args.json'))]
D={json.dumps(a['_axis_declaration']['swept_axes'],sort_keys=True) for a in A}
print('tasks with job_args', len(A), '| distinct axis declarations', len(D))
print({k:(v['low'],v['high'],v['log']) for k,v in json.loads(sorted(D)[0]).items()})
print('active names', {tuple(a['_active_param_names']) for a in A})
T=sorted(glob.glob(C+'/sweep_*/topo_00000')); T=T[::max(1,len(T)//12)]
Z=[sorted(glob.glob(t+'/iter_*.npz'))[0] for t in T if glob.glob(t+'/iter_*.npz')]
z=[np.load(f) for f in Z]
print('npz sampled', len(z), '| params', {x['params'].shape for x in z},
      '| seed_verified True', sum(bool(x['seed_verified']) for x in z if 'seed_verified' in x.files),
      '| rng_scheme', {str(x['rng_scheme']) for x in z if 'rng_scheme' in x.files})
"
```

**4. Virtual-MEA cost per culture per layout (A7).** One topology, 10 runs, one worker; multiply by the number of runs and layouts. Change `--n_side`, `--pitch`, `--edge` and `--fs` per device.

```bash
cd ~/ANN/Astro-Neuron-Network/hpc/'MEA Traces' && T=$(ls -d ~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_lcdup15_rho1300_neur_n02/sweep_* | head -1) && /usr/bin/time -v python process_campaign.py --campaign "$T" --out /tmp/mea_timing_$$ --limit_topos 1 --limit_iters 10 --workers 1 --n_side 3 --pitch 60 --edge 26.59 --fs 10110.09 2>&1 | grep -E 'Elapsed|Maximum resident|\[mea\]' ; rm -rf /tmp/mea_timing_$$
```

**5. Filesystem and quota (A10).**

```bash
df -h /davinci-1; lfs quota -u $USER /davinci-1 2>/dev/null || quota -s 2>/dev/null || echo "no quota tool"
```

**6. Scheduler accounting, if PBS still holds the array (A4).** Gives the real `cput` and `mem` rather than the elapsed-time bound.

```bash
qstat -fx '2113190[].pbsserver01' 2>/dev/null | sed ':a;N;$!ba;s/\n\t//g' | grep -E 'resources_used|Resource_List.(ncpus|walltime)|array_state_count' || echo "array no longer in the PBS history"
```

## 14. What was checked here, and what was not

**Checked** `[REPO, RUN]`: the registry, boxes, scales and freeze lists of all three campaign packages, read at `main` 01ca0cc; the topology builder's placement rule; the synapse and neuron equations and every parameter's role in them; the virtual MEA's probe, synthesis, detection and output contract; the replay driver and its chain; the launchers' geometry and sizing; the electrode-count arithmetic and the cost and storage arithmetic of sections 4 and 5; the decision log D-001 to D-020.

**Read in full** `[PUBMED-FT]`: Doorn et al., *Commun Biol* 2025, [10.1038/s42003-025-08209-2](https://doi.org/10.1038/s42003-025-08209-2); van Hugte et al., *Brain* 2023, [10.1093/brain/awad245](https://doi.org/10.1093/brain/awad245); Hommersom et al., *Brain* 2025, [10.1093/brain/awae330](https://doi.org/10.1093/brain/awae330); Frega et al., *J Vis Exp* 2017, [10.3791/54900](https://doi.org/10.3791/54900). All four are open in PubMed Central.

**Not read**: anything on davinci. No campaign file, log, PROVENANCE file or `qstat` output was opened for this reply; every `[CLUSTER]` value is one the user brought back earlier and is dated in the table of section 1.

**Not measured, and blocking** (the handoff's own dependency order): A1's co-culture run count and every campaign's disk size and file count; A4's compile time, memory and 600-s cost; A7's cost per culture per layout; A3's 60-electrode and high-density geometries and every device's noise level in uV rms; A11's recording device. Commands 1 to 6 settle all but the device geometries and the noise levels, which must come from the data sheets or the experimental side.

**Open for Leon, before the work starts:**

1. Which co-culture campaign block F uses: GiuliaGate (300 um, 108 + 108, d_theta = 18, as v8 assumes) or the combined campaign (350 um, 104 + 104, d_theta = 24, and the same geometry and fixed neuron values as the neurons-only estimator). Section 2b.
2. Whether the neurons-only estimator is named primary for K1 to K7, with the co-culture one as a declared secondary comparison. Section 8.
3. Confirmation or correction of the block R prediction table, including the statement that K3, K4, K6 and K7 are only partly testable. Section 7.
4. Whether block V commits to aligning the virtual detector with each device's own filter and threshold, which is what "the whole real-data branch" requires. Section 9.
5. The control point, scenarios, effect sizes and nuisance parameter of section 10.
