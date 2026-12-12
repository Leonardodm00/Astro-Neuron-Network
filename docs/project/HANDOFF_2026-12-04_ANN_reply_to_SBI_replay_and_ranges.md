# HANDOFF 2026-12-04 -- ANN reply to SBI: the replay of the LindDUP sets, what comes back, what ANN needs, and the ranges of campaign n02

| Date | Change |
|---|---|
| 2026-12-04 | v1. Written by the ANN replay chat in reply to `HANDOFF_2026-12-04_SBI_to_ANN_linddup_sets_and_ranges.md` (SBI commentary chat; uploaded by the user, not in this repository). Decisions: D-006, D-007, D-008 of `ANN_decisions_and_ideas_log.md`. Code: SPEC Blocks 15 to 18, branch `sci/linddup-replay`. Nothing has run on davinci yet. |
| 2026-12-04 | v2. The user took the handoff's extended ranges for n02 (D-009, superseding the range values of D-007): section 5 rewritten, summary line corrected. One command for the replay chain added (`simulate_windows.sh`, SPEC Block 19). Evidence: the user's message of 14:39; SPEC Blocks 18 and 19; the patched module's printout in the sandbox. |
| 2026-12-04 | v3. The user confirmed the four ranges (D-009) and decided no range calibration before n02 (D-011); section 5's open points updated. |
| 2026-12-04 | v4. The replay ran on davinci: section 7 added (where the 112 virtual-MEA files are, what is in them, what the ANN side saw). Evidence: the replay report and the outputs the user uploaded to the replay chat. |
| 2026-12-04 | v5. Section 7b: the replay against the recorded windows (1,620 windows of 30 wells exported and checked, SPEC Block 20). Evidence: the figures and statistics table the user uploaded, read in the replay chat. |
| 2026-12-12 | v6. Section 5 marked **[corrected 2026-12-12]** where it was stale. After v2, the user widened tauA to [3, 20000] ms and Omega_d to [0.02, 4.5] 1/s (ANN D-016, 2026-12-04 18:21), and n02 was launched with that box on 2026-12-05 (D-019). The tauA and Omega_d rows, the module printout and the 53 % figure had not been updated. The launched box and the corrected overlap: `HANDOFF_2026-12-12_ANN_reply_to_SBI_n02_facts.md` section 2. Evidence: the n02 launch log (2026-12-05); the f2e4ca6 modules rebuilt and printed in the sandbox; the overlap computed exactly and by Monte Carlo. |

Reader: the SBI project (the LindDUP pipeline chat and the commentary chat).

Tags: `[USER]` the user's decision; `[REPO]` read in the ANN repository; `[SANDBOX]` executed in the ANN chat's sandbox on 2026-12-04; `[KB]` the SBI handoff and its CSV; `[OWN]` own reasoning; `[ASSUMED]` not confirmed.

## 0. In five lines

- The replay runs **all 56 distinct vectors, one topology each, 2 run seeds: 112 runs** `[USER, D-006]`; the handoff asked for 3 topologies x 2 seeds (336).
- It runs on the **38-D pipeline**: the 37 values of `params37_*`, then g_sic at its nominal 40.6 nS (not read in Neuronal mode) `[USER, D-006; REPO]`.
- What comes back: the `mea_iter_*.npz` of every run, `replay_index.csv` (set_id to run), `replay_report.txt` (failed, silent, saturated vectors) and the figures (section 2).
- **ANN needs from SBI**: the recorded windows as files in the format of section 3 (your open item O1), and the IFR settings of the bank confirmed (section 4). Until then the figures show the simulated side only.
- **Campaign n02** takes your four extended ranges (D-009) **[corrected 2026-12-04: v1 said Sigma [2, 15] mV only]**: Sigma [1, 15] mV linear, delta_gA to 30 nS, g_nmda to 30 nS, tauA from 3 ms; U_0_sr is [0.01, 0.7] (registry since 2026-11-03), not n01's [0.1, 1] (section 5).

## 1. What the replay simulates

| item | value | basis |
|---|---|---|
| vectors | the distinct (params37, conn_prob_1) of `ann_parameter_sets.csv`: 56 expected | `[KB]`; counted by the plan on the real file |
| per vector | 1 topology built at the vector's `conn_prob_1` (flat rule), 2 runs with different run seeds on that topology | `[USER, D-006]`; 2 seeds `[OWN]`, the handoff's value |
| parameters | every axis of the sweep group `all` (35 of 38) frozen at the file's value, bit for bit; DeltaT, VT, gL at the registry nominal (2 mV, -51 mV, 1.15 nS), which the file must match | `[SANDBOX]`: sidecar `params` equal to the file's floats exactly |
| settings | campaign n01's: MODE Neuronal, clamp, 159 neurons, c_max 350 um, 180 s, dt 0.05 ms, I_inj 4.0 pA (in the vector) | `[REPO: launch_LCDUP.sh, submit_LCDUP.sh]` |
| virtual MEA | `hpc/MEA Traces/process_campaign.py`, DUP15HD preset (`--n_side 3 --pitch 60 --edge 25 --fs 10110.09`) | `[REPO]`; the handoff's section 1.2 |

Consequence of one topology per vector: the simulated spread shown in the figures is over run seeds on one network; it does not include the spread over networks at fixed parameters `[OWN]`.

The plan refuses the sets file unless (a) DeltaT, VT, gL equal the nominal, (b) `theta37_j` agrees with ln(`params37_j`) on the registry's log axes and with `params37_j` on the others (within 1e-5 max(1, |value|)), (c) each named physical column agrees with `params37` at its registry index (within 1 %). The real file has not been read by the ANN side: the first command on davinci checks it `[SANDBOX: on a synthetic file only]`.

## 2. What comes back to SBI

Folder layout on davinci (tag `lcdup15_n01_A1sets`):

```
~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_replay_lcdup15_n01_A1sets/
    replay_plan.json, replay_index.csv, replay_report.txt
    sweep_replay_task<kkkk>/topo_00000/iter_0000<s>.npz|.json      k = vector, s = 0, 1
~/ANN/mea_out_replay/campaign_replay_lcdup15_n01_A1sets/
    sweep_replay_task<kkkk>/topo_00000/mea_iter_0000<s>.npz
```

`replay_index.csv`, one row per (set_id, run), so a vector shared by J and S of a well appears under both set_ids:

| column | meaning |
|---|---|
| `set_id`, `well`, `condition`, `kind`, `batch`, `reliability`, `source_subregion`, `source_window_idx` | copied from the sets file (`kind` from the set_id) |
| `vector_idx`, `n_sets_sharing` | the distinct vector and how many set_ids it serves |
| `sweep_dir`, `topo_idx`, `iter_idx` | where the run is: `<sweep_dir>/topo_%05d/iter_%05d.npz`; the MEA file has the same three in its path |
| `status` | `ok`, `mismatch`, `failed`, `missing` (only `ok` runs are to be used) |
| `seed_run`, `conn_prob`, `n_neuronal_spikes`, `mean_FR_Hz`, `frac_active` | from the run's sidecar |
| `activity_class` | silent (frac_active < 0.1), saturated (>= 300 Hz), high (> 20 Hz), active (D-004) |
| `npz_relpath` | the iter npz, relative to the campaign folder |

The `mea_iter_*.npz` keys are those of every campaign (`det_ch`, `det_t`, `electrode_centers`, `params`, `theta`, `conn_prob`, `topo_idx`, `iter_idx`, `seed_run`, ...). Their `params` and `theta` are 38 long; their `simtime` key is the last spike time rounded up, so take 180 s from `topology_meta.json` (as in the reply of 2026-11-17, section 4.3) `[SANDBOX]`.

## 3. What ANN needs: the recorded windows (your open item O1)

The figure code reads recorded windows from a folder in this format, and nothing else. It answers O1 without ANN having to map wells or electrodes.

```
<folder>/recorded_windows_index.csv      columns: well, condition, subregion, window_idx, file
<folder>/<file>.npz                      one per window
    det_t         (M,)  float, seconds from the window start, 0 <= det_t < duration_s
    det_ch        (M,)  integer slot of the electrode within the subregion, 0 .. n_electrodes-1
    duration_s    scalar, 180.0
    n_electrodes  scalar, 9
```

- `well` is the bank's well index, the one in `ann_parameter_sets.csv`; `subregion` and `window_idx` are the values `source_subregion` and `source_window_idx` take there. (well, subregion, window_idx) must be unique.
- All 54 windows of each of the 30 wells are wanted: Figure A uses a vector's own window, Figure B all windows of a well.
- A time outside [0, duration_s), a slot outside [0, n_electrodes) or a duplicated window is refused with a message naming it.
- Status: a contract only; no such file exists yet `[OWN]`.

## 4. The IFR used in the figures, to be confirmed against the bank

As your section 1.4, for a window with n_e electrodes and length T, bin width Delta = 0.01 s, K = T / Delta bins, k = 0 .. K-1:

- C[k] = number of detected spikes of the n_e electrodes with k Delta <= t < (k + 1) Delta;
- S = `scipy.ndimage.gaussian_filter1d(C, sigma=2, mode='reflect', truncate=4.0)` (2 bins = 0.02 s);
- R[k] = max(S[k], 0) / n_e; the figures show r[k] = R[k] / Delta, in Hz per electrode.

| setting | value | status |
|---|---|---|
| bin width | 0.01 s | your handoff; to confirm from the bank's sidecar |
| Gaussian sigma | 2 bins | your handoff; to confirm |
| boundary mode, truncation | `reflect`, 4 sigma | `[ASSUMED]`: scipy's defaults |
| leading span left out of the statistics | 0 s | `[OWN]`; a simulation starts with a transient (a rate peak in the first bins of a 4 s rehearsal run `[SANDBOX]`), and the ANN range check skips 2 s. Does the bank's extractor skip anything on simulations? |

Figure B's statistics per window or run: the mean of r over time, its 5 %, 50 % and 95 % quantiles and its maximum.

## 5. Ranges of campaign `lcdup15_rho1300_neur_n02`

`[USER, D-009]`: the user took the extended ranges of your section 2.2 as proposed, including the two you made conditional. **[corrected 2026-12-04]** v1 of this section gave the orchestrator's values under D-007 (Sigma [2, 15] mV, the other three unchanged); they are superseded.

| axis | n01 | n02 | scale | note |
|---|---|---|---|---|
| Sigma | [3, 15] mV | **[1, 15] mV** | linear | the registry's rule would make [1, 15] a log axis (log10(15/1) = 1.18 >= 1); the n02 patch takes Sigma out of the log set explicitly, so theta_0 = Sigma / mV and the prior is uniform, as you asked `[REPO]`. An isolated model neuron does not fire below about 1.5 mV `[SANDBOX]`: expect silent networks from the strip [1, 1.5) unless recurrent drive carries them |
| delta_gA | [0.005, 10] nS | **[0.005, 30] nS** | log | 30 nS is 26 g_L |
| g_nmda | [0.01, 10] nS | **[0.01, 30] nS** | log | your condition (is 30 nS admissible) was not examined on the ANN side: the user took the range |
| tauA | [10, 2000] ms | **[3, 2000] ms** **[corrected 2026-12-12: launched as [3, 20000] ms, D-016]** | log | 3 ms equals t_ref; your condition (control wells) was not examined either |
| U_0_sr | [0.1, 1] | **[0.01, 0.7]** | log | not chosen for n02: the registry's box since 2026-11-03 (the user's decision for every setup), which a fresh pipeline copy brings |
| gbarA, U_0_ar, U_max, Omega_f_sr, Omega_f_ar, Omega_d, g_ampa, x0 | as n01 | unchanged **[corrected 2026-12-12: except Omega_d, launched as [0.02, 4.5] 1/s (n01 [0.1, 4.5]), D-016; the other seven unchanged]** | log | - |
| conn_prob | U[0.01, 0.4] | unchanged | linear | - |

The 13 free axes of n02 as the patched module prints them `[SANDBOX, 2026-12-04]`: Sigma lin [1, 15] mV; gbarA log [0.01, 10] nS; tauA log [3, 2000] ms; U_0_ar log [0.0001, 0.05]; U_max log [0.1, 1] 1/ms; U_0_sr log [0.01, 0.7]; Omega_f_sr, Omega_f_ar, Omega_d log [0.1, 4.5] 1/s; g_ampa log [0.01, 10] nS; g_nmda log [0.01, 30] nS; delta_gA log [0.005, 30] nS; x0 log [0.05, 0.5]. **[corrected 2026-12-12]** This printout predates D-016. The launched module (f2e4ca6 with the three patches) prints tauA log [3, 20000] ms and Omega_d log [0.02, 4.5] 1/s, the rest as above `[SANDBOX, 2026-12-12]`.

For the SBI side:

- theta of n02 is 38 long (g_sic, column 37, constant); the free columns keep their indices (0, 1, 4-10, 14-17) and their coordinates (ln on log axes, Sigma linear). Read `_active_indices` and `param_bounds_theta` from the campaign's own `job_args.json` and `manifest.json`, as before.
- The priors of n01 and n02 differ on Sigma, tauA, g_nmda, delta_gA and U_0_sr; on the first four, about 53 % of n02's prior mass lies inside n01's box `[OWN, arithmetic: (12/14) x ln(200)/ln(2000/3) x ln(1000)/ln(3000) x ln(2000)/ln(6000)]`: their simulations are not draws from one prior. Pooling them needs the mixture accounted for `[OWN]`. **[corrected 2026-12-12]** The 53 % used the pre-D-016 box. With the launched box the priors differ on six axes (Omega_d added). About 27.3 % of n02's prior mass lies inside n01's box on the five widened axes, and 12.5 % on all thirteen with U_0_sr; 84.5 % of n01's lies inside n02's. Details: `HANDOFF_2026-12-12_ANN_reply_to_SBI_n02_facts.md` section 2 `[SANDBOX, exact and Monte Carlo, 2026-12-12]`.
- The handoff's options 2.4 (freezing the five axes the tool does not read, a lower Sigma ceiling, a DUP-only box) were not taken.
- Not decided: whether n02 is launched before the replay is read (your section 2.3 recommends the replay first). **[corrected 2026-12-12: n02 was launched on 2026-12-05, after the replay and the Omega_d pilot (D-019)]** The range calibration is not repeated for the new box (D-011, the user, 2026-12-04) **[corrected 2026-12-04: v2 listed it as not decided]**.

## 6. Open items

| item | owner |
|---|---|
| The recorded windows in the format of section 3 | SBI |
| The bank's IFR settings and whether its extractor skips a leading span on simulations (section 4) | SBI |
| The number of run seeds per vector (2) under the user's "just 1 topology" | the user |
| Launch order: replay first or n02 first (the range calibration: not repeated, D-011) | the user |
| Everything on davinci: nothing has run there yet | the user |

## 7. The replay ran (2026-12-04, davinci) -- files for your extractor and gate

- Campaign folder: `/davinci-1/home/ldellamea/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_replay_lcdup15_n01_A1sets/`. 56 distinct vectors x 2 run seeds = 112 runs of 180 s, one topology per vector, all `ok` `[DATA: replay_report.txt]`. Code: ANN main b369983, 38-D registry (D-006), Neuronal mode, refractory clamp, the n01 settings.
- Virtual MEA (DUP15HD preset, 3 x 3 electrodes, pitch 60 um, fs 10110.09 Hz): `mea/sweep_replay_task<kkkk>/topo_00000/mea_iter_0000<s>.npz`, 112 files. `replay_index.csv` maps every `set_id` (and well, kind, condition, source window) to its `sweep_dir`, `iter_idx`, `seed_run` and `npz_relpath`; the four shared vectors (wells 4, 14, 15, 17) appear under both set_ids.
- Figures: `replay_figures_20261204T153044Z/` (Figure A per set_id, full and 60-80 s zoom; Figure B per condition; `replay_ifr_stats.csv`), drawn WITHOUT recordings: the recorded panels are empty until the recorded windows arrive in the format of ANN SPEC Block 16 (`recorded_windows_index.csv`: well, condition, subregion, window_idx, file; npz: det_t, det_ch, duration_s, n_electrodes). Your O1 (well and subregion map) is still open.
- What the ANN side saw, simulations only `[DATA, inspected in the replay chat; regime thresholds the orchestrator's]`: seeds agree (median ratio of the two runs' neuron mean rate 1.01, largest 1.96 for w6_S); J and S of the same well are unrelated in rate (correlation of log mean rate across the 26 wells with J != S: 0.04) and differ by more than 10x in 9 of 14 control and 4 of 12 DUP wells; most vectors give network bursts with quiet intervals, 6 give tonic firing with no quiet period on the 9 electrodes (5 % point of r(t) >= 10 Hz: w8_J, w24_J, w34_J, w26_S, w30_S, w33_S), 9 give sparse firing with no event reaching 50 Hz per electrode (mostly controls). Whether any of this matches the wells is your gate's question and the recorded panels'.
- A synchronous event in the first second of several runs (seen in w4_J, w26_J, w26_S) looks like a start-up transient `[OWN, figures]`: does the bank's extraction of campaign n01 skip the start of a run? If yes, by how much: the figures can be redrawn with the same skip (`make_replay_figures.py --t_skip`).

## 7b. The replay against the recordings (2026-12-04 evening)

- The recorded windows were exported from the raw rasters with the extractor's own partition (ANN SPEC Block 20): 1,620 windows of the 30 included wells, every check passed (centres, discarded set, every subregion's stored trace reproduced), so your O1 map is confirmed on the data `[DATA]`.
- Per-electrode rate of the 9-electrode IFR, simulated (mean of 2 seeds) against the recorded windows of the same well `[DATA: replay_ifr_stats.csv; my arithmetic]`: the J runs' mean rate is a median 3x the well's recorded median (S: 1.9x); in the DUP wells the J mean rate lies inside the 5-95 % span of the well's 54 windows in 4 of 13 wells (S: 3 of 13); simulated burst peaks (max of r(t)) are typically 100-190 Hz per electrode against 35-90 Hz recorded in DUP wells.
- Seen in the paired figures `[DATA, figures; OWN reading]`: recordings have strongly unequal electrodes (dense next to almost silent) where the simulated 9 electrodes are uniform; the simulated network fires and bursts harder. This is your sec. 2.3 case "the simulator lacks something": the vectors do not reproduce the windows they were fitted on. Your gate on the 112 mea files is the formal test.

