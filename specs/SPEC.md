# SPEC -- Astro-Neuron-Network (hpc/): refractory hold, refractory audit, LindaColloDUP and GiuliaGate launch packages

Single source of truth for what the covered code must do. The code follows
this file; when the two disagree, fix whichever is wrong and record why in the
decision log. The integration tester reads only the repository, so every
constraint the code must satisfy is stated here, including those that come
from the author's decisions.

Notation rules: every symbol is defined at first use; a conditional quantity
keeps its conditioning every time it appears; quantifiers ("for each neuron
i", "for all t in ...") are stated explicitly.

Drafted from the code on 2026-10-30. An entry says `Confirmed: inferred`
until the author has checked it against what was intended; a constraint that
comes from an explicit decision of the author says `Confirmed: yes` with the
date of the decision.

Last reviewed at commit: 4aa3fdb (first draft at 562a9fd; Block 5, the repository
invariant of Block 1 and section 5.1 added on 2026-10-30 on top of 5f21a3d;
Block 5's REFUSED rule for an unrecognised CAdEx line added on top of 4aa3fdb;
its GIT CLONE status and queued-job hold added on top of 4e12a40; Block 4's
g box patch, conn_prob box, VA/VR values and clone folder, and Block 6's
two-node split, added on top of 15f82c9; Block 7 and Block 1's GitHub-wide
check added on top of a811543; Block 6 rewritten as the standard prior range
calibration on top of dcb52ab; Block 9, Block 6's four-node split, GiuliaGate
setup and astrocyte outcomes, and the diagnosis of the astrocyte NaN
(section 8) added on top of fbc20f6; Block 10, the mean astrocyte drive,
and GiuliaGate's O_N box added on top of 04dcaac; Block 10 rewritten for
the median drive, the registry's O_N box [0.0001, 1] (MEAMA's box, the
default) and the decision on the earlier simulations added on top of
823a9ac; LindaColloDUP's conn_prob box and queues (2026-11-02) added on top
of f397e29; GiuliaGate's queues and its range-check findings (2026-11-02)
added on top of 3188be6; t_ref 3 ms, the quiet-corner check and the SIC
candidates (2026-11-02) added on top of 4430a47; U_0_sr's box [0.01, 0.7]
(2026-11-03) added on top of 6204b40; the SIC decision and its open
choices (2026-11-03) added on top of 004ed7b; Block 11 (seeds) on top of
2bf3857; Block 12 (the SIC) on top of 6c50aed; the author's decisions on
its results, the g_sic axis (38-D registry), the uncapped pairs and Block 13
(astrocyte initial conditions) on top of 916bf61;
Blocks 15 to 18 (the replay of prescribed parameter vectors, its comparison
figures and the Sigma floor of campaign n02) on top of 58be1e6, 2026-12-04,
with contract amendments 1 to 3 and the clarifications of the two final
checks of that day; Block 18 rewritten for the handoff's extended ranges
and Block 19 (the replay chain in one command) on top of c49de50,
2026-12-04, D-009, with contract amendments 4 and 5 and the third final
check of that day; Block 29 (the astrocytes' default model) on top of ed241dc,
2026-12-22, D-039; Block 30 (campaign lcdup15 n03) on top of 5e7cc07,
2026-12-23, D-046, D-047)

## 0. Coverage

- `hpc/refractory_audit/` (the audit and its `checks/`)
- `hpc/Phenomenological_finalv1/LindaColloDUP/` (launch package and its `checks/`) [2026-12-23: with
  Block 30, campaign n03]
- `hpc/Phenomenological_finalv1/GiuliaGate/` (launch package of Giulia's new
  campaign, Block 9)
- the astrocyte's glutamate drive (Block 10): the coupling line of
  `Synapse_to_astro` in `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` and
  `smoke_test_astro_drive.py` -- not the rest of the astrocyte model
  [corrected 2026-10-31: the links and the median drive of
  `Synapse_to_astro`, `astro_median_function` and `_ASTRO_MEDIAN_CPP`]
- `hpc/range_check/` (the standard prior range calibration, Block 6)
- the seed guard (Block 7): `hpc/Phenomenological_finalv1/seed_alloc.py`, its
  identical copies in `MEAMA/` and `LindaColloDUP/`, its smoke test
  `smoke_test_seed_allocation.py`, and the seed-allocation blocks of
  `launch_campaign.sh`, `MEAMA/launch_MEAMA.sh` and
  `LindaColloDUP/launch_LCDUP.sh` -- not the rest of those launchers
- the refractory handling of every CAdEx neuron model in the repository
  (today `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` and
  `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py`): in
  `Neuronal_Network`, the dV/dt line and the threshold, reset and refractory
  arguments of the neuron `NeuronGroup` -- not the rest of those files
- the slow inward current (Block 12): `get_SICparam`, `sic_pairs`,
  `Astro_to_Neuron_SIC`, `SIC_SCHEME` and the SIC lines of `Neuronal_Network`
  in `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`; the SIC pairs of
  `build_topology`, the SIC group of `build_and_run` and of the sweep worker,
  `sic_record_keys`; `smoke_test_sic.py`
- the astrocytes' initial conditions (Block 13): `astro_driven_state`,
  `astro_ic_phases`, `astro_ic_jitter`, `astro_driven_ics`, `ASTRO_IC_SCHEME` in
  `ASD_fun_BD_cpp.py`; their run_args in `build_and_run` and in the sweep
  worker; `smoke_test_astro_ic.py`
- the astrocytes' calcium set, the switch of their exogenous IP3 flux and the
  box of O_N (Block 29): the options, defaults, records and package settings
  that Block 29 lists, and `smoke_test_astro_model.py`
- the root pipeline's registry (37-D; 38-D since 2026-11-04), sweep groups and astrocyte contact gate
  (Block 8): `hpc/Phenomenological_finalv1/HPC_main_sweep.py` and
  `HPC_single_run.py` as far as Block 8 describes them, and the `O_N` lines
  of `ASD_fun_BD_cpp.py` -- not yet the model's equations or the rest of the
  sweep loop (their entries are being written with the author, 2026-10-31)
- the behaviour inspection of a finished campaign (Block 14):
  `hpc/Phenomenological_finalv1/campaign_inspect.py`,
  `campaign_inspect_plots.py`, `submit_campaign_inspect.sh` and
  `smoke_test_campaign_inspect.py` -- not `aggregate_sweep.py`, whose
  index it reads
- the replay of prescribed parameter vectors (Block 15):
  `hpc/Phenomenological_finalv1/LindaColloDUP/replay_sets.py`,
  `launch_replay.sh`, `submit_replay.sh` and `smoke_test_replay.py`
- the replay comparison (Blocks 16 and 17): `hpc/replay_compare/`
  (`config.py`, `containers.py`, `ifr.py`, `loading.py`, `plotting.py`,
  `make_replay_figures.py`, `submit_replay_figures.sh` and the two smoke
  tests) -- not `hpc/MEA Traces/`, whose output it reads
- the ranges of campaign lcdup15 n02 (Block 18):
  `LindaColloDUP/apply_n02_ranges_patch.py`, `smoke_test_n02_ranges.py`
  and the RANGES lines of `launch_LCDUP.sh` and `submit_LCDUP.sh`
- the replay chain in one command (Block 19):
  `LindaColloDUP/simulate_windows.sh`, `submit_windows_post.sh`,
  `smoke_test_simulate_windows.py`
- [added 2026-12-22, final check S3] the export of the recorded windows
  (Block 20): `hpc/replay_compare/export_recorded_windows.py`,
  `submit_recorded_windows.sh`, `smoke_test_recorded_export.py`
- [added 2026-12-22, final check S3] the synaptic sweep (Block 21):
  `LindaColloDUP/synaptic_sweep_sets.py`, `synaptic_sweep_analysis.py`,
  `smoke_test_synaptic_sweep.py`
- [added 2026-12-22, final check S3] the LindaColloDUP_Full campaign package
  (Block 22): `hpc/Phenomenological_finalv1/LindaColloDUP_Full/`
- the astrocyte check of a Full-mode campaign (Block 25):
  `hpc/Phenomenological_finalv1/astro_inspect.py`,
  `astro_inspect_plots.py`, `submit_astro_inspect.sh` and
  `smoke_test_astro_inspect.py`
- asynchronous release opening the receptors (Block 26): the two blocks
  marked `[async receptors rule A]` and the constant `ASYNC_RECEPTOR_SCHEME`
  in `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, and
  `smoke_test_async_receptors.py` -- not the rest of the synapse model
- the record key `async_receptor_scheme` and the patcher of the other copies
  (Block 27): `async_receptor_record_keys` and its calls in
  `HPC_single_run.py` and `HPC_main_sweep.py`, `smoke_test_async_record.py`,
  and `hpc/async_receptors/` (`apply_async_receptors.py`, its smoke test);
  the two blocks as the patcher wrote them into `hpc/ASD_fun_BD_cpp.py` and
  `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py`; and [amendment 3,
  2026-12-22] the record-key lines of the seven older drivers and of
  `sic_demo.py` that Block 27 lists

- the register of identification codes (Block 31): `specs/register/`
- the recorded box of the distance-kernel axes (Block 32):
  `build_axis_declaration` in `hpc/Phenomenological_finalv1/HPC_main_sweep.py`
  and `smoke_test_kernel_record.py`
- the refusal of an invalid distance-kernel box (Block 33):
  `_apply_kernel_overrides` in `hpc/Phenomenological_finalv1/HPC_main_sweep.py`
  and `smoke_test_kernel_box.py`
- the 3-D topology figure of the single run (Block 34):
  `_add_collection3d_fixed_limits` and `_draw_voronoi_3d_at_z` in
  `hpc/Phenomenological_finalv1/HPC_single_run.py` and
  `smoke_test_topology_figure.py`
- the packing tool of the migration (Block 35): `hpc/migration/`

Everything else in the repository is not specified yet and is out of scope
for the tester.

## 1. Scientific goal

The sweep pipeline simulates cultured neuron-astrocyte networks (Brian2,
cpp_standalone; CAdEx neurons of Gorski et al. 2021, Neural Comput 33:41) to
build training sets for simulation-based inference. The covered code
(a) holds each neuron's membrane potential at the reset value during its
refractory period, as the cited model defines it; (b) measures, for campaigns
already run without that hold, how many runs lost neurons to the refractory
runaway; (c) launches the neurons-only LindaColloDUP campaign on davinci.
Consumers: the author (audit verdicts, campaign outputs) and the SBI training
(campaign outputs).

## 2. Mathematical formulation

For each neuron i = 0, ..., Nn - 1 (`Neuronal_Network`):

    dV_i/dt = noise_i + [ gL (EL - V_i) + gL DeltaT exp((V_i - VT)/DeltaT)
                          + g_A,i (EA - V_i) + I_inj b_i - I_syn,i ] / Cm
    dg_A,i/dt = ( gbar_A / (1 + exp((V_A - V_i)/Delta_A)) - g_A,i ) / tau_A
    noise_i = sigma sqrt(2 gL_ref / Cm) xi_i / sqrt(dt), xi_i ~ N(0, 1) drawn
              each step and held constant over the step

Spike of neuron i at time t_s,i: V_i(t_s,i) > V_D while neuron i is not
refractory. Reset at t_s,i: V_i <- V_R and g_A,i <- g_A,i + delta_gA.
Refractory hold, for each neuron i and each of its spike times t_s,i:

    V_i(t) = V_R   for all t in (t_s,i, t_s,i + t_ref],   t_ref = 3 ms

implemented as the Brian2 flag `(unless refractory)` on the dV/dt line;
g_A,i, the synaptic variables and the noise generator keep evolving
(Gorski et al. 2021, Sec. 2: V "remains at this value during a refractory
period"). Brian2 evaluates the threshold as `(V > VD) and not_refractory`;
without the hold V_i integrates during t_ref with no threshold able to stop
it, and a neuron pushed past the unstable fixed point of the current balance
diverges to inf/NaN and never spikes again.

Refractory-runaway screen (`refractory_scan.classify_run`), for one run of
simulated duration T [s] with spike times t_k [s] and neuron indices i_k:

    count_i        = number of finite spikes k with i_k = i (0 <= i_k < Nn)
    last_i         = max over those k of t_k (-inf if count_i = 0)
    spiked_i       = (count_i > 0)
    early_i        = spiked_i and last_i <= t_early        (evaluated only if T >= 5 t_early)
    early_strict_i = spiked_i and last_i <= t_early_strict (same condition)
    tau_late       = max(late_min_s, late_frac T)
    late_i         = spiked_i and t_early < last_i <= T - tau_late and
                     #{k spiking : last_k > last_i + late_gap_s}
                         >= max(1, ceil(late_active_frac (Nn - 1)))

A run is "affected" when it has at least one early neuron (the headline,
calibrated rule) and "fully silenced early" when every spiking neuron is early.

### Notation

| Symbol | Meaning | Type / shape | Units |
|---|---|---|---|
| V_i | membrane potential of neuron i | Brian2 state, float64 | mV |
| g_A,i | adaptation conductance of neuron i | state, float64 | nS |
| V_R, V_D, VT, EL, EA, V_A | reset, detection limit (-40 mV), soft threshold, leak and adaptation reversal, adaptation half-activation | scalars per neuron | mV |
| DeltaT, Delta_A | spike-initiation and adaptation slopes | scalars | mV |
| gL, gL_ref, gbar_A, delta_gA | leak, fixed noise-reference leak, maximal subthreshold adaptation, spike-triggered increment | scalars | nS |
| Cm | membrane capacitance | scalar | pF |
| tau_A | adaptation time constant | scalar | ms |
| I_inj b_i | frozen per-neuron bias, b_i ~ U(-0.5, 0.5) drawn once at build | scalar per neuron | pA |
| I_syn,i | synaptic current (inward negative); in Full mode I_AMPA,i + I_NMDA,i + I_SIC,i (Block 12) | state | pA |
| G_A,a | gliotransmitter concentration of astrocyte a (`Gliot_release.G_A`) | state, float32 | uM |
| P, P_i | SIC pairs (astrocyte a, neuron i); P_i = {a : (a, i) in P} | int32 arrays `SIC_i` (a), `SIC_j` (i) | -- |
| x_ai, r_ai | bound and open fractions of the extrasynaptic NMDA receptors of SIC pair (a, i) | states in [0, 1], float64 | -- |
| r_SIC,i, I_SIC,i | sum over a in P_i of r_ai; slow inward current of neuron i (inward negative) | `r_sic_tot` (summed), `I_sic` | --, pA |
| sigma | noise amplitude (stationary SD of the passive membrane) | scalar | mV |
| t_ref | refractory period | scalar, 3 ms | ms |
| t_s,i | a spike time of neuron i | float | s |
| T | simulated time of one run | float | s |
| Nn | number of neurons | int | -- |

## 3. Data contracts

| Item | Source / format | Shape and axis order | dtype | Units | Conventions |
|---|---|---|---|---|---|
| `spk_N_t` | `topo_*/iter_*.npz` of a sweep task | (K,) | float32 | s | from t = 0 of the run; non-finite times dropped by the screen |
| `spk_N_i` | same file | (K,) | int32 | -- | 0-based neuron index, aligned with `spk_N_t` |
| `job_args.json` | task folder `sweep_<queue>_task<NNNN>/` | dict | JSON | -- | `simtime` [s], `Nn`, `lib_dir` (folder of the `ASD_fun_BD_cpp.py` the task ran) |
| `iter_*.json` | next to each npz | dict | JSON | -- | `param_names` (column names of the parameter vector) |
| `<campaign>_runs.csv` | refractory_scan output | one row per run | CSV | s for times | columns: task, topo, iter, status, T, Nn, nn_source, n_spikes, n_spiking, n_early, n_early_strict, n_late, n_suspect, frac_suspect, net_silent_early, t_last_any, conn_prob, then par_<name> |
| `<campaign>_summary.json` | refractory_scan output | dict | JSON | percent | includes runs_early, pct_runs_early, ci95_early (Wilson 95 %), runs_any_suspect, runs_late, pct_runs_net_silent_early, pct_neurons_early |

## 4. Global conventions

- Units: Brian2 units in the model; seconds in the saved spike files; mV, nS,
  pF, pA, ms in documentation and checks.
- Randomness: the pipeline's seeds are unchanged by the covered code; the
  screen's sampling uses `numpy.random.default_rng(--seed)`, default seed 1.
  [corrected 2026-11-04] Since Block 11 the sweep and the single run seed
  every simulation on two levels: network seeds for the draws made before the
  run, a run seed applied inside the binary and read back after the run.
- Binding decisions. The project's decision log is not available where this
  file was written, so the decisions are recorded in the project doc
  `claude/LindaColloDUP_Campaign_Operations.md`:
  - 2026-10-30 [author]: fix the refractory runaway: the refractory hold of
    section 2 in every repository copy of the CAdEx network and in
    LindaColloDUP (`REFRACTORY_CLAMP=yes`). Not applied in place to the
    cluster's `MEAMA/` (its campaigns run there). Superseded for `MEAMA/` by
    the next entry: MEAMA is rerun clamped, and Block 5 patches its folder
    once its arrays are stopped.
  - 2026-10-30 [author]: every project is rerun with the clamped model --
    Giulia's simulations, MEAMA, LindaColloDUP and the rho1300 family (the
    100-electrode project, confirmed by the author on 2026-10-30) -- so every
    project folder must hold a clamped `ASD_fun_BD_cpp.py` before its rerun
    (section 5.1, Block 5). Reruns use new campaign tags; data from the
    unclamped model is never pooled with clamped runs.
  - 2026-10-30 [author]: the campaigns run with the unclamped model are kept
    apart from the clamped reruns and deleted later; where they are is
    recorded in the project doc `claude/Unclamped_Campaigns_Inventory.md`.
    Clamped tags carry `clamp` in their stem, and any tool that reads several
    campaigns at once is given the clamped campaigns explicitly (for
    `multi_campaign_report.py`, `--glob` with the clamped stem; its default
    `campaign_*` takes every campaign in the folder).
  - 2026-10-30 [author]: the rho1300 rerun is Neuronal, as the eight
    `campaign_cadex_rho1300v*` (637 neurons, no astrocytes).
  - 2026-10-30 [author]: before relaunching, the activity produced over the
    prior boxes is measured with 20 s runs (Block 6) -- now for Giulia's
    setup and LindaColloDUP's, each as an independent 48-core job; the boxes
    of MEAMA and of the rho1300 family are retuned later (section 8).
    [corrected 2026-10-30] Each setup now runs on two 48-core nodes (the
    range-check entry below).
  - 2026-10-30 [author]: every running campaign is stopped, and the reruns
    are launched from folders of the git clone on davinci,
    `/davinci-1/home/ldellamea/ANN/Astro-Neuron-Network`: everything under
    the clone is clamped, every other `campaign_*` folder under `ANN/` is
    old. Tags as proposed: `cadex_rho1300_clamp_v1`, `cadex_hhgap_clamp_v1`,
    `meama_rho1600_clamp_n01`; LindaColloDUP keeps
    `lcdup15_rho1300_neur_n01` (never launched, and launched only clamped;
    the one exception to the `clamp` stem). LindaColloDUP goes first, from
    `hpc/Phenomenological_finalv1/LindaColloDUP/` in the clone; its 37-D
    pipeline is copied in from the cluster's `MEAMA/` and kept out of git
    (`.gitignore`, as is the campaign output) until the author sends the
    files to be versioned.
  - 2026-10-30 [author]: LindaColloDUP values. VA = -48 mV and VR = -58.2 mV,
    the registry nominals (the cluster's `MEAMA/` registry has the root
    copy's neuron and synapse rows: the author's paste, 2026-10-30);
    I_inj = 4.0 pA; conn_prob ~ U[0.01, 0.5] per topology, to lighten the
    simulations, with the density (1300 neurons/mm^2) and the culture width
    (C_MAX 350 um, so Nn = 159) unchanged; g_ampa and g_nmda boxes
    [0.01, 10] nS, log-uniform, nominal 0.3 nS (registry box [0.01, 5] nS).
  - 2026-10-30 [author]: the range check of a setup runs on two 48-core
    nodes, split as proposed by Claude: the one-axis sweeps on one node, the
    prior sample (16 topologies) on the other, and the analysis as a short
    job once both have ended (Block 6). [corrected 2026-10-30] Superseded by
    the next entry.
  - 2026-10-30 [author]: the standard prior range calibration, for every
    setup: the corners of the prior box (every free axis and conn_prob at
    their minimum or maximum, all combinations; a two-level fraction keeping
    every main effect and two-axis interaction when the 2^d corners exceed
    16,384) and as many random cells of the 7-bin grid (bin midpoints), as
    two 48-core jobs with a 24 h walltime, then the analysis job (Block 6).
    It replaces the one-axis sweeps and the prior sample.
  - 2026-10-30 [author]: the seed guard covers every launch folder under the
    cluster's ANN folder, not only the launching one (Block 7): the reruns
    start in fresh folders of the git clone, which hold no seed history.
    Asked by the author ("double check the seed guard") under the standing
    rule of 2026-08 that every campaign launch gets seeds no other launch has
    used.
  - 2026-10-30 [author]: every CAdEx model on GitHub carries the refractory
    hold, the second branch `Inverse-Transform-Sampling` included (Block 1).
  - 2026-10-31 [author]: the 37-D pipeline with the astrocyte contact gate,
    as the cluster's `MEAMA/` runs it, is the repository default at
    `hpc/Phenomenological_finalv1/` (Block 8), with section 2's hold; the
    36-D root pipeline is retired (last on `main` at c06363b). The
    independent tester runs on this version once the model's equations are
    specified and confirmed, as a night run (decided 2026-10-31).
  - 2026-10-31 [author]: every campaign runs from the git clone on davinci,
    so what runs is in the repository ("we will run from the cloned repo in
    the cluster thus what i run is in the repo"). Nothing is copied in from
    a cluster folder outside the clone: LindaColloDUP's step 0 copies the
    pipeline from the clone's root folder (Block 4), and Block 6's giulia
    setup moves from `Giulia_Astro/` to the new Giulia folder of the clone
    when that is built. The cluster's other copies are no longer checked.
  - 2026-10-31 [author]: Giulia's new campaign (GiuliaGate, Block 9) runs
    from its own folder of the clone, `hpc/Phenomenological_finalv1/GiuliaGate/`,
    with the root pipeline copied in ("They have their own copied and
    updated version in the clone"), MODE Full. Its prior, answering the open
    points of section 8: the default cell, every neuron axis at its registry
    value except Sigma, free in [2, 10] mV; C_Theta fixed; O_beta, O_3K and
    Omega_5P fixed; the asynchronous release fixed (U_0_ar, U_max,
    Omega_f_ar); g_ampa and g_nmda in [0.05, 10] nS; conn_prob in [0.05,
    0.4]; the contact gate drawn per network from U[0.2, 1] ("it's the
    standard model"; "It is the same as in MEAMA"); 180 s per simulation;
    the densities as proposed, 1200 neurons and 1200 astrocytes per mm^2 on
    300 um ("Densities are ok"). The other axes of Giulia's group
    `synapse_astro` are drawn from the registry boxes as proposed: U_0_sr,
    Omega_f_sr, Omega_d, alpha_syn, x0, O_G, Omega_G, I_bias, F, U_A, G_T,
    O_N. 15 free axes in all. This closes "when that is built" in the
    clone entry above: Block 6's giulia setup is this folder.
  - 2026-10-31 [author]: GiuliaGate's range check runs on four 48-core
    jobs ("Can you run the range check over 4 jobs with 48 cores?") and
    reports astrocyte outcomes ("Add astrocyte outcomes"); the gate is drawn
    per network, not designed (Block 6).
  - 2026-10-31 [author]: the astrocyte NaN of section 8 is fixed by option
    (a), "use the option a": an astrocyte's glutamate drive is the mean of
    Y_A over its links, not the sum (Block 10), in the root model, so for
    every Full campaign from now on. Option (b), the exact per-step update
    of Gamma_A, is not adopted. [corrected 2026-10-31] The median, not the
    mean (the entry below).
  - 2026-10-31 [author] [superseded 2026-12-22: [0.001, 0.1], Block 29]:
    GiuliaGate's O_N box is [0.0001, 1] per (uM s),
    log-uniform. Asked first for the upper bound, the author chose 2 (the
    recommended cap, inside RK4's stability bound under the mean drive);
    asked for the lower bound, the author answered "do also 0.0001 up to 1,
    the gate p is useful for the number of synapses influenced", read here
    as the box [0.0001, 1]. The gate stays: under the mean drive p sets how
    many synapses are linked, in both directions (glutamate into the
    astrocyte's mean, gliotransmitter back onto synapses), and how many
    astrocytes have any link; it does not rescale the drive of a linked
    astrocyte (Block 10). [corrected 2026-10-31] The same under the median
    drive; [0.0001, 1] is now the registry box (the MEAMA entry below).
  - 2026-10-31 [author]: an astrocyte's glutamate drive is the median of
    Y_A over its links, not the mean ("I would use the median instead";
    Block 10, commit 4a7c5c8).
  - 2026-10-31 [author]: option (a) with the median is the default standard
    ("make the option a the default standard"): it is in the root model, so
    every Full campaign started from the clone runs it (GiuliaGate, MEAMA's
    rerun, `launch_campaign.sh`). The model copies outside the root keep the
    sum and run no rerun (section 8).
  - 2026-10-31 [author] [superseded 2026-12-22: [0.001, 0.1], Block 29]:
    MEAMA's O_N box is [0.0001, 1] per (uM s),
    log-uniform ("MEAMA: set the box as discussed here", the box of
    GiuliaGate above), set as the registry's row 36 (Block 8, commit
    823a9ac), so it is the default of every setup that does not patch it.
    The registry had [0.03, 3] (Giulia's table), over which the receptor is
    near saturation (mean Gamma_A of the linked astrocytes 0.910 at O_N 0.03
    to 0.999 at O_N 3 at nominal activity, mean drive; Block 10, section 8)
    and which crosses RK4's bound above about 2.2.
  - 2026-10-31 [author]: "the earlier simulations will be eliminated", the
    answer to the open points on Giulia's earlier campaigns and MEAMA's first
    campaign (section 8): the Full campaigns simulated before the fix (with
    the summed drive) are not checked for the astrocyte NaN on their data and
    are deleted with the unclamped campaigns (the entry of 2026-10-30 above;
    where they are: `claude/Unclamped_Campaigns_Inventory.md`); nothing run
    with the summed drive is pooled with the reruns.
  - 2026-11-02 [author]: the neuron's refractory period is 3 ms
    ("cell_t_ref this must be 3 ms, just take note"); the root model has it
    (Block 1), the legacy `Giulia/` copy has 5 ms.
  - 2026-11-02 [author]: GiuliaGate's campaign runs on five 48-core intel
    nodes and four 48-core cpu nodes at once ("the submission of 5 x 48
    intel and 4 x 48 cpu"): QUEUES intel:48:5 and cpu:48:4 (Block 9), after
    its range check (`~/ANN/range_check/giulia_20261102T092309Z/`, section 8).
  - 2026-11-02 [author]: after the range check (Block 6, on davinci at
    `~/ANN/range_check/lcdup_20261031T053658Z/`), LindaColloDUP's conn_prob
    box is U[0.01, 0.4] ("Let's lower the connection probability to 0.4");
    0.4 lies inside the calibrated box [0.01, 0.5]. The campaign runs on
    one cfd node and four 48-core cpu nodes at once ("1 cdf and 4 x 48 core
    in the cpu queue", read here as `cfd:192:1`, a cfd node having 192
    cores, and `cpu:48:4`). Block 4.
  - 2026-11-03 [author]: U_0_sr's box is [0.01, 0.7], log-uniform ("let's
    lower the U_0_sr range to [0.01 and 0.7]"; it was [0.1, 1]), set as
    the registry's row 7 (Block 8) and in GiuliaGate's prior table
    (Block 9), so every setup draws from it; it reaches a campaign through
    a fresh copy of the root pipeline (GiuliaGate's APPLY_GG.txt steps 0-8,
    LindaColloDUP's APPLY_LCDUP.txt, MEAMA from the clone), not a folder
    already copied. log10(0.7/0.01) = 1.85, so the axis stays log (the rule
    of Block 8); the nominal 0.15 lies inside. The range checks of
    LindaColloDUP and GiuliaGate covered [0.1, 1]; [0.01, 0.1) is new to
    the calibration (Block 6).
  - 2026-12-22 [author]: the astrocytes' defaults: "I would definitely switch
    to FM, remove the bias lowering ON from [0.001 0.1]. Now implement these
    as defaults." Read as: (1) the calcium set is 'FM' (K_P 0.05 uM, O_delta
    0.05 uM/s), no longer 'AM' (0.1, 0.01); (2) no exogenous IP3 flux: the
    term J_ex of the IP3 equation is absent in every astrocyte, which is not
    the same as I_bias = 0 (that would drain IP3); (3) O_N's box is [0.001,
    0.1] 1/(uM s), log-uniform. Block 29 (D-039). It supersedes the two O_N
    boxes of 2026-10-31 below and I_bias as a free axis. No campaign ran on
    davinci at that time ("NOting is running I've stopped everyting"), so the
    packages change in place, under new campaign tags.
  - 2026-11-04 [author], on Block 12's results (section 8): "Rerun please
    with the g_sic which will be the further searched parameter in Giulia
    gate": g_sic becomes a free axis of GiuliaGate and so axis 37 of the
    registry (38-D), box [4, 400] nS, log-uniform (chosen from three
    proposals: a decade either side of the calibrated 40.6 nS), nominal
    40.6 nS; the range check of GiuliaGate is run again with the SIC, 20 s
    per run ("Increase the simulation time up to 20s", already the default),
    with fewer simulations only if needed. "g_sic per pair, do not apply the
    150um cap": no normalisation by the number of partners and no distance
    cap on the SIC pairs. "set the initial conditions in order to not
    trigger this artefact": Block 13. The contact gate does not thin the SIC
    pairs ("is right"). The roadmap: the proposed grouping ("the grouping is
    right"), named ANN, with I3, I4, I6 and I9 as cluster stages ("yes").
    "Push everything".
  - 2026-11-04 [author]: the SIC (Block 12). The equation: the synaptic
    NMDA scheme driven by G_A(t) at every step, dx/dt = k_on H(G_A)(1 - x)
    - x/tau_d, dr/dt = (x - r)/tau_r, with the synaptic Hill constants (EC50
    3 mM, n 1.9) and tau_r 2 ms; k_on, tau_d and g_sic calibrated to
    Kovacs & Pal 2017 ("Our Hill, n = 1.9"). The reach rule: "I would say
    the first [the astrocytes of the neuron's input synapses], but i'm not
    sure whether the sic currents are elicited in the perisynaptic space or
    generally across the arbour. In the first case do the per synapse, in
    the second case do all the astrocytes whose voronoi region touches that
    neuron's one"; the literature read the same day supports the arbour
    (Block 12), so the Voronoi rule. The switch: "Always on in Full mode"
    (no pipeline flag; the constants fixed; the 37-D registry unchanged).
    The roadmap: every block plus the SIC, and two theory topics, this
    implementation and the biology of astrocyte-mediated SICs.
  - 2026-11-04 [author]: the seed problem of section 8 is solved in the
    pipeline, with no silent path left ("Solve absolutely the seed problem.
    Everything must be bulletproof"): Block 11.
  - 2026-11-03 [author]: the astrocytes also act on the neurons
    postsynaptically: a slow inward current (SIC) through extrasynaptic
    NMDA receptors on the postsynaptic neuron, gated by the astrocyte's
    gliotransmitter G_A ("Apply the SIC with the NMDA extrasynaptic model on
    the post synaptic neuron"); the presynaptic route (Gamma_S in U_0)
    stays. The range check's null result for the astrocyte axes is read as
    a main-effect (single-axis) result, not as evidence against an
    astrocyte effect ("do not worry"). The block is specified after the
    author's choices on the plan (section 8).
  - 2026-10-29 [author]: LindaColloDUP runs MODE Neuronal; freezes Cm,
    I_inj, VR, VA, DeltaA, EC50_ampa, EC50_nmda (and the inert alpha_syn,
    O_G, Omega_G); SIMTIME 180 s; RHO_TOTAL 1300 cells/mm^2; everything else
    as MEAMA. The frozen values of VA, VR and I_inj were decided on
    2026-10-30 (entry above).

## 5. Blocks

### Block 1: refractory hold in the CAdEx neuron

- Module: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` and
  `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py`, `Neuronal_Network`.
- Change: the dV/dt line ends with ` (unless refractory)`; four comment lines
  above it. Nothing else.
- Inputs / outputs: unchanged (same parameters in; spike trains out).
- Refractory period (decided 2026-11-02, section 4): t_ref = 3 ms,
  `Params_NN['t_ref']` in the root `ASD_fun_BD_cpp.py`, not a sweep axis.
  The repository's legacy `Giulia/ASD_fun_BD_cpp.py` has 5 ms (Gorski 2021)
  and runs no rerun.
- Library calls relied on: Brian2 equation flag `unless refractory`;
  `NeuronGroup(threshold='V > VD', reset='V = VR; gA += delta_gA', refractory=t_ref)`.
- Custom code: none.
- Test oracles: (1) paired runs (`hpc/refractory_audit/checks/check_refractory_blowup.py
  --allow_clamped_source`, LindaColloDUP prior, seed 2026, 4 runs x 5 s):
  0 NaN neurons in every run (the same runs as shipped: 141, 159, 159, 116 of
  159); (2) spike counts equal to those of the same runs with the flag added
  by `check_refractory_blowup.py --clamp` (exact equality: same equations,
  same seeds); (3) `apply_refractory_clamp.py --check` reports the file as
  already clamped and the audit's CODE section reports it CLAMPED.
- Repository invariant: in every model file (a file named
  `ASD_fun_BD_cpp.py`, the module the workers import), the dV/dt line that
  contains the CAdEx term `exp((V-VT)/DeltaT)` ends with ` (unless refractory)`,
  and no Hodgkin-Huxley model file carries the flag (`hpc/ASD_fun_BD_cpp.py`
  must stay unflagged: holding V would break an HH neuron). Standalone checks
  that mirror the model use the clamped equation by default
  (`LindaColloDUP/checks/check_rs_reset_adaptation.py`; `--unclamped` gives
  the old model). Test fixtures that deliberately hold the unclamped line are
  exempt: `ASD_LINE` in `smoke_test_refractory_scan.py`, `_FIXTURE` in
  `apply_refractory_clamp.py`, `_CADEX` in `clamp_cadex_copies.py`. Oracle:
  `python3 hpc/refractory_audit/clamp_cadex_copies.py <repository root>` exits
  0 and lists exactly the two files above as CLAMPED and
  `hpc/ASD_fun_BD_cpp.py` as SKIP.
- GitHub-wide check (2026-10-30, asked by the author): every voltage
  equation in every tracked file of both branches was read (`git grep` for
  `d v.../dt =` and for the exponential term in any spelling). `main`
  a811543: the two files above are the only runnable CAdEx models, both
  clamped; the other hits are Hodgkin-Huxley models (top-level legacy
  scripts, `hpc/ASD_fun_BD_cpp.py`), a toy LIF in `MEAMA/env_check.py`, test
  fixtures, detection code and documentation. Branch
  `Inverse-Transform-Sampling`: its CAdEx copy
  `hpc/Phenomenological main/ASD_fun_BD_cpp.py` (an older model, `I` in place
  of `I_inj*bias_unit`) got the same flag and comment lines in 2f5b260;
  Brian2 parses it, `clamp_cadex_copies.py` rates it CLAMPED, and its own
  sweep pipeline on identical draws (60 neurons, 3 s, 6 runs, seed 1000)
  logged 4 NaN warnings unclamped and 0 clamped. (That commit's message says
  the branch no longer holds its sweep pipeline; it does.) Not CAdEx and not
  changed: the Izhikevich model of the top-level `ASN_fun_pheno.py` (used
  only by `Main_code_pheno.py`) has `refractory=2*ms` and no hold, the same
  failure class (section 8).
- Data flow: every campaign launched from a copy of these files.
- Confirmed: yes 2026-10-30 (decision in section 4).
- Status: smoke-tested 2026-10-30 (skipped: the cluster's 37-D copies, which
  are not in the repository; runs longer than 5 s).

### Block 2: refractory_scan, the spike-train screen

- Module: `hpc/refractory_audit/refractory_scan.py` (numpy only).
- Public API: `classify_run(spk_t, spk_i, Nn: int, T: float, cfg: dict | None = None) -> dict`;
  `scan_campaign(campaign_dir, out_dir, sample, seed, workers, cfg)`;
  CLI `python refractory_scan.py CAMPAIGN_DIR [...] --out DIR [--sample N] [--seed S] [--workers W]`.
- Inputs: spk_t (K,) float [s]; spk_i (K,) int, 0-based; Nn; T [s];
  cfg overrides of DEFAULT_CFG.
- Outputs: classify_run returns length-Nn arrays count (int), last (float,
  s, -inf if no spike), spiked, early, early_strict, late (bool), and the
  scalars tau_late (s) and early_evaluated (bool). scan_campaign writes the
  CSV and summary files of section 3 and a text summary.
- Parameters: DEFAULT_CFG t_early = 1.0 s, t_early_strict = 0.1 s,
  late_frac = 0.5, late_min_s = 20 s, late_active_frac = 0.10,
  late_gap_s = 1.0 s; `--sample` 1000 (0 = all runs), `--seed` 1, `--workers` 4.
- Custom code: the rules themselves; no library implements this screen.
- Test oracles: `smoke_test_refractory_scan.py` (41 checks: classify_run unit
  cases, a synthetic campaign, the driver end to end with a fake HOME, the
  bytes of the six package files); calibration against Brian2's NaN record
  (`checks/calibrate_refractory_scan.py`, 5 s runs): early-rule sensitivity
  0.964, 0.964 and 0.910 in three run sets, 0 false positives among 6,531
  healthy neurons. The late rule is logic-tested only.
- Data flow: reads sweep outputs (section 3); feeds Block 3.
- Confirmed: inferred (rules and thresholds proposed in the conversation of
  2026-10-30 and calibrated; the author has not confirmed the thresholds).
- Status: smoke-tested 2026-10-30; on davinci only the smoke test has run.

### Block 3: the audit driver and its PBS job

- Module: `hpc/refractory_audit/check_refractory_nan.sh` (login node) and
  `hpc/refractory_audit/submit_refractory_scan.sh` (PBS).
- CLI: `bash check_refractory_nan.sh [--sample N] [--workers W] [--out DIR] [CAMPAIGN_DIR ...]`;
  default campaigns, under `/davinci-1/home/ldellamea/ANN/Phenomenological/`:
  `MEAMA/campaign_meama_rho1600_n01` and
  `Main/Giulia_Astro/campaign_cadex_hhgap_v1`, `_v2`, `_v4`, `_v5`.
- Outputs: `refractory_audit_<UTC>/` next to the script, holding `audit.log`
  (sections 1 CODE, 2 LOGS, 3 DATA, VERDICT) and Block 2's files per
  campaign. Reads campaigns and job logs only; writes nothing else.
- `submit_refractory_scan.sh`: `qsub -q cpu`, 16 cores, 12 h; `CAMPAIGNS`
  colon-separated through `qsub -v`; Block 2 with `--sample 0`; output
  `refractory_audit_full_<UTC>/` in the submission folder.
- Test oracles: smoke test T3 (fake HOME; CODE clamped / not clamped /
  missing, LOGS table, DATA, VERDICT, unknown option refused).
- Roadmap marker [2026-11-04]: `submit_refractory_scan.sh` sources
  `specs/roadmap/hpc_status.sh` (stage I3 of `specs/roadmap/ANN.yaml`) inside
  a PBS job only (PBS_JOBID set, `ROADMAP_DISABLE` not 1, the helper
  present): it pushes "running", then "done" or "failed" with the job's exit
  status, to the hpc-status branch; it never changes the job's exit status.
- Confirmed: inferred.
- Status: smoke-tested 2026-10-30. [2026-11-04] The marker lines checked
  [SANDBOX] against a local bare origin: a stub scan exiting 3 gives the job
  exit 3 and a "failed" marker with last_exit 3; with ROADMAP_DISABLE=1, and
  without PBS_JOBID, no marker.

### Block 4: LindaColloDUP launch package

[amended 2026-12-23, D-046, D-047] Campaign n03: the default tag, the freeze
list with `EC50_ampa=6.4` and `EC50_nmda=3.87`, the x0 row and its patch, the
setting QUEUES_SPEC in place of the fixed QUEUES array, PILOT and the
launcher's check of the receptor rule are Block 30; where this entry states
a default that Block 30 replaces, Block 30 holds.

[amended 2026-12-04, D-009] Campaign n02 draws Sigma, tauA, g_nmda and
delta_gA on the extended ranges of Block 18: the patch, the launcher's RANGES
check and the new default tag are Block 18. [corrected 2026-12-04: this note
first said Sigma on [2, 15] mV with a SIGMA_FLOOR check, D-007, superseded]

- Module: `hpc/Phenomenological_finalv1/LindaColloDUP/`: `launch_LCDUP.sh`,
  `submit_LCDUP.sh`, `apply_freeze_patch.py`, `apply_box_patch.py`,
  `smoke_test_freeze.py`, `apply_refractory_clamp.py`, `APPLY_LCDUP.txt`
  (procedure), `.gitignore`, `seed_alloc.py` (Block 7; tracked here since
  2026-10-30, not copied from `MEAMA/`, whose copy cannot scan other
  folders). Deployed on davinci in this same folder of the git clone
  (decided 2026-10-30, section 4), with the 7 pipeline files copied in from
  the cluster's 37-D `MEAMA/`, which is not in the repository [corrected
  2026-10-31: copied from the clone's root folder `hpc/Phenomenological_finalv1/`
  (Block 8; section 4, run from the clone): `HPC_main_sweep.py` and
  `HPC_single_run.py` equal `MEAMA/`'s, `ASD_fun_BD_cpp.py` is `MEAMA/`'s with
  the hold]. `.gitignore` (anchored patterns) keeps the copies, their
  backups (`*.bak-*`, `*.crlf_bak`), `campaign_*/` and `artifacts/` out of
  git; `git clean -x` would delete them.
- `launch_LCDUP.sh` settings (environment variable = default): MODE =
  Neuronal; SWEEP_GROUP = neuron_synapse; RHO_TOTAL = 1300; ASTRO_FRAC = 0;
  C_MAX = 350 um; SIMTIME = 180 s; FREEZE =
  Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,alpha_syn,O_G,Omega_G
  (VA and VR written out at the registry nominals, so a changed registry
  cannot move them); CONN_RULE = flat; CONN_PERIODIC = 0; CONN_PROB_LO/HI =
  0.01/0.5 [corrected 2026-11-02: 0.01/0.4, section 4; the worker's fallback
  default follows]; STOA_GATE_LO/HI = 1.0/1.0; N_TOPOLOGIES_WORKER = 32; K_PARAMS = 1;
  WALLTIME = 24:00:00; TARGET = 1000000; HEADROOM_PCT = 200; CAMPAIGN_TAG =
  lcdup15_rho1300_neur_n01; CONDA_ENV = brian_final; DRYRUN = 0. QUEUES (an
  array in the script, `name:ncpus:concurrency`; added 2026-11-02, section
  4): `cfd:192:1` and `cpu:48:4`, until then `intel:48:2` and `cpu:48:2` as
  MEAMA. Per queue q, w_q = ncpus x concurrency and ntasks_q =
  ceil((TARGET w_q / sum w) x HEADROOM_PCT/100 / (N_TOPOLOGIES_WORKER x
  ncpus x K_PARAMS)): 163 cfd tasks (`-J 0-162%1`) and 652 cpu tasks
  (`-J 0-651%4`) with the defaults. The PROVENANCE file records the queues. The g boxes
  are not launcher settings: they live in the folder's `HPC_main_sweep.py`
  after `apply_box_patch.py`; the launcher prints them (`g boxes : ...`) and
  writes them into the PROVENANCE file.
- Guards of `launch_LCDUP.sh`: exit 2 missing pipeline or package files, a
  `HPC_main_sweep.py` without the freeze patch, or one without both box
  markers; exit 3 SIZING_CONFIRMED not set, or REFRACTORY_CLAMP unset or not
  yes/no; exit 4 REFRACTORY_CLAMP disagreeing with the file, MODE,
  ASTRO_FRAC, gate, conn_prob bounds, FREEZE syntax, existing campaign tag;
  exit 5 seed allocator missing, an allocator without `--scan-tree`, a
  missing SEED_SCAN_TREE, or no free seed range (Block 7). `submit_LCDUP.sh`
  repeats the freeze and box guards on the compute node (exit 2).
- `apply_freeze_patch.py`: adds `--freeze` to the folder's own
  `HPC_main_sweep.py` (3 insertions, marker `[LindaColloDUP patch 2026-10-29]`);
  `--check`, `--self-test`; refuses CR bytes, partial or foreign patches,
  missing or duplicate anchors.
- `apply_box_patch.py` (decided 2026-10-30): in the folder's own
  `HPC_main_sweep.py`, rewrites the two rows of the `PARAM_BOUNDS` array
  whose comments name g_ampa and g_nmda from the registry box (0.01, 5.0) to
  (0.01, 10.0) nS and appends the marker `[LindaColloDUP box 2026-10-30]` to
  each; nothing else in the file changes. Everything derived from
  `PARAM_BOUNDS` follows at import: both axes stay in `LOG_PARAMS` (both
  bounds > 0 and log10(hi/lo) >= 1), the theta box becomes
  [ln 0.01, ln 10], and `job_args.json` `_axis_declaration` records
  low 0.01, high 10, log true. Refuses, writing nothing (exit 1): CR bytes,
  not UTF-8, no `PARAM_BOUNDS` block, a row missing or found twice, a box
  other than (0.01, 5.0) or (0.01, 10.0), the new box without the marker, a
  partial patch. Exit 0 patched or already patched. Backup
  `HPC_main_sweep.py.bak-box-<YYYYmmdd_HHMMSS>`; atomic write keeping the
  permissions; re-read (must classify as patched) and `py_compile`; restores
  the backup on failure. `--check`, `--self-test`, `--file`.
- `apply_refractory_clamp.py`: Block 1's flag on the folder's own
  `ASD_fun_BD_cpp.py` (marker `[LindaColloDUP clamp 2026-10-29]`); `--check`,
  `--self-test`; exit 0 patched or already clamped, 1 refused.
- Custom code: the two patchers and the box rule; no library edits a
  registry in place.
- Environment of `submit_LCDUP.sh` (2026-10-31): after `conda activate`
  the interpreter is `$CONDA_PREFIX/bin/python`, never a bare `python` from
  PATH (on davinci a module-loaded python can win on PATH after a successful
  activate; MEAMA's cluster job script resolves it the same way); exit 2
  when that file is not executable or fails the environment check.
- Test oracles: `smoke_test_freeze.py` (41 checks: T1-T9 [51 since
  2026-12-04: T10, the n02 ranges of Block 18, on a copy with the three
  patches; valid on an n02-patched copy only]; T4 also sets a
  value off the nominal to prove NAME=VALUE is applied, since the campaign's
  values equal the nominals; T7 checks the g boxes in `job_args.json`; T8
  the box patch: both markers, box, log flag and theta box of each g axis;
  T9 the job script under stub module and conda: worker and manifest rebuild
  run with CONDA_PREFIX/bin/python, none with a python from PATH);
  the three patchers' `--self-test` (the box patcher's 20 checks include the
  refusals, the backup, idempotence and file permissions; the clamp's
  includes a Brian2 parse of the patched equations); the dry run (Nn = 159,
  `conn_prob : U[0.01, 0.5] per topology`, `g boxes : g_ampa [0.01, 10.0]
  nS; g_nmda [0.01, 10.0] nS`, two qsub lines `-J 0-651%2`); the worker
  probe of `APPLY_LCDUP.txt` step 6 (NaN warnings 0 when clamped; its
  `job_args.json` records 13 free axes, conn_prob 0.01-0.5, both g boxes,
  VA -48, VR -58.2, I_inj 4.0). [corrected 2026-11-02] The dry run prints
  `conn_prob : U[0.01, 0.4] per topology` and the qsub lines `-q cfd -l
  select=1:ncpus=192,walltime=24:00:00 ... -J 0-162%1` and `-q cpu -l
  select=1:ncpus=48,walltime=24:00:00 ... -J 0-651%4`; the probe's
  `job_args.json` records conn_prob 0.01-0.4.
- Data flow: launches campaigns from the patched folder copies.
- Confirmed: yes 2026-10-29 for the settings the author decided (freeze
  list, SIMTIME, RHO_TOTAL, the rest as MEAMA); yes 2026-10-30 for
  REFRACTORY_CLAMP = yes, VA = -48 mV and VR = -58.2 mV, I_inj = 4.0 pA,
  conn_prob U[0.01, 0.5], the g boxes [0.01, 10] nS and the clone folder;
  yes 2026-11-02 for conn_prob U[0.01, 0.4] and the queues.
- Status: smoke-tested 2026-10-30 in the sandbox on a fresh folder built
  from the package files and a stand-in for the `MEAMA/` copy (the
  repository's root 36-D files, whose registry rows equal `MEAMA/`'s; the
  unclamped model of d0ced88; the three 37-D flags as no-op options):
  `APPLY_LCDUP.txt` steps 2-7 as written, the guards above, the probe.
  Skipped: the 37-D files and davinci. [2026-10-31] Re-run on a folder built
  from the cluster's own 37-D files (the author's zip of `MEAMA/`, Block 8):
  steps 2-7 as written: both patches CHECK OK and PATCHED, smoke test 41
  passed (with T9), CLAMPED, probe 2 ok with 0 NaN warnings and the gate
  declared inert, dry run with Nn=159. [2026-10-31] Step 0 from the clone's
  root folder (section 4), on a scratch copy of the clone: `git status`
  empty after the copy; both patches PATCHED; smoke test 41 passed; step 5a
  `ALREADY CLAMPED` with exit 0 twice; probe 2 ok with the clamped dV/dt
  line and 0 NaN warnings; dry run with Nn=159, the freeze list and
  `V clamp (t_ref): yes`; Block 6's precheck OK on the folder.
  [2026-11-02] After the box and queue change, on a fresh copy of the clone:
  steps 0-7 as written: both patches PATCHED, smoke test 41 passed, step 5a
  `ALREADY CLAMPED` with exit 0, probe 2 ok with 0 NaN warnings and conn_prob
  0.01-0.4 in its `job_args.json`, dry run with `U[0.01, 0.4]`, cfd 163
  tasks (`-J 0-162%1`, 192 cores) and cpu 652 tasks (`-J 0-651%4`, 48
  cores); Block 6's smoke test 76 passed with `--no-sim`. Skipped: davinci,
  the cfd queue's limits (walltime, cores) and its per-core speed.
  [2026-11-04] On a fresh copy of the 38-D root (g_sic, Block 12: an
  astrocyte axis, inert in Neuronal mode and outside neuron_synapse): both
  patches CHECK OK and PATCHED, smoke test 41 passed; `APPLY_LCDUP.txt`
  step 3 now expects 38. `submit_LCDUP.sh` carries the roadmap marker lines
  (stage I4; inside a PBS job only, as Block 3's) and `launch_LCDUP.sh`
  passes each array's size as ROADMAP_N_TASKS.

### Block 5: clamp_cadex_copies, the cluster-wide clamp

- Module: `hpc/refractory_audit/clamp_cadex_copies.py` (standard library only;
  Brian2 only in its self-test, optional).
- CLI: `python3 clamp_cadex_copies.py [ROOT ...] [--apply] [--force-running]
  [--recent-hours H] [--max-depth D] [--self-test]`; default ROOT
  `/davinci-1/home/ldellamea/ANN`, H = 6 h, D = 6.
- Finds: every file named `ASD_fun_BD_cpp.py` under the roots (the module
  name every worker imports from its `lib_dir`), descending at most D levels
  and skipping folders named `campaign_*`, `scratch*`, `mea_out*`, hidden
  folders and `__pycache__`.
- Classifies each file: SKIP (the CAdEx term `exp((V-VT)/DeltaT)`, spaces
  ignored, appears nowhere in the file), CLAMPED (one CAdEx dV/dt line ending
  in the flag), NOT CLAMPED (one CAdEx dV/dt line without flags), REFUSED (CR
  bytes, not UTF-8, more than one CAdEx dV/dt line, other flags on it, the
  marker `[refractory clamp]` present without the flag, or the term present
  but carried by no single-line `dV/dt = ... : volt`). An unrecognised CAdEx
  copy is therefore REFUSED, never SKIP.
- A NOT CLAMPED file tracked by a git clone (git `ls-files --error-unmatch`
  succeeds in its folder; without git, a `.git` entry in its folder or above)
  becomes GIT CLONE, in both modes, and is never edited: a local edit would
  block every later `git pull` there; the remedy is `git pull` in that clone.
- Queued jobs: `qstat -u $USER`, then `qstat -f <id>` per job (lines rejoined
  where qstat wraps them with newline + TAB); a job belongs to a folder when
  its `Variable_List` has `PBS_O_WORKDIR` or `REPO_DIR` equal to that folder
  (real paths). Report mode names such jobs in the file's row. Without
  qstat, or for a job whose record names neither variable, a WARNING line is
  printed and the verdict line points to it; the check then does not hold
  anything (fail open, loudly).
- With `--apply`, for each NOT CLAMPED file: HELD (left untouched) if a job
  of the user still listed by qstat belongs to its folder, or if a
  `campaign_*` folder next to it, or one of that folder's children, was
  modified less than H hours ago, and `--force-running` is not given;
  otherwise backup `<file>.bak-clamp-<YYYYmmdd_HHMMSS>`, insert one comment
  line holding the marker above the dV/dt line, append ` (unless refractory)`,
  write atomically keeping the permissions, re-read, re-classify (must be
  CLAMPED), syntax-check; on any failure restore the backup and report
  FAILED; else PATCHED. Nothing else in the file changes.
- Output: one row per file (status, age of the newest campaign output in its
  folder, path, the dV/dt line or the reason) and a verdict line.
- Exit status: 0 every CAdEx copy is clamped (after patching, with
  `--apply`); 3 report mode with at least one NOT CLAMPED copy; 1 any
  REFUSED, HELD, FAILED or GIT CLONE row, a missing root, or no CAdEx copy
  at all.
- Custom code: the scan and the patch rule; no library does this. Same patch
  rule as `hpc/Phenomenological_finalv1/LindaColloDUP/apply_refractory_clamp.py`,
  with the CAdEx-term condition added and a neutral marker.
- Test oracles: `--self-test` (28 checks: classification of each case, the
  patch adds only the comment line and the flag, HH untouched, HELD and
  `--force-running`, backups, idempotence, exit codes, a copy tracked by a
  git clone, qstat parsing with a wrapped `Variable_List` and a job without
  one, HELD by a queued job, no qstat, Brian2 parse of the patched
  equations); `smoke_test_clamp_cadex_copies.py` (18 checks: a mock of the
  cluster folders built from the repository's real model files, report exit
  3, apply exit 0, byte-exact diff, one backup per patched file, second apply
  a no-op; bytes; a stub `qstat` on PATH: a queued job holds its folder, none
  left lets the patch through).
- Confirmed: yes 2026-10-30 for the goal (every project folder runs the
  clamped model, section 4); inferred for the H = 6 h hold rule, the pruned
  folder names, the git-clone rule and the queued-job rule (the real
  `qstat -f` layout on davinci has not been read).
- Status: smoke-tested 2026-10-30 in the sandbox (skipped: davinci).

### Block 6: range_check, the standard prior range calibration

- Modules: `hpc/range_check/range_design.py`, `hpc/range_check/range_check.py`, `hpc/range_check/range_analysis.py`, `hpc/range_check/range_plots.py`, `hpc/range_check/submit_range_check.sh`, `hpc/range_check/launch_range_check.sh` (their roles in the item below).
- Purpose (decided by the author on 2026-10-30, the standard for every
  setup): before a campaign is launched, measure the activity its prior box
  produces, through the setup's own sweep code, at the corners of the box and
  at random cells of its B-bin grid; 20 s per run.
- Modules (`hpc/range_check/`): `range_design.py` (the designs; pure
  functions, numpy only), `range_check.py` (driver), `range_analysis.py`
  (metrics, labels, summaries), `range_plots.py` (figures only),
  `submit_range_check.sh` (the PBS job), `launch_range_check.sh` (login node:
  one setup as three PBS jobs on two 48-core nodes, or five on four with
  NODES=4),
  `smoke_test_range_check.py`, `README_RANGE_CHECK.txt`.
- Notation. For a setup with sweep group G and freeze list Phi:
  F = (j_1, ..., j_dr), the indices of G minus Phi (`resolve_sweep_group`,
  the module's `_apply_freeze`) whose theta box has lo_j < hi_j, is the set of
  free axes; theta_j is the sweep's coordinate of axis j (`PARAM_BOUNDS_THETA`:
  ln on `LOG_PARAMS` axes, natural units otherwise), box [lo_j, hi_j].
  conn_prob is a design dimension when the setup's conn_rule is flat and its
  box [c_lo, c_hi] (`--conn_prob_lo/hi`) has c_lo < c_hi, in natural units.
  d = dr + 1 with conn_prob, d = dr without. theta0 =
  natural_to_theta(NOMINAL_PARAMS) after the freeze. N_w = n_workers (the
  module's `_resolve_n_workers`). seed = `--rc-seed` (default 20261030).
- Corners: X in {-1, +1}^(N_c x d), columns F then conn_prob.
  - If 2^d <= N_max (`--rc-corner-budget`, default 16,384): the full
    factorial, N_c = 2^d, row r column k = +1 if bit k of r is 0, else -1.
  - Else a regular 2^(d-p) fraction: b = floor(log2 N_max), N_c = 2^b,
    p = d - b; columns 0..b-1 the full factorial of b; column b+i the product
    of the base columns set in the generator mask g_i. The masks come from the
    greedy search `range_design.fraction_generators` (random orders from
    `default_rng(seed + 20000)`), trying the resolution R = 8, 7, 6, 5 in turn
    (8 orders each) and keeping the first found; `min_word_length` verifies
    that every word of the defining relation, |G| + popcount(xor of the masks
    in G) for a nonempty generator set G, is >= R. R >= 5: no main effect or
    two-axis interaction is aliased with another. None found: error.
  - A run with codes x: theta_j = lo_j where x_j = -1, hi_j where +1 (j in
    F), every other axis at theta0; conn_prob = c_lo where x_conn = -1, c_hi
    where +1.
  - Level L in {0, 1} (conn_prob at c_lo, c_hi; level 0 only when conn_prob
    is not a dimension): the n_L rows with x_conn = 2L - 1, permuted by
    `default_rng(seed + 20100 + L)`, split over T_c topologies
    (`--rc-corner-topologies`, default 8) of N_w k_c consecutive slots,
    k_c = ceil(n_L / (T_c N_w)); the T_c N_w k_c - n_L last slots hold the box
    centre, theta_j = (lo_j + hi_j) / 2 for j in F (centre points).
- Interior: B bins per dimension (`--rc-bins`, default 7) of equal width in
  the dimension's own coordinate, so equal prior mass under a uniform or
  log-uniform prior; midpoints m_(j,i) = lo_j + (i + 1/2)(hi_j - lo_j)/B,
  i = 0..B-1, and the same over [c_lo, c_hi] for conn_prob. Level L = the
  conn_prob bin, L = 0..B-1 (level 0 only when conn_prob is not a
  dimension): conn_prob = m_(conn,L); n = T_i N_w k_i cells,
  k_i = ceil(ceil(N_i / n_levels) / (T_i N_w)), N_i = `--rc-interior-runs`
  (default 16,384), T_i = `--rc-interior-topologies` (default 7); for each
  cell and each j in F independently, i_j ~ U{0, ..., B-1}
  (`default_rng(seed + 30000 + L)`), theta_j = m_(j,i_j); every other axis
  at theta0.
- Driver: `python3 range_check.py --rc-phase {corners,interior} --rc-level L
  --rc-out DIR [--rc-like JOB_ARGS] [--rc-bins B] [--rc-corner-budget N]
  [--rc-corner-topologies T] [--rc-interior-runs N] [--rc-interior-topologies
  T] [--rc-simtime T] [--rc-seed S] [--rc-subset N] [--rc-design-only]
  [--rc-allow-unclamped] <HPC_main_sweep.py arguments>`. It imports
  `HPC_main_sweep` from the `--lib_dir` among the pass-through arguments and
  calls its `main()` with them followed by `--out_dir DIR/corners_c<L>` or
  `DIR/interior_b<L>`, `--simtime` (default 20 s), `--n_topologies T`,
  `--n_params_per_worker k`, `--seed_master` (seed + 2000 + L for corners,
  seed + 3000 + L for the interior) and `--conn_prob_lo P --conn_prob_hi P`
  with P the level's conn_prob. Later arguments win. In the parent process
  only, `sample_theta` is replaced by a function that returns the padded
  design in order, so successive topologies take successive chunks of N_w k
  slots: the only change to the production path. `--rc-subset N`: the first
  N design points of the level, on one topology (tests). `--rc-like` rebuilds
  the base argument list from a campaign's `job_args.json` through the
  module's own parser (each key that is a parser destination; store_true
  options as flags when true; None values skipped; never out_dir,
  scratch_root, lib_dir, seed_master, n_workers, n_topologies,
  n_params_per_worker, simtime, rebuild_manifest_only); explicit arguments
  after it override. Refuses (exit non-zero, nothing run) an unclamped model
  unless `--rc-allow-unclamped`, an output folder that already holds runs,
  and a level outside the phase's range. Exit 1 when not every slot was drawn
  (a topology failed to build); the runs made stay usable.
- `design.json` (one per level folder): phase, level, free_axes, theta_lo,
  theta_hi, has_conn, conn_box, conn_prob, nominal_theta, n_workers,
  n_topologies, k, n_slots, n_design, n_padding; corners: corner_design (kind,
  n_runs, resolution, base, generators, d, n_levels, n_level_corners), codes
  (n_design x dr), centre_theta; interior: bins, n_levels, midpoints, cells
  (n x dr); and simtime, seed_master, lib_dir, module, model_line,
  param_names, log_params, argv.
- Analysis (`range_analysis.py DIR`): per run, the neuron spikes in the
  window [t_skip, T] (t_skip default 2 s, shifted to start at 0) go through
  `burst_metrics.compute_all` for the burst rate (log-ISI detector,
  `li_burst_rate_per_min`), CV of ISI and adaptation index; mean rate =
  spikes in the window / (Nn (T - t_skip)); active fraction = neurons with a
  window rate > 0.1 Hz. Labels come from the run's stored theta and its
  folder's design.json, independent of the draw order: corners, per free
  axis, code -1 or +1 where theta equals lo or hi and 0 at the box centre
  (tolerance 1e-9 of the box width), 'corner' when every code is +-1,
  'centre' when every code is 0; interior, per free axis the bin whose
  midpoint theta equals, 'interior' when every axis has one; else
  'unmatched' (exit 1). conn_prob: code 2L - 1 (corners), bin L (interior).
  Outcomes: y = log10(rate + 0.01 Hz); silent = 1[active fraction < 0.1];
  high = 1[rate > 20 Hz]; bursting = 1[burst rate > 0] (reporting
  conventions, not targets). Writes `runs.csv`; `corner_effects.csv`: for
  every dimension j, over the corner runs, E_j(f) = mean(f | x_j = +1) -
  mean(f | x_j = -1) for f = y, silent, high, bursting, with n(+) and n(-);
  `corner_interactions.csv`: for every pair (j, k), E_jk(y) =
  mean(y | x_j x_k = +1) - mean(y | x_j x_k = -1), the two-level interaction
  contrast; `interior_bins.csv`: per dimension and bin, n, rate quartiles,
  shares silent / high / bursting, median burst rate; `interior_pairs.csv`:
  per pair of dimensions and pair of bins, n, share silent, share high,
  median y; `interior_spearman.csv`: Spearman rho (`scipy.stats.spearmanr`)
  of each dimension (theta; the run's conn_prob) with y and with the burst
  rate; `calibration_summary.txt`: corner runs and the distinct corners of
  the design they cover, centre points, shares, the curvature mean y(centre)
  - mean y(corners), the main effects, the 20 largest interactions, the five
  lowest- and highest-rate corners, the interior bins where more than half
  the runs are silent or above 20 Hz, the Spearman list.
- Full mode (2026-10-31; a level folder whose `job_args.json` has mode Full
  and Na > 0, Na the density-resolved count): per run, from the astrocyte
  events `spk_A_t`, `spk_A_i` of the npz (threshold crossings C > C_osc of
  the astrocyte group) in the same window: astro rate = events in the window
  / (Na (T - t_skip)); astro active fraction = astrocytes with at least one
  event in the window; and the run's gate p (`stoa_gate_p` of the sidecar;
  NaN when absent). Outcomes y_astro = log10(astro rate + 0.001 Hz) and
  astro_silent = 1[astro active fraction < 0.1]. `corner_effects.csv` adds
  E_j(y_astro) and E_j(astro_silent); `interior_bins.csv` adds the astro
  rate quartiles and the share astro-silent; `interior_spearman.csv` adds
  Spearman rho of each dimension with y_astro; the summary adds the
  astrocyte shares, quartiles, curvature, main effects, astro-silent bins
  (more than half) and Spearman list. Runs without astrocyte metrics leave
  these NaN; a table without any (Neuronal setups) is unchanged.
  `gate_networks.csv` (only when some run carries a gate): one row per
  network (level folder, topology) with its p, conn_prob, number of runs,
  median y and, in Full mode, median y_astro and share astro-silent; dy =
  the network's median y minus the median of those over the networks of its
  folder (dy_astro likewise), which removes the conn_prob level a folder
  shares. The summary gives Spearman rho of p with dy and with dy_astro over
  the networks (at least 3 with spread, else "too few networks"). The gate
  is drawn per topology, not designed, so it is read across networks only.
- Plots (`range_plots.py DIR`): `corner_effects.png` (main effects on y and
  on the shares), `interior_bins.png` (one panel per dimension: median rate
  per bin with the interquartile band on one shared scale, shares per bin),
  `rate_distributions.png` (log rate of corners, centre points, interior).
  Full mode: a third panel of `corner_effects.png` (effects on y_astro and
  astro_silent), `interior_bins_astro.png` (median astro rate per bin with
  its interquartile band, share astro-silent), and a second panel of
  `rate_distributions.png` (y_astro).
- Job script (`submit_range_check.sh`, 48 cores, walltime 24 h, `-k eo`):
  SETUP = lcdup | giulia (else exit 2). lcdup: LIB_DIR default
  `/davinci-1/home/ldellamea/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP`
  (Block 4's folder); the settings of `launch_LCDUP.sh` written out
  [note 2026-12-23, Block 30: they are the launcher's settings for n01 and
  n02; since Block 30 the launcher's default list holds `EC50_ampa=6.4` and
  `EC50_nmda=3.87`, and this setup was not changed, because the range check
  is not run for n03; give the n03 list in FREEZE_ENC to run it there]
  (FREEZE
  default `Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,alpha_syn,O_G,Omega_G`
  or FREEZE_ENC decoded, `:` for `,` and `@` for `=`; `--conn_prob_lo 0.01
  --conn_prob_hi 0.5`; `--Nn 115` overridden by the density, so Nn = 159);
  refuses a LIB_DIR without both box markers. giulia (2026-10-31; until then
  `Phenomenological/Main/Giulia_Astro` with LIKE from its
  `campaign_cadex_hhgap_v5`): LIB_DIR default
  `/davinci-1/home/ldellamea/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/GiuliaGate`
  (Block 9), no LIKE. Before conda it refuses (exit 2) a LIB_DIR without
  `apply_prior_patch.py` or `prior_config.tsv`, or whose `HPC_main_sweep.py`
  lacks `def _apply_freeze(` or `--stoa_gate_lo`; with CHECK_ONLY=1 and a
  `python3` on PATH it also runs `apply_prior_patch.py --check-applied`
  (failure: exit 2). After the environment check, with
  `$CONDA_PREFIX/bin/python`: `--check-applied` (failure: exit 2), the
  freeze list from `--freeze-list` unless FREEZE_ENC is given, and the
  conn_prob and gate boxes from `--topology conn_prob` and `--topology
  stoa_gate_p` (each value must be a number, else exit 2; an empty freeze
  list: exit 2). Settings: `--mode Full --sweep_group tripartite --freeze
  <list> --density 1200 --density_astro 1200 --c_max 300 --Nn 115 --Na 115
  --conn_rule flat --conn_prob_lo/hi <TSV> --stoa_gate_lo/hi <TSV>
  --seed_stoa_gate 71`, the geometry and seeds as lcdup (`--dpi 100`).
  CORNER_LEVELS and INTERIOR_LEVELS may separate their levels with `:`
  (decoded to spaces); every level must be a non-negative integer (else
  exit 2). The banner prints the freeze list.
  EXTRA (space-separated) ends every call. PHASES = all (default) | corners |
  interior | none: corners at levels CORNER_LEVELS (default `0 1`) with
  `--rc-corner-topologies CORNER_TOPOS` (8) `--rc-corner-budget
  CORNER_BUDGET` (16384); interior at levels INTERIOR_LEVELS (default
  0..BINS-1, BINS 7) with `--rc-bins BINS --rc-interior-runs INTERIOR_RUNS`
  (16384) `--rc-interior-topologies INTERIOR_TOPOS` (7); ANALYZE = 1
  (default) | 0: `range_analysis.py OUT --workers <ncpus>` then
  `range_plots.py OUT`. Exit 2 before conda: PHASES or ANALYZE invalid,
  PHASES=none with ANALYZE=0, `range_check.py` or `range_design.py` missing
  from the submission folder, a LIB_DIR without `HPC_main_sweep.py`, the
  lcdup box guard, PHASES=none with no `OUT/*/design.json`. CHECK_ONLY=1
  runs those guards (all but the last), prints `[range_check] precheck OK:
  ...` and exits 0. Exit 2 also when `conda activate` or the environment
  check fails; otherwise 1 if any call failed, else 0. Every interpreter call
  after `conda activate` uses `$CONDA_PREFIX/bin/python` (2026-10-31; as
  `submit_LCDUP.sh`, Block 4): exit 2 when that file is not executable.
- Launcher (`launch_range_check.sh`, login node): refuses (exit 2) an
  unknown SETUP and a comma in OUT or in a passed variable (`qsub -v` splits
  on commas); runs the job script once with CHECK_ONLY=1 (failure: exit 2,
  nothing submitted); then submits into one OUT (default
  `~/ANN/range_check/<setup>_<UTC>`): job 1 `rc_corners` (Q_CORNERS, default
  intel, PHASES=corners ANALYZE=0), job 2 `rc_interior` (Q_INTERIOR, default
  cpu, PHASES=interior ANALYZE=0), both `select=1:ncpus=NCPUS` (48) and
  WALLTIME (24 h); job 3 `rc_analysis` (Q_ANALYSIS cpu, ANALYSIS_NCPUS 8,
  ANALYSIS_WALLTIME 2 h, `-W depend=afterany:<job 1>:<job 2>`, PHASES=none
  ANALYZE=1). Passed on when set: LIB_DIR, LIKE, BINS, CORNER_LEVELS,
  CORNER_TOPOS, CORNER_BUDGET, INTERIOR_LEVELS, INTERIOR_TOPOS,
  INTERIOR_RUNS, RC_SIMTIME, EXTRA, FREEZE_ENC, CONDA_ENV. A refused job 1:
  exit 3, nothing else submitted; job 2: exit 3 and the `qdel` line for job
  1; job 3: exit 3 and the manual command. DRYRUN=1 prints the three qsub
  lines and submits nothing. NODES = 2 (default, the above) | 4 (else exit
  2; 2026-10-31): four compute jobs, `rc_corners_a` and `rc_corners_b`
  (Q_CORNERS; PHASES=corners with CORNER_LEVELS=0 and 1), `rc_interior_a`
  and `rc_interior_b` (Q_INTERIOR; PHASES=interior with INTERIOR_LEVELS =
  0..H-1 and H..B-1 joined by `:`, B = BINS (default 7, at least 2, else
  exit 2), H = ceil(B/2)), then `rc_analysis` with `-W
  depend=afterany:<the four jobs>`; with NODES=4 a set CORNER_LEVELS or
  INTERIOR_LEVELS exits 2. A refused compute job k > 1: exit 3 and the
  `qdel` line for the jobs already submitted. DRYRUN=1 prints N + 1 qsub
  lines (N compute jobs).
- LindaColloDUP sizes: dr = 13, d = 14, so the full factorial: per conn
  level 8,192 corners + 256 centre points = 8 x 48 x 22 = 8,448 runs (16,896
  in all, conn_prob 0.01 and 0.5); interior 7 levels of 2,352 cells
  (7 x 48 x 7), 16,464 runs, conn_prob = 0.045 + 0.07 L.
- GiuliaGate sizes (Block 9): dr = 15, d = 16 > 14, so a 2^(16-2) fraction,
  N_c = 16,384, resolution 8 in the sandbox; per conn level 8,192 corners +
  256 centre points = 8 x 48 x 22 = 8,448 runs at conn_prob 0.05 and 0.4;
  interior 7 levels of 2,352 cells, conn_prob = 0.075 + 0.05 L. Gate p per
  topology: 16 corner networks and 49 interior networks.
- Custom code: the fraction's generator search (`range_design.py`
  docstring: pyDOE3 1.6.2's `fracfact_by_res(n, 5)` is not resolution V for
  n = 14 or 23, checked 2026-10-30), the labels and the effect contrasts.
- Test oracles (`smoke_test_range_check.py`, R1-R11 and R6b; 87 checks with
  Brian2, 76 and 2 skipped with `--no-sim`; 65 and 58 before 2026-10-31).
  Added 2026-10-31: R6b end to end in Full mode on a patched GiuliaGate copy
  (12 neurons, 6 astrocytes: Na = 6, astrocyte metrics and one gate p in its
  box in runs.csv, astrocyte columns in the corner effects,
  `gate_networks.csv`); R7 also plants astrocyte events (0.05 Hz and 0.4 Hz
  with B at its lower and upper bound, times p / 0.6 per network) and
  recovers E_B(y_astro) = 0.884 for a planted 0.892 with |E_A(y_astro)| =
  0.002, and the gate Spearman over 12 networks, 0.986; R9 the giulia setup
  (freeze list and both boxes from the TSV, Full, tripartite, 1200/1200 on
  300 um; `:` level lists; an unpatched copy and a missing TSV exit 2 before
  any `range_check.py` call); R10 NODES=4 (queues, levels, the dependency on
  all four, BINS=5, NODES=3, a level list with NODES=4, a refused third
  submission, the dry run, giulia on four nodes, an unpatched copy refused
  by the precheck); R11 the GiuliaGate design (the 15 free axes of the TSV,
  the 16-dimension fraction of resolution >= 5, 8,192 corners at conn_prob
  0.05, 2,352 interior cells at 0.075, Sigma linear [2, 10], g_ampa and
  g_nmda log [0.05, 10], every fixed axis at its TSV value). R1 the fraction for the 37-D root (the
  36-D root until 2026-10-31)
  pipeline (resolution 8 here, floor 7; no aliased main/two-axis pair in a
  Gram check; balanced; the two levels together are the design; every vector
  at the bounds its codes name; centre points; inactive axes at nominal); R2
  the full factorial with the LindaColloDUP freeze (each level all 2^13
  corners once; VA, VR held, also off the nominal); R3 `--rc-like`; R4 the
  37-D Giulia copy; R5 the interior (sizes, conn midpoints, every value a bin
  midpoint, chi-square uniformity over 91 tests, seed determinism); R6 end to
  end on a tiny network (labels equal the design's codes and bins, tables,
  figures, refusals); R7 a planted effect recovered (E_A = 0.5985 for a
  planted 0.6004; inert axes |E| < 0.003; interior medians doubling per bin;
  an off-grid run unmatched, exit 1); R8 bytes; R9 the job script and R10
  the launcher with stubs in a sealed environment, each probed first (in R9
  the stub conda activate points CONDA_PREFIX at a stub environment, and
  every interpreter call must go to its bin/python, none to a python on
  PATH). Ten
  planted faults (2026-10-30) were each caught by a named check.
- Confirmed: yes 2026-10-30 for the design (corners at every free axis's
  bounds in all combinations, the same number of random cells of the 7-bin
  grid, a fraction keeping every main effect and two-axis interaction when
  2^d > 16,384, two 48-core jobs with a 24 h walltime then the analysis job,
  the standard for every setup), the two setups and the 20 s runs; yes
  2026-10-31 for four 48-core jobs for GiuliaGate, the astrocyte outcomes,
  the gate drawn per network, and the giulia setup = GiuliaGate (section 4);
  inferred for T_c = 8, T_i = 7, the centre points, the seeds, t_skip = 2 s,
  the reporting cut-offs, the queue assignment, the four-node split (corner
  levels on intel, interior halves on cpu), the astrocyte definitions (rate
  floor 0.001 Hz, astro-silent below 0.1) and the per-network gate analysis.
- Status: smoke-tested 2026-10-30 in the sandbox (36-D root pipeline,
  freeze-patched copy, 37-D `Giulia/` copy; both phases with the exact
  LindaColloDUP settings on 159 neurons: corners at conn_prob 0.5, interior
  at 0.465, labels and analysis correct). Skipped: davinci, the cluster's
  gate version [2026-10-31: run on it, Block 8; 65 passed on the 37-D root].
  History: until 2026-10-30 (a3878d2) this block specified
  one-axis sweeps at three conn_prob levels and a prior sample, replaced by
  this design at the author's request. The R8 failure on davinci of
  2026-10-30 (an exported `module` function reaching the job) was fixed by
  the sealed environment, now used by R9 and R10; it passed on davinci at
  1757d3e. Smoke-tested 2026-10-31 in the sandbox after the four-node split,
  the giulia setup and the astrocyte outcomes: 87 passed (76 + 2 skipped
  with `--no-sim`). Skipped: davinci. The astrocyte outcomes of a real
  GiuliaGate run carry no information until section 8's astrocyte NaN is
  fixed (R6b checks the plumbing only). [corrected 2026-10-31] Fixed by
  Block 10; 87 passed again with it, and again with the median drive and
  the registry's O_N box [0.0001, 1] (823a9ac).
  [2026-11-04] GiuliaGate gains g_sic (Block 12; decided, section 4): 16
  free axes + conn_prob = 17 dimensions, still a resolution-8 fraction of
  16,384 corners (2^(17-3); `range_design.two_level_design(17)`, verified by
  `min_word_length`), interior unchanged (2,352 cells per conn_prob bin);
  runs of 20 s (RC_SIMTIME, unchanged) with the SIC and the driven
  astrocyte start (Block 13). R11 checks the 17 dimensions and g_sic log in
  [4, 400] nS. `submit_range_check.sh` carries the roadmap marker lines
  (stage I6; one marker per job, inside a PBS job only). Smoke-tested
  [SANDBOX]: 77 passed + 2 skipped with `--no-sim`, 88 passed with the
  simulations. Runtime with the SIC: +7 to +13 % per 40 s run at 1,170
  synapses and 333 SIC pairs (sandbox twins, SIC on/off, Block 12's demo);
  the share falls as the synapse count grows (inferred), so the four-node
  estimate of section 6 holds within that margin; not timed on davinci.
  [2026-12-22] GiuliaGate has 15 free axes again (I_bias left, Block 29): 16
  dimensions with conn_prob, O_N log in [0.001, 0.1]; the giulia settings pass
  `--astro_set FM --astro_exo_flux off`. `range_check.py` prints a NOTE when
  `--rc-like` points to a Full-mode campaign without the astrocyte-model
  record (a campaign of before Block 29: AM with the flux), because the design
  would then run today's model, not that campaign's. The range check of the
  new model has not been run.

### Block 7: the seed guard across ~/ANN

- Module: `hpc/Phenomenological_finalv1/seed_alloc.py` (standard library
  only), byte-identical copies in `MEAMA/` and `LindaColloDUP/`; callers: the
  seed blocks of `launch_campaign.sh` (rho1300 family), `MEAMA/launch_MEAMA.sh`
  and `LindaColloDUP/launch_LCDUP.sh`.
- Invariant (author, 2026-08, extended 2026-10-30): a launch's seed span
  [base, base + span) contains no `_resolved_seed_master` recorded by any
  campaign and overlaps no span reserved by any launch, in its own folder and
  in every launch folder under SEED_SCAN_TREE (default
  `/davinci-1/home/ldellamea/ANN`).
- `scan_tree(tree, max_depth=6)`: `os.walk` of `tree`, symbolic links to
  folders not followed. In every folder at most `max_depth` levels below
  `tree` (`tree` is level 0): the child `campaign_*` folders are read as one
  launch folder (`used_seeds_from_job_args`: `campaign_*/sweep_*/job_args.json`,
  truncated files counted and skipped) and not entered; `artifacts/seed_ledger.tsv`,
  if present, is read as a ledger. Not entered: hidden folders, names starting
  `campaign_`, `scratch`, `mea_out`, `topo_`, and `__pycache__`, `artifacts`.
  Returns the seeds, the spans and counts (campaign folders, readable and
  unreadable job_args.json, ledgers, unreadable ledgers and folders). A tree
  that is not a directory raises ValueError.
- `allocate(..., scan_trees, scan_depth)`: the own folder's seeds and ledger
  (unchanged) plus every scan; spans read twice (the own ledger lies inside
  the tree) are de-duplicated; a random base is redrawn until the span is
  free (256 attempts, else RuntimeError, exit 3). Only the own `--ledger` is
  written.
- CLI: `--scan-tree DIR` (repeatable), `--scan-depth N` (default 6); a
  missing tree exits 2 with no base on stdout; `--report` prints each scan
  (campaign folders, job_args.json, seeds, ledgers with their span counts)
  and the totals. Without `--scan-tree` the behaviour is unchanged.
- Launchers: `SEED_SCAN_TREE` (default the ANN folder) passed as
  `--scan-tree`; refuse (exit 5) an allocator without `--scan-tree`, a
  missing tree and a failed allocation, with nothing submitted; the header
  prints `Seed guard : this folder and every launch folder under ...`;
  `launch_LCDUP.sh` also writes it, and the sha256 of `seed_alloc.py`, into
  the PROVENANCE file. A dry run still reserves its span (note
  `DRYRUN-not-submitted`). `launch_campaign.sh` and `launch_MEAMA.sh` keep
  their existing fallback when no allocator is found (raw OS entropy with a
  warning); the LindaColloDUP launcher refuses.
- Not covered by the scan, by design: the range check's runs (fixed seeds,
  outside any `campaign_*` folder, never training data); launchers outside
  the three above (`Burst Tests/`, `Multiple Sweeps/` with its hard-coded
  bases, the MEAMA benchmark's fixed seed).
- Test oracles: `smoke_test_seed_allocation.py` T7 (10 checks): the scan
  reads the campaigns and ledgers of launch folders at depths 1 and 2 and
  skips hidden, `scratch*`, `topo_*`, inside-campaign and too-deep folders;
  `--scan-depth 7` reaches depth 7; a missing tree is refused; from one
  folder, 40 allocations in a small seed space overlap a neighbouring
  folder's span without the scan (16 of 40 in the run of 2026-10-30) and
  never with it; only the own ledger is written; `--report` lists the scan.
  Groups T1-T6 unchanged (47 checks in all).
- Confirmed: yes 2026-10-30 for the scope (all of ANN) and the refusal of a
  missing tree; inferred for the depth 6, the skipped folder names and the
  default path.
- Status: smoke-tested 2026-10-30 in the sandbox; the three launchers run
  against a mock ANN tree (an old MEAMA-like campaign and ledger beside the
  clone): each allocated clear of it and refused (exit 5, no qsub call) an
  old allocator; `launch_LCDUP.sh` also refused a missing tree and a tree
  whose ledgers reserve the whole seed space. A git pull replaces an ignored
  copy of MEAMA's allocator left by an earlier step 0 (git 2.43). Skipped:
  davinci (the real ANN tree, its size and its git 2.31).

### Block 8: the 37-D pipeline with the astrocyte contact gate (the default)

- Module: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`,
  `HPC_single_run.py`, `ASD_fun_BD_cpp.py`, `synapse_pdist.csv`: the
  pipeline the cluster's `Phenomenological/MEAMA/` runs, the repository
  default since 2026-10-31 (decision in section 4). Callers: every launcher
  that uses the root folder or a copy of it (`launch_campaign.sh` /
  `submit_sweep_mixed.sh`, `MEAMA/`, `LindaColloDUP/`, Block 6).
- Provenance (the author's zip of `MEAMA/`, 2026-10-31): `HPC_main_sweep.py`
  (sha256 d609504e...) and `HPC_single_run.py` (f71851d5...) byte-identical
  to the cluster's; `ASD_fun_BD_cpp.py` = the cluster's file (01e4f998...,
  unclamped) plus Block 1's hold, so it differs from the cluster's only by
  section 2's `(unless refractory)` and its four comment lines;
  `smoke_test_param_recording.py` (ebcdb93b...) byte-identical;
  `smoke_test_stoa_gate.py` was already identical. `synapse_pdist.csv` is
  `MEAMA/synapse_pdist.csv` (the root folder had none; `hpc/synapse_pdist.csv`
  holds the same numbers with CRLF line ends). `aggregate_sweep.py` is
  unchanged: the cluster's copy was not in the zip (section 8). The
  pipeline files keep their non-ASCII comment characters (valid UTF-8, as on
  the cluster), so their sha256 still matches the cluster's.
- Registry (37-D). `PARAM_NAMES` gains `O_N` at index 36 (unit `1/(uM*s)`,
  nominal 0.3, in `ASTRO_PARAMS`); `PARAM_BOUNDS` row 36 is (0.03, 3.0),
  log-uniform [corrected 2026-10-31: (0.0001, 1.0), log-uniform, theta in
  [ln 1e-4, 0]; decided for MEAMA and so the default of every setup,
  section 4; commit 823a9ac]; the `I_bias` box is (0.3, 1.0) [was (0.3, 1.5)];
  `assert PARAM_BOUNDS.shape == (37, 2)`. `HPC_main_sweep.py` repairs a stale
  36-D registry from `HPC_single_run.py` at import (appends `O_N`, nominal
  0.3). The model declares `O_N : 1/mole/second` per astrocyte, default
  `Params_astroGT['O_N']`, and run_args sets it to `params[36] / umole /
  second`. [corrected 2026-11-04] 38-D: `g_sic` at index 37 (unit nS,
  nominal 40.6, box (4.0, 400.0) log-uniform, in `ASTRO_PARAMS`; Block 12);
  `assert PARAM_BOUNDS.shape == (38, 2)`; the stale-registry repair also
  appends `g_sic`. [corrected 2026-12-22] `O_N`: box (0.001, 0.1)
  log-uniform, nominal 0.003; `I_bias` in no sweep group (Block 29).
- Sweep groups: `tripartite` = the free neuron, synapse and astrocyte axes
  minus `I_Theta` and `omega_I` (held at their nominals 0.3 uM and 0.05 uM):
  32 axes. `neuron_synapse` 23 (unchanged), `all` 34. [2026-11-04: 33 and 35
  with `g_sic`; 2026-12-22: 32 and 34 again without `I_bias`, Block 29.]
- Astrocyte contact gate (a topology-level axis). CLI of the sweep:
  `--stoa_gate_lo`, `--stoa_gate_hi` (default 1.0 each: off) and
  `--seed_stoa_gate` (default 71); of the single run: `--stoa_gate_p`,
  `--seed_stoa_gate`.
  - Per topology k: under mode Full with lo < hi, p_k ~ U[lo, hi] drawn from
    the task's master RNG (only then, so gate-off and Neuronal campaigns keep
    a byte-identical seed stream); with lo == hi, p_k = lo; under Neuronal
    the gate is not drawn, is declared inert and is held at 1.0. The prior
    must satisfy 0 <= lo <= hi <= 1 (else ValueError).
  - The gate draws come from a dedicated generator,
    `default_rng((topo_seed_base + seed_stoa_gate) mod (2^31 - 1))`, never
    from the position or wiring streams.
  - `build_topology(..., stoa_gate_p, seed_stoa_gate)`: every viable
    (synapse, astrocyte) pair of the topology rule is kept independently with
    probability p_k; both directions (spillover synapse -> astrocyte and
    gliotransmission astrocyte -> synapse) are built from the same kept list;
    p_k >= 1 draws nothing (output bit-identical to pre-gate builds); p_k
    outside [0, 1] raises ValueError. `StoA_viable_i/j` keep the pre-gate list.
  - Records: `stoa_gate_p` in each simulation's npz, sidecar and failure
    record; `seed_stoa_gate` and `n_stoa_viable` in `topology_meta.json`; the
    keys are absent under Neuronal. `manifest_version` 5.
- Unchanged by this block: the inverse-transform (BINV) `Binomial_fun` of
  the asynchronous release (python, cython and cpp implementations), Block
  1's hold, the CAdEx equations, the seed chain.
- Callers on `main`: `launch_campaign.sh` and `submit_sweep_mixed.sh` pass
  the gate flags since 0d8a1c9; with the 36-D root the worker rejected them
  as unrecognized arguments, now the two agree.
- `MEAMA/` launch code follows the cluster's copies: `submit_MEAMA.sh`,
  `bench_sizing.sh`, `env_check.py`, `make_brian_final.sh` byte-identical to
  them (the environment fixes of 2026-08-31: `set +u` around the conda
  calls, the interpreter from `CONDA_PREFIX`, the brian2/python profiles);
  `launch_MEAMA.sh` keeps Block 7's guard and takes the cluster's queues
  (intel:48:2, cpu:48:2; cfd commented out) and default walltime 300:00:00.
- Test oracles: `smoke_test_stoa_gate.py` (36 checks) and
  `smoke_test_param_recording.py` (119 checks, 11 astrocyte axes) on the root;
  Block 6's smoke test (R1 the 24-dimension fraction, R3 the 41 values of a
  `--rc-like` rebuild, R6 the tiny end-to-end run); Block 5's report on the
  repository (both CAdEx copies CLAMPED); an end-to-end Full `tripartite`
  sweep with the gate.
- Confirmed: yes 2026-10-31 that this version, with the contact gate and 37
  parameters, is the default (author); inferred for the content of this
  entry, read from the cluster's code, to be confirmed with the model's
  equations (section 8).
- Status: smoke-tested 2026-10-31 in the sandbox. `smoke_test_stoa_gate.py`
  36 passed (it failed on the 36-D root); `smoke_test_param_recording.py` 119
  passed; Block 6's smoke test 65 passed; Block 5 report: 2 CLAMPED, 1 SKIP;
  audit smoke tests 18 and 41 passed; seed allocation 47; burst metrics
  passed. End to end (`HPC_main_sweep.py`, Full, `tripartite`, 20 + 20
  cells, 2 topologies, 0.5 s, seed 4242): 32 free axes including `O_N`;
  gate p = 0.737 and 0.648 kept 184 of 254 and 59 of 92 viable links; 2 runs
  ok per topology; `manifest_version` 5; theta of length 37; `stoa_gate_p`
  in the npz and the sidecar. `APPLY_LCDUP.txt` steps 2-7 and Block 6's
  corners and interior ran on a LindaColloDUP folder built from the cluster
  files (Block 4). `smoke_test_cadex.py` fails stage 1 as before (section 8).
  `MEAMA/launch_MEAMA.sh` dry run on a mock folder: the guard's scan, intel
  and cpu at 48 cores, walltime 300:00:00. Skipped: davinci. [2026-10-31]
  After the O_N box change: `smoke_test_stoa_gate.py` 36 (it checks the new
  row), `smoke_test_param_recording.py` 119, Block 6's smoke test 87 passed.

### Block 9: GiuliaGate launch package (Giulia's new campaign)

- Purpose (decided 2026-10-31, section 4): launch Giulia's new campaign on
  davinci from `hpc/Phenomenological_finalv1/GiuliaGate/` in the clone:
  MODE Full on the root pipeline (Block 8, with Block 1's hold), neurons at
  the default cell, the astrocyte contact gate drawn per network, 15 free
  axes [corrected 2026-11-04: 16, g_sic added, free in [4, 400] nS log,
  the registry box (Block 12); the TSV has 40 rows (38 registry axes plus
  the two topology rows); `--check-applied` prints `BOXES OK: 16 free axes
  ...`; `smoke_test_gg.py` expects N_DIMS 38 and 16 free axes].
- Modules: `prior_config.tsv` (the prior), `apply_prior_patch.py` (its only
  reader; standard library), `apply_freeze_patch.py` (Block 4's, a byte
  copy), `launch_GG.sh` (login node), `submit_GG.sh` (PBS worker),
  `seed_alloc.py` (Block 7's, a byte copy), `smoke_test_gg.py`,
  `APPLY_GG.txt`, `.gitignore` (the pipeline copies, `campaign_*/`,
  `artifacts/`, the patchers' backups). The pipeline files are copied in
  from the root folder (`APPLY_GG.txt` step 0) and patched in place.
- `prior_config.tsv`: ASCII, LF, tab-separated; `#` lines are comments; the
  header `axis group unit status low high value scale registry giulia_copy
  meaning`; one row per registry axis (37) plus `conn_prob` and
  `stoa_gate_p` (group `topology`). status `free` (low < high, natural
  units; value `-`) or `fixed` (a number in value; low, high `-`). scale is
  derived, not read: `log` iff low > 0 and high/low >= 10 (the rule of
  `HPC_main_sweep.py`), else `lin`. `apply_prior_patch.py` refuses (exit 1,
  nothing written) a TSV that does not list exactly those axes once each, a
  status other than free or fixed, a free row without 0 < high - low, a
  fixed row without a number, DeltaT, VT, gL, I_Theta or omega_I (outside
  `tripartite`, so the freeze list cannot move them) not fixed at the
  registry value, a topology box outside 0 <= low <= high <= 1, and a file
  with CR bytes.
- `apply_prior_patch.py` modes: none: every free axis whose `PARAM_BOUNDS`
  row differs from the TSV gets the TSV box, the row marked
  `[GiuliaGate box 2026-10-31] registry (lo, hi)`; timestamped backup,
  temporary file, re-read, compile, restore on failure; a second run prints
  `ALREADY APPLIED` and writes nothing; a file patched to other boxes is
  refused (copy it in again). `--check` (validate, print what would change);
  `--check-applied` (exit 0 iff every free row equals its TSV box; prints
  `BOXES OK: 15 free axes ...; changed from the registry: ...`);
  `--freeze-list` (every fixed axis of `tripartite`, `NAME=VALUE` as written
  in the TSV, comma-separated); `--topology NAME` (`LOW HIGH`);
  `--self-test` (12 checks). Options `--tsv`, `--file`, `--nominal`.
  [corrected 2026-11-02] The self-test writes no file: it compiles the
  patched fixture in memory (`compile`). Until then it compiled a temporary
  file in the system temp folder, so py_compile wrote its `.pyc` into that
  folder's `__pycache__`; on davinci's login node that directory belongs to
  another user, and the self-test crashed with PermissionError (G1).
- Decided values (section 4). Free (15): Sigma [2, 10] mV (lin); U_0_sr
  [0.1, 1]; Omega_f_sr [0.1, 4.5] 1/s; Omega_d [0.1, 4.5] 1/s; alpha_syn
  [0.1, 1]; g_ampa, g_nmda [0.05, 10] nS; x0 [0.05, 0.5]; O_G [0.1, 10]
  1/(uM s); Omega_G [0.001, 0.1] 1/s; I_bias [0.3, 1] uM (lin); F [0.1, 10]
  uM/s; U_A [0.1, 0.9] (lin); G_T [50, 1000] mM; O_N [0.03, 3] 1/(uM s); log
  unless marked lin; the registry boxes except Sigma (registry [3, 15]) and
  g_ampa, g_nmda (registry [0.01, 5]). [corrected 2026-10-31] O_N [0.0001, 1]
  1/(uM s), log (registry [0.03, 3]; section 4). [corrected 2026-10-31,
  later] The registry box is [0.0001, 1] too (Block 8), so O_N is drawn
  from the registry box and the prior patch changes three rows: Sigma,
  g_ampa, g_nmda. [corrected 2026-11-03] U_0_sr [0.01, 0.7], log, in the
  table and in the registry (section 4), so the patch still changes three
  rows. Fixed at the registry nominals:
  gbarA 0.9 nS, delta_gA 0.135 nS, tauA 200 ms, VA -48 mV, DeltaA 5 mV, VR
  -58.2 mV, I_inj 4 pA, Cm 17.25 pF, DeltaT 2 mV, VT -51 mV, gL 1.15 nS,
  EC50_ampa 8.6 mM, EC50_nmda 3 mM, U_0_ar 0.003, U_max 0.5 1/ms,
  Omega_f_ar 1.42857 1/s, O_beta 1 uM/s, O_3K 4.5 uM/s, Omega_5P 0.1 1/s,
  I_Theta 0.3 uM, omega_I 0.05 uM, C_Theta 0.5 uM. Topology: conn_prob
  [0.05, 0.4], stoa_gate_p [0.2, 1].
- Launcher (`launch_GG.sh`): reads the freeze list, the boxes changed from
  the registry and both topology boxes through `apply_prior_patch.py`
  (python3 on the login node); refuses (exit 2) a missing pipeline file,
  worker, patcher or TSV, a missing python3, a copy without `--freeze`, a
  copy failing `--check-applied`, a topology value that is not a number;
  (exit 3) SIZING_CONFIRMED != 1, REFRACTORY_CLAMP neither yes nor no;
  (exit 4) a model with other than one dV/dt line, REFRACTORY_CLAMP not
  matching it, a density <= 0, a topology box outside 0 <= LOW <= HIGH <= 1,
  a freeze list that is not `NAME[=NUMBER]` items, an existing
  `campaign_<tag>` folder (not in a dry run); (exit 5) no seed range from
  `seed_alloc.py` or an allocator without `--scan-tree`. Settings: MODE
  Full, SWEEP_GROUP tripartite, CONN_RULE flat, C_MAX 300 um, SIMTIME 180 s,
  DENSITY 1200 and DENSITY_ASTRO 1200 per mm^2 (Nn = Na = 108),
  N_TOPOLOGIES_WORKER 48 (an estimate), K_PARAMS 1, WALLTIME 24 h, TARGET
  10^6, HEADROOM_PCT 200, QUEUES intel:48:2 and cpu:48:2 [corrected
  2026-11-02: intel:48:5 and cpu:48:4, section 4], CAMPAIGN_TAG
  `cadex_hhgap_clamp_v1`, CONDA_ENV `brian_final`; ntasks per queue =
  ceil(TARGET w_q / sum w x HEADROOM / (N_TOPOLOGIES_WORKER x ncpus x k)),
  w_q = ncpus x concurrency (435 per queue with the defaults) [corrected
  2026-11-02: 483 intel tasks, `-J 0-482%5`, and 386 cpu tasks, `-J
  0-385%4`; the PROVENANCE file records the queues]. The seed
  guard as Block 7 (SEED_SCAN_TREE default the cluster's ANN). `qsub -v`
  carries REPO_DIR, NODETAG, SEED_BASE, CONDA_ENV, LAUNCH_ID, CAMPAIGN_TAG,
  N_TOPOLOGIES, N_PARAMS_PER_WORKER, C_MAX, SIMTIME, DENSITY, DENSITY_ASTRO,
  MODE, SWEEP_GROUP, FREEZE_ENC (`:` for `,`, `@` for `=`), CONN_RULE,
  CONN_PERIODIC, CONN_PROB_LO/HI, STOA_GATE_LO/HI. A launch writes
  `campaign_<tag>/PROVENANCE_<launch id>.txt` with the settings and the
  sha256 of the pipeline files, the TSV, the patcher, both scripts and the
  allocator. DRYRUN=1 prints the qsub lines and submits nothing.
- Worker (`submit_GG.sh`, `#PBS -N gg_campaign`, `-k eo`): refuses (exit 2)
  no NODETAG, no FREEZE_ENC, a REPO_DIR without `HPC_main_sweep.py` or
  `apply_prior_patch.py`, a copy without `--freeze`, a SEED_BASE that is not
  a non-negative integer, a failed `conda activate` or environment check,
  and a copy failing `--check-applied` (run with the environment's python,
  `$CONDA_PREFIX/bin/python`; with GG_NO_ENV=1 the ambient `python`, for the
  probe). Calls `HPC_main_sweep.py` with the injected settings, NN = NA =
  115 (overridden by the densities), displ_bias 20, topology_mode wallach,
  gj_dist 200, gj_max_dist 150, stoa_cutoff 70, stoa_sigma 200,
  seed_stoa_gate 71, seeds 50 / 39 / 35 / 60, dpi 150, `--seed_master
  SEED_BASE + PBS_ARRAY_INDEX`, then `--rebuild_manifest_only`.
- Test oracles (`smoke_test_gg.py`, G1-G8; 32 passed and 1 skipped without
  `--sim`, 35 with it [corrected 2026-11-02: 33 and 1 skipped, 36 with
  `--sim`; G1 adds the self-test with TMPDIR's `__pycache__` made unusable,
  which must still pass]): G1 the TSV (self-test, the 39 rows, 15 free axes,
  the scale rule); G2 the patches on a fresh copy (PATCHED with Sigma,
  g_ampa, g_nmda [and O_N since 2026-10-31]; ALREADY APPLIED; BOXES OK;
  compiles; 3 marked rows [4 since 2026-10-31]) [corrected 2026-10-31,
  later: Sigma, g_ampa, g_nmda and 3 marked rows again, O_N's box being the
  registry's]; G3
  the patched module (N_DIMS 37; tripartite minus the freeze list = the 15
  TSV axes; their boxes; LOG_PARAMS); G4 refusals (a TSV edited after
  patching; DeltaT off the registry); G5 the launcher's dry run (banner,
  two qsub lines with every injected value; refusals); G6 the worker with a
  stub python (`--check-applied` first; the arguments; refusals); G7 bytes;
  G8 the real worker on a tiny Full network (2 runs ok, the gate p in every
  sidecar, no neuron NaN warning; it prints the astrocyte NaN warnings).
  [corrected 2026-10-31] G8 also requires no astrocyte NaN warning (Block
  10); 35 passed with `--sim`.
- Confirmed: yes 2026-10-31 for the prior, the folder, MODE Full, 180 s,
  the densities and the gate (section 4); inferred for the sizing
  (N_TOPOLOGIES_WORKER 48 from MEAMA's measured 22.5 min per topology at
  ~3,300 synapses and 200 s, scaled to ~2,600 synapses and 180 s: ~16 min,
  so ~13 h per task; not measured), the tag, TARGET and HEADROOM (as
  MEAMA), the queues and the probe.
- Status: smoke-tested 2026-10-31 in the sandbox (35 passed with `--sim`).
  Skipped: davinci. Blocked for the campaign by section 8's astrocyte NaN:
  in G8 and in every Full run at nominal parameters the astrocytes go
  non-finite within about 30 ms. [corrected 2026-10-31] Unblocked by Block
  10 (G8: 0 astrocyte NaN warnings).
  [2026-11-04] g_sic free in [4, 400] nS (log; `prior_config.tsv` row 40;
  the registry box, so the prior patch leaves it alone): 16 free axes,
  "BOXES OK: 16 free axes"; G1 checks 40 rows and the g_sic box, G3 N_DIMS
  38, G8 the SIC and astro_ic keys in the sidecars. `submit_GG.sh` carries
  the roadmap marker lines (stage I9; inside a PBS job only) and
  `launch_GG.sh` passes each array's size as ROADMAP_N_TASKS; checked
  [SANDBOX] against a local bare origin with a stub python: an array of two
  tasks gives "running" after the first and "done" (n_done 2) after the
  second. Smoke-tested [SANDBOX]: 34 passed + 1 skipped, 38 passed with
  `--sim`.
  [2026-12-22] The astrocytes' new default (Block 29, D-039): I_bias fixed
  (`prior_config.tsv`: 0.8 uM, read by nothing), O_N free in [0.001, 0.1]
  1/(uM s), so 15 free axes, "BOXES OK: 15 free axes"; default tag
  `cadex_hhgap_clamp_fm_v1`; ASTRO_SET=FM and ASTRO_EXO_FLUX=off in the
  launcher's banner, the qsub line and the PROVENANCE file, and as options of
  the worker; exit 2 on a pipeline copy of before Block 29. The campaign
  `cadex_hhgap_clamp_v1` (stopped by the author before 2026-12-22, 17:08) ran
  the former model. Smoke-tested
  [SANDBOX]: 37 passed + 1 skipped, 42 passed with `--sim`.

### Block 10: the astrocyte's glutamate drive is the median over its links

- Modules: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` (`Synapse_to_astro`, `astro_median_function`).
- Purpose (decided by the author on 2026-10-31, section 4): the fix of the
  astrocyte NaN of section 8, option (a) with the median ("I would use the
  median instead"), the default standard of the model ("make the option a
  the default standard"). Module: `Synapse_to_astro` and
  `astro_median_function` in `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`
  (the root model, so every Full campaign copied from it: GiuliaGate,
  MEAMA's rerun, `launch_campaign.sh`). Not changed: the repository's
  `Giulia/ASD_fun_BD_cpp.py` copy, the Hodgkin-Huxley `hpc/ASD_fun_BD_cpp.py`
  and the top-level legacy `ASN_fun*.py`, which keep the sum (section 8).
- History: the sum (`Y_extra_post = Y_A_pre : mole (summed)`) until
  2026-10-31; the same day the mean (`Y_extra_post = Y_A_pre / N_incoming`,
  summed; commit 9b076b6, as in Stimberg et al. 2019, Computational
  Glioscience ch. 18, p. 498, `Y_S_post = Y_S_pre/N_incoming`, project
  knowledge), then the median (commit 4a7c5c8).
- Equation. L is the list of (synapse j, astrocyte k) links of the topology
  (`build_topology`'s `StoA_i`, `StoA_j`, after the contact gate). For each
  astrocyte k let J_k = {j : (j, k) in L} and N_k = |J_k|. For each time
  step n (t_n = n dt): if N_k = 0, Y_extra,k(t_n) = 0; if N_k >= 1,
  Y_extra,k(t_n) = median{Y_A,j(t_n) : j in J_k} with the numpy.median
  convention: with the values sorted, y_(1) <= ... <= y_(N_k), the median is
  y_((N_k + 1)/2) for N_k odd and (y_(N_k/2) + y_(N_k/2 + 1)) / 2 for N_k
  even. Y_A,j is the slow cleft glutamate of synapse j (mM in the model's
  concentration convention). Y_extra,k is set at the start of each step
  (`when='start'`, before the state update integrates Gamma_A) from the
  Y_A,j left by the previous step, and held over the step.
- Brian2: `Syn_Astro` carries the links only (`model=''`); `Y_extra : mole`
  is a plain variable of the astrocyte group, set by
  `Astro.run_regularly('Y_extra = astro_median_Y_A(i, t)', when='start',
  name='Astrocyte_Y_extra_median')`. `astro_median_Y_A` is a
  `brian2.Function` (arg_units [1, second], return unit mole, `stateless=False`)
  with two implementations: NumPy (`numpy.median` per astrocyte; the runtime
  device, used by the tests) and C++ (`_ASTRO_MEDIAN_CPP`, cpp_standalone):
  per-astrocyte index lists built once, at the first call, from the link
  arrays (`_synaptic_pre`, `_synaptic_post` of `Syn_Astro`; array names from
  `get_device().get_array_name(..., access_data=False)`), and every
  astrocyte's median recomputed once per time value with `std::nth_element`
  into a cache that the other calls of the step read. The cache assumes a
  single-threaded standalone build: the pipeline sets no `openmp_threads`
  (one process per simulation).
- Custom code: yes, marked `# Custom:` at the definition. Brian2 aggregates
  a synaptic variable onto its target only as a sum (the mean was a summed
  variable divided by N_incoming; a median cannot be written so), and
  `network_operation` runs Python, not available under cpp_standalone.
- Stability (own derivation): dGamma_A/dt is linear in Gamma_A with rate
  lambda_A = O_N (Y_bias + s Y_extra)^n + Omega_N (1 + zeta C/(C + K_KC));
  the group's explicit RK4 is stable for lambda_A dt < 2.785 (the stability
  interval of classical RK4 on the negative real axis; textbook, from
  memory). A median is at most the largest of its values, so
  Y_extra,k(t_n) <= max over j in J_k of Y_A,j(t_n) (as under the mean), and
  each release adds rho Y_T r_Sr <= rho Y_T = 30 mM to Y_A,j (r_Sr = u_sr
  x_S <= 1), so Y_extra stays near or below ~30-34 mM. Measured maximum at
  the high-drive corner of section 8 (3 s, sandbox): 29.8 mM with the median
  at O_N = 1 (finite: 0 non-finite astrocytes, an event in 108 of 108);
  29.9 mM with the mean at O_N = 1 and 3. With s = 0.75, n = 1, Y_bias = 0
  and dt = 0.05 ms that gives stability for O_N below about 2.2 per (uM s);
  the registry box O_N <= 1 (Block 8) has the bound at 74 mM. A box reaching
  O_N = 3 is not safe (section 8: NaN at 7 ms at that corner under the mean).
- The contact gate: p sets N_k and which synapses are linked (and, through
  the same list, which receive gliotransmitter); for synapses of similar
  activity it does not move Y_extra,k. Measured under the mean (sandbox,
  108 + 108 cells on 300 um, conn_prob 0.225, O_N 0.01, 5 s, seed 7,
  astrocytes with at least one link, t > 1 s): mean Gamma_A 0.774, 0.774,
  0.775 at p = 0.2, 0.6, 1.0; linked astrocytes 83, 93, 94 of 108; median
  Y_extra 1.70 mM. Not repeated under the median (it differs from the mean
  by 2-3 % here, next point).
- Median against mean (same setting, gate 0.6): median Y_extra over the
  linked astrocytes, t > 1 s, 1.67 mM against 1.71 mM at the nominal O_N
  0.3, mean Gamma_A 0.988 against 0.989; at O_N 0.01, 1.66 against 1.70 mM
  and 0.768 against 0.774; an event from 108 of 108 astrocytes in all four
  runs.
- Receptor operating point (mean drive, same setting, gate 0.6): mean
  Gamma_A of the linked astrocytes 0.035, 0.262, 0.774, 0.910, 0.989, 0.997
  at O_N = 0.0001, 0.001, 0.01, 0.03, 0.3, 1 per (uM s); the steady state
  Gamma_A* = a/(a + b), a = O_N s Y_extra, b = Omega_N (1 + zeta C/(C +
  K_KC)), for Y_extra and C held fixed, gives the same numbers (algebra).
  The median moves the two points measured with it (O_N 0.01, 0.3) by at
  most 0.006.
- Cost: one median per astrocyte per step. Sandbox, 108 + 108 cells,
  conn_prob 0.4 (4,706 links), gate 1, 4 s, two runs each: 20.3 and 21.6 s
  with the median against 19.3 and 18.4 s with the mean, +5 % to +17 % wall
  time. Not measured on davinci.
- Test oracles (`smoke_test_astro_drive.py`; 10 checks, about 35 s; 4 passed
  and 2 skipped with `--no-sim`): A1 the model code (links without a model,
  the median `run_regularly`, no `Y_extra_post =` line left, sum or mean);
  A2 the NumPy implementation through the library's own `Synapse_to_astro`
  on a stand-in network (runtime device, numpy target): 15 synapses with
  known Y_A, links given as explicit (i, j) pairs; after two steps the six
  astrocytes hold the medians 2, 10, 0, 5, 5, 2.5 mM (odd counts; a skewed
  set, 4, 10, 20, whose mean would be 11.3; no link; one link; four equal
  links; an even count with an outlier, 1, 2, 3, 100, whose mean would be
  26.5) to relative error < 1e-12, and the returned (astrocyte, synapse)
  pairs; A3 the same stand-in under cpp_standalone, the C++ implementation:
  the same values and pairs; A4 end to end, `HPC_single_run.py`, Full,
  nominal, 48 + 48 cells on 200 um, conn_prob 0.225, gate 0.6, 3 s, seed 7:
  exit 0, no NaN warning, events from at least half of the astrocytes (48 of
  48). Planted faults (2026-10-31, scratch copies): the even-count rule
  returning the upper middle value (astrocyte 5: 3 instead of 2.5 mM) and
  each link reading the next link's synapse (astrocyte 0: 3 instead of
  2 mM) are both caught, by A3 alone (9 passed, 1 failed each). With the
  summed drive the A4 run gives 4 NaN warnings and one astrocyte event.
  Regression on the root: Block 8's `smoke_test_stoa_gate.py` 36 and
  `smoke_test_param_recording.py` 119 passed; Block 6's smoke test 87; Block
  9's 35 with `--sim`.
- Confirmed: yes 2026-10-31 (author: "use the option a"; "I would use the
  median instead"; "make the option a the default standard").
- Status: smoke-tested 2026-10-31 in the sandbox (10 passed). Skipped:
  davinci. [2026-11-04] A4's event count assumed the quiescent start: from
  Block 13's driven start the astrocytes begin above C_osc and refractory
  (0 events of 48 at the nominal point). A4 now checks the driven start's
  record, and A4b runs the same network from the quiescent start
  (build_and_run(..., astro_ic='quiescent')), where the event check keeps
  its sensitivity to the summed drive: 13 passed [SANDBOX] (A4b: 48 of 48
  astrocytes with an event, no NaN warning).

### Block 11: random seeds, per network for the draws made before the run, per run for the dynamics

- Modules: `hpc/Phenomenological_finalv1/HPC_single_run.py`, `hpc/Phenomenological_finalv1/HPC_main_sweep.py`.
- Purpose (decided by the author on 2026-11-04, section 4). The defect
  (section 8, 2026-11-03): the worker compiled the binary once and called
  `device.seed(seed_run)` before each `device.run(run_args=...)`. Brian2
  cpp_standalone only writes `device.seed()` into `main()` at build time
  (`brian2/devices/cpp_standalone/device.py`, `seed()` appends to
  `main_queue`; 2.10.1 and 2.11.0), so no run seed was ever applied: every run
  started from the build seed `seed_device` (50). The draws made before the run
  were the same in every network of a campaign: the build seed and the IC seeds
  the worker passed (`cli['seed_neuron']`, `cli['seed_astro']`) were campaign
  constants. `HPC_single_run.py` had the same defect for `--seed_run`. Modules:
  `HPC_single_run.py` (the helpers below and the single run) and
  `HPC_main_sweep.py` (parent and worker) in `hpc/Phenomenological_finalv1/`;
  campaign folders get them with their step 0 copy. Confirmed: yes
  (2026-11-04).
- Semantics, for each simulation s on network (topology) T:
  - network level: every draw made before the run. In the binary, for each
    neuron i, V_i(0) = El + U_i V0_span and bias_unit_i = U'_i - 0.5 (U, U'
    ~ Uniform[0, 1), `ASD_fun_BD_cpp.Neuronal_Network` and the worker); in
    numpy, the astrocytes' +-5 % jitter of I, C, h (`Astrocyte_Group`,
    `ics='steady'`) and the x_A jitter (`Gliotransmission`, `ics='jitter'`).
    These come from seeds derived from (seed_device, network_key_T):
    identical in every run on T, different between networks. network_key_T
    is the topology's `topo_seed_base` in the sweep, 0 in a single run.
  - run level: every draw made during the run, the membrane noise (`randn()`
    in `noise`) and the asynchronous-release draws of `Binomial_fun`, from
    seed_run(s), applied inside the binary just before the network runs.
  - So the output of s is a deterministic function of (the topology arrays of
    T, the network seeds of T, the parameter vector theta(s), seed_run(s)),
    whatever other runs share the binary and in whatever order they run.
- Derivation: `derive_network_seeds(seed_device, network_key)` returns
  {seed_build, seed_ic_neuron, seed_ic_synapse, seed_ic_astro}; each is
  1 + w mod (2^31 - 2), w the first uint32 word of numpy
  `SeedSequence([seed_device, network_key, tag]).generate_state(1)`, with tags
  1, 2, 3, 4. seed_build seeds Brian2 (`device.seed`, the network-level draws
  in the binary); seed_ic_neuron and seed_ic_synapse go to
  `Neuronal_Network` (whose position and bouton draws the worker overrides
  with the topology's arrays); seed_ic_astro to `Astrocyte_Group` and
  `Gliotransmission` (which uses seed_ic_astro + 1). These streams share no
  state with `build_topology`'s generators, seeded with the raw
  seed_neuron_T / seed_synapse_T / seed_astro_T integers (passing
  seed_astro_T itself would have reused the astrocyte-position stream for the
  IC jitter).
- Run seed in the binary: `install_run_seed(device, NeuronGroup)`, called
  after the last initial-value statement and before `net.run`. It adds the
  group `Run_seed_holder` (1 element; `run_seed : integer (constant)` and
  `run_seed_applied : integer`, both -1 at build), calls
  `device.apply_run_args()` (so that `set_from_command_line` follows every
  initial value), then inserts C++ into `main()`: read run_seed; if it is
  below 0, print an error and return 97 from `main()` (no results); else
  seed every generator k with run_seed + k (Brian2's own convention) and
  write run_seed into run_seed_applied. Each run passes
  `run_args[Run_seed_holder.run_seed] = seed_run`; after it,
  `check_run_seed(net, seed_run)` reads run_seed_applied and raises
  `SeedNotAppliedError` unless it equals seed_run.
- Validity: `validate_run_seed`: an integer with 0 <= seed_run < 2^31 - 1
  (int32), else ValueError, for every seed of a pack before anything is
  built. A pack without `topo_seed_base` raises KeyError. A Brian2 device
  without `apply_run_args`, `insert_code` or `get_array_name` raises
  RuntimeError before the build. The parent draws seed_run from
  `master_rng.integers(0, 2^31 - 1)` as before and draws nothing new from
  master_rng (smoke_test_param_recording T1).
- Failure policy: `SeedNotAppliedError` discards the run (no npz, a line in
  `_failures.jsonl`) and ends the worker's chunk with a record
  `seed_failure: True`; the parent then prints a FATAL line after the
  topology's report and the manifest rebuild, and exits with code 3.
- Records: npz and json of every run: `seed_run` (the applied, verified
  seed), `seed_verified` True, `noise_mode` 'fresh', `topo_seed_base`,
  `seed_build`, `seed_ic_neuron`, `seed_ic_synapse`, `seed_ic_astro`,
  `rng_scheme` 'v2-2026-11-04'. `topology_meta.json`: the four network seeds
  and `rng_scheme`. The worker prints one line per topology: its build seed,
  topo_seed_base and the number of run seeds. The single run's npz:
  `seed_run` (applied; -1 without `--seed_run`), `seed_build`,
  `seed_ic_astro`, `seed_device`, `rng_scheme`.
- Single run: network seeds from `derive_network_seeds(--seed_device, 0)`;
  `--seed_run`, when given, applied and checked as above; without it no
  reseed (the run continues the network-level stream).
- Not changed: copies with the same defect that no launcher uses --
  `hpc/Phenomenological_finalv1/Giulia/` (superseded, section 4),
  `hpc/Phenomenological_finalv1/Burst Tests/`, `hpc/Multiple Sweeps/`
  (Hodgkin-Huxley) and `hpc/Single Test Run/`. A campaign already running
  keeps its folder's copies: never repeat step 0 into a running campaign's
  folder. Campaigns run before Block 11 cannot be reproduced by it.
- Custom code: yes, the inserted C++ (marked at `_RESEED_CPP`): Brian2 has
  no runtime seed for a compiled standalone binary.
- Tests: `smoke_test_seeding.py` (S0-S12, docstring).
- Status: implemented 2026-11-04. Checked [SANDBOX] the same day:
  `smoke_test_seeding.py` 20/20 under Brian2 2.11.0 and 20/20 under 2.10.1;
  the earlier suites unchanged (param_recording 119, stoa_gate 36,
  astro_drive 10, seed_allocation 47, range_check 76 + 2 skipped and 87 with
  the simulations, GiuliaGate 33 + 1 skipped and 36 with --sim, LindaColloDUP
  41 on a freshly patched copy); the GiuliaGate step-7 and LindaColloDUP
  step-6 probes on freshly patched copies print two "[worker 00k] topo_00000:
  build seed B ...; 1 run seeds, each applied in the binary and read back"
  lines with the same B, "2 ok", and write seed_run, seed_verified True,
  seed_build and rng_scheme into each npz.

### Block 12: the slow inward current (SIC), astrocyte to neuron through extrasynaptic NMDA receptors

- Modules: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `hpc/Phenomenological_finalv1/HPC_single_run.py`, `hpc/Phenomenological_finalv1/HPC_main_sweep.py`.
- Purpose (decided by the author on 2026-11-03 and 2026-11-04, section 4).
  Each astrocyte's gliotransmitter also acts on neurons postsynaptically,
  through extrasynaptic NMDA receptors with the Mg block; the presynaptic
  route (Gamma_S in U_0) is unchanged. Modules, in
  `hpc/Phenomenological_finalv1/`: `ASD_fun_BD_cpp.py` (`SIC_SCHEME`,
  `get_SICparam`, `sic_pairs`, `Astro_to_Neuron_SIC`, the SIC lines of
  `Neuronal_Network`), `HPC_single_run.py` (`build_topology`,
  `build_and_run`, `sic_record_keys`, the records) and `HPC_main_sweep.py`
  (the worker, the records, `topology_meta.json`). Campaign folders get
  them with their step 0 copy. Confirmed: yes (2026-11-04) for the
  equation, the constants, the switch and the reach rule as the author
  specified it; the items marked (proposed) are inferred.
- Equations. G_A,a(t) is the gliotransmitter of astrocyte a
  (`Gliot_release.G_A`, the variable the presynaptic route reads; De Pitta &
  Brunel 2016 eq. A.9: at each release of a, G_A,a += rho_e G_T U_A x_A,a;
  between releases dG_A,a/dt = -Omega_e G_A,a). For each SIC pair (a, i) in
  P and all t >= 0:

      dx_ai/dt = k_on H(G_A,a(t)) (1 - x_ai(t)) - x_ai(t) / tau_d
      dr_ai/dt = (x_ai(t) - r_ai(t)) / tau_r
      H(G) = (G / EC50_sic)^n_sic / (1 + (G / EC50_sic)^n_sic)
      x_ai(0) = r_ai(0) = 0

  For each neuron i, with P_i = {a : (a, i) in P}:

      r_SIC,i(t) = sum over a in P_i of r_ai(t)      (`r_sic_tot`; 0 if P_i is empty)
      I_SIC,i(t) = g_sic r_SIC,i(t) (V_i(t) - E_NMDA) / (1 + exp(-0.062 V_i(t)/mV) / 3.57)
      I_syn,i(t) = I_AMPA,i(t) + I_NMDA,i(t) + I_SIC,i(t)

  x_ai is the fraction of pair (a, i)'s receptors with gliotransmitter
  bound and r_ai their open fraction. The binding rate follows G_A,a(t) at
  every step (the synapses' NMDA scheme reads its Hill input once per
  release), so the SIC's rise and size depend on G_A's peak and on how long
  it lasts (Omega_e). Each pair is its own receptor population: the SICs of
  several partner astrocytes add.
- Constants, fixed, not registry axes (`get_SICparam`): k_on_sic
  3.596 /ms, tau_d_sic 651.9 ms, tau_r_sic 2 ms, EC50_sic 3 mM, n_sic 1.9,
  g_sic 40.6 nS; E_NMDA is the neurons' E_nmda (0 mV). [corrected
  2026-11-04, the author's decision of section 4] g_sic is a registry axis:
  index 37 (`g_sic`, unit nS, nominal 40.6, box [4, 400] nS log-uniform,
  in `ASTRO_PARAMS`, so in the groups astro, tripartite and all), a
  per-neuron parameter `g_sic : siemens` of the neuron group (default the
  nominal; `get_SICparam()['g_sic']` keeps 40.6 nS as the library
  default) that run_args sets to `params[37] nS` in Full mode with the SIC
  on. Under Neuronal mode no neuron has it: a swept g_sic is declared inert
  there, as the other astrocyte axes. The other five stay fixed constants. EC50_sic and n_sic
  equal the synaptic NMDA nominal values but are separate constants: the
  synapses' EC50_nmda (a registry axis) and n_nmda do not change the SIC.
  The De Pitta & Brunel parameters G_sic, tau_sic_r, tau_sic of
  `get_Synparam` stay unused.
- Calibration (the validation target). One release with G0 = rho_e G_T U_A
  x_A = 6.5e-4 x 200 mM x 0.6 x 1 = 78 uM, Omega_e = 5 /s, V clamped at
  -60 mV: 0-100 % rise 220.1 ms, single-exponential decay tau 706.0 ms
  (fitted from the peak down to 10 % of it), peak r 0.2233, peak current
  -43.31 pA. Target: Kovacs & Pal 2017, Front Cell Neurosci 11:16 (PPN,
  1 mM Mg, -60 mV; full text in project knowledge): 43.3 pA, rise
  220.1 ms, decay tau 706 ms. k_on and tau_d were fitted to the two times
  (residual 1.3e-9) and g_sic to the amplitude, with scipy, in the chat of
  2026-11-04 (scratchpad scripts `sic_kinetics_check.py`,
  `sic_continuous_variants.py`; not in the repository). Over the prior's
  G0 range (3-585 uM: G_T 50-1000 mM, U_A 0.1-0.9): rise 231 to 56 ms,
  peak r 5.3e-4 to 0.984 (peak current up to about 191 pA at -60 mV);
  with Omega_e 1 and 25 /s instead of 5 /s: rise 484 and 76 ms.
- Reach rule P (the author on 2026-11-04: per synapse if SICs arise in the
  perisynaptic space, "all the astrocytes whose voronoi region touches that
  neuron's one" if across the arbour). The literature read the same day
  places the SIC receptors on the arbour: extrasynaptic, pharmacologically
  distinct from the synaptic NMDA receptors, from perisomatic to distal
  dendritic sites, one astrocyte reaching several neurons and one neuron
  reached by several astrocytes (Pal 2024 review, Kovacs & Pal 2017, De
  Pitta & Brunel 2016, in project knowledge; Petralia et al. 2010,
  doi 10.1016/j.neuroscience.2010.01.022, PMC full text; Angulo et al. 2004, Ashhad &
  Narayanan 2016 and Pirttimaki et al. 2011 read from the PMC pages through
  a fetch tool; no study tests whether ensheathment of the neuron's own
  synapses is needed). So: (a, i) is in P iff astrocyte a and neuron i are
  joined by an edge of the Delaunay triangulation of the joint point set
  {neuron somata} union {astrocyte somata} (their cells in the joint
  Voronoi tessellation share a border) and |p_a - p_i| <= d_max, with
  d_max = `gj_max_dist` (default 150 um), the soft cap the wallach gap
  junctions use against the long edges at the boundary [corrected
  2026-11-04, the author: no cap, d_max = infinity; the long boundary edges
  stay]. `sic_pairs(N_pos, A_pos, max_dist)` computes P in `build_topology`
  with max_dist = numpy.inf, for both topology modes, in Full mode; P is
  empty in Neuronal mode. No random draw; the pairs are
  sorted by (astrocyte, neuron). A degenerate point set (collinear or
  coincident somata) raises ValueError. The contact gate stoa_gate_p does
  not thin P (it acts on synapse-astrocyte contacts) (confirmed by the
  author 2026-11-04). In the
  GiuliaGate geometry (108 + 108 cells, 300 um box, five random layouts,
  sandbox): 302-326 pairs, 2.8-3.0 partner astrocytes per neuron on
  average, 0-6 neurons with none, median contact distance 22 um; the cap
  removes 1-3 edges per layout [corrected 2026-11-04: no cap, so those
  edges, up to about 240 um long, are pairs too].
- Switch: `Neuronal_Network(..., sic=None)`. None: on in Full mode, off
  otherwise; True with a mode other than Full raises ValueError. Off: the
  neuron equations are those before Block 12 (the same parsed equations;
  the string differs only in indentation), so a run with the SIC off is
  spike-for-spike the run before Block 12 (smoke_test_sic.py). [corrected
  2026-12-22, D-036; final check F4: true with the asynchronous pathway off
  (U_0_ar = 0) in both runs. Since Block 26 a released quantum opens the
  receptors, so at the nominal U_0_ar the current model differs from the run
  before Block 12 by design. S11 passes `--U_0_ar 0` to both codes, and runs
  the current code in Neuronal mode once more for it: 46 checks, not 45.] The
  pipeline has no flag: Full mode always builds the SIC; `sic=False` exists
  for tests and ablations only. In Full mode both entry points build
  `Astro_to_Neuron_SIC(GT, N, [SIC_i, SIC_j])`, which raises ValueError if
  the neuron group has no `r_sic_tot` (built with the SIC off), if the two
  index arrays differ in length, or if an index is out of range.
- Implementation: `Astro_to_Neuron_SIC` builds the Synapses group
  `ecs_astro_to_neuron_sic` from `Gliot_release` to `Neuron` with
  clock-driven x_sic, r_sic (exponential_euler, dtype float64, namespace
  `get_SICparam()`, x_sic = r_sic = 0 at t = 0) and the summed
  `r_sic_tot_post`; with no pair it has no synapse and r_SIC = 0. It draws
  no random number, so the random streams are consumed as before until
  the dynamics differ. Brian2 updates the summed `r_sic_tot` before the
  synapses' state in each step, so I_SIC,i at step n uses the open
  fractions of step n - 1 (one step, 0.05 ms; the synapses' r_nmda_tot
  and r_ampa_tot behave the same way).
- `build_and_run(topo, args, params, sic=None, record=None)` in
  `HPC_single_run.py`: `sic=False` builds the SIC-off twin (the neurons
  without `r_sic_tot`, no SIC group) and `record` adds state monitors (V,
  I_sic and r_sic_tot of chosen neurons; I_sic and r_sic_tot of every
  neuron; C and G_A of every astrocyte), returned under `record`; both
  serve `sic_demo.py`. `main()` passes neither, and any other value of
  `sic` raises ValueError. The SIC group sits at the same place in the
  network's object list in the single run and in the sweep worker.
- Records (`sic_record_keys(mode, n_sic_pairs, sic_scheme)`): in Full mode
  the npz and json of every run carry `sic_scheme` ('sic-v1-2026-11-04',
  from the library the run imported) and `n_sic_pairs`;
  `topology_meta.json` carries `n_sic_pairs`; `topology.npz` carries
  `SIC_i` (astrocyte) and `SIC_j` (neuron). Under Neuronal these keys are
  absent (the convention of `stoa_gate_record_keys`); `topology.npz` then
  holds empty `SIC_i`, `SIC_j`. A Full-mode record without `sic_scheme`
  comes from a run before Block 12.
- Not changed: the copies no launcher uses (`Giulia/`, `Burst Tests/`)
  and the folders of running campaigns (never repeat step 0 into a running
  campaign's folder). Full-mode campaigns run before Block 12 have no SIC;
  a rerun from a fresh step 0 has it (MEAMA, GiuliaGate); LindaColloDUP
  runs Neuronal and is unaffected.
- Custom code: `sic_pairs` (scipy Delaunay, as `voronoi_astro_gj_pairs`;
  no library function returns the neuron-astrocyte edges of a joint
  triangulation with a cap).
- Tests: `smoke_test_sic.py` (docstring). Demonstration: `sic_demo.py`
  (SIC on/off twins, simulation only) and `sic_demo_plots.py` (figures);
  their results are in section 8.
- Status: implemented 2026-11-04. Checked [SANDBOX] the same day:
  `smoke_test_sic.py` 45/45 under Brian2 2.11.0 and under 2.10.1 (pairs
  against the Voronoi ridge oracle and a hand-solved layout; Brian2
  against scipy, first order in dt; the clamp at -60 mV gives -43.30 pA,
  rise 220.2 ms, decay 706.2 ms; C++ = numpy to 3.8e-14; with the SIC off,
  and with the SIC terms but r_SIC = 0, the Full-mode spikes of 6c50aed
  exactly; Neuronal mode unchanged); the earlier suites unchanged
  (param_recording 119, stoa_gate 36, astro_drive 10, seed_allocation 47,
  burst_metrics, seeding 20/20 under 2.11.0 and 2.10.1, range_check 76 + 2
  skipped and 87 with the simulations, GiuliaGate 33 + 1 skipped and 36
  with --sim, LindaColloDUP 41 on a freshly patched copy); the repository
  invariant of Block 1 (`clamp_cadex_copies.py`): all CAdEx copies
  clamped. [2026-11-04, later] g_sic a per-neuron parameter set from
  registry axis 37 and the pairs uncapped (section 4): `smoke_test_sic.py`
  45/45 under Brian2 2.11.0 and 2.10.1 (S3 g_sic per neuron, S7 no cap, S10
  the astro_ic key, S11 against 6c50aed with the quiescent start).

### Block 13: astrocyte initial conditions at the driven state

- Modules: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `hpc/Phenomenological_finalv1/HPC_single_run.py`, `hpc/Phenomenological_finalv1/HPC_main_sweep.py`.
- Purpose (decided by the author on 2026-11-04, section 4: "set the
  initial conditions in order to not trigger this artefact"). Every
  Full-mode run started each astrocyte from the isolated quiescent state
  (`_astrocyte_steady_state`: no exogenous IP3 drive, Gamma_A = 0; I 0.001,
  C 0.052 uM), so at t = 0 the exogenous drive toward I_bias and the
  glutamate drive switched on together and C overshot: one synchronous
  release per astrocyte at 0.9-2.4 s (section 8, Block 12's twins), an
  artefact of the initial state. A single astrocyte under a constant drive
  (the live equations, no gap junctions; sandbox, `single_astro.py`,
  2026-11-04): from the quiescent state C peaks at 0.64-0.87 uM within
  10 s (above C_Theta 0.5 uM) at the nominal point, O_N 1e-4 or 0.01,
  Y_extra 0-1.7 mM, I_bias 1.0 with F 10; from the driven state it stays at
  its fixed point (0.28-0.45 uM) or on its cycle (I_bias 0.3: 0.17-0.43 uM).
  Modules: `ASD_fun_BD_cpp.py`, `HPC_single_run.py` (`build_and_run`),
  `HPC_main_sweep.py` (the worker). Confirmed: yes (2026-11-04) for the aim;
  the construction below is inferred (proposed by Claude, not yet reviewed).
- Semantics. For each Full-mode run s and each astrocyte a, the state
  (Gamma_A, I, C, h) at t = 0 comes from the driven state of one astrocyte
  with the run's astrocyte parameters (O_beta, O_3K, Omega_5P, I_bias, F,
  I_Theta, omega_I, O_N of theta(s); every other constant from
  `get_Astroparam`), the exogenous drive included, no gap-junction flux,
  and a constant glutamate drive Y_a: Y_ref = 1.7 mM if astrocyte a has at
  least one synapse link after the contact gate, 0 otherwise. The driven
  state is found by integrating these equations for 600 s from the
  quiescent guess (0, 0.1 uM, 0.05 uM, 0.9) (scipy solve_ivp, LSODA, rtol
  1e-8, atol 1e-10). If C varies by at most 1e-4 uM over the last 100 s it
  is a fixed point, and every astrocyte of that kind (linked, unlinked)
  starts exactly there: no jitter. Otherwise it is a limit cycle: the last
  full cycle in that window, from one trough of C to the next (period P),
  sampled at n = 1000 equally spaced times, and astrocyte a starts at
  sample floor(u_a n), with u_a ~ U[0, 1) drawn once per network from
  SeedSequence((seed_ic_astro, 13)) (`astro_ic_phases`; not the stream of
  the jitter): the starting points are spread uniformly in time over one
  period, the stationary state of uncoupled oscillators (if fewer than two
  troughs lie in the window, every astrocyte of that kind takes the state at
  the minimum of C). Both the Astrocyte and the Gliot_release groups start
  refractory (not_refractory = False): a release (and an astrocyte event)
  needs an upward crossing of its threshold during the run, so an astrocyte
  that starts above C_Theta releases only after C has fallen below it and
  risen again. Gliot_release (G_A = 0, the x_A jitter) is unchanged.
- Why no jitter and why phases (sandbox, 2026-11-04; the GiuliaGate
  geometry, 108 + 108 cells, conn_prob 0.10, seed 7, 20 s, SIC on). The
  first draft gave I, C and h the +-5 % jitter of before: at gate 1, 9 of
  108 astrocytes still released in the first 2 s at the registry nominal
  point (7 linked ones with C(0) 2-5 % above the fixed point, which
  relaxed with an overshoot past C_Theta, and 2 unlinked ones), and 43 of
  108 at O_N 1e-4 with C_Theta 0.3 uM (the first at 0.04 s); without the
  jitter none did, at gate 1 and at gate 0.2. On a limit cycle a common
  start (the trough) would put every first peak at the same time: the
  driven state is a cycle at 28 of 150 random points of GiuliaGate's
  astrocyte box for a linked astrocyte and at 48 of 150 for an unlinked
  one (amplitude 0.05-0.33 uM; I_bias, F and O_N drawn from the box).
- Evidence for the final rule [SANDBOX] (same network, gate 1, 20 s; the
  driven start against the quiescent one, `build_and_run(...,
  astro_ic='quiescent')`):

  | regime | start | astrocytes releasing in 0-5 s | largest share of the 0-10 s releases in 1 s | releases in 2-20 s | neuron rate 0-2 s / 2-20 s (Hz) |
  |---|---|---|---|---|---|
  | registry nominal | driven | 0 of 108 | - | 0 | 4.38 / 2.66 |
  | registry nominal | quiescent | 108 of 108 | 1.00 | 0 | 67.2 / 10.6 |
  | O_N 1e-4 | driven | 0 | - | 0 | 4.38 / 2.66 |
  | O_N 1e-4 | quiescent | 108 | 0.90 | 28 | 33.4 / 14.7 |
  | O_N 1e-4, C_Theta 0.3 | driven | 0 | - | 0 | 4.38 / 2.66 |
  | O_N 1e-4, C_Theta 0.3 | quiescent | 108 | 1.00 | 108 | 64.4 / 21.2 |
  | I_bias 0.3, C_Theta 0.3 (a cycle) | driven | 55 | 0.20 | 166 (98 astrocytes) | 22.6 / 26.3 |
  | I_bias 0.3, C_Theta 0.3 (a cycle) | quiescent | 100 | 0.92 | 107 | 54.3 / 21.9 |

  Reading: no synchronous release at the start in any regime. Where the
  driven state is a fixed point below C_Theta the astrocytes do not release
  at all in 20 s, and then they do not act on the neurons (no G_A, no SIC,
  no presynaptic switch): the three driven runs give the same spikes. The
  quiescent start raised the neurons' rate in the window [2 s, 20 s] four-
  to eightfold, through the onset release (the presynaptic switch decays
  with 1/Omega_G = 120 s at the nominal point). On the cycle the releases
  are spread over the period and go on through the run. At O_N 1e-4 with
  C_Theta 0.3 the onset release of the quiescent start leaves the network
  releasing (108 releases in 2-20 s, 21 Hz) while the driven start leaves it
  quiet: two self-consistent behaviours (section 8).
- Y_ref: the median Y_extra of the linked astrocytes at the registry
  nominal point (1.67-1.71 mM, sandbox 2026-10-31,
  `claude/GiuliaGate_Campaign_Operations.md` section 6). The driven state is
  insensitive to it where Gamma_A saturates (Gamma_A 0.97-0.99 for Y 0.5-1.7
  mM at O_N 0.3, 0.53-0.79 at O_N 0.01) and Gamma_A is small below (0.012-
  0.039 at O_N 1e-4). Where the astrocyte's real drive differs from Y_ref
  at low O_N, the start relaxes toward the real state; this transient is
  not removed (the real drive is known only once the network runs).
- Where: `astro_driven_state(astro_params, Y_uM)` returns the driven
  state of one astrocyte (with `period` and `cycle` on a limit cycle);
  `astro_ic_phases(N_astro, seed)` the phases; `astro_driven_ics(
  params_by_name, linked, phases, Y_ref_uM)` the four arrays for every
  astrocyte. `astro_ic_jitter(N_astro, seed)` keeps the draws of
  `Astrocyte_Group(ics='steady')` (the quiescent start) unchanged. Both
  entry points compute the arrays for each run from that run's parameter
  vector and pass them through run_args (`Astrocyte.Gamma_A`, `.I`, `.C`,
  `.h`), which `main()` applies after every initial value and before the
  reseed (Block 11's order); the values set at build time (the quiescent
  state) are overwritten. In the worker the arrays are computed inside the
  run's try block, so a failure discards that run only. `build_and_run(...,
  astro_ic='quiescent')` keeps the old state, for the comparisons of the
  tests and the evidence only. Cost: 0.04-0.4 s per run (two driven states).
- Records: in Full mode the npz and json of every run carry `astro_ic`
  ('driven-v1-2026-11-04', `ASTRO_IC_SCHEME` of the library the run
  imported); absent under Neuronal. A Full-mode record without it started
  from the quiescent state. (The jittered first draft was never pushed: no
  record carries it.)
- Custom code: yes, the driven state (the fixed point or the sampled cycle
  of a 4-variable ODE; scipy has no such routine) and the phase draw.
- Tests: `smoke_test_astro_ic.py` (A1-A7, docstring): the driven state is a
  fixed point of the live equations (the library's own equations in Brian2,
  float64), a planted 1 % error is caught, the cycle's samples lie on the
  live model's cycle (phase 0.5 = phase 0 shifted by half a period), the
  artefact from the quiescent start and none from the driven one, the
  refractory start, the jitter of the quiescent start unchanged, the phase
  mapping, and the compiled pipeline (the recorded C at t = 0 equals the
  driven state; 0 of 27 astrocytes release in the first 5 s, 27 of 27 from
  the quiescent start).
- Status: implemented 2026-11-04. Checked [SANDBOX] the same day:
  `smoke_test_astro_ic.py` 32/32 (27 + A7); the evidence above. Confirmed:
  the aim (the author, 2026-11-04); the construction (driven state, Y_ref,
  no jitter, phases on a cycle, refractory start) is inferred, proposed by
  Claude and not yet reviewed by the author.
- [2026-12-22] The driven state follows the run's astrocyte model (Block 29):
  by default FM without the exogenous flux, so I_bias, F, I_Theta and omega_I
  no longer enter it. The construction and its label are unchanged. At 1.7 mM
  and the nominal O_N 0.003 it is now a cycle that crosses C_Theta (pulses),
  and an astrocyte without a link starts at rest. The integration can fail to
  return only with the flux on (Block 29, evidence). The numbers above and
  `smoke_test_astro_ic.py` are for the former model (AM, the flux, O_N 0.3).

### Block 14: campaign_inspect, the behaviour of a finished campaign (activity classes)

- Modules: `hpc/Phenomenological_finalv1/campaign_inspect.py` (configuration,
  loading, analysis, report text; CLI), `hpc/Phenomenological_finalv1/campaign_inspect_plots.py`
  (figures only), `hpc/Phenomenological_finalv1/submit_campaign_inspect.sh`
  (the PBS job: refresh the index, then inspect),
  `hpc/Phenomenological_finalv1/smoke_test_campaign_inspect.py`.
- Purpose (decided by the author on 2026-11-19, D-004): a brief look at what
  the simulated cultures of a finished or stopped campaign do, from the
  per-run sidecars only (no spike train is opened): the distribution of the
  mean rate and the shares of four activity classes. First use: lcdup15 n01
  after its arrays were stopped (2026-11-19). Bursts, parameter dependence
  and example rasters were offered and not chosen.
- Notation. Campaign C; task t = a folder `sweep_*` of C, with
  k_t = `_resolved_n_workers` x `n_params_per_worker` (its `job_args.json`),
  the number of simulations the sweep runs on each topology
  (`HPC_main_sweep.main`, f216b00 lines 1643-1866); topology = a folder
  `topo_<NNNNN>` of a task, topo_idx = NNNNN; run n = a sidecar
  `iter_*.json`, one per simulation that finished. For run n, with N_n
  neurons and T_n seconds (the run's `Nn` and simtime):
  - K_n = `n_neuronal_spikes`, the finite neuron spike times in [0, T_n];
  - rbar_n = `mean_FR_Hz` = K_n / (N_n T_n) [Hz], the population mean rate;
  - a_n = `frac_active` = (1/N_n) sum_i 1[K_(n,i) / T_n > 0.1 Hz], the share
    of neurons whose own rate exceeds 0.1 Hz (K_(n,i): spikes of neuron i).
  All three are written by the sweep worker into the sidecar (f216b00 lines
  1258-1261 and 1288-1293) and copied by `aggregate_sweep.py --write-index`
  into `campaign_index/summary.csv`. They cover the whole run, [0, T_n]: the
  range check (Block 6) applies the same silent and high rules on
  [t_skip, T] with t_skip = 2 s, so here the start-up transient is included.
- Topology states, from the folder tree: complete when `topology_meta.json`
  exists and (sidecars + non-empty lines of `_failures.jsonl`) >= k_t
  **[corrected 2026-11-20: sidecars >= k_t, see below]**;
  partial when it exists and the sum is < k_t; unstarted when it is missing
  (the sweep writes it before dispatching the topology's runs, line 1782, so
  an unstarted topology holds no sidecar); unknown when the task's
  `job_args.json` lacks the two keys (completeness not judged: kept, and
  reported). Kept runs: the index rows of complete and unknown topologies.
  Partial topologies are excluded: their runs are the ones that finished
  first, and run time grows with activity (handoff 2026-11-17, section 2.2).
  **[corrected 2026-11-20, D-005 [orchestrator]]** Complete means that all
  k_t runs left a sidecar (sidecars >= k_t), partial that some did not;
  failure records no longer count toward completeness and are reported by
  topology state. Evidence, lcdup15 n01 (the inspection of 2026-11-20:
  `aggregate_index.log` and `inspect_summary.json` of the author's zip
  [CLUSTER]): its 1,381 failure records lie in 12 cfd tasks, none in the
  other 177. In tasks 0013, 0028 and 0036, sidecars + records make a whole
  number of topologies (31, 32 and 31 x 192), and their records
  (41 + 124 + 76) add up to the 241 the report found in "complete"
  topologies (335 sidecars beside them if one topology per task holds
  them); in the other nine, the last topology lacks 1 to 5 records, and
  its sidecars add up, over the nine, to the 566 rows of partial
  topologies [OWN, arithmetic on the two files]. A run whose `device.run`
  raises leaves a record instead of a sidecar (the per-run
  `except Exception`, f216b00 lines 1113-1212). What made these runs raise
  is not established (the records' error messages are not inspected): if
  it was the kill or a resource failure of the slow runs, the topology's
  sidecars are a selected subset of its theta, as in a partial topology;
  only if it was a property of theta (the non-finite spike check) are they
  not. So completeness counts sidecars only. The cost, in the last case:
  about 335 usable runs dropped in n01 (0.07 % of those kept).
- Classes (D-004; thresholds in `InspectConfig`): a_min = 0.1,
  r_high = 20 Hz, r_sat = 300 Hz = 0.9 / t_ref (t_ref = 3 ms, the rate
  ceiling 1/t_ref = 333.3 Hz). For each kept run with finite rbar_n and a_n,
  in this order of precedence:
  - silent: a_n < a_min;
  - saturated: a_n >= a_min and rbar_n >= r_sat;
  - high: a_n >= a_min and r_high < rbar_n < r_sat;
  - active: a_n >= a_min and rbar_n <= r_high.
  The four form a partition of the kept runs with finite values. Reported
  beside them, not as classes: no spike (K_n = 0, a subset of silent) and
  silent with rbar_n > r_high (a few neurons firing fast). Rows with a
  missing value are counted and left out.
- Statistics over the classified runs: count and share of each class
  (share = count / number classified); quantiles of rbar and of a at
  p in {0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99} (`numpy.quantile`, default
  linear method); histogram of log10(rbar / Hz) over the runs with
  rbar > 0, bins of 0.05 decade on [-4.5, 2.7] (runs outside the range and
  the zero-rate runs counted apart); histogram of a, 50 equal bins on [0, 1]
  (`numpy.histogram`: the last bin is closed, so a = 1 falls in it); the
  largest rbar and the number of runs with rbar above 1/t_ref (a check of
  the refractory clamp: none is possible with it).
- Index consistency: for every complete topology, the number of index rows
  must equal its number of sidecars; any difference (an index built before
  the last sidecars were written, or a sidecar removed) is reported as a
  stale index with the number of topologies concerned, never silently.
- Inputs: `<C>/campaign_index/summary.csv` (columns used: task, topo_idx,
  iter_idx, mean_FR_Hz, frac_active, n_neuronal_spikes); the folder tree
  `<C>/sweep_*/job_args.json`, the listings of `topo_*/`, the presence of
  `topology_meta.json` and the line count of `_failures.jsonl`.
- Outputs, in `--out` (default `<C>/campaign_inspect_<UTC>/`, inside the
  campaign folder, which git ignores): `inspect_report.txt` (also printed),
  `inspect_summary.json` (every number of the report, the thresholds, the
  inputs' paths and modification times), `fig_rate_hist.png`,
  `fig_frac_active_hist.png`, `fig_class_shares.png`.
- Public API (`campaign_inspect.py`): `InspectConfig` (frozen dataclass:
  a_min 0.1, r_high_hz 20.0, r_sat_hz 300.0, t_ref_s 0.003, quantiles,
  log-rate bins, frac bins); `scan_tree(campaign) -> dict`;
  `load_index(campaign) -> dict` of numpy arrays; `classify(rate_hz,
  frac_active, cfg) -> int8 array` (codes 0 silent, 1 active, 2 high,
  3 saturated); `summarize(index, tree, cfg) -> dict`;
  `format_report(summary) -> str`; `main(argv) -> int`.
  `campaign_inspect_plots.py`: `write_all(summary, out_dir) -> list of
  paths`; it plots the counts the summary holds and computes nothing.
- Job: from the root folder, `qsub -q cpu -v CAMPAIGN=<campaign folder>
  submit_campaign_inspect.sh`; `#PBS -l select=1:ncpus=48`, walltime 1 h
  (the author's choice, D-004; the work is one process). REINDEX=auto
  (default) rebuilds `campaign_index/` with `aggregate_sweep.py
  --write-index` when `summary.csv` is missing, when a `sweep_*/manifest.json`
  is newer than it, or when the campaign has no manifest; REINDEX=1 always,
  REINDEX=0 never; its output goes to `<out>/aggregate_index.log`, exit 3 if
  it fails; exit 3 too when `summary.csv` is still missing before the
  inspection [clarified 2026-12-04, final check F1: that is, after a rebuild
  that left none; REINDEX=0 with no `summary.csv` is refused before the
  environment is activated, exit 2, like the job's other checks made there]. DRYRUN=1 prints the plan and runs nothing. SKIP_CONDA=1
  (tests outside davinci) uses `python3` on PATH. The interpreter comes from
  `CONDA_PREFIX` (as Block 6's job). Every value the job needs, the rebuild
  decision included, is copied into a `CI_*` variable before the
  environment is activated, and only `CI_*` variables are read after it:
  conda's activation exports variables of its own (its compiler packages
  export BUILD and HOST). **[corrected 2026-11-20]** The first version kept
  its rebuild flag in `BUILD`; on davinci the activation of brian_final
  overwrote it, so job 2100916 (intel queue, 2026-11-19) skipped the index
  rebuild and stopped with "summary.csv not found" (exit 2). The scripts are
  called by absolute path. Roadmap marker: stage I14, one task; from the
  compute nodes its pushes fail (no `hpc-status` branch exists on origin,
  2026-11-20), and the 4 attempts at the start and at the end took, by
  elimination, most of that job's 19 min (the inspection itself stopped at
  once) [OWN]: submit with ROADMAP_DISABLE=1 until the cluster can
  push (`specs/roadmap/` hpc marker guide).
- Library calls relied on: `pandas.read_csv`, `numpy.quantile`,
  `numpy.histogram`, matplotlib (Agg backend).
- Custom code: the topology-state scan (directory listings and counts; no
  library knows this layout).
- Test oracles (`smoke_test_campaign_inspect.py`): a synthetic campaign
  (two tasks with k = 4 and k = 2; complete, partial and unstarted
  topologies; a failure record; runs on every class boundary: a = 0.1
  exactly is not silent, rbar = 20 Hz exactly is active, 300 Hz exactly is
  saturated, 299.999 Hz is high; a zero-spike run; a silent run above
  20 Hz), indexed by the real `aggregate_sweep.py --write-index`. Expected:
  the class counts known by construction (exact integers); the quantiles
  equal `numpy.quantile` of the kept values (same function on the same
  float64 values, so exact); partial and unstarted topologies excluded; a
  stale index detected after one sidecar is added; JSON, report and three
  figures written; the job script with SKIP_CONDA=1 under DRYRUN=1 and for
  real, and `bash -n`; the job's real activation block through a stand-in
  `module` and conda whose activation exports BUILD and HOST and overwrites
  the job's former variable names: the index must still be rebuilt and the
  expected class counts written (the first version fails this check).
  A topology whose runs left 2 sidecars and 2 failure records (k = 4) must
  be partial (the first rule fails this check).
- Data flow: consumes the sweep tree of `HPC_main_sweep.py` and
  `aggregate_sweep.py --write-index` (neither specified here); feeds the
  author's reading and the SBI side's planning.
- Confirmed: yes, 2026-11-19 (the author's answers: activity classes only;
  the thresholds; a PBS job on the cpu queue, 48 cores, 1 h; on the roadmap
  as I14).
- Status: smoke-tested 2026-11-19 [SANDBOX: Python 3.13.18, numpy 2.5.3,
  pandas 3.0.5, matplotlib 3.11.2]: `smoke_test_campaign_inspect.py` 7 pass,
  1 skip (convergence: not a discretisation). Skipped here: davinci (the
  brian_final environment, `module load python`, qsub, the roadmap marker's
  push, the read time of about 4.4e5 sidecars). On davinci, 2026-11-19
  [CLUSTER, the author's paste]: the smoke test 7 pass, 1 skip; the dry run
  as expected; job 2100916 failed as described under "Job" (brian_final:
  numpy 2.5.2, pandas 3.0.5, matplotlib 3.11.1). Fixed 2026-11-20: 8 pass,
  1 skip [SANDBOX]; the new activation check fails on the first version.
  Job of 2026-11-20 [CLUSTER, the author's zip of
  `campaign_inspect_20261120T131116Z/`]: index of 476,005 runs rebuilt in
  about 11.5 min, report as specified; its counts showed the flaw corrected
  under "Topology states" (D-005), after which 8 pass, 1 skip [SANDBOX].

### Block 15: replay_sets, the simulation of prescribed parameter vectors

- Modules (all in `hpc/Phenomenological_finalv1/LindaColloDUP/`):
  `replay_sets.py` (configuration, loading of the sets file, plan, run,
  read-back; CLI `plan`, `run`, `verify`), `launch_replay.sh` (launcher,
  login node), `submit_replay.sh` (the PBS job; never submitted by hand),
  `smoke_test_replay.py`.
- Purpose (decided by the author, D-006 and D-007): run the simulator at
  the parameter vectors the SBI side sent (the handoff of 2026-12-04:
  `ann_parameter_sets.csv`, 60 rows = 30 wells x kind J, S; 56 distinct
  vectors), one topology per vector and n_s = 2 run seeds, so that the
  simulated activity can be put next to the recordings (Blocks 16, 17).
- Method (checked in the sandbox on 2026-12-04, 19 neurons, 2 s: the
  sidecars' `params` equal the prescribed vector exactly, `conn_prob`
  exactly, two different `seed_run` on one topology). A replay is a sweep
  whose prior is a point. For vector k the driver runs this folder's own
  freeze-patched `HPC_main_sweep.py` (Block 4) once, as a subprocess, with
  the options `submit_LCDUP.sh` passes and:
  - `--sweep_group all` and `--freeze "NAME=VALUE,..."` over every axis of
    the group `all` (35 of the 38 axes), VALUE = `repr(float(v))`, so that
    `_apply_freeze` puts the exact float64 v into the parameter matrix and
    no axis is drawn;
  - `--conn_prob_lo` = `--conn_prob_hi` = the vector's conn_prob (the
    sweep's `master_rng.uniform(c, c)` returns c exactly);
  - `--n_topologies 1`, `--n_workers n_s`, `--n_params_per_worker 1`: n_s
    runs of the same vector on one topology, each with its own run seed
    (Block 11);
  - `--seed_master` = seed_base + k, seed_base allocated by `seed_alloc.py`
    (Block 7) with span = the number of vectors.
  The three axes outside `all` (DeltaT, VT, gL; degenerate boxes) cannot be
  frozen by value: the driver refuses unless the vector's values equal the
  library's nominal ones. [2026-12-22, Block 29] Four axes: I_bias is outside
  `all` too, so check (a) compares four columns; a set of a neurons-only
  campaign holds it at the nominal 0.8 uM and passes, a set that varies it is
  refused.
  [amendment 2, 2026-12-04; Block 15] Tolerances of the three consistency
  checks of `check_sets_against_library` (the sets file was never read
  here and the number of digits it prints is not known; each check exists
  to catch a wrong column, order, scale or unit, which differ at order 1):
  (a) an axis outside the group equals the nominal n when
  |v - n| <= 1e-9 max(1, |n|); the plan then stores n itself for that axis
  (the value the simulator uses), so that `verify`'s exact comparison is
  against what was simulated; (b) theta37_j agrees with e_j (= ln p_j on a
  log axis, p_j on a linear one) when |theta37_j - e_j| <= 1e-5 max(1, |e_j|);
  (c) a named column c agrees with p_j when |c - p_j| <= 1e-2 |p_j| (for
  p_j = 0: |c| <= 1e-12). The plan summary prints, for (a), (b) and (c),
  the number of columns compared and the largest deviation as a fraction
  of its bound. The launcher forwards PLAN_EXTRA (space-separated options,
  for example `--no_named_check`) to both of its `plan` calls.
- Notation. Sets file: one row per set_id = `w<well>_<kind>`, kind in
  {J, S}. p37 in R^37: the row's `params37_0..36`, natural units, registry
  order (indices 0..36 of `PARAM_NAMES`). c = `conn_prob_1` in (0, 1]. The
  simulated vector is p38 = (p37, g_sic nominal) (D-006: the 38-D pipeline;
  g_sic, index 37, is not read in Neuronal mode). Two rows are the same
  vector when their (p38, c) are equal exactly; vector_idx k numbers the
  distinct vectors in order of first appearance.
- Public API: as the stub's signatures and docstrings (`ReplayConfig`,
  `Library`, `load_library`, `load_sets`, `vector_38`,
  `check_sets_against_library`, `distinct_vectors`, `freeze_spec`,
  `sweep_argv`, `build_plan`, `write_plan`, `read_plan`, `vector_state`,
  `run_vector`, `run_all`, `activity_class`, `verify`, `write_outputs`).
- CLI.
  - `plan --sets CSV --lib_dir DIR --out DIR --tag TAG --seed_base N
    [--n_seeds 2] [--simtime S] [--c_max UM] [--density D] [--limit N]
    [--dry] [--no_theta_check] [--no_named_check]`: prints the summary
    (rows, distinct vectors, the set_ids sharing a vector, wells per
    condition) and writes `<out>/replay_plan.json`; `--dry` writes nothing.
    A problem found by `check_sets_against_library` refuses the plan and
    lists every problem.
  - `run --plan PATH (--index K | --all) [--jobs J] [--python EXE]
    [--scratch_root DIR]`: runs the vectors; a vector already done is
    skipped; a partial sweep folder is renamed
    `<name>.partial-<UTC stamp>` (never deleted) and run again.
  - `verify --plan PATH`: writes `replay_index.csv` and
    `replay_report.txt`; exit 0 only when every planned run is `ok`; its
    last line starts with `[replay] verify:`.
- Inputs: the sets file (CSV; columns `SETS_REQUIRED`, `conn_prob_1`,
  `params37_0..36`; `theta37_0..36` and the named physical columns are
  used for the consistency checks when present); the pipeline copy in
  `--lib_dir` (N_DIMS = 38, last axis g_sic, `_apply_freeze` defined:
  refused otherwise).
- Outputs: `<out>/replay_plan.json` (schema 1: `tag`, `created_utc`,
  `sets_csv`, `sets_csv_sha256`, `lib_dir`, `lib_sha256` of
  HPC_main_sweep.py, HPC_single_run.py and ASD_fun_BD_cpp.py, `n_dims`,
  `param_names`, `config` = the `ReplayConfig` fields, `n_seeds`,
  `seed_base`, `vectors` = [{`vector_idx`, `set_ids`, `params` (38),
  `conn_prob`, `seed_master`, `sweep_dir`, `freeze`}], `sets` = [{`set_id`,
  `well`, `condition`, `kind`, `batch`, `reliability`,
  `source_subregion`, `source_window_idx`, `vector_idx`}]);
  `<out>/sweep_replay_task<kkkk>/` = the sweep's own output for vector k
  (`job_args.json`, `manifest.json`, `topo_00000/topology.npz`,
  `topology_meta.json`, `iter_0000<s>.npz` and `.json`, s = 0..n_s-1) plus
  `replay_sweep.log`; `<out>/replay_index.csv`: one row per (set_id, s),
  columns `INDEX_COLUMNS` in that order: `set_id`, `well`, `condition`,
  `kind`, `batch`, `reliability`, `source_subregion`, `source_window_idx`,
  `vector_idx`, `n_sets_sharing` (how many set_ids the vector serves),
  `sweep_dir` (folder name), `topo_idx` (0), `iter_idx` (= s), `status`,
  `seed_run`, `conn_prob`, `n_neuronal_spikes`, `mean_FR_Hz`,
  `frac_active`, `activity_class`, `npz_relpath` (relative to the campaign
  folder; empty unless `ok`); `<out>/replay_report.txt`.
  [amendment 1, 2026-12-04; Blocks 15 and 16] Cells of a row by status.
  Always filled, whatever the status: `set_id` to `iter_idx`, `status`, and
  `conn_prob` (the planned value c). `ok`: every column filled, the run's
  values from its sidecar. `mismatch`: `seed_run`, `n_neuronal_spikes`,
  `mean_FR_Hz` and `frac_active` from the sidecar; `activity_class` and
  `npz_relpath` empty. `failed`: `seed_run` from the failure record;
  `n_neuronal_spikes`, `mean_FR_Hz`, `frac_active`, `activity_class` and
  `npz_relpath` empty. `missing`: those five and `seed_run` empty. An empty
  cell is an empty CSV field.
  [amendment 3, 2026-12-04; Block 15; final check F2] A run is `ok` only
  when its sidecar also holds a finite `mean_FR_Hz`, a finite `frac_active`
  and an integer `n_neuronal_spikes` and `seed_run`; a sidecar that lacks
  one of them (key absent, null, or not finite) is `mismatch`, its readable
  cells filled and the others empty. So an `ok` row always has every column
  filled, and Block 16 never meets an `ok` row it must refuse.
  [clarified 2026-12-04, second final check F2] "Finite" is read with
  float(): a JSON number, and also numeric text (the worker writes numbers
  only); "integer" is a JSON integer (10.0 and true do not count).
- Status of a run slot (set by `verify`): `ok` (the sidecar exists, its
  `params` equal the planned p38 exactly and its `conn_prob` equals c
  exactly); `mismatch` (the sidecar exists and either differs, or two `ok`
  runs of a vector share a `seed_run`); `failed` (a record of the slot in
  `topo_00000/_failures.jsonl`); `missing` (neither). `activity_class`
  (D-004, `ok` rows only): silent when `frac_active` < 0.1; else saturated
  when `mean_FR_Hz` >= 300; else high when > 20; else active.
- Parameters: `ReplayConfig` (defaults = campaign n01's settings read in
  `launch_LCDUP.sh` and `submit_LCDUP.sh`: MODE Neuronal, flat rule, 180 s,
  c_max 350 um, 1300 neurons/mm^2 so Nn = 159, displ_bias 20, the seeds
  71/50/39/35/60; one topology); n_seeds = 2 (the handoff's value; the
  author asked for one topology per vector and did not change it).
- Job (`launch_replay.sh`, `submit_replay.sh`). The launcher is the single
  source of settings (as `launch_LCDUP.sh`): REPLAY_TAG (default
  `lcdup15_n01_A1sets`), SETS_CSV (default
  `/davinci-1/home/ldellamea/runs/linddup/first_look/ann/ann_parameter_sets.csv`),
  QUEUE cpu, NCPUS 48, WALLTIME 12:00:00, N_SEEDS 2, CONDA_ENV brian_final,
  LIMIT (optional), SIMTIME, C_MAX, REFRACTORY_CLAMP (yes or no, no default,
  must match `ASD_fun_BD_cpp.py`, as Block 4), DRYRUN=1 (prints the plan
  summary and the qsub line; submits nothing and writes no plan; like
  `launch_LCDUP.sh` it still reserves the seed span in
  `artifacts/seed_ledger.tsv`, with the note DRYRUN-not-submitted). It refuses
  when a pipeline file or the freeze patch is missing, when
  `campaign_replay_<tag>` exists, or when the active python cannot import
  numpy and brian2 (the user activates brian_final first). It allocates the
  seed range with `seed_alloc.py` exactly as `launch_LCDUP.sh` does, writes
  the plan, then submits ONE job. The job runs
  `replay_sets.py run --all --jobs NCPUS/N_SEEDS`, then `verify`, and exits
  with verify's status. Its environment block is the one of
  `submit_campaign_inspect.sh` (Block 14): job variables copied into
  prefixed variables before the activation and only those read after it;
  python from CONDA_PREFIX; `SKIP_CONDA=1` for tests. Roadmap marker: stage
  I15, one task.
- Library calls relied on: pandas.read_csv, numpy.array_equal,
  subprocess.run, concurrent.futures.ThreadPoolExecutor, hashlib.sha256.
- Custom code: none (no numerical algorithm).
- Test oracles (`smoke_test_replay.py`; `--sim` adds the compiled run):
  - round trip: for 1,000 random float64 values, float(repr(v)) == v
    exactly, and `freeze_spec` parsed back gives the vector exactly;
  - reference: `ReplayConfig` defaults equal the constants parsed from
    `submit_LCDUP.sh` (NN, NA, DISPL_BIAS, TOPOLOGY_MODE, GJ_DIST,
    GJ_MAX_DIST, STOA_CUTOFF, STOA_SIGMA, the five seeds, DPI) and the
    defaults parsed from `launch_LCDUP.sh` (C_MAX, SIMTIME, RHO_TOTAL, MODE,
    CONN_RULE), exact equality;
  - reference: every option of `sweep_argv` is declared by the patched
    sweep's `build_parser()` and parses; the option set equals the one in
    `submit_LCDUP.sh`'s ARGS;
  - invariants on a synthetic sets file built as the handoff describes
    (60 rows, J = S in 4 wells): 56 distinct vectors; every set_id in
    exactly one vector; seed_master = seed_base + k; plan JSON round trip
    exact (params bit for bit);
  - refusals: a 37-D or unpatched library; a DeltaT/VT/gL value off the
    nominal; a theta37 column inconsistent with params37 (swap two
    columns); a named column inconsistent; a duplicate set_id; a set_id
    not matching its well; conn_prob 0 or > 1; NaN;
  - [amendment 2] tolerances: a sets file whose theta37 and named columns
    are rounded to 6 significant digits is accepted, one whose named
    column is in another unit (x 1000) or whose theta of a log axis holds
    the natural value is refused; a DeltaT differing from the nominal by
    1 part in 1e12 is accepted and the plan stores the nominal, by 1 part
    in 1e6 is refused; the summary prints the three largest deviations;
  - verify on a fabricated tree: ok / mismatch (one parameter changed in
    the last bit) / failed / missing each detected; equal seed_run in a
    vector -> mismatch; the activity classes at the thresholds;
  - run: a stub sweep script (writes the sidecars it is asked for) checks
    skip-when-done and rename-when-partial;
  - `--sim` (Brian2 and a C++ compiler; C_MAX 120, SIMTIME 2, 2 vectors x
    2 seeds): `verify` exits 0, every row `ok`, `params` exact, the two
    runs of a vector have different `seed_run`; tolerance: exact equality
    (no arithmetic is done on the values);
  - job scripts: `bash -n`; zero CR bytes; DRYRUN with a stub `qsub`
    prints one qsub line and submits nothing; the worker with
    `SKIP_CONDA=1` and a stub sweep ends with `[replay] verify:`;
  - [amendment 3] verify: a sidecar whose `mean_FR_Hz` is null, or NaN, or
    absent -> `mismatch`, `verify` exits 1, and every row of the written
    index with status `ok` has every column filled; reference: the three
    thresholds of `ReplayConfig` equal those of `InspectConfig` in
    `../campaign_inspect.py` (D-004 is defined in both blocks, final check
    F3: the test pins them equal; skipped with the reason when that file
    is not in the parent folder).
- Data flow: consumes the sets file of the SBI side and Block 4's patched
  pipeline copy; feeds the virtual MEA (`hpc/MEA Traces/`, not specified
  here: `launch_mea_array.sh --campaign-root <campaign> --out-root <dir>`
  writes `<dir>/<campaign name>/sweep_replay_task<kkkk>/topo_00000/mea_iter_0000<s>.npz`)
  and Block 16 (`replay_index.csv`, the iter npz files).
- Confirmed: yes, 2026-12-04 (D-006: all 56 distinct vectors, one topology
  each, the 38-D pipeline; D-007: "Deliver me the codes"); n_seeds = 2 and
  the freeze-by-value method are the orchestrator's (D-007).
- Status: smoke-tested 2026-12-04 [SANDBOX: Python 3.13.18, numpy 2.5.3,
  pandas 3.0.5, brian2 2.11.0]: `smoke_test_replay.py --sim` 11 pass, 1 skip
  (convergence: not a discretisation); without `--sim` 10 pass, 2 skip.
  `APPLY_REPLAY.txt` rehearsed on a scratch copy of the clone with a
  synthetic sets file: the launcher's dry run (56 vectors), a 3-vector
  launch with a stub qsub, the job script with SKIP_CONDA=1 (6 of 6 runs
  ok, `params` exact), then the virtual MEA and the figure job on its
  output. Skipped: davinci (qsub, module and conda, the roadmap marker's
  push), the real sets file, runs of 180 s at Nn = 159.
  Integration-tested 2026-12-04, reports
  `specs/test_reports/2026-12-04_1400_incremental.md` and
  `specs/test_reports/2026-12-04_1500_incremental.md` (PASS WITH ISSUES, no
  BLOCKER or MAJOR; the findings and their settlement are in the triage tables).

### Block 16: replay_compare, the instantaneous firing rate and the loaders

- Modules (in `hpc/replay_compare/`): `ifr.py` (analysis), `loading.py`
  (reading and validation), `smoke_test_ifr.py`; they use `config.py`
  (`IFRConfig`, `CompareConfig`) and `containers.py` (`SpikeWindow`,
  `IFRResult`, `SimRun`, `RecordedWindow`), which belong to the contract.
- Purpose: one definition of the instantaneous firing rate (IFR), applied
  identically to a recorded window and to a simulated one (the handoff of
  2026-12-04, section 1.4), and the loaders of the two sides.
- Mathematics. A window is a finite set of spikes {(t_m, c_m)}, m = 1..M,
  with t_m in [0, T) seconds from the window start and c_m in
  {0, ..., n_e - 1} the channel (electrode slot), observed on n_e >= 1
  channels for T seconds. With bin width Delta = `bin_s` = 0.01 s and
  K = round(T / Delta) bins (T must be a whole number of bins:
  |K Delta - T| <= 1e-9 T), for each k in {0, ..., K - 1}:
  - C[k] = #{m : k Delta <= t_m < (k + 1) Delta}, all channels pooled;
  - S[k] = sum over j of w[j] C~[k - j], the discrete Gaussian smoothing
    `scipy.ndimage.gaussian_filter1d(C, sigma = sigma_b, mode, truncate)`
    with sigma_b = `sigma_bins` = 2 bins (0.02 s), where w is the
    normalised kernel w[j] proportional to exp(-j^2 / (2 sigma_b^2)) for
    |j| <= int(truncate * sigma_b + 0.5) = 8 and C~ is C extended beyond
    its ends by `mode` ('reflect': (d c b a | a b c d | d c b a));
  - R[k] = max(S[k], 0) / n_e, the smoothed count per bin per channel
    (dimensionless);
  - r[k] = R[k] / Delta, in Hz per channel; t_k = (k + 1/2) Delta.
  The handoff writes R; the figures show r, as it asks ("Hz per
  electrode"). For T = 180 s, K = 18,000.
  [clarified 2026-12-04, D-008; final check F4] Bin edges in floating
  point: the edges are the float64 values k T / K of `numpy.histogram`
  (equal to k Delta within 1e-9 T). A time that is exactly a decimal
  multiple of Delta, such as k / 100, is not in general the same float as
  that edge and may be counted in either adjacent bin. Detection times are
  multiples of 1 / fs stored as float32, so this concerns no real window.
  Statistics of a trace r over the kept bins (k with
  (k + 1) Delta > t_skip, t_skip = `t_skip_s` = 0 by default; [D-008] a bin
  end within 1e-9 t_skip of t_skip counts as at t_skip, so that
  t_skip = 0.35 s leaves out exactly 35 bins although
  35 x 0.01 = 0.35000000000000003 in float64): the mean,
  the quantiles 0.05, 0.50, 0.95 (`numpy.quantile`, method 'linear') and
  the maximum.
- Public API: `ifr.spike_counts(t, duration_s, bin_s) -> (K,) int64`;
  `ifr.ifr(window: SpikeWindow, cfg: IFRConfig) -> IFRResult`;
  `ifr.ifr_stats(rate_hz, bin_s, t_skip_s=0.0, quantiles=(0.05, 0.5, 0.95))
  -> dict` with keys `mean_hz`, `q05_hz`, `q50_hz`, `q95_hz`, `max_hz`;
  `loading.read_replay_index`, `loading.mea_path`, `loading.load_sim_run`,
  `loading.load_sim_runs`, `loading.read_recorded_index`,
  `loading.load_recorded_window` (signatures and rules in the stubs).
- Inputs.
  - The replay index [amendment 1, 2026-12-04; Blocks 15 and 16]:
    `read_replay_index` returns `well`, `source_subregion`,
    `source_window_idx`, `vector_idx`, `topo_idx` and `iter_idx` as int64
    (always filled); `seed_run` as the pandas nullable `Int64` (`pd.NA`
    where the cell is empty); `conn_prob`, `mean_FR_Hz` and `frac_active`
    as float64 (NaN where empty). A row with status `ok` must have
    `seed_run`, `mean_FR_Hz`, `frac_active` and `npz_relpath` filled
    (ValueError naming the rows otherwise); rows of any other status may
    have them empty and are returned as they are.
  - Simulated run: a row of `replay_index.csv` with status `ok` (Block
    15); `<campaign>/<npz_relpath>` with `spk_N_t` float32 [s] and
    `spk_N_i` int32; `topology_meta.json` beside it (`Nn`, `simtime_s`);
    the virtual-MEA file
    `<mea>/<sweep_dir>/topo_%05d/mea_iter_%05d.npz` with `det_t` float32
    [s], `det_ch` int32, `electrode_centers` (n_e, 2), `seed_run`. The
    window length is `simtime_s` of `topology_meta.json`, never the MEA
    file's `simtime` (the last spike time rounded up).
  - Recorded windows (a contract for the SBI side; no such file exists
    yet): a folder with `recorded_windows_index.csv` (columns `well`,
    `condition`, `subregion`, `window_idx`, `file`; (well, subregion,
    window_idx) unique; `well` is the bank's well index, as in the sets
    file) and one npz per window with `det_t` (M,) [s from the window
    start, 0 <= det_t < duration_s], `det_ch` (M,) integer slot in
    [0, n_electrodes), and the scalars `duration_s` and `n_electrodes`.
- Outputs: `SpikeWindow` (t float64, ch int64), `IFRResult`, `SimRun`,
  `RecordedWindow` as `containers.py` defines them; times float64.
- Parameters: `IFRConfig` (bin_s 0.01 s, sigma_bins 2, mode 'reflect',
  truncate 4.0); `CompareConfig` (duration_s 180, n_electrodes 9,
  t_skip_s 0, quantiles). The boundary mode and the truncation are scipy's
  defaults, assumed: the bank's own values are to be confirmed (section 8).
- Library calls relied on: numpy.histogram (uniform bins on [0, T]),
  scipy.ndimage.gaussian_filter1d, numpy.quantile, pandas.read_csv,
  numpy.load.
- Custom code: none.
- Test oracles (`smoke_test_ifr.py`):
  - known answer: a single spike at the centre of bin k0, 8 < k0 < K - 9,
    n_e = 1: S[k] = w[k - k0] with w the normalised kernel computed in the
    test from its formula; tolerance rtol 1e-12 (float64 roundoff);
  - known answer: c spikes in every bin (at bin centres): R[k] = c / n_e
    for every k, also at the ends ('reflect' preserves a constant);
    tolerance rtol 1e-12;
  - reference: S against a brute-force convolution of the explicitly
    reflected array with the explicit kernel (numpy only) on a random
    count vector; tolerance rtol 1e-10, atol 1e-12;
  - invariant: sum over k of R[k] n_e = M (mode 'reflect' conserves the
    total), hence mean(r) = M / (n_e T), rtol 1e-12; R >= 0; scaling:
    doubling n_e halves R;
  - contract: shapes (K,), dtypes float64, t_centers = (k + 1/2) Delta;
    K = 18,000 for T = 180;
  - edge cases: empty window -> zeros and all statistics 0; a spike at
    t = 0 is in bin 0; a spike at t = T, a negative or NaN time ->
    ValueError; T not a whole number of bins -> ValueError; t_skip
    removes exactly the bins that end at or before it; no kept bin ->
    ValueError;
  - loaders on files written by the test in the two formats (keys and
    dtypes as above, taken from a real run of the sweep and of
    `process_campaign.py`, 2026-12-04): round trip of the spikes; the MEA
    file absent -> `electrodes` None; duration from `topology_meta.json`
    while the MEA file's `simtime` differs; a `seed_run` mismatch, a
    missing index column, a duplicated recorded window, an out-of-range
    slot or time -> ValueError; a non-ok row -> ValueError;
  - convergence: not a discretisation (skip); determinism: no randomness
    in the code under test (skip).
- Data flow: consumes Block 15's `replay_index.csv` and iter files, the
  virtual MEA's files and the recorded-window files; feeds Block 17 and
  `make_replay_figures.py`.
- Confirmed: yes for the definition (the handoff of 2026-12-04, section
  1.4, sent at the author's request, D-255 of the SBI log); inferred for
  the boundary mode, the truncation and t_skip_s = 0 (orchestrator, D-007).
- Status: smoke-tested 2026-12-04 [SANDBOX: Python 3.13.18, numpy 2.5.3,
  scipy 1.18.1, pandas 3.0.5]: `smoke_test_ifr.py` 6 pass, 2 skip
  (convergence: not a discretisation; determinism: no randomness);
  `smoke_test_end_to_end.py` 25 passed (the entry point on a synthetic
  campaign; mean rate = M / (n_e T) to 2e-16). Loaders also run on the
  real output of the sweep and of `process_campaign.py` (19 neurons, 2 s
  and 4 s). Skipped: recorded windows (none exists), davinci.
  Integration-tested 2026-12-04, reports
  `specs/test_reports/2026-12-04_1400_incremental.md` and
  `specs/test_reports/2026-12-04_1500_incremental.md` (PASS WITH ISSUES, no
  BLOCKER or MAJOR; the findings and their settlement are in the triage tables).

### Block 17: replay_compare, Figures A and B

- Modules (in `hpc/replay_compare/`): `plotting.py` (figures only),
  `smoke_test_replay_plots.py`. The entry point `make_replay_figures.py`
  and its job `submit_replay_figures.sh` wire Blocks 16 and 17 (section 6).
- Purpose (the handoff of 2026-12-04, section 1.4; the author's request,
  D-255 of the SBI log: "a comparison of the ifr and rasters (across
  electrodes for the real data and across the neurons and electrodes
  across the simulated data)").
- Public API: `figure_a(rec, rec_ifr, sim, sim_ifr, other_ifrs, cfg, t_lo,
  t_hi, title) -> Figure`; `figure_b(stats, condition, cfg) -> Figure`;
  `save_figure(fig, path, cfg)`; `STATS_COLUMNS` (docstrings in the stub).
- Figure A, one per set_id, on [0, T] and on the zoom
  [`zoom_start_s`, `zoom_start_s` + `zoom_len_s`] = [60, 80] s: five rows
  on one shared time axis: (1) recording, raster over the 9 electrodes of
  the vector's own window (`source_subregion`, `source_window_idx`);
  (2) recording, r[k] (Block 16); (3) simulation, raster over the Nn
  neurons of the first `ok` run; (4) simulation, raster over the 9 virtual
  electrodes of that run; (5) simulation, r[k] of that run from its 9
  virtual electrodes, the other runs of the vector as thin lines. Rows 2
  and 5 have the same y limits (Hz per electrode). A missing side is an
  empty row carrying the text of the stub.
- Figure B, one per condition: five rows (mean, 5 %, 50 %, 95 % and
  maximum of r over time), x = the wells of the condition; per well the
  recorded windows (one dot each and their median) next to the simulated
  runs of its J and of its S vector.
- Inputs: the containers of Block 16; `stats`: a pandas DataFrame with
  `STATS_COLUMNS` (`condition`, `well`, `source` in {'recording', 'J',
  'S'}, `unit`, `reliability`, `mean_hz`, `q05_hz`, `q50_hz`, `q95_hz`,
  `max_hz`), one row per recorded window or simulated run.
- Outputs: matplotlib Figure objects (Agg backend); `save_figure` writes
  one file and closes the figure.
- Parameters: `FigureConfig` (appearance only). [amendment 3, 2026-12-04;
  Block 17; final check F7] Every appearance constant of `plotting.py` is
  a field of `FigureConfig` (the raster tick height and line width, the
  line widths of the rate traces, the headroom of the common y limit, the
  row label size, the row height ratios of Figure A, the group offset and
  width of Figure B, the three markers, the colour of a recorded dot); the
  module keeps no module-level appearance constant of its own, only the
  two texts of a missing side and the list of Figure B's rows.
  [clarified 2026-12-04, second final check F1 and F3] Literal sizes inside
  the drawing calls (font sizes of titles and legends, marker sizes, alpha,
  zorder, the grey of the grid, the separators and the missing-side text,
  the overhang of the median bar) are layout and stay in the functions.
  `ylim_headroom` must be >= 1 (below 1 the traces are clipped); the
  configuration does not validate it.
- Library calls relied on: matplotlib (subplots with sharex, scatter or
  eventplot with `rasterized`, step or plot).
- Custom code: none. The module computes no statistic: no binning,
  smoothing, quantile or mean; only axis limits from the data it is given
  (the common y limit of rows 2 and 5 is `ylim_headroom` = 1.05 times the
  largest value shown in the span; 1 when nothing is shown).
- Test oracles (`smoke_test_replay_plots.py`, synthetic containers):
  - contract: Figure A has exactly 5 axes sharing x; x limits =
    (t_lo, t_hi); rows 2 and 5 have equal y limits and the limit is >= the
    largest rate drawn; row 5 holds 1 + len(other_ifrs) lines; row 3's y
    range covers [0, Nn) and rows 1 and 4 cover [0, n_e);
  - known answer: the offsets of the raster artists equal the (t, ch)
    pairs passed in, within [t_lo, t_hi] (exact, float64);
  - edge cases: rec None -> rows 1 and 2 have no data artist and carry
    'recording not provided'; `sim.electrodes` None -> rows 4 and 5 carry
    'virtual MEA output not found'; an empty raster (no spike) draws;
    [amendment 3] changing a `FigureConfig` field changes the figure
    (`ylim_headroom` 1.5 -> the common limit is 1.5 times the largest
    rate; `marker_j` 'v' -> the J markers are 'v'; `row_ratios_a` -> the
    row heights) and no source line of `plotting.py` outside comments and
    docstrings assigns a module-level appearance constant;
    Figure B with no row of the condition -> ValueError; Figure B without
    recording rows draws J and S only;
  - Figure B: one x position per well of the condition, in increasing
    well order; the number of recording dots equals the number of
    recording rows; the median bar's height equals `numpy.median` of the
    values passed (computed in the test), rtol 1e-12;
  - output: `save_figure` writes a non-empty file and leaves no open
    figure (`matplotlib.pyplot.get_fignums()` empty);
  - determinism: the same inputs give the same artist data;
  - no-computation rule: the module's source does not import scipy and
    does not call numpy.histogram, numpy.quantile or numpy.percentile
    (the median bar uses numpy.median only).
- Data flow: consumes Block 16; feeds the author and the SBI side.
- Confirmed: yes for the content of the two figures (the handoff's section
  1.4, [pick] items included, delivered at the author's request, D-007);
  the zoom start and the appearance are the orchestrator's (D-007).
- Status: smoke-tested 2026-12-04 [SANDBOX: Python 3.13.18, numpy 2.5.3,
  pandas 3.0.5, matplotlib 3.11.2]: `smoke_test_replay_plots.py` 8 pass,
  1 skip (convergence: not a discretisation); a Figure A at T = 180 s with
  2.5 million neuron spikes saves in about 2 s; figures looked at by the
  implementer and the orchestrator (synthetic data, and a real 4 s replay
  without recordings). Skipped: real recordings, davinci.
  Integration-tested 2026-12-04, reports
  `specs/test_reports/2026-12-04_1400_incremental.md` and
  `specs/test_reports/2026-12-04_1500_incremental.md` (PASS WITH ISSUES, no
  BLOCKER or MAJOR; the findings and their settlement are in the triage tables).

### Block 18: the ranges of campaign lcdup15 n02, the handoff's extended box (amends Block 4)

[amended 2026-12-23, D-046, D-047] This entry stays the record of campaign
n02. For campaign n03 the default tag, the default of RANGES (`n03`) and the
row of x0 in the ranges check are Block 30; where this entry states a default
that Block 30 replaces, Block 30 holds.

[rewritten 2026-12-04, D-009] The first version of this block (Sigma floor
2 mV, `apply_sigma_floor_patch.py`, `smoke_test_sigma_floor.py`, the
launcher's SIGMA_FLOOR; D-007; branch `sci/linddup-replay` at c49de50) is
superseded: the author took the handoff's extended ranges. It was never run
on davinci. The two files are replaced by the ones below.

- Modules (in `hpc/Phenomenological_finalv1/LindaColloDUP/`):
  `apply_n02_ranges_patch.py`, `smoke_test_n02_ranges.py`, and edits to
  `launch_LCDUP.sh`, `submit_LCDUP.sh` and `smoke_test_freeze.py`.
- Purpose (decided by the author on 2026-12-04, D-009: "use the extended
  ranges of the handoff"): campaign `lcdup15_rho1300_neur_n02` draws four
  axes on the ranges of section 2.2 of the SBI handoff of 2026-12-04:

  | axis (registry index) | n01 | n02 | scale |
  |---|---|---|---|
  | Sigma (0) | [3, 15] mV | [1, 15] mV | linear |
  | tauA (4) | [10, 2000] ms | [3, 2000] ms | log |
  | g_nmda (15) | [0.01, 10] nS | [0.01, 30] nS | log |
  | delta_gA (16) | [0.005, 10] nS | [0.005, 30] nS | log |

  Every other box is the one a fresh step 0 and the g box patch give (n01's,
  except U_0_sr, [0.01, 0.7] in the registry since 2026-11-03); the freeze
  list, conn_prob U[0.01, 0.4] and the settings are campaign n01's (Block 4).
- Sigma stays linear. The registry makes axis k log when both bounds are
  positive and log10(hi_k / lo_k) >= 1 (`LOG_PARAMS`), and
  log10(15 / 1) = 1.18. The handoff asks for a linear axis ("linear",
  "scales unchanged"), so the patch takes index 0 out of `LOG_PARAMS`
  explicitly. theta_0 = Sigma / mV as in n01, and the prior of Sigma is
  uniform on [1, 15] mV.
- The patch (`apply_n02_ranges_patch.py`), on the folder's
  `HPC_main_sweep.py` after `apply_freeze_patch.py` and `apply_box_patch.py`.
  All five changes are verified before anything is written, and applied
  together or not at all:
  - in the block `PARAM_BOUNDS = np.array([ ... ])`, each of the four rows
    is found by its comment `# <index> <name>`, exactly once, and must hold
    its box before the patch: Sigma (3.0, 15.0); tauA (10.0, 2000.0);
    g_nmda (0.01, 10.0) with the marker `[LindaColloDUP box 2026-10-30]`
    of the g box patch on the row; delta_gA (0.005, 10.0). The row gets its
    n02 box (Sigma (1.0, 15.0); tauA (3.0, 2000.0); g_nmda (0.01, 30.0);
    delta_gA (0.005, 30.0)) and the marker
    `[LindaColloDUP n02 ranges 2026-12-04]` appended to its comment;
  - the statement `LOG_PARAMS = { ... }` is found exactly once (from the
    line starting with `LOG_PARAMS = {` to the first following line that
    is `}`), and the line
    `LOG_PARAMS.discard(0)   # [LindaColloDUP n02 ranges 2026-12-04] Sigma stays linear on [1, 15] mV (D-009)`
    is inserted immediately after its closing `}`.
  Nothing else changes. The marker occurs 5 times in a patched file. The
  script follows `apply_box_patch.py` in every other respect: `--check`,
  `--file`, `--self-test`; a timestamped backup `.bak-n02ranges-<stamp>`;
  written through a temporary file; re-read and compiled; the backup
  restored on failure; a second run is a no-op (`ALREADY PATCHED`); exit
  0 = patched or already patched, 1 = refused. REFUSED with nothing
  written: CR bytes; a row missing or duplicated; a row holding another
  box (a g_nmda row still at (0.01, 5.0) names `apply_box_patch.py`); a
  target box without the marker; 1 to 4 markers (a partial patch); no or
  several `LOG_PARAMS = {` statements; the discard line already present
  without the marker.
- After the patch, on import of the patched module: `PARAM_BOUNDS[0]` =
  (1, 15), `PARAM_BOUNDS[4]` = (3, 2000), `PARAM_BOUNDS[15]` = (0.01, 30),
  `PARAM_BOUNDS[16]` = (0.005, 30); every other row is unchanged; index 0
  is not in `LOG_PARAMS` and `LOG_PARAMS` equals the set of the copy
  without this patch (4, 15 and 16 were already in it, 0 was not);
  `PARAM_BOUNDS_THETA[0]` = (1, 15); `PARAM_BOUNDS_THETA[4]` =
  (ln 3, ln 2000); `PARAM_BOUNDS_THETA[15]` = (ln 0.01, ln 30);
  `PARAM_BOUNDS_THETA[16]` = (ln 0.005, ln 30); `theta_to_natural` of a
  theta drawn by `sample_theta` lies inside `PARAM_BOUNDS` on every axis,
  and its Sigma equals its theta_0.
- Launcher and worker. `launch_LCDUP.sh`: the default CAMPAIGN_TAG is
  `lcdup15_rho1300_neur_n02`; the setting `RANGES` (default `n02`; `n01`)
  replaces SIGMA_FLOOR, which is removed with its check. The launcher reads
  the four rows of the folder's `HPC_main_sweep.py` (each found exactly
  once, else exit 2) and refuses (exit 2), naming
  `apply_n02_ranges_patch.py`, unless: for RANGES=n02 the rows hold the n02
  boxes, the marker occurs 5 times and the discard line is present; for
  RANGES=n01 the rows hold n01's boxes and the marker does not occur. Any
  other value of RANGES exits 2. It prints, in the banner and into the
  provenance file, the line
  `ranges         : Sigma [1, 15] mV (linear); tauA [3, 2000] ms; g_nmda [0.01, 30] nS; delta_gA [0.005, 30] nS (RANGES=n02)`
  (for n01: the four n01 boxes and `(RANGES=n01)`), and forwards RANGES to
  the worker with qsub -v. `submit_LCDUP.sh`: its default tag follows;
  when RANGES is set it applies the same check before the run and prints
  the same line in its banner; when RANGES is not set (a hand submission)
  its behaviour is unchanged. No other line of the two scripts changes
  behaviour; the sizing lines of the dry run (`-J 0-162%1`, `-J 0-651%4`)
  are unchanged.
- `smoke_test_freeze.py`: T10 checks the statements of "After the patch" on
  the folder's copy (run after the three patches) and its g box checks
  expect g_ampa (0.01, 10) and g_nmda (0.01, 30); its worker stub gets the
  four rows, the 5 markers and the discard line, with RANGES=n02 in its
  environment.
- Library calls relied on: re, py_compile, shutil, tempfile.
- Custom code: none (text patching, as Block 4).
- Test oracles (`smoke_test_n02_ranges.py` and the script's `--self-test`):
  - the embedded fixture: patched; exactly five lines differ (four changed,
    one inserted); the marker 5 times; idempotent; each refusal above;
  - on a scratch copy of the root pipeline with the freeze and box
    patches, then this one: every statement of "After the patch", by
    importing the module in a subprocess; `smoke_test_freeze.py` passes
    with 0 failed;
  - reference: 2,000 draws of `sample_theta` (fixed seed) mapped by
    `theta_to_natural`: Sigma within [1, 15] with a sample mean within
    0.25 mV of 8 (a uniform on [1, 15] has mean 8 and standard error
    4.04 / sqrt(2000) = 0.09 mV; a log-uniform one has mean 5.17 mV, 31
    standard errors away); the fraction of draws with Sigma < 3 within
    0.03 of 1/7; tauA, g_nmda and delta_gA within their boxes and, for
    each of these axes k, the sample median of ln x_k within
    4 * W_k / (2 * sqrt(2000)) of the box midpoint in ln, with
    W_k = ln(hi_k / lo_k): 0.291 (tauA), 0.358 (g_nmda), 0.389 (delta_gA)
    [amendment 4, 2026-12-04, D-010 [orchestrator]: the first tolerance,
    0.15 on every axis, was 1.5 to 2.1 standard errors of the median
    (for ln x_k uniform on a width W_k the median of n draws has standard
    error W_k / (2 sqrt(n))) and failed for about a quarter of the seeds;
    a linear-uniform tauA has median ln about 6.9 against the midpoint
    4.35, 35 standard errors away];
  - reference: `_apply_freeze(CAMPAIGN_FREEZE, group)` still leaves the 13
    free axes of Block 4;
  - launcher (stub `qsub`, a mock scan tree): the dry run on a patched
    folder prints the `ranges` line for n02 and `-J 0-162%1`; an unpatched
    folder with the default RANGES exits 2 and names the patch; an
    unpatched folder with RANGES=n01 passes and prints n01's boxes; a
    patched folder with RANGES=n01 exits 2; RANGES=abc exits 2; the
    provenance file of a real launch (stub qsub) holds the `ranges` line;
    the worker with RANGES=n02 on an unpatched copy exits 2; `bash -n` on
    both scripts; zero CR bytes;
  - convergence: not a discretisation (skip).
- Data flow: amends Block 4 (the launch package); the range check (Block
  6) reads the patched copy's `PARAM_BOUNDS_THETA` and `LOG_PARAMS`, so
  `SETUP=lcdup bash launch_range_check.sh` calibrates the new box with no
  change (its conn_prob box stays [0.01, 0.5], a superset of the
  campaign's, as Block 6's lcdup setup is written).
- Confirmed: yes, 2026-12-04 (D-009, the author: "Please use the extended
  ranges of the handoff"); taking g_nmda and tauA, which the handoff made
  conditional, and the explicit linear exception for Sigma are the
  orchestrator's reading of that sentence (D-009).
- Status: smoke-tested 2026-12-04 [SANDBOX: Python 3.13.18, numpy 2.5.3,
  brian2 2.11.0]: `apply_n02_ranges_patch.py --self-test` PASS;
  `smoke_test_n02_ranges.py` 6 pass, 1 skip (convergence: not a
  discretisation); `smoke_test_freeze.py` 51 passed on a copy with the
  three patches; the 13 boxes of n02 printed from the patched module
  (`APPLY_LCDUP.txt` step 7b). Four corner runs of the new box (10 s, full
  culture): no NaN; Sigma 1 mV silent, the g_nmda 30 nS / tauA 3 ms corners
  at about 300 Hz. Skipped: davinci; the range calibration of the new box.
  Integration-tested 2026-12-04, report
  `specs/test_reports/2026-12-04_1700_incremental.md` (PASS WITH ISSUES, no
  BLOCKER or MAJOR; settlement in its triage table).

- [amendment 1, 2026-12-04, D-016 [USER]] The box gains two rows: tauA's
  n02 box is (3.0, 20000.0) ms (was (3.0, 2000.0)) and Omega_d (index 10)
  goes from (0.1, 4.5) to (0.02, 4.5) 1/s (log); the marker then occurs 6
  times; the launcher's and worker's ranges line reads
  `ranges         : Sigma [1, 15] mV (linear); tauA [3, 20000] ms; Omega_d [0.02, 4.5] 1/s; g_nmda [0.01, 30] nS; delta_gA [0.005, 30] nS (RANGES=n02)`
  (n01: tauA [10, 2000] ms; Omega_d [0.1, 4.5] 1/s). `launch_LCDUP.sh`'s
  QUEUES become `cfd:192:1` and `cpu:48:8` (576 cores): the dry run sizes
  109 cfd tasks (`-J 0-108%1`) and 869 cpu tasks (`-J 0-868%8`). [corrected
  2026-12-04 19:37, D-018: QUEUES `intel:48:7` (336 cores): 1303 tasks,
  `-J 0-1302%7`; smoke_test_n02_ranges.py 6 pass, 1 skip] A copy
  patched before (5 markers) is refused as a partial patch: copy the
  pipeline again. Smoke-tested 2026-12-04 [SANDBOX]: `--self-test` PASS;
  `smoke_test_n02_ranges.py` 6 pass, 1 skip (Omega_d's median-ln oracle
  -0.025 within 0.242); `smoke_test_freeze.py` 52 passed on the patched
  copy.

### Block 19: simulate_windows, the replay chain in one command

- Modules (in `hpc/Phenomenological_finalv1/LindaColloDUP/`):
  `simulate_windows.sh` (login node), `submit_windows_post.sh` (the
  post-processing PBS job), `smoke_test_simulate_windows.py`.
- Purpose (decided by the author on 2026-12-04, D-009: "deliver me the
  bash code to simulate the windows"): one command that simulates the
  parameter sets inferred from the recorded windows and brings them to the
  figures: the replay job of Block 15, then one post-processing job that
  runs the virtual MEA on every replayed run and draws Figures A and B
  (Blocks 16 and 17).
- `simulate_windows.sh`. Usage, in the brian_final environment, from
  anywhere:
  `REFRACTORY_CLAMP=yes DRYRUN=1 bash simulate_windows.sh` (prints
  everything, submits nothing) and
  `REFRACTORY_CLAMP=yes bash simulate_windows.sh` (submits the two jobs).
  - Settings. Everything `launch_replay.sh` reads reaches it through the
    environment, unchanged (REPLAY_TAG, SETS_CSV, QUEUE, NCPUS, WALLTIME,
    N_SEEDS, CONDA_ENV, LIMIT, SIMTIME, C_MAX, REFRACTORY_CLAMP,
    PLAN_EXTRA, SEED_SCAN_TREE, SEED_BASE_OVERRIDE, DRYRUN). Its own:
    POST_QUEUE (cpu), POST_NCPUS (24), POST_WALLTIME (04:00:00),
    RECORDINGS (optional: the recorded-windows folder of Block 16),
    MEA_ARGS (default `--n_side 3 --pitch 60 --edge 25 --fs 10110.09`; an
    empty value also gives this default [final check F3]),
    FIG_ARGS (optional: options for `make_replay_figures.py`, for example
    `--t_skip 2`), PREPARE (0 or 1, default 0).
  - Steps. (1) It checks that its folder holds `launch_replay.sh`,
    `submit_windows_post.sh` and `replay_sets.py`, and that
    `../../MEA Traces/process_campaign.py`,
    `../../MEA Traces/eap_template_library.py` and
    `../../replay_compare/make_replay_figures.py` exist (exit 2
    otherwise); a RECORDINGS folder without
    `recorded_windows_index.csv` exits 2. (2) PREPARE=1, only when the
    folder has no `HPC_main_sweep.py`: it copies the 7 pipeline files of
    `APPLY_LCDUP.txt` step 0 from the parent folder and runs
    `apply_freeze_patch.py` and `apply_box_patch.py`; it never overwrites
    an existing pipeline file (it says what it found and goes on). (3) It
    runs `launch_replay.sh` in the same environment, shows its output,
    and stops with the launcher's exit status when that is not 0. (4)
    Without DRYRUN it reads the replay job id from the launcher's line
    `stop    : qdel <job id>` (exit 4 when there is none), writes the
    settings of the post-processing job to
    `<campaign>/windows_post.env` and submits ONE job,
    `qsub -q POST_QUEUE -l select=1:ncpus=POST_NCPUS,walltime=POST_WALLTIME -W depend=afterany:<replay job id> -v "REPO_DIR=<folder>,POST_ENV=<campaign>/windows_post.env" submit_windows_post.sh`
    (`afterany`, as Block 6's analysis job: it also runs when the replay
    job ended with some runs not ok). (5) It prints both job ids, where the
    outputs will be, and `stop all: qdel <replay id> <post id>`.
  - With DRYRUN=1 it runs the launcher's dry run, prints the qsub line of
    the post-processing job with `<replay job id>` in place of the id, and
    writes no file of its own.
  - `<campaign>/windows_post.env`: lines `KEY=VALUE` (PLAN, CAMPAIGN,
    CONDA_ENV, POST_NCPUS, RECORDINGS, MEA_ARGS, FIG_ARGS, MEA_DIR =
    `<campaign>/mea`); the job reads them as text (no `source`); a value
    may hold spaces and '='; neither qsub's ',' nor quoting is involved.
- `submit_windows_post.sh` (`#PBS -N windows_post`, `#PBS -k eo`; the
  environment block and the prefixed variables (WP_) of
  `submit_campaign_inspect.sh`, Block 14; SKIP_CONDA=1 for tests; DRYRUN=1
  prints the steps and exits). Variables: REPO_DIR and POST_ENV
  (required). Steps, each announced on a line starting with `[windows]`:
  (a) `replay_sets.py verify --plan PLAN` (refreshes
  `replay_index.csv` and `replay_report.txt`); when no run is `ok` the job
  stops, exit 3. (b) Virtual MEA: the template library
  `<MEA_DIR>/eap_library.npz` is built once when absent
  (`eap_template_library.py --out`); then, for each folder
  `sweep_replay_task<kkkk>` of the campaign (the name is exactly
  `sweep_replay_task` followed by digits: a folder Block 15 renamed
  `<name>.partial-<UTC>` holds the runs of an interrupted attempt and is
  never processed nor counted [amendment 5, 2026-12-04, final check F1])
  that holds at least one `topo_*/iter_*.npz`,
  `process_campaign.py --campaign <sweep> --out <MEA_DIR>/<sweep name> --library <library> --workers 1 MEA_ARGS`,
  POST_NCPUS at a time, its output in `<MEA_DIR>/<sweep name>.log`; a
  sweep folder whose every `iter_*.npz` already has its
  `mea_iter_*.npz` is skipped; a sweep whose MEA run fails is counted and
  named, and the job goes on. (c) Figures:
  `make_replay_figures.py --campaign <campaign> --mea <MEA_DIR> --out <campaign>/replay_figures_<UTC> [--recordings RECORDINGS] FIG_ARGS`;
  its failure is exit 3. (d) The last line is
  `[windows] done: <a> of <b> planned runs ok, <c> MEA files, <d> sweep folder(s) with a failed MEA run, figures in <folder>`.
  Exit status: 0 when a = b and d = 0; 1 when the figures were written but
  a < b or d > 0; 2 for a refused start (a missing file or variable); 3 as
  above. Roadmap marker: stage I16, one task.
- Outputs: `<campaign>/mea/sweep_replay_task<kkkk>/topo_00000/mea_iter_0000<s>.npz`
  and `mea_manifest.json` (the files of `process_campaign.py`),
  `<campaign>/mea/eap_library.npz`,
  `<campaign>/replay_figures_<UTC>/` (the files of
  `make_replay_figures.py`), `<campaign>/windows_post.env`.
- Library calls relied on: none of its own (bash; the Python programs of
  Blocks 15 to 17 and of `hpc/MEA Traces/`).
- Custom code: none.
- Test oracles (`smoke_test_simulate_windows.py`; `--sim` adds the
  compiled chain):
  - `bash -n` on both scripts; zero CR bytes; pure ASCII;
  - with a stub `qsub` (records its arguments, prints a job id) and a
    scratch folder built as Block 15's test builds it, on a synthetic sets
    file: DRYRUN=1 prints the launcher's dry-run qsub line and a second
    qsub line holding `-W depend=afterany:<replay job id>`, calls qsub
    zero times and writes no `windows_post.env`; a real launch calls qsub
    exactly twice, the second call holding `-W depend=afterany:` followed
    by the id the stub returned for the first, `REPO_DIR=` and
    `POST_ENV=`; the env file holds the eight keys, MEA_ARGS with its
    spaces and FIG_ARGS as given; without REFRACTORY_CLAMP the script
    exits 3 (the launcher's status) and qsub is called zero times; a
    RECORDINGS folder without its index exits 2 before the launcher runs;
    PREPARE=1 on a folder without pipeline files copies the 7 files and
    applies the two patches, and on a folder that has them changes no
    byte of them;
  - the job with SKIP_CONDA=1 on a fabricated campaign with stub
    `process_campaign.py` and `make_replay_figures.py` programs (they
    record their arguments and write the expected files): the MEA program
    is called once per sweep folder that holds runs, with MEA_ARGS split
    into words; a folder `sweep_replay_task0000.partial-<UTC>` holding
    runs is not passed to it and its MEA files are not counted; a second run of the job calls it zero times; a sweep whose
    stub MEA run fails is named, d = 1 and the exit status is 1; no `ok`
    run: exit 3; the last line has the stated form; the conda stand-in
    whose activation overwrites the job's variable names (Block 14's
    check) does not change the result;
  - `--sim` (Brian2 and a C++ compiler): a real replay of 2 vectors x 2
    seeds (C_MAX 120, SIMTIME 2) run through `submit_replay.sh` with
    SKIP_CONDA=1, then `submit_windows_post.sh` with SKIP_CONDA=1 and the
    real programs: 4 `mea_iter_*.npz`, the Figure A and B files and
    `replay_ifr_stats.csv` exist, the last line reports 4 of 4 runs ok and
    0 failed MEA runs, exit 0;
  - convergence: not a discretisation (skip).
- Data flow: consumes Block 15 (`launch_replay.sh`, `replay_sets.py
  verify`, the campaign layout), `hpc/MEA Traces/` (not specified here)
  and Blocks 16 and 17 (`make_replay_figures.py`); feeds the author and
  the SBI side.
- Confirmed: yes, 2026-12-04 (D-009); reading "the bash code to simulate
  the windows" as this chain, the two-job design and every default are the
  orchestrator's.
- Status: smoke-tested 2026-12-04 [SANDBOX, as Block 18; pandas 3.0.5,
  matplotlib 3.11.2, g++]: `smoke_test_simulate_windows.py` 7 pass, 2 skip;
  with `--sim` 8 pass, 1 skip (a real replay of 2 vectors x 2 seeds through
  both job scripts with SKIP_CONDA=1 and a stub qsub: 4 of 4 runs ok, 4 MEA
  files, Figures A and B). Skipped: davinci (qsub and its `afterany`
  dependency, module and conda, the roadmap marker), the real sets file,
  180 s runs, recorded windows.
  Run on davinci 2026-12-04 (main b369983, the folder's pipeline copy
  refreshed to the 38-D root): 112 of 112 runs ok (4 silent, 95 active, 13
  high, 0 saturated), 120 Figure A files, 2 Figure B files,
  `replay_ifr_stats.csv`, without RECORDINGS [USER: the report and the
  outputs uploaded, inspected in the chat]. The dry run first refused the
  folder's 37-D copy (D-006), as the driver should; APPLY_REPLAY R0 now checks
  it.
  Integration-tested 2026-12-04, report
  `specs/test_reports/2026-12-04_1700_incremental.md` (PASS WITH ISSUES; its
  one MINOR finding, F1, fixed by amendment 5 and re-run by the implementer
  and the orchestrator, not by a second tester).

### Block 20: export_recorded_windows, the real windows of the LindDUP wells

- Modules (in `hpc/replay_compare/`): `export_recorded_windows.py`,
  `submit_recorded_windows.sh` (PBS job: export, then the figures),
  `smoke_test_recorded_export.py`.
- Purpose (D-012, the author 2026-12-04: "I need to see the real windows on
  which these simulated recordings are taken from"): write the recorded
  windows of SBI's LindDUP real bank in the format Block 16 reads
  (`recorded_windows_index.csv`, one npz per window), from the raw rasters,
  so that Figures A and B show the recording next to the replay.
- Identity of a window [SBI CODE, Sbi-extractor `export_windows/bank_real.py`]:
  (well, subregion, window_idx), with well = the position of the well in the
  cohort manifest's `wells` list (all 35 wells, the excluded ones included);
  batch = the index of the well's plate folder (the second component of its
  `out_dir`, `<class>/<plate folder>/<well>`) among the sorted set of plate
  folders of every manifest well; subregion s = the archive
  `<extract_root>/<out_dir>/trace_subregion_<ss>.npz`; window j = samples
  [j W, (j + 1) W) of that archive's stored trace, W = round(t_win_s /
  w_size), for every j with (j + 1) W <= K (K the trace's length): the times
  [j t_win_s, (j + 1) t_win_s) of the recording.
- Electrodes of subregion s: the members of the s-th subregion returned by
  the extractor's `partition_subregions` (imported from `--sbix_dir`,
  `extractor/channel_subset_extraction.py`, with `load_ptrain_folder`,
  `validate_grid`, `_rowcol`, `mean_firing_rates`), called as
  `extract_channel_subsets` calls it, with the well's `traces_meta.json`
  values (n_subsets, electrodes_per_subset, mfr_threshold, mfr_max when
  recorded, fs_raw, index_base, grid_width, ptrain_format, ptrain_varname,
  ptrain_name_pattern when recorded) on the raw folder `source_folder`.
  Slot c in [0, 9) of a window is the c-th member (centre first).
- Inputs (options): `--manifest` (default
  `/davinci-1/home/ldellamea/Deep Summary Network/Deep_bio/extracted_v2/cohort_manifest.json`,
  read with the extractor's `cohort_manifest.read_manifest`, which checks its
  `.sha256`), `--cohort_map` (default
  `/davinci-1/home/ldellamea/SBI/hpc/pipeline/projects/linddup/linddup_cohort_map.csv`;
  columns out_dir, include; a well with include != yes is never exported),
  `--replay_index` (a campaign's `replay_index.csv`, Block 15: its wells,
  conditions, batches and source windows), `--sbix_dir` (default
  `/davinci-1/home/ldellamea/repos/Sbi-extractor`), `--sbi_hpc_dir` (default
  `/davinci-1/home/ldellamea/SBI/hpc`; set as SBI_HPC_DIR when that is not
  set: the extractor's `cohort_config` imports SBI's `hpc/dsn/cohort.py`
  through it [found in check 2, 2026-12-04]), `--out` (required, a new
  or empty folder), `--t_win_s` (180), `--only_source` (export only the
  replay index's source windows), `--wells` (comma list, default every well
  of the replay index), `--workers` (default 1).
- Checks, per well, all before anything of the well is written; a failing
  well is REFUSED (named, with the check and the numbers), nothing of it is
  written, the others go on:
  (m1) the well's manifest class is `control` and the replay index says
  `control`, or it is `pathological` and the index says `DUP`; (m2) the
  replay index's batch equals the computed batch; (m3) the cohort map
  includes the well; (r1) the raw folder's n_samples equals the record's
  `n_samples_raw`, its electrode count equals `n_present`; (r2) the
  recomputed discarded set equals the record's `discarded` and the
  recomputed centres equal the record's `centers`, in order; (r3) for every
  subregion s, the IFR of its members over [0, K w_size), computed with
  Block 16's `ifr.ifr` (bin w_size, sigma gaussian_window / w_size bins,
  mode reflect, truncate 4, per-electrode mean, before division by the bin),
  matches the archive's stored trace: |ours - stored| <= 1e-4 max(stored)
  + 1e-6 at every sample [the stored trace is float32 (relative spacing
  1.2e-7) and both are sums of the same terms; 1e-4 leaves room for the
  summation order and the histogram's closed last bin]; (r4) for every
  exported window, the window's own IFR (from its exported spikes) matches
  the stored samples [j W + b, (j + 1) W - b) with b = ceil(4 sigma) bins
  (the kernel's reach: the window's edges are smoothed without their
  neighbours), same tolerance. A replay-index window outside the archive's
  windows is refused (m4).
- Outputs, in `--out`: `w<well>/s<ss>_win<j>.npz` with det_t (float64, s
  from the window start, in [0, t_win_s)), det_ch (int16, slot 0-8),
  duration_s = t_win_s, n_electrodes = 9, electrodes (int64 (9,), the
  members' linear indices), t0_s = j t_win_s; `recorded_windows_index.csv`
  with Block 16's columns (well, condition, subregion, window_idx, file) and
  batch, out_dir, t0_s, electrodes (space-separated), n_spikes,
  check_r4_maxdev, is_source (1 when a replay set names the window);
  `export_report.txt`. Last line:
  `[recorded] wrote <n> window(s) of <w> well(s); <r> well(s) refused` ;
  exit 0 when r = 0, 1 otherwise (the windows of the accepted wells are
  written in both cases), 2 for a refused start (a missing input, a
  non-empty `--out`).
- `submit_recorded_windows.sh` (`#PBS -N recorded_windows`, `#PBS -k eo`,
  the environment block of `submit_windows_post.sh`, prefix RW_, SKIP_CONDA,
  DRYRUN): variables CAMPAIGN (required), REPO_DIR (required: the clone's
  `hpc/replay_compare`), OUT (default `<CAMPAIGN>/recorded_windows`),
  WORKERS (default the job's cores), EXPORT_ARGS, FIG_ARGS. Runs the export
  (`--replay_index <CAMPAIGN>/replay_index.csv`), then, when at least one
  window was written, `make_replay_figures.py --campaign <CAMPAIGN> --mea
  <CAMPAIGN>/mea --recordings <OUT> --out <CAMPAIGN>/replay_figures_<UTC>_rec
  FIG_ARGS`. Last line `[recorded-job] export exit <a>, figures exit <b>,
  figures in <folder>`; exit = the export's exit when the figures succeeded,
  3 when they failed or no window was written.
- [amendment 1, 2026-12-04, D-013 [USER]: on many cores] Module
  `launch_recorded_windows.sh` (login node) added. `export_recorded_windows.py`
  gains `--part --well_rank K` (export only the K-th well, 0-based, of the
  sorted wells of the replay index, into `w<well>/` and
  `parts/w<well>.json` = the well's result: well, ok, reason, rows, lines;
  `--out` may be non-empty, `w<well>/` must not exist, else exit 2) and
  `--merge` (no export: reads `parts/w<well>.json` for every well of the
  replay index, a well without a part is refused "no part", then writes
  the index, the report and the last line exactly as a single run).
  `submit_recorded_windows.sh` gains MODE: all (as before), part (WELL_RANK,
  default PBS_ARRAY_INDEX; last line `[recorded-job] part <k>: export exit
  <a>`, exit = the export's) and merge (merge, then the figures, as all).
  The launcher counts the replay index's wells N (N >= 2), refuses a
  non-empty OUT or a comma in a setting, then submits
  `qsub -q QUEUE -N rw_part -J 0-(N-1) -l select=1:ncpus=PART_NCPUS:mem=PART_MEM -l walltime=PART_WALLTIME -v ...,MODE=part,WORKERS=1`
  (defaults 2 cores, 8gb, 00:30:00: SBI's per-well extraction job) and
  `qsub -q QUEUE -N rw_merge -l select=1:ncpus=MERGE_NCPUS:mem=MERGE_MEM -l walltime=MERGE_WALLTIME -W depend=afterany:<array id> -v ...,MODE=merge`
  (8, 32gb, 01:00:00); prints both ids and `stop all : qdel <array> <merge>`;
  DRYRUN=1 prints both lines and submits nothing. Oracles added: the parts
  of every well merged give an index byte-identical to the single run; a
  missing part is refused "no part" (exit 1); a part on an existing well
  folder exits 2; the launcher with a stub qsub (DRYRUN; then exactly two
  calls, the second depending on the first's id); the job's MODE=part and
  MODE=merge.
- Library calls relied on: the extractor's functions named above
  (Sbi-extractor, not a package: imported from `--sbix_dir`); numpy,
  pandas; Block 16's `ifr`, `containers`, `loading`.
- Custom code: none of numerical substance (slicing of spike times; the IFR
  is Block 16's, the partition the extractor's).
- Test oracles (`smoke_test_recorded_export.py`; needs the Sbi-extractor
  and SBI clones for the fixture, skipped with the reason otherwise):
  - fixture: 2 raw wells (one per class, index_base 1, 48-wide grid, 100
    electrodes, Poisson spikes with distinct rates, 1 of them below 0.1 Hz)
    written as `ptrain_<k>.mat` rasters; the archives written by the REAL
    `run_channel_subset_extraction.py --mode per_region_single`; a manifest
    with its `.sha256`; a cohort map; a replay index naming 3 source
    windows; t_win_s 2 on 6.1 s recordings (3 windows per subregion);
  - known answer: every exported spike equals a planted spike of the
    member electrode (sample index / fs_raw - t0) and every planted spike
    of a member inside the window is exported;
  - contract: Block 16's `read_recorded_index` and `load_recorded_window`
    read every row; 2 wells x 9 subregions x 3 windows = 54 rows; the
    replay's 3 source windows have is_source 1;
  - refusals: an archive whose centres are permuted (r2), a stored trace
    rolled by one bin (r3), a replay index with a wrong batch (m2) or a
    wrong condition (m1), a well left out by the cohort map (m3), a source
    window past the archive (m4): each refuses that well only, exit 1;
    a non-empty `--out`: exit 2;
  - determinism: two runs give byte-identical index files;
  - the job script with SKIP_CONDA=1 and stub programs; `bash -n`; bytes.
- Data flow: consumes the SBI side's files on davinci (manifest, archives,
  raw rasters, cohort map), the extractor's code, Block 15's
  `replay_index.csv`; feeds Blocks 16 and 17.
- Confirmed: yes, the request (D-012); the route, the checks and the
  export of all windows are the orchestrator's (D-012).
- Status: smoke-tested 2026-12-04 [SANDBOX: Python 3.13.18, numpy 2.5.3,
  pandas 3.0.5, scipy 1.18.1; Sbi-extractor feat/real-arm-parity 78ec33a,
  SBI main 503812b]: `smoke_test_recorded_export.py` 7 pass, 1 skip
  (convergence); worst |window IFR - stored trace| 5.3e-08; the six
  refusals each refuse their well only; the job's export ran and its figure
  step failed as expected on the fixture campaign (exit 3). Blocks 16-17
  regression: 6, 8 and 25 passed. Written inline by the orchestrator (one
  block, directive 6); no independent tester run. Not run here: the real
  manifest, archives and rasters on davinci (their record keys are read from
  the extractor's code, not from the files), the PBS job.
  Amendment 1 smoke-tested the same day: 9 pass, 1 skip (test_parts,
  test_launcher added).

### Block 21: the synaptic sweep, a quick check (D-014, D-015)

- Modules (in `hpc/Phenomenological_finalv1/LindaColloDUP/`): `synaptic_sweep_sets.py`, `synaptic_sweep_analysis.py`, `smoke_test_synaptic_sweep.py`; and Block 15 amendment 4 in `replay_sets.py`: a set_id may end in `__<suffix>` (`[A-Za-z0-9_.-]+`), and an optional `seed_master` column sets a vector's seed_master (all rows of one vector must agree, else the plan is refused), so a vector runs on its base vector's replay topology and run seeds.
- `synaptic_sweep_sets.py --sets S --base_plan P --lib_dir . --out_dir D [--n_chunks 8]`: for every row of S and every axis a of U_0_ar, U_max, Omega_f_ar, x0, Omega_d, U_0_sr, Omega_f_sr, 5 levels x_l = exp(ln lo_a + l (ln hi_a - ln lo_a) / 4), l = 0..4, over campaign n01's box (lo_a, hi_a) (U_0_ar [1e-4, 0.05], U_max [0.1, 1], x0 [0.05, 0.5], U_0_sr [0.1, 1], the three Omega [0.1, 4.5] 1/s); the row's params37 and theta37 (ln x_l) of a, its named column and u_a are set, set_id `<set_id>__<a>_l<l>`, seed_master = the base set's in P; extra columns sweep_base, sweep_axis, sweep_level. Rows go to chunk (rank of the base seed_master) mod n_chunks: `D/synsweep_c<k>.csv`, `D/synsweep_manifest.json`.
- Each chunk is a replay campaign (`simulate_windows.sh`, REPLAY_TAG synsweep_c<k>, N_SEEDS 3, FIG_ARGS "--no_fig_a --no_fig_b": the post job's verify, virtual MEA and `replay_ifr_stats.csv`).
- `synaptic_sweep_analysis.py --campaigns GLOB --out OUT`: per run (status ok, one row per sweep folder x iteration) mean_FR_Hz, frac_active, `burst_metrics.compute_all`'s pr_burst_rate_per_min, pr_burst_dur_mean_s, pr_nibi_mean_s, pr_nibi_cv, pr_frac_spikes_outside_burst (neuron raster), and mean_hz, q05_hz, q50_hz, q95_hz, max_hz (the campaign's latest `replay_ifr_stats.csv`); per base x axis x read-out y: `scipy.stats.f_oneway` over the levels (y = log10(x + 1e-3) except frac_active, pr_nibi_cv, pr_frac_spikes_outside_burst), q = `scipy.stats.false_discovery_control` over the tests of each read-out, size = 10^(max - min) of the level means (fold) or max - min (linear); effect = q < 0.05 and fold >= 1.2 or |size| >= 0.05. Writes runs.csv, effects.csv, summary.csv (per axis x read-out: vectors, effects, share, median and max size), effects_heatmap.png (share per axis x read-out), report.txt; last line `[synsweep-analysis] <n> runs, <t> tests, <e> effects; summary in <out>`.
- Library calls relied on: scipy.stats.f_oneway, scipy.stats.false_discovery_control, burst_metrics.compute_all (Block of the root pipeline), Block 16's loading.
- Custom code: none of numerical substance.
- Test oracles: `smoke_test_synaptic_sweep.py`: the levels (ends, even log spacing, U_0_sr box); set_id parsing; a planted table (one axis with a 1.5-fold step per level, one null axis, 3 seeds, noise 0.1 in ln): every planted test flagged, false discoveries <= 10 % of discoveries (BH bounds the share, not the count). Convergence: not a discretisation.
- [amendment 1, 2026-12-04, D-016] The generator takes `--bases` (set_ids),
  `--axes`, `--box LO HI` (one axis) and `--n_levels`, for the pilot of
  D-016 (one vector, Omega_d over [0.02, 0.05] 1/s); checked in the sandbox:
  5 rows, a plan of 5 vectors x 3 seeds on the base seed_master, and one
  2 s run at Omega_d = 0.02 1/s ok (the freeze notes it is outside the box).
- Status: smoke-tested 2026-12-04 [SANDBOX]: `smoke_test_synaptic_sweep.py` 3 pass (28 discoveries, 1 on the null axis); `smoke_test_replay.py` 10 pass, 2 skip after amendment 4; the chain run for real on a scratch copy: the generator on the synthetic sets (2,100 rows, 56 base vectors), a plan of 1 base vector x 2 axes x 5 levels with checks (a)-(c) passed and every vector on the base seed_master 5000, 20 of 20 runs ok (2 s, c_max 120 um), every level with the same two run seeds, the analysis writing its five files (electrode statistics absent there: no virtual MEA run in the scratch check). Quick check by the user's word (D-015): no independent tester. Not run on davinci.

### Block 22: the LindaColloDUP_Full campaign package (D-017)

- Modules (in `hpc/Phenomenological_finalv1/LindaColloDUP_Full/`): copies of GiuliaGate's package (Block 9 and its amendments) renamed `launch_LCF.sh`, `submit_LCF.sh`, `smoke_test_lcf.py`, `APPLY_LCF.txt`, with `prior_config.tsv`, `apply_prior_patch.py`, `apply_freeze_patch.py`, `seed_alloc.py`, `.gitignore`; new `pilot_report.py`.
- Purpose: campaign `lcdup15_rho1700_full_f01` of D-017 (the full model on LindaColloDUP's culture, 22 free axes, conn_prob and the contact gate per network) and its prior-predictive pilot.
- [2026-12-22, Block 29, D-039] The next campaign of this package: the astrocytes' new default (FM, no exogenous flux), I_bias fixed and O_N [0.001, 0.1], so 21 free axes (LOG_PARAMS 19 of them), tag `lcdup15_rho1700_full_fm01`; `submit_LCF.sh`'s by-hand default tag was GiuliaGate's by mistake and is now this one. Campaign f01 ran the former model. Smoke-tested [SANDBOX]: `smoke_test_lcf.py` 41 passed, 1 skipped; 46 passed with `--sim`.
- Differences from Block 9, all else as there:
  - `prior_config.tsv`: the 22 free rows and boxes of D-017 (Sigma [1, 15] lin, gbarA [0.01, 10], delta_gA [0.005, 30], tauA [3, 20000], U_0_ar [1e-4, 0.05], U_max [0.1, 1], U_0_sr [0.01, 1], Omega_f_sr and Omega_f_ar [0.1, 4.5], Omega_d [0.02, 4.5], alpha_syn [0.1, 1], g_ampa and g_nmda [0.01, 20], x0 [0.05, 0.5] [corrected 2026-12-22: x0 [0.01, 0.5], D-031, for the campaign that follows `lcdup15_rho1700_full_f01`, which ran with [0.05, 0.5]; the row is the eighth that differs from the registry, and `smoke_test_lcf.py` and `APPLY_LCF.txt` say so; the tag in `launch_LCF.sh` is still f01's and is changed when the next launch is decided], O_G [0.1, 10], Omega_G [0.001, 0.1], I_bias [0.3, 1], F [0.1, 10], U_A [0.1, 0.9], G_T [50, 1000], O_N [1e-4, 1], g_sic [4, 400]; conn_prob [0.01, 0.4]; stoa_gate_p [0.2, 1]); the fixed rows unchanged.
  - `apply_prior_patch.py` (MARK `[LindaColloDUP_Full box 2026-12-04]`): the scale column of a free row is required and authoritative: equal to the rule (log iff low > 0 and high/low >= 10), or `lin` over a rule `log`, which inserts `LOG_PARAMS.discard(k)   # <MARK> <name> stays linear (prior_config.tsv scale lin)` right after the closing `}` of `LOG_PARAMS = {`; `log` over a rule `lin` is refused; `--check-applied` also requires every such line once and prints "linear against the rule: <names>"; a discard line of the MARK not asked for is refused.
  - `launch_LCF.sh`: C_MAX 350, DENSITY = DENSITY_ASTRO = 850 (Nn = Na = 104), CAMPAIGN_TAG lcdup15_rho1700_full_f01, QUEUES cfd:192:1 and cpu:48:7, TARGET 600000, banner line "kept linear    : <names>"; `PILOT=1`: QUEUES cpu:48:1, N_TOPOLOGIES_WORKER 4, TARGET 192, HEADROOM_PCT 100, WALLTIME 06:00:00 (PILOT_WALLTIME), tag `<tag>_pilot` (one task, no -J); PILOT other than 0 or 1 exits 2.
  - `submit_LCF.sh`: defaults C_MAX 350, DENSITY and DENSITY_ASTRO 850; PBS name lcf_campaign; the roadmap marker only when LCF_ROADMAP_STAGE is set (no stage yet).
  - `pilot_report.py CAMPAIGN [--csv]`: every `sweep_*/topo_*/iter_*.json` (frac_active, mean_FR_Hz, conn_prob), failures from `_failures.jsonl` and unreadable sidecars; class per run (D-004: silent frac_active < 0.1, saturated rate >= 300 Hz, high > 20 Hz, active); shares overall and per conn_prob third; rate quantiles; wall time per topology from file times (max iter mtime - min mtime of the other files of the topology); last line `[pilot] <n> runs: silent <a> %, active <b> %, high <c> %, saturated <d> %; <f> failed`.
- Test oracles: `smoke_test_lcf.py` G1-G8 updated to these values (22 free axes; the 7 boxes that differ from the registry [corrected 2026-12-22: 8, with x0]; Sigma linear by the override with its discard line; LOG_PARAMS 19 of the 22; cfd 192 x 1 and cpu 48 x 7; 850/850; PILOT=1 one cpu job with 4 topologies; the discard line removed fails --check-applied); `apply_prior_patch.py --self-test` adds the override checks; `pilot_report.py` checked on a fabricated campaign (classes, a failure counted).
- Status: smoke-tested 2026-12-04 [SANDBOX]: self-test PASS; `smoke_test_lcf.py` 38 passed, 1 skipped; with `--sim` 41 passed (2 runs of 2 s, Full, 120 um, no NaN in neurons or astrocytes); the dry run printed 48 cfd and 332 cpu tasks; `pilot_report.py` on a fabricated campaign: the expected class shares. Written inline by the orchestrator (one package); no independent tester. Not run on davinci. [2026-12-22: with the x0 box of D-031 the count with `--sim` is 42 passed (final check S3); the fallback of `submit_LCF.sh` for CONN_PROB_LO, used only when the worker is submitted by hand, was 0.05 (GiuliaGate's) and is 0.01 (D-017; final check F6, D-036).]
- Status for the rerun [2026-12-22, D-043, SANDBOX; the merged branch at bd584b0: `main`'s Block 29 with its amendment 1 and rule A]. `APPLY_LCF.txt` v3: the campaign `lcdup15_rho1700_full_fm01` runs with rule A as well; step 0 has a variant from a clone of `sci/async-receptors`, step 2b stops if the folder's library lacks the rule, step 6 reads the pilot's record keys and its astrocytes (Block 25's `astro_inspect.py`, which works on this package's folders). Steps 0 to 5 rehearsed in a fresh clone of the branch with a stub qsub: every expected line as written (21 free axes, x0 [0.01, 0.5], "astrocytes : calcium set FM, exogenous IP3 flux off", 48 cfd and 332 cpu tasks; the pilot one cpu job with 4 topologies). Mini-pilot, the first runs with the new astrocytes and rule A under this prior: `submit_LCF.sh` run by hand with the launcher's variables, 6 topologies x 2 draws = 12 runs of 30 s at the campaign's size (Nn = Na = 104, 350 um): 12 of 12 ok, no failure, records `async_receptor_scheme` ruleA-v1-2026-12-22, `astro_set` FM, `astro_exo_flux` off. `pilot_report.py`: silent 8.3 %, active 41.7 %, high 50.0 %, saturated 0 %; mean rate per neuron, median 20.4 Hz, q95 88.3 Hz, max 99 Hz. `astro_inspect.py` (event: calcium of an astrocyte crossing 0.2 uM upwards, 2 to 30 s): 6 of 12 runs with 10 % or more of the astrocytes having an event, in those a median of 88.5 % of the astrocytes and 2.08 events per astrocyte per minute; none without any event. Cost: 1.18 to 6.49 s of run time per simulated second (median 3.9), growing with conn_prob, 34 s of compilation per run; extrapolated to 180 s, 4.1 to 20.1 min per run, mean 0.204 core-hours on the sandbox's core (the former model on davinci: 0.157 to 0.271). Twelve runs are a first look, not shares to rely on. Not done: 180 s runs, davinci, the pilot of step 5.

### Block 25: astro_inspect, the astrocytes' event activity in a Full-mode campaign (D-026)

- Modules (in `hpc/Phenomenological_finalv1/`): `astro_inspect.py`
  (configuration, loading, analysis, report text; CLI),
  `astro_inspect_plots.py` (the figure only), `submit_astro_inspect.sh` (the
  PBS job), `smoke_test_astro_inspect.py`.
- Purpose (decided by the author on 2026-12-22, D-026): a brief look at what
  the astrocytes do in the simulations of a finished or stopped Full-mode
  campaign, from the events saved with every run. First use: GiuliaGate,
  `campaign_cadex_hhgap_clamp_v1`. The calcium and the releases of a
  re-simulated sample, the dependence on O_N, I_bias and F, and example
  rasters were offered and not chosen.
- Notation. Campaign C, tasks `sweep_*`, topologies `topo_<NNNNN>`, runs
  `iter_<NNNNN>` as in Block 14. For run n: N_a(n) astrocytes and T(n)
  simulated seconds (`Na`, `simtime_s` of the run's `topology_meta.json`);
  an event (t, a) of astrocyte a at time t is an upward crossing of
  C_osc = 0.2 uM by its calcium C_a (the threshold of the group `Astrocyte`,
  refractory while C_a > C_osc; `spk_A_t` in s, float32, and `spk_A_i`,
  0 <= a < N_a(n), int32, of the run's npz). With t_0 = 2 s:
  - K(n, a) = the number of events of astrocyte a at times t >= t_0;
  - r(n) = (1 / (N_a(n) (T(n) - t_0))) sum_a K(n, a), the event rate per
    astrocyte [1/s; also printed per minute, 60 r(n)];
  - p(n) = (1 / N_a(n)) sum_a 1[K(n, a) >= 1], the share of the astrocytes
    with at least one event; every astrocyte counts, linked to a synapse or
    not.
  r(n) and p(n) are the outcomes `astro_rate_win_hz` and `astro_frac_active`
  of the range check, computed by its own function
  (`hpc/range_check/range_analysis.py`, `astro_window_metrics`) with its own
  constants (`CFG['t_skip']` = 2 s, `CFG['silent_frac_active']` = 0.1): one
  definition for both (Block 6).
- Classes (D-026, the range check's rule): astro-silent, p(n) < 0.1;
  astro-active, p(n) >= 0.1. Reported beside them: the runs with no event at
  all in the window (p(n) = 0, a subset of astro-silent).
- What the classes do not say, printed in the report: an event needs an
  upward crossing, so calcium that stays above C_osc for the whole window (a
  plateau) gives no event, and an astro-silent run may hold quiescent
  astrocytes, astrocytes in a plateau, or both. The gliotransmitter releases
  (upward crossings of C_Theta, 0.5 uM in GiuliaGate) are not saved by the
  sweep and not reported.
- Runs analysed: every run with a sidecar `iter_*.json` (the sweep writes it
  after the npz) in a topology whose runs all left one (state complete of
  `campaign_inspect.scan_tree`, Block 14 and D-005), or whose completeness
  cannot be judged (unknown). Runs of partial topologies are left out and
  counted. A run whose npz cannot be read, lacks the two arrays, or holds an
  index outside [0, N_a) or a time outside [0, T] is left out and counted,
  never dropped silently (the first five are named in the report, the first
  20 in the JSON).
- Statistics: number and share of each class over the analysed runs;
  quantiles of r(n) and p(n) at 0.05, 0.25, 0.5, 0.75, 0.95 (`numpy.quantile`,
  default linear method) over all analysed runs and over the astro-active
  ones; histogram of log10(r(n) / (1/s)) over the runs with r(n) > 0, bins of
  0.1 decade on [-4.5, 0.5], per class (runs outside the range and runs with
  r(n) = 0 counted apart); histogram of p(n), 20 equal bins on [0, 1], the
  last one closed (`numpy.histogram`; 0.1 is a bin edge).
- Inputs: the folder tree of C (`job_args.json`, `topology_meta.json`, the
  listings, the npz arrays above). No index is needed; nothing is written
  outside the output folder.
- Outputs, in `--out` (default `<C>/astro_inspect_<UTC>/`, inside the campaign
  folder, which git ignores): `astro_report.txt` (also printed),
  `astro_summary.json` (every number of the report, the histograms, the
  thresholds, the inputs), `astro_runs.csv.gz` (one row per analysed run:
  task, topo_idx, iter_idx, n_astro, simtime_s, n_events (the whole run),
  n_events_window, astro_rate_win_hz [1/s], astro_frac_active, astro_silent;
  sorted by task, topo_idx, iter_idx), `fig_astro_activity.png` (left:
  histogram of p(n), right: histogram of r(n) over the runs with an event;
  both by class).
- Public API (`astro_inspect.py`): `AstroInspectConfig` (frozen dataclass);
  `list_jobs(campaign, tree) -> list` of (task, topo_idx, folder);
  `read_topology(job, t_skip_s) -> (rows, problems)`; `build_table(jobs,
  workers, cfg) -> (DataFrame, problems)`, a problem being (path, reason,
  runs left out); `summarize(table, tree, problems, cfg) -> dict`;
  `format_report(summary) -> str`; `main(argv) -> int` (0 done; 2 no such
  folder, not a Full-mode campaign, or no run to analyse).
  `astro_inspect_plots.py`: `write_figure(summary, out_dir) -> path`, which
  plots the counts the summary holds and computes nothing.
- Job: from the root folder of the clone, `qsub -q intel
  submit_astro_inspect.sh`; CAMPAIGN (default
  `GiuliaGate/campaign_cadex_hhgap_clamp_v1`), OUT, CONDA_ENV (default
  brian_final) through `-v`; `#PBS -l select=1:ncpus=48`, walltime 2 h
  (`[orchestrator]`: the read time of the campaign's npz files on davinci is
  not measured), one reading process per core of the job (outside a job
  WORKERS, default 4). DRYRUN=1 prints the plan and runs nothing;
  SKIP_CONDA=1 (tests outside davinci) uses `python3` on PATH.
  The environment block and the `AI_*` variables follow Block 14's job
  (nothing set before the activation is read after it unless it is an `AI_*`
  variable). No roadmap marker: the author declined a stage (D-026).
- Library calls relied on: `numpy.load` on a zip archive (reads only the
  arrays asked for), `numpy.quantile`, `numpy.histogram`,
  `multiprocessing.Pool`, `pandas.DataFrame.to_csv`, matplotlib (Agg).
- Custom code: none of numerical substance (the metrics are Block 6's, the
  topology states Block 14's).
- Test oracles (`smoke_test_astro_inspect.py`): a synthetic campaign in the
  sweep's layout (two tasks, k = 4 and k = 2, N_a 108 and 20; complete,
  partial and unstarted topologies) whose runs sit on every edge of the rule:
  no event; events before 2 s only; an event at exactly 2 s (counted); 10 of
  108 astrocytes (silent) and 11 of 108 (active); 2 of 20, p(n) = 0.1 exactly
  (active); a periodic run of known rate. Expected: K, r, p and the class of
  each run known by construction (exact, or 1e-12 relative for the
  quotients, float64 roundoff); every run equal to a brute-force count that
  shares no code with the module, on random event lists too; a damaged npz
  counted and named; a task without `job_args.json` kept as unknown; one and
  three reading processes give the same table; a
  Neuronal campaign, an empty folder and a missing one refused with exit 2;
  the job script under DRYRUN=1, for real with SKIP_CONDA=1, and through a
  stand-in conda that overwrites variables (as Block 14's test).
- Data flow: consumes the sweep tree of `HPC_main_sweep.py`, `scan_tree` of
  Block 14 and `astro_window_metrics` of Block 6; feeds the author's reading.
- Confirmed: yes, 2026-12-22 (D-026: the view, the rule, the place, no
  roadmap stage); the quantiles, bins, file names, walltime and the handling
  of unreadable runs are the orchestrator's.
- Status: smoke-tested 2026-12-22 [SANDBOX: Python 3.13.18, numpy 2.5.3,
  pandas 3.0.5, scipy 1.18.1, matplotlib 3.11.2]:
  `smoke_test_astro_inspect.py` 9 pass, 1 skip (convergence: not a
  discretisation); ten faults planted one at a time (the class limit, the
  window's start and its closed end, the rate's denominator, partial
  topologies, silent drops, the row order, the index range, the quantiles'
  group, a variable read after the activation), each caught. On the output of
  the real GiuliaGate worker (a scratch copy patched as `APPLY_GG.txt` steps 0
  and 4; 6 networks x 4 prior draws, 108 + 108 cells, 30 s): 24 of 24 runs
  analysed, the event counts equal to the sidecars' `n_astrocyte_events` in
  all 24, no two events of one astrocyte closer than 4.3 s (no chatter at the
  threshold); 13 runs astro-silent, 9 of them without any event. What those
  runs' calcium does: section 8, 2026-12-22. Written inline as one block; no
  independent tester. Not run on davinci (the queue, brian_final, the read
  time of the campaign). [corrected 2026-12-22, 15:42] Run there once: job
  2132714 (dvnode084, 48 processes; brian_final, numpy 2.5.2, pandas 3.0.5) on
  `campaign_cadex_hhgap_clamp_v1`: 352 tasks, 16,641 complete networks,
  798,768 runs read in 187 s, none unreadable, the 299 runs of 15 partial
  networks left out; output in the campaign folder,
  `astro_inspect_20261222T143358Z/` [CLUSTER: the report, pasted by the
  author]. Its numbers and how to read them: section 8, the last item.

### Block 26: asynchronous release opens the postsynaptic receptors (rule A)

- Numbering [2026-12-22 16:20]: this entry was written as Block 23, and Block
  27 as Block 24, in a branch that was not pushed; Blocks 23 and 24 are the
  window replays' (branch `sci/dup15div35-replay`) and Block 25 is
  `astro_inspect`, so the two were renumbered before the first push. Commit
  subjects and messages to the author before that time use 23 and 24. The two
  begin markers below carried "(SPEC Block 23)" until then and carry no
  number now, so that a renumbering cannot touch code; no copy outside this
  branch ever held the earlier markers.

- Modules: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` (the two marked
  blocks of this entry and nothing else in the file) and
  `hpc/Phenomenological_finalv1/smoke_test_async_receptors.py`.
- Purpose (decided by the author: D-029, D-030, D-031; the handoff of
  2026-12-22 from the paper project). Until commit 5ce9071 the receptor
  variables of a synapse were incremented only by the presynaptic-spike code:
  an asynchronous quantum added glutamate to the cleft (`Y_S`, `Y_A`) and
  depleted the pool (`x_S`) but opened no receptor. From this block on, every
  time step in which a synapse releases at least one asynchronous quantum
  gives its receptors the same Hill increment as a presynaptic spike does
  (rule A), for the AMPA open fraction and for the NMDA reservoir. The rule
  replaces the earlier behaviour outright: there is no argument and no switch
  (D-030 point 5). Confirmed: yes (2026-12-22) for the rule, the two receptor
  types, the order when a quantum and a spike share a step, and the outright
  replacement; the form of the code (the gate, the markers) is the
  orchestrator's (D-032).
- Notation. s indexes the synapses of the `Synapses` group `Synapse`
  (s = 1, ..., N_syn). Time is discrete: t_n = n dt, n = 0, 1, 2, ...,
  dt = 0.05 ms (`defaultclock.dt`). For each synapse s:
  x_s(t) in [0, 1], the available fraction of the vesicle pool (`x_S`,
  dimensionless); x0_s in (0, 1], the fraction of the pool released by one
  asynchronous quantum (`x0`, dimensionless; a per-synapse parameter, the same
  for all s in a run); u^ar_s(t) >= 0, the asynchronous release rate per
  quantum (`uar`, 1/s); n^ar_{s,n} in {0, 1, ..., floor(x_s(t_n) / x0_s)}, the
  number of asynchronous quanta synapse s releases in step n, drawn once per
  step from Binomial(floor(x_s(t_n) / x0_s), u^ar_s(t_n) dt) by the sampler
  passed to `Neuronal_Network` (`nar` = n^ar_{s,n} / dt, 1/s, constant over the
  step); Y_s(t) >= 0, the glutamate concentration the receptors read (`Y_S`,
  declared in mole in the code, read as a concentration: 1 mmole = 1 mM);
  Omega_c > 0, its clearance rate (`Omega_c`, 500 /s); rho Y_T, the
  concentration a release of the whole pool adds (`rho` 0.005 times `Y_T`
  6000 mM = 30 mM); r^AMPA_s(t) in [0, 1], the AMPA open fraction
  (`r_ampa`); x^NMDA_s(t) in [0, 1], the NMDA reservoir (`x_r_nmda`), which
  the NMDA open fraction r^NMDA_s(t) (`r_nmda`) follows; for a receptor type
  R in {AMPA, NMDA}, EC50_{R,s} > 0 (`EC50_ampa`, `EC50_nmda`, same unit as
  Y_s) and n_{R,s} > 0 (`n_ampa`, `n_nmda`) its half-activation concentration
  and Hill exponent, and for y >= 0

      H_{R,s}(y) = (y / EC50_{R,s})^{n_{R,s}} / (1 + (y / EC50_{R,s})^{n_{R,s}}).

- Equations. Within step n Brian2 executes, in this order: (i) the draw of
  n^ar_{s,n} from the state at t_n (slot `before_start`); (ii) the state
  update of every synapse variable from t_n to t_{n+1} (slot `groups`,
  exponential Euler); (iii) rule A (slot `after_groups`); (iv) the threshold
  test of the neurons and, for each synapse whose presynaptic neuron spiked in
  step n, the presynaptic-spike code (slots `thresholds` and `synapses`, no
  delay), which is unchanged. Write v^-_{s,n} for the value of a variable v of
  synapse s after (ii) and before (iii). Then, for each synapse s and each
  step n:

      Y*_{s,n} = Y^-_{s,n}
               = Y_s(t_n) exp(-Omega_c dt)
                 + rho Y_T x0_s n^ar_{s,n} (1 - exp(-Omega_c dt)) / (Omega_c dt)       (H1)

      if n^ar_{s,n} >= 1:
          r^AMPA_s  <-  r^{AMPA,-}_{s,n} + H_{AMPA,s}(Y*_{s,n}) (1 - r^{AMPA,-}_{s,n})   (H2)
          x^NMDA_s  <-  x^{NMDA,-}_{s,n} + H_{NMDA,s}(Y*_{s,n}) (1 - x^{NMDA,-}_{s,n})   (H3)
      if n^ar_{s,n} = 0: nothing changes for synapse s in (iii).

  (H1) is what the existing state update already gives for `Y_S` (no code of
  this block computes it): the rule reads `Y_S` after the state update of the
  same step. The increments of (H2) and (H3) have the form of the spike
  code's (dossier equation S8), with Y*_{s,n} in place of the cleft
  concentration right after a synchronous release. The rule writes only
  `r_ampa` and `x_r_nmda`: `x_S`, `usr`, `uar`, `Y_S`, `Y_A`, `r_nmda` and
  every other variable are not written by it. When a quantum and a
  presynaptic spike fall in the same step n, both increments are applied,
  rule A's first, then the spike code's on the values rule A left (D-030
  point 3). With u^ar_s = 0 for all s and all t (the axis `U_0_ar` = 0) no
  quantum is ever drawn and the model is the earlier one.
- Form of the code (D-032, the orchestrator's). The Hill term is evaluated
  only for the synapses that released a quantum in the step. Written as
  `int(nar*dt > 0.5) * (Hill expression) * (1 - r)`, Brian2 evaluates the two
  powers for every synapse at every step: measured here on the campaign's
  network (Full mode, 104 neurons and 104 astrocytes, 2,117 synapses, 20 s,
  cpp_standalone, two runs of the unchanged code 76.6 s and 75.7 s) that form
  takes 111.3 s (+45 %) and the gated form 76.5 s, with identical spikes in
  all four runs (`U_0_ar` = 0). The gate is a Brian2 `Function`
  `async_hill(nq, yr, n)` whose C++ body returns 0 before computing the power
  when nq <= 0.5.
- Public API (module level of `ASD_fun_BD_cpp.py`, inside the module block):
  - `ASYNC_RECEPTOR_SCHEME = 'ruleA-v1-2026-12-22'` (str): the name of the
    rule, written by Block 27 in every run's records.
  - `async_hill_function() -> brian2.Function`: a new `Function` object at
    each call, for use in abstract code as `async_hill(nq, yr, n)`. All three
    arguments and the result are dimensionless (`arg_units=[1, 1, 1]`,
    `return_unit=1`). nq: the number of quanta released by the synapse in the
    current step (the code passes `nar*dt`, an integer-valued float); yr: the
    ratio Y_S / EC50 (>= 0); n: the Hill exponent (> 0). Value: yr^n /
    (1 + yr^n) where nq > 0.5, exactly 0.0 where nq <= 0.5; yr = 0 with
    nq > 0.5 gives 0 (no NaN). Implementations: the Python callable (numpy
    target; scalars and arrays, with broadcasting), `cython` and `cpp`
    (generated-code name `async_hill`); in the compiled ones the power is not
    evaluated when nq <= 0.5. Deterministic and stateless
    (`stateless=True`). It may use only names every Hill copy of the library
    has at module level: `np` (numpy) and what `from brian2 import *` gives.
- The two blocks and their markers (the contract with Block 27, whose
  patcher copies these blocks, markers included, from this file into the other
  copies; the four marker lines are fixed and each occurs exactly once in the
  file):
  - Module block: from the line
    `# >>> [async receptors rule A] module block >>>` to the
    line `# <<< [async receptors rule A] module block <<<`, both at column 0,
    followed by exactly two empty lines and then the line that starts with
    `def Neuronal_Network(`. It holds the constant and `async_hill_function`,
    and nothing that is not needed by them.
  - Operation block: inside `Neuronal_Network`, from the line
    `    # >>> [async receptors rule A] operation block >>>`
    to the line `    # <<< [async receptors rule A] operation block <<<`
    (four spaces of indentation). It comes right after the call that builds
    the synapses: the line `                 )` (17 spaces) that closes
    `    S = Synapses(N, N, model=eqs_Syn,`, then exactly one empty line, then
    the begin marker. It is shared by the two values of `Simulated_network`
    (`'Neuronal'` and `'Full'`). It registers the gate in the group's
    namespace (`S.namespace['async_hill'] = async_hill_function()`) and adds
    one operation with `S.run_regularly(..., when='after_groups',
    name='Synapse_async_receptors')` (default clock, so every step) whose
    code is the two statements

        r_ampa   += async_hill(nar*dt, Y_S/EC50_ampa, n_ampa) * (1 - r_ampa)
        x_r_nmda += async_hill(nar*dt, Y_S/EC50_nmda, n_nmda) * (1 - x_r_nmda)

    The call that builds `S` and every line outside the two blocks stay byte
    for byte as they are at the contract commit. Both blocks are pure ASCII
    with LF line endings and no tab.
- Library calls relied on: `brian2.Function` and its `implementations`
  (numpy, cython, cpp), `Synapses.run_regularly`, the scheduling slot
  `after_groups`, the `(constant over dt)` subexpression `nar`.
- Custom code: the gate `async_hill` (three implementations of one
  expression). Why: Brian2's abstract code has no conditional evaluation, and
  the ungated form costs 45 % of the run time (above). Checked: `int(cond) *
  expr` (evaluates `expr` everywhere); the named subexpressions `H_ampa` and
  `H_nmda` of the equations (they read 0 inside event code in Brian2 2.10.1,
  see the note above the spike code, and would still be evaluated
  everywhere).
- Test oracles (`smoke_test_async_receptors.py`; `--no-sim` leaves out the
  compiled checks). The checks run the code objects that the library builds:
  either the groups returned by `Neuronal_Network` itself (connections given as
  index lists, the neurons kept silent except for the spikes the test imposes,
  the sampler argument replaced by a scripted one where a check needs chosen
  quanta), or a stand-in `Synapses` whose equations, spike code, namespace and
  operation code are read from the objects `Neuronal_Network` built; never a
  retyped copy of the equations. Reference values below are for the
  registry's nominal synapse (Omega_d 2 /s, Omega_f_sr 2 /s, Omega_f_ar
  1/(0.7 s), U_0_sr 0.15, U_0_ar 0.003, U_max 0.5 /ms, x0 0.2, rho Y_T
  30 mM, Omega_c 500 /s, EC50_ampa 8.6 mM, n_ampa 1.4, EC50_nmda 3.0 mM,
  n_nmda 1.9, tau_decay_ampa 5 ms, tau_decay_nmda 100 ms, tau_rise_nmda 2 ms,
  dt 0.05 ms), computed in float64 from (H1)-(H3) and the spike code
  [SANDBOX 2026-12-22]; "rest" is x_S = 1, usr = 0, uar = 0, Y_S = Y_A = 0,
  r_ampa = x_r_nmda = r_nmda = 0. The synapse variables are float32, so a
  value read after one step is compared with absolute tolerance 2e-5 (the
  references are rounded to 6 decimals and float32 carries 7 digits), and
  one read after 20 steps with 5e-5.
  - A1 one step with quanta, from rest, no spike: for 1, 2 and 3 quanta, Y_S =
    5.925621, 11.851242, 17.776863 mM; r_ampa = 0.372509, 0.610387, 0.734308;
    x_r_nmda = 0.784702, 0.931519, 0.967094 (3 quanta need x0 <= 1/3: use
    x0 = 0.2 for all three). (The handoff's O2.)
  - A2 nothing without a quantum or a spike: from rest, no spike and zero
    quanta for 2,000 steps, r_ampa, x_r_nmda and r_nmda stay exactly 0. After
    one quantum at step n0 and none later, r_ampa at step n0 + k equals
    0.372509 exp(-k dt / tau_decay_ampa) for k = 1, 20, 200 (the increment is
    applied in the quantum's step only); x_r_nmda likewise with
    tau_decay_nmda; tolerance 2e-5 for k = 1 and 5e-5 for k = 20 and 200
    [amendment 1, 2026-12-22, D-033: the tolerance at 200 steps was not
    stated]. (O3.)
  - A3 a first spike of a rested synapse, no quantum (the spike code is
    unchanged): Y_S = 4.500000 mM, r_ampa = 0.287664, x_r_nmda = 0.683604.
  - A4 a quantum and a presynaptic spike in the same step, from rest: x_S
    after the state update 0.80001000 (tolerance 1e-6), Y_S after the spike
    code 9.525666 mM, r_ampa = 0.708668, x_r_nmda = 0.978431; with the
    operation switched off (its `active` attribute False) the same step gives
    0.535719 and 0.899819. (O7, option 3a.)
  - A5 a second quantum k steps after a first, no spike: k = 1: Y_S =
    11.704938 mM, r_ampa = 0.751462, x_r_nmda = 0.984901; k = 20: 9.519692,
    0.677166, 0.977625.
  - A6 A1 and A4 with `Simulated_network='Full'` (no astrocyte attached, so
    G_A_syn = 0, Gamma_S = 0 and the release probability is U_0_sr): the same
    values.
  - A7 the pathway off: with U_0_ar = 0, a seeded network with imposed spikes
    gives, with the operation active and with it switched off, bit-identical
    r_ampa, x_r_nmda, r_nmda, x_S, Y_S at every recorded step. (O1.)
  - A8 release is untouched: with U_0_ar > 0, the real inverse-transform
    sampler (seeded) and imposed spike trains on at least 20 isolated
    synapses for at least 2 s, x_S, usr, uar, Y_S, Y_A and the quanta per
    step are bit-identical with the operation active and switched off; r_ampa
    and x_r_nmda with it active are >= those with it off minus 5e-7 at every
    recorded step, and larger at some. [amendment 1, 2026-12-22, D-033:
    before, ">= those with it off", exactly. In real arithmetic the increment
    r + H (1 - r) increases with r, so the order of the two runs is kept; in
    float32 it is kept to a few spacings (measured: two close values are
    inverted by at most 6e-8 by one increment). 5e-7 is 8 float32 spacings
    just below 1.] (O4.)
  - A9 bounds: Poisson input at 100 Hz on at least 20 synapses for 5 s, with
    U_0_ar = 0.05 and x0 = 0.01, then x0 = 0.5: r_ampa, x_r_nmda and r_nmda
    stay in [0, 1] and are finite at every recorded step. (O5.)
  - A10 the gate alone: the Python implementation of `async_hill_function()`
    on arrays (nq in {0, 1, 2, 7}, yr on a grid from 0 to 50, n in {1.4,
    1.9}) equals yr^n / (1 + yr^n) (relative 1e-12) where nq >= 1 and is
    exactly 0 where nq = 0; yr = 0 gives 0; scalars broadcast; two calls
    return two distinct `Function` objects.
  - A11 the file: each of the four marker lines occurs exactly once;
    `ASYNC_RECEPTOR_SCHEME == 'ruleA-v1-2026-12-22'`; the network built by
    `Neuronal_Network` has exactly one operation named
    `Synapse_async_receptors`, in slot `after_groups`, for both values of
    `Simulated_network`; with the two blocks removed (markers included, and
    the two empty lines after the module block and the one before the
    operation block) the file equals `git show
    5ce9071:hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` byte for byte
    (skipped without git); pure ASCII, no CR, no tab in the blocks.
  - A12 compiled = numpy (cpp_standalone, not with `--no-sim`): a
    deterministic case (imposed spikes; a sampler stub that is a
    deterministic function of its two arguments, given for numpy and C++, so
    that both targets release the same quanta) gives the same quanta in every
    step in the two targets, and r_ampa, x_r_nmda and x_S equal between them
    at every recorded step within 2e-4, Y_S within 2e-3 mM. [amendment 1,
    2026-12-22, D-033: before, all four within 1e-5, no unit for Y_S. The
    two targets order the float32 arithmetic of the pool's exponential-Euler
    step differently; at a release that step goes through 1 - x0 k /
    (Omega_d dt), -1999 for one quantum of x0 = 0.2, where the float32
    spacing is 1.2e-4. Measured between the targets on four cases: at most
    4.0e-5, 4.4e-5 and 4.6e-5 for r_ampa, x_r_nmda and x_S and 5.0e-4 mM for
    Y_S, the same for x_S and Y_S with the operation switched off. The new
    tolerances are four times those and three orders of magnitude below one
    release's effect.] [corrected 2026-12-22, D-036; final check S2,
    verified here: the attribution in amendment 1 is wrong in one point. It
    is the numpy target that carries the error, not both. The compiled
    targets (cython, cpp_standalone) hold the intermediate of the pool's
    step in double precision and agree with the float64 step to about 3e-8.
    The numpy target adds x_S to -(1 - x0 k / (Omega_d dt)) in float32,
    where the spacing of float32 numbers is 1.2e-4 at 2000 and 1.6e-2 at
    2e5. Measured in one step with one quantum of x0 = 0.2, from x_S = 0.9
    and 0.6137: numpy off by 2.4e-5 and 5.3e-5 at Omega_d = 2 /s and by
    6.3e-3 and 4.3e-3 at Omega_d = 0.02 /s, cython off by at most 2e-8 in
    the four cases; the final check found at most 2.1e-4 at 2 /s and 9.9e-3
    at 0.02 /s over its runs. So A12's tolerances hold at the nominal
    Omega_d = 2 /s and x0 = 0.2 of the check and not at the low end of
    Block 22's box of Omega_d, and a numpy run is not a reference for the
    pool at small Omega_d. Campaigns run compiled and are not concerned.]
  - A13 the pipeline, pathway off (cpp_standalone, needs git, not with
    `--no-sim`): `HPC_single_run.main()` with its figures switched off, 2 s,
    `--U_0_ar 0`, modes Full and Neuronal: the spike times and indices of
    neurons and astrocytes equal, bit for bit, those of the same command run
    with the driver and the library of commit 5ce9071 (`HPC_single_run.py`,
    `ASD_fun_BD_cpp.py`, `burst_metrics.py`, `burst_plots.py` and
    `synapse_pdist.csv` of `hpc/Phenomenological_finalv1/`, taken with `git
    show` into a scratch folder; the driver of the working tree cannot run
    that library once Block 27 imports the scheme constant from it). (O1 on
    the whole model.)
  - A14 the pipeline, nominal (cpp_standalone, not with `--no-sim`): the same
    command without `--U_0_ar`, modes Full and Neuronal: exit 0, one `.npz`,
    every spike time finite.
  - A15 time-averaged open fractions (statistical; in the default run when it
    takes less than about two minutes, otherwise behind `--stat`, and then
    run once and reported): 400 isolated synapses, independent Poisson input
    at 2.66 Hz and at 10 Hz, the real sampler, 40 s measured after 10 s
    discarded: the mean over time and synapses of r_ampa is 0.010399 and
    0.015277, of r_nmda 0.3264 and 0.4615, each within 3 % (the reference is
    an independent C implementation of the same equations, standard error of
    its means at most 0.25 %; the handoff's Brian2 prototype gave 0.3254 and
    0.4614 for r_nmda; 3 % is the handoff's criterion and more than four
    standard errors of the difference of two such runs). (O6.)
- The three copies differ outside the blocks [2026-12-22, final check S5]:
  `hpc/ASD_fun_BD_cpp.py` (the Hodgkin-Huxley copy) has `tau_decay_ampa` =
  2 ms, the root library and Giulia's 5 ms (read in the three files). The
  rule's two lines and the values of A1 at the step of the quantum are the
  same in the three; the decay that follows is each copy's own. The
  equations of the pool, of the two release probabilities and of the decays
  have no entry of their own yet (section 8).
- Data flow: consumes the sampler passed to `Neuronal_Network` and the state
  the existing equations update; feeds the neurons' AMPA and NMDA currents
  through the summed variables `r_ampa_tot` and `r_nmda_tot` (unchanged);
  `ASYNC_RECEPTOR_SCHEME` and the two marked blocks feed Block 27.
- Independent checks [2026-12-22]: two runs of the integration tester on Opus, neither of which wrote the code. First: `specs/test_reports/2026-12-22_1445_incremental.md` on 5c8c92a, PASS WITH ISSUES, settled in D-036. Second: `specs/test_reports/2026-12-22_1716_incremental.md` on e32b3bf, PASS WITH ISSUES: the four fixes of the first round hold (its F1, F4, F5, F6), no regression, two new NOTEs and four remarks on this specification, settled in D-042 (the triage column of the report). Open and not introduced by these blocks: the 3-D figure of the single run (F4 there) and the sampler written twice (F5). The hang of `astro_driven_state` (F3 there, F2 of the first report): on the merged branch its reproducer returns in 3 s, because Block 29 (`main`, D-039) took the exogenous flux, whose switch at I = I_bias stopped the solver, out of the default model; with the former model chosen explicitly (`exo_flux=True`) the exposure remains, as Block 29's entry says. After the second check the branch was merged with `main` (Block 29, the astrocytes' default model): the root library of the merge is `main`'s b448e3b plus the two blocks of Block 26, byte for byte (P9 of the patcher's smoke test); the two smoke tests that compare with the code before rule A now compare with b448e3b (`PRE_COMMIT`), 5ce9071 until then. That merged state was checked by its smoke tests (section 6), not by an independent tester.
- Status: smoke-tested 2026-12-22 [SANDBOX] (Brian2 2.10.1, numpy 2.5.5,
  Python 3.13, g++ 13): `smoke_test_async_receptors.py` 55 passed, 0 failed
  (about 8 min on 2 cores); `--no-sim` 38 passed, 4 skipped. Written by an
  implementer agent, read against this entry by the orchestrator; contract
  amendment 1 (A2, A8, A12). Limits of the checks: in the 2-s pipeline runs
  of A13 and A14 no astrocyte fires, so their astrocyte half compares
  nothing; A9 at x0 = 0.5 releases only 12 quanta. Not run on davinci (its
  compiler and conda environment).

### Block 27: the record key `async_receptor_scheme` and the patcher of the other copies (`apply_async_receptors.py`)

- Modules: the record-key lines of
  `hpc/Phenomenological_finalv1/HPC_single_run.py` and
  `hpc/Phenomenological_finalv1/HPC_main_sweep.py`;
  `hpc/Phenomenological_finalv1/smoke_test_async_record.py`;
  `hpc/async_receptors/apply_async_receptors.py` (standard library only) and
  `hpc/async_receptors/smoke_test_apply_async_receptors.py`. [amendment 3,
  2026-12-22, D-036: also the record-key lines of the seven older drivers
  and of `sic_demo.py` listed in amendment 3 below.]
- Numbering: written as Block 24 (see Block 26's note).
- Purpose (D-030, D-031 point 5). (a) Every run's records name the receptor
  rule of the library that produced them, so that a bank simulated before
  rule A and one simulated after it can be told apart from the records alone.
  [corrected 2026-12-22, second independent check S1, D-042: not from the
  records alone. A record written before 2026-12-22 has no key and comes
  from the earlier behaviour because no library had the rule then; that
  date is the campaign's (its launch ID, `job_args.json`, the files' times),
  not a field this block adds. From that date on the key decides, by the
  reading rule of amendment 3.]
  (b) The two other tracked copies of the library that use the Hill scheme
  (`hpc/ASD_fun_BD_cpp.py`, `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py`)
  and the cluster's untracked copies get the two blocks of Block 26, copied
  from the root pipeline's file, or are reported as still running the
  earlier behaviour. Confirmed: yes (2026-12-22) for the goal; the key's
  name, the patcher's rules and its statuses are the orchestrator's (D-032).
- Part (a), the record key.
  - `HPC_single_run.async_receptor_record_keys(scheme) -> dict`:
    `{'async_receptor_scheme': str(scheme)}`; raises `ValueError` when
    `scheme` is None or an empty string. Same in both modes (the synapse
    model is in both).
  - Both drivers import `ASYNC_RECEPTOR_SCHEME` from the library they run, in
    the import statement that already brings `SIC_SCHEME` (a library without
    the constant therefore fails at import: a new driver cannot run an
    unpatched library silently), and write
    `**async_receptor_record_keys(ASYNC_RECEPTOR_SCHEME)` into every record
    that gets `**sic_record_keys(...)` or `**astro_ic_record_keys(...)`
    today: the run's `.npz`, its sidecar `iter_*.json` and the results
    dictionary of `HPC_single_run.py` (which also prints the scheme in
    `run_summary.txt`), in Neuronal mode too, where the two older helpers
    return nothing.
  - Reading rule (for every consumer): a record with
    `async_receptor_scheme == 'ruleA-v1-2026-12-22'` comes from Block 26's
    rule; a record without the key comes from the earlier behaviour (only a
    presynaptic spike incremented the receptors). [corrected 2026-12-22,
    D-036; final check F1: true only of a record written by a driver that
    writes the key; restated in amendment 3 below.]
  - The comment above the sampler in both drivers says the loop that builds
    q^n is short because n <= floor(1/x0) = 5; with the box of D-031 n
    reaches 100 at x0 = 0.01. The comment is corrected; the sampler's code is
    not changed (measured here, Full mode, 104 neurons, 20 s, cpp_standalone:
    replacing the loop by one `pow` call made the run slower at x0 = 0.2,
    0.0707 and 0.01, 77.7, 96.6 and 109.6 s against 64.0, 81.0 and 96.2 s,
    with the same spikes at x0 = 0.01 and the same spike counts at the other
    two). [amendment 1, 2026-12-22, D-033: the clause "the loop is not what
    makes a run at small x0 longer" is withdrawn. A profile shows that the
    sampler as a whole is what makes it longer, 2.6 s of a 20-s run at
    x0 = 0.2 against 21.9 s at x0 = 0.01: with a small x0 the number of
    trials is almost never 0, so one uniform number is drawn for every
    synapse at every step. One `pow` call costs about as much as the loop,
    which is why replacing the loop does not help.]
- Part (b), `apply_async_receptors.py`.
  - CLI: `python3 apply_async_receptors.py [PATH ...] [--reference FILE]
    [--apply] [--allow-tracked] [--force-running] [--recent-hours H]
    [--max-depth D] [--self-test]`. PATH: a file or a root folder; default
    root `/davinci-1/home/ldellamea/ANN`; H = 6 h; D = 6. Without `--apply`
    nothing is written (report mode).
  - Reference: `--reference`, default
    `<folder of the script>/../Phenomenological_finalv1/ASD_fun_BD_cpp.py`.
    It must be readable, UTF-8 without CR, and hold each of Block 26's four
    marker lines exactly once, begin before end, with pure-ASCII text between
    them; otherwise exit 2 and nothing else is done. The module block and the
    operation block are the reference's lines from a begin marker to its end
    marker, both included.
  - Finds: under a root, every file named `ASD_fun_BD_cpp.py`, descending at
    most D levels and skipping folders named `campaign_*`, `scratch*`,
    `mea_out*`, hidden folders and `__pycache__` (as Block 5); a PATH that is
    a file is taken as it is.
  - Classifies each file, in this order:
    REFERENCE (the same real path as the reference; never edited);
    REFUSED (CR bytes; not UTF-8; some but not all four marker lines, or one
    more than once, or an end before its begin; or the file is none of the
    following);
    SKIP (no Hill increment in a spike code: no line with `x_r_nmda +=` that
    also holds `EC50_nmda`; such copies use another receptor scheme and are
    outside this block);
    RULE A (the four markers present, both blocks byte-identical to the
    reference's, each at its place as Block 26 defines it);
    STALE (the four markers present and well-formed, a block that differs
    from the reference's or is misplaced); [corrected 2026-12-22, D-036:
    a misplaced block is REFUSED, amendment 3 below;]
    EARLIER (a Hill increment, no marker, and both anchors exactly once: a
    line starting with `def Neuronal_Network(`, and a line starting with
    `    S = Synapses(N, N, model=eqs_Syn,` followed, within 12 lines, by a
    line equal to `                 )`).
    An EARLIER or STALE file tracked by a git clone (rule of Block 5) is
    GIT CLONE unless `--allow-tracked` is given: it is not edited, and the
    remedy printed is `git pull` in that clone.
  - With `--apply`, for each EARLIER or STALE file: HELD (untouched) if a
    `campaign_*` folder next to it, or one of that folder's children, was
    modified less than H hours ago and `--force-running` is not given;
    otherwise a backup `<file>.bak-async-<YYYYmmdd_HHMMSS>`, then for an
    EARLIER file the module block is inserted immediately before the line
    starting with `def Neuronal_Network(`, followed by exactly two empty
    lines, and one empty line and the operation block are inserted
    immediately after the closing line `                 )` of the synapses
    call; for a STALE file each block's lines, markers included, are replaced
    by the reference's. Nothing else in the file changes. The file is
    written atomically with its permissions kept, read again and classified
    again (it must be RULE A) and compiled with `compile()`; on any failure
    the backup is restored and the row says FAILED; otherwise PATCHED.
  - Output: one row per file (status, path, and the reason or the action),
    then one verdict line. Exit status: 0 when every file is REFERENCE,
    SKIP, RULE A or PATCHED; 3 in report mode with at least one EARLIER or
    STALE file and nothing worse; 1 when any row is REFUSED, HELD, FAILED or
    GIT CLONE, when a root is missing, or when no file was found; 2 for a
    bad reference or bad arguments. [amendment 3 below: also 1 for a
    keyless driver; a PATH that does not exist stops the call before any
    row.]
  - Application in the repository (done by the orchestrator at the merge,
    with the reference of the merged commit):
    `python3 hpc/async_receptors/apply_async_receptors.py --apply
    --allow-tracked hpc/ASD_fun_BD_cpp.py
    hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py`; the backups are
    not committed.
  - Custom code: the scan and the transplant; no library does this. The
    scan, the git-clone test, the hold on recent campaign output, the backup
    and the atomic write follow `hpc/refractory_audit/clamp_cadex_copies.py`
    (Block 5), without its qstat part.
- Amendment 3 (2026-12-22, D-036 [orchestrator]; final check F1, F5, S4).
  Where it and the text above differ, it wins.
  - Why. A library that carries rule A, run by a driver that does not write
    the key, gives records without the key, and the reading rule above
    attributes them to the earlier behaviour. The final check produced three
    such records, each from a run that exits 0: a folder of commit 5ce9071
    after `--apply`; `Giulia/HPC_single_run.py` with its own library; and
    `hpc/Multiple Sweeps/HPC_single_run.py` with `hpc/ASD_fun_BD_cpp.py`.
  - Driver. A file named `HPC_*.py` whose bytes contain `ASD_fun_BD_cpp`.
    It writes the key when its bytes contain `async_receptor_scheme`, letter
    case ignored; otherwise it is keyless.
  - Part (a): every tracked driver writes the key. Besides the two root
    drivers, which stay as they are:
    `hpc/Phenomenological_finalv1/Giulia/HPC_single_run.py`,
    `hpc/Phenomenological_finalv1/Giulia/HPC_main_sweep.py`,
    `hpc/Phenomenological_finalv1/Burst Tests/HPC_main_sweep.py`,
    `hpc/Multiple Sweeps/HPC_single_run.py`,
    `hpc/Multiple Sweeps/HPC_main_sweep.py`,
    `hpc/Single Test Run/HPC_single_run.py`,
    `hpc/Single Test Run/TEST TIME/HPC_single_run_test.py`, and the
    demonstration `hpc/Phenomenological_finalv1/sic_demo.py` (not a driver by
    the rule above; its records get the key all the same). In these eight
    files the scheme is read from the library module the file runs,
    `getattr(<that module>, 'ASYNC_RECEPTOR_SCHEME', None)`. When it is not
    None, `async_receptor_scheme = str(scheme)` goes into every file in which
    the script stores the results of a run: the results `.npz` (not the
    topology file) and the run's sidecar JSON where the script writes one.
    When it is None (a library without the rule) no key is written and the
    script runs as before [corrected 2026-12-22, second independent check
    S2: except `sic_demo.py`, which imports the root `HPC_single_run.py`;
    that driver needs the constant, so `sic_demo.py` cannot run with a
    library without the rule]. Nothing else in these files changes; every line
    added is pure ASCII.
  - Reading rule, restated. A record with `async_receptor_scheme ==
    'ruleA-v1-2026-12-22'` comes from Block 26's rule. A record without the
    key comes from the earlier behaviour if the driver that wrote it writes
    the key, which every tracked driver does from this amendment on. A
    record written by a keyless driver says nothing about the rule: the
    library that ran it decides.
    [added 2026-12-22, second independent check S1 and F1, D-042: before
    2026-12-22 every driver was keyless and no library had the rule, so a
    keyless record of a campaign run before that date is the earlier
    behaviour; `lcdup15_rho1700_full_f01` and the three other campaigns of
    dossier 05 section 5 are such. A keyless writer that the patcher's
    driver rule (`HPC_*.py`) does not see: `hpc/Main_code_notebook.py`, the
    export of a Colab notebook, which writes `iter_<n>.npz` without the key;
    read by the tester, not run (it needs Colab). Its records say nothing
    about the rule. Whether it is still used is asked of the author
    (section 8).]
  - Part (b): the patcher looks at the drivers of every copy. For each
    library file it lists, whatever its status except SKIP and REFUSED, its
    drivers are the drivers in the file's folder and below it, descending at
    most D levels with the finder's folder skips, and not entering a
    subfolder that holds its own `ASD_fun_BD_cpp.py`. Under the file's row
    it prints one line per keyless driver: `NO KEY`, the driver's path, and
    "does not write async_receptor_scheme". With `--apply`, an EARLIER or
    STALE file with at least one keyless driver is not edited and gets no
    backup: its row says `NO KEY` (tested after GIT CLONE and before HELD).
    `--allow-keyless-driver` lifts both: the file is edited as before, the
    driver lines are still printed, marked "(allowed)", and they no longer
    change the exit status. The verdict line gives the number of keyless
    drivers when there is at least one, and does not say that no copy runs
    the earlier behaviour without saying it. Exit status 1 when a `NO KEY`
    line or row was printed without `--allow-keyless-driver`.
  - Part (b): a misplaced block. A file whose four markers are present and
    well-formed but with a block that is not at its place is REFUSED, reason
    "misplaced block: restore the file by hand"; it is never edited and gets
    no backup. Replacing the lines of a misplaced block cannot move it, and
    `--apply` ended FAILED with one more backup at each attempt (F5). STALE
    is now: the four markers present and well-formed, each block at its
    place, at least one block different from the reference's. The script's
    docstring says the same.
  - Part (b): a PATH that does not exist is an error of the call: the
    message names it, no PATH is processed, no row and no verdict line is
    printed, exit status 1 (S4: this is what the tool did; it is now stated).
  - The patcher's own files stay standard library only, pure ASCII, LF.
- Test oracles.
  - `smoke_test_async_record.py` (in `hpc/Phenomenological_finalv1/`): R1
    `async_receptor_record_keys('x') == {'async_receptor_scheme': 'x'}`,
    `ValueError` for None and for ''; R2 each driver's source imports
    `ASYNC_RECEPTOR_SCHEME` from the library and calls the helper at every
    place it calls `sic_record_keys` or `astro_ic_record_keys` for a record
    (counted in the source); R3 (cpp_standalone, about two minutes, not with
    `--no-sim`) `HPC_single_run.main()` with its figures switched off, 2 s,
    modes Full and Neuronal: the `.npz` holds `async_receptor_scheme` equal
    to the library's `ASYNC_RECEPTOR_SCHEME`, and `run_summary.txt` names it;
    R4 (the same runs or one more, not with `--no-sim`) one topology of
    `HPC_main_sweep.py` with 2 workers and 1 s: every `iter_*.json` and
    `.npz` holds the key (skipped, with the reason, if the sweep cannot run
    in the sandbox); R5 no CR in the two drivers and the test; the test is pure
    ASCII; in each driver no line holds a non-ASCII byte unless the same line
    is in the driver of the contract commit 320087d (so every line this block
    adds or changes is pure ASCII; skipped without git). [amendment 2,
    2026-12-22, D-034: before, "pure ASCII, no CR in the two drivers and the
    test". The drivers were not pure ASCII before this block: at 320087d
    `HPC_single_run.py` has 180 lines with non-ASCII bytes and
    `HPC_main_sweep.py` 76, in older comments and printed strings.]
  - `apply_async_receptors.py --self-test` and
    `smoke_test_apply_async_receptors.py`: built on a scratch tree made from
    the repository's real files and on a synthetic reference (the root
    library with test text between the markers), so that they do not depend
    on what Block 26 puts in the blocks. P1 each status on a file built for
    it (REFERENCE, SKIP on `ASN_fun_PRINCIPAL.py` renamed, EARLIER on `git
    show 5ce9071:hpc/ASD_fun_BD_cpp.py`, RULE A, STALE, REFUSED for CR, for
    a missing end marker, for a duplicated marker, for a Hill copy without
    the synapses anchor); P2 report mode writes nothing (every file's bytes
    and modification time unchanged) and exits 3; P3 `--apply` on an EARLIER
    file: the unified diff against the original holds only added lines,
    which are the two blocks, the two empty lines after the module block and
    the one before the operation block; the result is RULE A, compiles, and
    one backup equal to the original exists; a second `--apply` writes
    nothing and exits 0; P4 `--apply` on a STALE file replaces only the lines
    of the blocks; P5 a file tracked in a scratch git repository is GIT
    CLONE and untouched, and patched with `--allow-tracked`; P6 HELD with a
    `campaign_x` folder modified now, patched with `--force-running`, and
    patched when that folder is older than H; P7 a failure after the write
    (a reference block that does not compile) restores the original bytes
    and says FAILED; P8 exit codes 0, 1, 2, 3 as specified, exit 2 for a
    reference with a missing marker; P9 the transplant on the three tracked
    Hill copies of commit 5ce9071 (`git show`; skipped without git) leaves
    each file compiling and RULE A, and applied to the root copy of 5ce9071
    with the root file of the working tree as reference it gives the root
    file of the working tree byte for byte; P10 pure ASCII, no CR in both
    files. [amendment 3] P11 a scratch folder with an EARLIER library and a
    file `HPC_single_run.py` that contains `ASD_fun_BD_cpp` and not the key:
    in report mode the row is EARLIER, a `NO KEY` line names the driver,
    nothing is written, exit 1; P12 the same with `--apply`: the row is `NO
    KEY`, the library's bytes and modification time are unchanged, no backup
    exists, exit 1; with `--apply --allow-keyless-driver`: PATCHED, the
    driver line marked "(allowed)", exit 0; P13 a RULE A library with a
    keyless driver beside it: row RULE A, a `NO KEY` line, exit 1, and the
    verdict line gives the count; once the driver contains
    `ASYNC_RECEPTOR_SCHEME` (upper case), no such line and exit 0; P14
    attribution: a keyless driver three folders below the library is listed;
    one in a subfolder that has its own `ASD_fun_BD_cpp.py` is listed under
    that file and not under the parent's; one in a folder named `campaign_x`
    or `scratch_y` is not listed; a file `HPC_notes.py` without
    `ASD_fun_BD_cpp` and a file `run_model.py` with it are not drivers; P15
    a misplaced block (the module block moved to the end of a RULE A file):
    REFUSED with its reason in report mode and with `--apply`, bytes
    unchanged, no backup (this replaces the misplaced case of STALE in P1 and
    P4); P16 two PATHs of which one does not exist: no row, no verdict line,
    exit 1, nothing written; P17 (in a clone; skipped elsewhere) the report
    on the working tree's `hpc/` folder: REFERENCE 1, RULE A 2, no `NO KEY`
    line, exit 0. `--self-test` gains the cases of P11 and P12.
    `smoke_test_async_record.py` gains R6: every tracked file named
    `HPC_*.py` whose bytes contain `ASD_fun_BD_cpp` (from `git ls-files`;
    without git, the nine files named in this entry) contains the key, so
    does `sic_demo.py`, each of the eight files of amendment 3 compiles, and
    every line they gained since commit 5c8c92a is pure ASCII (skipped
    without git); and R7 (not with `--no-sim`; a run that cannot be made in
    the sandbox is skipped with its reason): `Giulia/HPC_single_run.py` with
    its own library, and `hpc/Multiple Sweeps/HPC_single_run.py` with
    `hpc/ASD_fun_BD_cpp.py`, each exit 0 with a results `.npz` whose
    `async_receptor_scheme` equals that library's constant; the second
    driver with the library of commit 5ce9071 (`git show
    5ce9071:hpc/ASD_fun_BD_cpp.py` in a scratch folder): exit 0 and no key
    in the `.npz`.
- Data flow: consumes `ASYNC_RECEPTOR_SCHEME` and the two marked blocks of
  Block 26; feeds every record of `HPC_single_run.py` and
  `HPC_main_sweep.py`. The readers of those records (`aggregate_sweep.py`,
  the inspection of Block 14, the SBI extractor) are not changed: the first
  two do not name `sic_scheme`, the key Block 12 added the same way; the SBI
  extractor was not read for this block. [amendment 3: also every record
  of the seven older drivers and of `sic_demo.py`.]
- Independent checks [2026-12-22]: two runs of the integration tester on Opus, neither of which wrote the code. First: `specs/test_reports/2026-12-22_1445_incremental.md` on 5c8c92a, PASS WITH ISSUES, settled in D-036. Second: `specs/test_reports/2026-12-22_1716_incremental.md` on e32b3bf, PASS WITH ISSUES: the four fixes of the first round hold (its F1, F4, F5, F6), no regression, two new NOTEs and four remarks on this specification, settled in D-042 (the triage column of the report). Open and not introduced by these blocks: the 3-D figure of the single run (F4 there) and the sampler written twice (F5). The hang of `astro_driven_state` (F3 there, F2 of the first report): on the merged branch its reproducer returns in 3 s, because Block 29 (`main`, D-039) took the exogenous flux, whose switch at I = I_bias stopped the solver, out of the default model; with the former model chosen explicitly (`exo_flux=True`) the exposure remains, as Block 29's entry says. After the second check the branch was merged with `main` (Block 29, the astrocytes' default model): the root library of the merge is `main`'s b448e3b plus the two blocks of Block 26, byte for byte (P9 of the patcher's smoke test); the two smoke tests that compare with the code before rule A now compare with b448e3b (`PRE_COMMIT`), 5ce9071 until then. That merged state was checked by its smoke tests (section 6), not by an independent tester.
- Status: smoke-tested 2026-12-22 [SANDBOX] with amendment 3 (written for the
  final check's F1, F5 and S4; the report is
  `specs/test_reports/2026-12-22_1445_incremental.md`), on the merged code:
  `smoke_test_async_record.py` 47 passed, 0 failed (R7: Giulia's single run
  and the `Multiple Sweeps` single run write `ruleA-v1-2026-12-22`; the
  second with the library of commit 5ce9071 exits 0 without the key);
  `apply_async_receptors.py --self-test` PASS;
  `smoke_test_apply_async_receptors.py` 77 passed, 0 failed (Python 3.13);
  the report over `hpc/`: REFERENCE 1, RULE A 2, no keyless driver, exit 0.
  Amendment 3 was written by an implementer agent and read against this
  entry by the orchestrator. Accepted at its gate, where the entry was
  silent: in `sic_demo.py` the key goes into the `run_*.npz` files, not into
  `clamp.npz` (not a run of the network) nor `demo_meta.json`; in the sweeps
  not into `_failures.jsonl`, `job_args.json`, `manifest.json` or
  `topology_meta.json`; for a library reached through a symbolic link the
  drivers of the link's folder and of the target's folder are both read; a
  driver that cannot be read counts as keyless; a misplaced block is REFUSED
  also in a file without a Hill increment; a driver line is indented and
  holds no " | "; R7 puts the library's folder on the Python path and does
  not pass `--seed_run` (section 8, the older drivers). By hand, not in the
  tests: the two older sweeps and the TEST TIME driver write the key (1 s,
  27 + 27 cells), and `sic_demo.py` writes it into both `run_*.npz`. Before
  amendment 3: smoke-tested 2026-12-22 [SANDBOX]:
  `smoke_test_async_record.py` 24 passed, 0 failed; `apply_async_receptors.py --self-test` PASS and
  `smoke_test_apply_async_receptors.py` 52 passed, 0 failed under Python
  3.13 and 3.11 (3.8, the oldest the script is written for, is not
  installed here). Written by an implementer agent, read against this entry
  by the orchestrator; contract amendments 1 (the sentence on the sampler)
  and 2 (R5). R4 runs on the sweep group `synapse`. Applied at the merge to
  `hpc/ASD_fun_BD_cpp.py` and `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py`
  (66 lines added to each); on the merged code the patcher's report over
  `hpc/` gives REFERENCE 1, RULE A 2, and the one-quantum case of Block 26's
  A1 gives its three reference values on each of the three copies (for
  `hpc/ASD_fun_BD_cpp.py`, whose neuron model Block 26's harness cannot
  drive, by a minimal run of one synapse in both modes). Not run on davinci.
- Amendment 4 (2026-12-23, D-057 [orchestrator]; change audit of the first
  registration of identification codes, report
  `specs/change_audits/2026-12-23_1900_register.md`, F1 and F2, reproduced
  by the orchestrator: with `# codes:` lines inside the two marked blocks of
  the reference library, every copy without them was reported STALE).
  1. An identification comment is a line whose text after its leading
     spaces starts with `# codes:` (Block 31). Such lines are not part of
     what the patcher compares or transplants: the reference's two blocks
     are held without them, and a copy's blocks are compared without them.
     A copy whose blocks equal the reference's except for identification
     comments is RULE A.
  2. With `--apply`, the blocks written into a copy are the reference's
     without identification comments (a copy is not a registered file).
  3. Tests. `--self-test`: P18, a copy with one identification comment in
     each block is RULE A, and a reference with identification comments in
     its blocks is loaded without them. `smoke_test_apply_async_receptors.py`
     P9 and `smoke_test_async_receptors.py` A11 compare the library with the
     commit before rule A byte for byte after removing the library's
     identification comments.
  4. Change scope. Changes: `hpc/async_receptors/apply_async_receptors.py`
     (items 1 and 2: `load_reference`, `classify_lines`, one helper, the
     self-test case); the comparison of P9 in
     `hpc/async_receptors/smoke_test_apply_async_receptors.py` and of the
     last check of A11 in
     `hpc/Phenomenological_finalv1/smoke_test_async_receptors.py`. Must not
     change: the status of any file that holds no identification comment
     (every status, row, verdict line and exit status as before); what
     `--apply` writes into a copy when the reference holds no identification
     comment; the markers, the anchors, the placement rule, the keyless
     driver rule, the git-clone and campaign-age rules; every other check of
     the two smoke tests; the library and the drivers.
  5. After the change audit of this amendment (report
     `specs/change_audits/2026-12-23_2030_block27_amendment4.md`, F1,
     reverted): the rule "non-ASCII text between the reference's markers is
     a bad reference, exit 2" covers every line between the markers,
     identification comments included, as before the amendment: the check
     is made before those lines are left out. Text only (F2): the header
     of the patcher and the headers of the two smoke tests name the
     identification comments, and the docstring of the self-test names its
     check P18; the printed rows are unchanged.
  6. Status (2026-12-23) [SANDBOX: python 3.13.18]: run by the
     orchestrator on a clone of commit 148879f: `--self-test` PASS (with
     P18); the report over `hpc/` REFERENCE 1, RULE A 2, exit 0;
     `smoke_test_apply_async_receptors.py` 77 passed, 0 failed;
     `smoke_test_async_receptors.py --no-sim` 38 passed, 0 failed, 4
     skipped. Change audits (independent agents): of the amendment,
     UNDECLARED DIFFERENCES, one MINOR, reverted (item 5); of the revert,
     ONLY THE DECLARED CHANGE. Not run on davinci.

### Block 29: the astrocytes' default model: FM calcium set, no exogenous IP3 flux, O_N on [0.001, 0.1] (D-039)

- Numbering: Blocks 23, 24, 26, 27 and 28 are in use on branches that are not
  on `main` (decision log, row of 2026-12-22, 17:20).
- Modules: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`
  (`get_Astroparam`, `Astrocyte_Group`, `astro_driven_state`,
  `astro_driven_ics`, `_astro_constants_um`, `_check_exo_flux`, the constants
  `ASTRO_SETS`, `ASTRO_SET_DEFAULT`, `ASTRO_EXO_FLUX_DEFAULT`);
  `HPC_single_run.py`; `HPC_main_sweep.py`; the packages `GiuliaGate/` and
  `LindaColloDUP_Full/` (prior table, prior patcher, launcher, worker script,
  smoke test); `hpc/range_check/submit_range_check.sh` and `range_check.py`;
  `smoke_test_astro_model.py`.
- Purpose (decided by the author on 2026-12-22, section 4). The Full-mode
  campaigns ran the 'AM' calcium set with an exogenous IP3 flux on every
  astrocyte; with it a connected astrocyte rarely releases (section 8, the
  item of 2026-12-22, 16:25). The default becomes the 'FM' set without that
  flux, with a narrower box for O_N. The former model stays available, only
  as an explicit choice.
- Notation. a = 0, ..., N_a - 1 indexes the astrocytes; t >= 0 is time [s].
  Gamma_A,a(t) in [0, 1] is the activated fraction of the astrocyte's
  glutamate receptors, I_a(t) its IP3 [uM], C_a(t) its calcium [uM]; J_gj,a(t)
  [uM/s] is the net IP3 flux into astrocyte a through its gap junctions, which
  reads F, I_Theta and omega_I and is unchanged. chi in {0, 1} is the switch
  of the exogenous flux (code `exo_flux`: False is 0, True is 1). The
  constants O_beta, O_delta, O_3K, F [uM/s], K_delta, K_D, K_3K, I_bias,
  I_Theta, omega_I [uM] and Omega_5P [1/s] are those of `get_Astroparam`
  (meaning and values: `docs/project/ANN_model_dossier/`, file 04, section 6).
- Equation. For each astrocyte a and all t >= 0:

      dI_a(t)/dt = O_beta Gamma_A,a(t)
                   + [O_delta / (1 + I_a(t)/K_delta)] C_a(t)^2 / (C_a(t)^2 + K_delta^2)
                   - O_3K [C_a(t)^4 / (C_a(t)^4 + K_D^4)] I_a(t) / (I_a(t) + K_3K)
                   - Omega_5P I_a(t) + J_gj,a(t) + chi J_ex,a(t)               (29.1)
      J_ex,a(t) = -(F/2) [1 + tanh((|I_a(t) - I_bias| - I_Theta) / omega_I)]
                  sign(I_a(t) - I_bias)                                        (29.2)

  Reading: (29.1) is the IP3 balance of the code as before, production by the
  receptors and by PLC-delta, degradation by the 3-kinase and the
  5-phosphatase, exchange with the neighbours; the only change is the switch
  chi in front of (29.2), the flux that pulls every astrocyte's IP3 towards
  the set-point I_bias. Default: chi = 0, so J_ex,a(t) = 0 for every a and all
  t, I_bias enters no equation, and F, I_Theta, omega_I act through the gap
  junctions alone. With chi = 1 the group holds the term, its two definitions
  and the per-astrocyte constant I_bias, as before; with chi = 0 none of them
  exists.
- Calcium sets (`oscillations`): FM (default) K_P = 0.05 uM, O_delta = 0.05
  uM/s; AM K_P = 0.10 uM, O_delta = 0.01 uM/s. Every other constant is common
  to both (the sets also give different I_bias, which only chi = 1 reads and
  which every run overwrites with registry axis 23).
- O_N: box [0.001, 0.1] 1/(uM s), log-uniform (registry row 36, and the
  prior tables of the two packages); nominal 0.003 1/(uM s) in the registry
  and in the library [orchestrator]: the former nominal 0.3 lies outside the
  new box; 0.003 is where the default network's astrocytes pulse (evidence
  below).
- API. `get_Astroparam(oscillations='FM')`: ValueError for any other name
  than 'FM', 'AM'. `Astrocyte_Group(..., oscillations='FM', exo_flux=False)`,
  `astro_driven_state(..., oscillations=, exo_flux=)` and
  `astro_driven_ics(..., oscillations=, exo_flux=)` take the same two
  arguments, which must agree within a run; `exo_flux` other than a bool is a
  TypeError (the drivers' option is the string 'off', which is true in
  Python). `HPC_single_run.py` and `HPC_main_sweep.py`: `--astro_set {FM,AM}`
  (default FM) and `--astro_exo_flux {off,on}` (default off), passed to the
  group and to the driven start by `build_and_run` and by the sweep worker.
  `--I_bias` in the single run without `--astro_exo_flux on` stops with an
  error.
- Registry and groups. The vector stays 38-D with the same indices. `I_bias`
  (23) is in no sweep group (`EXO_FLUX_PARAMS`): it stays at its value and is
  declared inert while the flux is off. Free axes: neuron 9, synapse 14, astro
  11 (12 before), neuron_synapse 23, tripartite 32 (33), all 34 (35).
- Records. In Full mode `astro_set` ('FM' or 'AM') and `astro_exo_flux`
  ('off' or 'on') are written in every run's npz and sidecar, in the failure
  record, in `job_args.json`, in the axis declaration and so in the manifest
  (`manifest_version` 7), and in the single run's npz and run_summary.txt;
  absent under Neuronal, except from `job_args.json`, which lists every
  option of the command line. A Full-mode record without them comes from a run of
  before this block: AM, with the flux. Runs of the two models are not
  pooled.
- Packages. GiuliaGate: 15 free axes (16 before), 17 dimensions with
  conn_prob and the gate, tag `cadex_hhgap_clamp_fm_v1`. LindaColloDUP_Full:
  21 (22), tag `lcdup15_rho1700_full_fm01`. In both, the launcher and the
  worker script pass the two options explicitly and print them, the prior
  patcher refuses a free I_bias, and the launcher refuses (exit 2) a pipeline
  copy without `--astro_exo_flux`, that is one copied before this block.
- What keeps the former model: `sic_demo.py` and `sic_demo_plots.py` (their
  regimes were chosen for it) and the tests written for it
  (`smoke_test_astro_ic.py`, S11 of `smoke_test_sic.py`, A4b of
  `smoke_test_astro_drive.py`) name it explicitly, O_N 0.3 included. The
  replay of prescribed vectors (Block 15, Neuronal) now counts I_bias among
  the axes that must be at the nominal. The two
  older copies of the library, `hpc/ASD_fun_BD_cpp.py` and
  `Giulia/ASD_fun_BD_cpp.py`, are unchanged: 'AM', with the flux, no option.
  An older driver (`hpc/Single Test Run/`, `hpc/Multiple Sweeps/`, `Burst
  Tests/`) given today's library stops with an AttributeError when it sets
  the group's I_bias: it cannot run the new model unnoticed.
  MEAMA and `launch_campaign.sh` take the new default from the parser, under
  their old tags: the worker's refusal (amendment 1, below) keeps their new
  runs out of a folder of the former model;
  LindaColloDUP is Neuronal and has no astrocytes.
- Test oracles: `smoke_test_astro_model.py` M1 to M7 (its docstring). M2 and
  M6, M7 compare the former model of today's code with commit 5c13c1d, the
  last before this block: the equations, the namespace and the constants as
  text and numbers, the calcium of 27 astrocytes and the spikes of a single
  run and of the sweep worker bit for bit. M3: the driven start of the default
  model against the live equations (a fixed point holds to 1e-6 relative over
  12 s; a cycle's phase 0.5 is phase 0 half a period later to 5e-3 uM).
- Library calls: as Blocks 11 to 13. Custom code: none.
- Data flow: consumes the registry (Block 8) and the driven start (Block 13);
  feeds every Full-mode run, the packages of Blocks 9 and 22, the giulia setup
  of Block 6, and the reading of the records by Block 25.
- Evidence [SANDBOX, 2026-12-22].
  - The former model from today's code against the runs stored before the
    change, networks 0, 2 and 4 of Block 25's status, 30 s, 108 + 108 cells:
    the sweep worker with AM and the flux gives the stored spikes of neurons
    and astrocytes exactly in 6 of 6 runs. `build_and_run` with the new
    default gives, in 3 of 3 networks, exactly the calcium and the release
    times of section 8's runs with FM and J_ex = 0 in a copy of the library.
  - One connected astrocyte, the glutamate recorded in 12 networks, 3,600
    points of GiuliaGate's prior, counted from 30 to 198 s (the method of
    section 8, item of 17:00): releases at 71.2 % of the points with the new
    default and O_N on [0.001, 0.1] (95 % interval over the networks 59 to 84
    %; 89.5 % for O_N below 0.01, 53.0 % above); 47.8 % with O_N on [0.0001,
    1]; 3.3 % with the former model and its box. By quarter decade of O_N from
    0.001 up: 89, 92, 100, 77, 74, 60, 42, 37 %.
  - The nominal network (108 + 108 cells, 300 um, conn_prob 0.225, gate 0.6,
    30 s; 101 of the 108 astrocytes linked), releases after 2 s: 107
    astrocytes at O_N 0.003 (3 on the plateau, that is above 0.2 uM for more
    than 90 % of the time), 29 at O_N 0.01 (90 on the plateau), 0 with the
    former model at its nominal O_N 0.3 (108 on the plateau).
  - The driven start returns. The former model's (29.2) is discontinuous at
    I_a = I_bias, and LSODA can stop advancing there (found in the chat of
    D-034, its point 5). 80 draws of the registry's box of the eight astrocyte
    parameters (O_N on its former box), each in its own process under a 20 s
    limit, glutamate 1.7 mM:
    the former model does not return in 15, the new default returns in all
    (longest 0.8 s); 600 further draws of the new default, with and without
    glutamate: all return (longest 0.7 s). With `exo_flux=True` the exposure
    remains.
- Merging with `sci/async-receptors` (Blocks 26 and 27, not on `main`): both
  sides change the library, the two drivers, the LindaColloDUP_Full package
  and this file. A trial merge with its commit e32b3bf (2026-12-22) leaves
  conflicts only in the docstring of `smoke_test_lcf.py` and where both add an
  entry in this file: keep both sides (8 boxes that differ from the registry
  and 21 free axes). On the merged code [SANDBOX]: `smoke_test_astro_model.py`
  34 passed, `smoke_test_param_recording.py` 123, `smoke_test_stoa_gate.py`
  42, `smoke_test_lcf.py --sim` 46, `smoke_test_sic.py` 46,
  `smoke_test_async_record.py` 47. `smoke_test_async_receptors.py` compares
  the library with commit 5ce9071 (its `PRE_COMMIT`), whose astrocytes are the
  former ones: 2 of its 55 checks fail until `PRE_COMMIT` names the commit of
  `main` that is merged (b448e3b or later); with that, 55 passed.
- Confirmed: yes (2026-12-22, D-039) for the calcium set, the removal of the
  flux and the box of O_N as defaults. Orchestrator's: the nominal 0.003, the
  former model as an explicit option, the names of the options and of the
  records, I_bias outside every group, the new campaign tags, the launchers'
  refusal.
- Status: smoke-tested 2026-12-22 [SANDBOX: Python 3.13.18, numpy 2.5.3, scipy
  1.18.1, brian2 2.11.0]: `smoke_test_astro_model.py` 34 passed; every other
  smoke test of the root pipeline, of GiuliaGate (42 with `--sim`), of
  LindaColloDUP_Full (46 with `--sim`), of LindaColloDUP and of the range
  check (89) passes, except `smoke_test_cadex.py`, which fails as before
  (section 8). Fourteen faults planted one at a time, each caught by
  `smoke_test_astro_model.py`: AM as the default, the former O_N box, I_bias
  back in the astrocyte group, another nominal O_N in the library, the wrong
  sign of the flux term, the driven start with the flux or with the AM set,
  the string 'off' taken for a flux, `--I_bias` accepted without it; in the
  sweep worker the options ignored by the group or by the driven start, the
  keys missing from the npz, I_bias not set with the flux on; the flux option
  ignored by `build_and_run`. Written inline by the orchestrator (one block).
  Not run on davinci.
- Independent check, 2026-12-22 (19:45 to 19:57): a Fable agent that wrote none
  of the code, at the author's request ("Logic and implementation with a
  independent fable agent"), on the diff ed241dc..bdd2da0 and on the merge of
  it into `sci/async-receptors` (def697d). Verdict: PASS WITH ISSUES, no
  BLOCKER; the model, the defaults, the box and nominal of O_N, the records and
  the two packages do what this entry says, and the merge kept them intact. It
  ran no compiled simulation and did not recompute the evidence numbers above.
  Its findings, settled by the orchestrator the same evening (amendment 1):
  - F1 (MAJOR if such a folder exists on the cluster). `launch_campaign.sh`
    (tag `cadex_rho1300_full_v1`) and MEAMA (`meama_rho1600_full_v1`) are
    Full-mode launchers that take the new default under their old tag, so a
    relaunch would have written runs of the new model beside those of the
    former one. Settled in the worker, for every launcher:
    `refuse_mixed_astro_models` in `HPC_main_sweep.py`. A Full-mode task whose
    out_dir is named `sweep_*_task*` stops before it writes anything when its
    own job_args.json (a resumed task) or that of a sibling task of the
    campaign folder is Full-mode with another (calcium set, flux); a
    job_args.json without the two keys counts as AM with the flux. The readers
    (`aggregate_sweep.py`, `status_sweep.py`, `astro_inspect.py`,
    `campaign_inspect.py`) still do not look at the keys.
  - F2. `--rebuild_manifest_only` on a task of a former campaign would have
    written manifest version 7 with today's O_N box and groups. Settled:
    `rebuild_manifest` refuses a Full-mode task whose job_args.json lacks
    `astro_set` and leaves its manifest.json as it is. Such a manifest is
    rebuilt only with the pipeline copy that ran it.
  - F3. The launchers' stale-copy test read one of the three pipeline files.
    Settled: `launch_GG.sh` and `launch_LCF.sh` test all three (exit 2).
  - F4. The launchers took any ASTRO_SET / ASTRO_EXO_FLUX. Settled: other
    values than FM, AM and off, on stop the launch (exit 4), and so does a
    model other than FM without the flux under a tag that contains `_fm`.
  - F5, a limit, not changed: with `--astro_exo_flux on` a sweep holds I_bias
    at 0.8 (it is in no group and `--freeze` cannot move it) and draws O_N from
    the new box. The former model is given back exactly run by run (a single
    run with `--I_bias` and `--O_N`, or the worker given a vector), not as a
    campaign with the former prior.
  - Notes. `Gliotransmission()` calls `get_Astroparam()` without the set, so in
    an AM run its namespace holds FM's K_P and O_delta; it reads neither. The
    by-hand default CONN_PROB_LO of `submit_LCF.sh` was 0.05 against the
    table's 0.01 (the launcher always passes the table's): now 0.01, as on
    `sci/async-receptors`.
- Status: smoke-tested again after amendment 1, 2026-12-22 [SANDBOX]:
  `smoke_test_astro_model.py` 43 passed (M8, nine checks, is the two refusals;
  31 passed and 2 skipped with `--no-sim`), `smoke_test_gg.py --sim` 42,
  `smoke_test_lcf.py --sim` 46, `smoke_test_param_recording.py` 123,
  `smoke_test_stoa_gate.py` 42, `smoke_test_seeding.py` 20,
  `smoke_test_range_check.py` 89; the launchers' refusals tried on a scratch
  copy of each package (default: 2 qsub lines, exit 0; AM with the flux under
  the default tag: exit 4, under a tag of its own: exit 0; flux `ON`: exit 4;
  the library of ed241dc in the copy: exit 2). Not run on davinci.

### 5.1 Projects and where their model runs

The tester can check only what is in the repository. The cluster folders
below are separate copies (not git checkouts, `HPC_Repository_Hierarchy.md`
in project knowledge); Block 5 clamps them and its report, pasted by the
author, is the record for them.

| project | campaign family (job name) | model file it runs | in the repository | how it gets the clamp |
|---|---|---|---|---|
| Giulia's simulations | `campaign_cadex_hhgap_*` (`asn_campaign`) | `Phenomenological/Main/Giulia_Astro/ASD_fun_BD_cpp.py` (worker `lib_dir` = launch folder) (inferred) [corrected 2026-10-31: the new campaign, `cadex_hhgap_clamp_v1` (`gg_campaign`), runs the root pipeline copied into `Astro-Neuron-Network/hpc/Phenomenological_finalv1/GiuliaGate/` in the clone, Block 9] | `hpc/Phenomenological_finalv1/Giulia/` (relationship to `Giulia_Astro/` unresolved); the new campaign's launch package `GiuliaGate/` (Block 9) | repository copy: Block 1; cluster copy: Block 5; GiuliaGate copies the clamped root file (step 0), and its launcher refuses a mismatch with `REFRACTORY_CLAMP` |
| rho1300 family, the 100-electrode project (confirmed 2026-10-30; 637 neurons, `C_MAX` 700 um in `submit_sweep_mixed.sh`) | `campaign_cadex_rho1300v*` (`asn_campaign`) | `Phenomenological/Main/ASD_fun_BD_cpp.py` (inferred) | root pipeline `hpc/Phenomenological_finalv1/` (the cluster copy may drift) | repository copy: Block 1; cluster copy: Block 5 |
| MEAMA | `campaign_meama_rho1600_*` (`meama_campaign`) | `Phenomenological/MEAMA/ASD_fun_BD_cpp.py`, 37-D | launch code only (`hpc/Phenomenological_finalv1/MEAMA/`); the 37-D model is not in the repository [corrected 2026-10-31: the 37-D model is the root pipeline, Block 8; the cluster's copy is the same file without the hold] | Block 5 |
| LindaColloDUP | `campaign_lcdup15_*` (`lcdup_campaign`) | `Phenomenological/LindaColloDUP/ASD_fun_BD_cpp.py`, copied from `MEAMA/` [corrected 2026-10-31: copied from the clone's root folder, Block 8, already clamped] [corrected 2026-10-30: `Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/ASD_fun_BD_cpp.py` in the git clone, copied from `MEAMA/` and ignored by git; Block 5 sees it as an ordinary file, not GIT CLONE, since it is untracked] | launch package (Block 4); the model file is not in the repository | inherits it from a clamped `MEAMA/` copy, or Block 4's `apply_refractory_clamp.py` (step 5a); its launcher refuses a mismatch with `REFRACTORY_CLAMP`. On a copy clamped by Block 5, step 5a prints `ALREADY CLAMPED` with exit 0 for `--check` and the patch, and the launcher reads the file as clamped (sandbox, 2026-10-30) |

After each relaunch, Block 3's CODE section, run on the new campaign
folders, must report CLAMPED for each (it reads the model file named by the
campaign's `job_args.json` `lib_dir`).

### Block 30: campaign lcdup15 n03, the neurons-only rerun (amends Blocks 4 and 18; D-046, D-047)

- Modules: `hpc/Phenomenological_finalv1/LindaColloDUP/apply_n03_x0_patch.py`,
  `hpc/Phenomenological_finalv1/LindaColloDUP/smoke_test_n03.py` (both new);
  in the same folder, edits to `launch_LCDUP.sh`, `submit_LCDUP.sh`,
  `smoke_test_freeze.py`, `smoke_test_n02_ranges.py` and `APPLY_LCDUP.txt`
  [line rewritten 2026-12-23 in the form the roadmap tool reads: the block's
  own modules first, full paths, then a semicolon]. No code file outside
  that folder changes: the root pipeline is the one of `main` (rule A,
  Blocks 26 and 27). [corrected 2026-12-23, amendment 1, D-048: this said
  "No file outside that folder changes"; the block's commits also change
  `specs/SPEC.md` and `specs/roadmap/` (Change scope, item 6)]
- Purpose (the author, 2026-12-23, D-046 and D-047): campaign
  `lcdup15_rho1300_neur_n03`, neurons only, is campaign n02 run again with

  | what | n02 | n03 |
  |---|---|---|
  | asynchronous release | the earlier behaviour | rule A (`ASYNC_RECEPTOR_SCHEME = 'ruleA-v1-2026-12-22'`), required |
  | `EC50_ampa`, fixed | 8.6 mM (the nominal) | 6.4 mM |
  | `EC50_nmda`, fixed | 3.0 mM (the nominal) | 3.87 mM |
  | x0 (registry index 17), free | [0.05, 0.5], log | [0.01, 0.5], log |
  | queues at once | `intel:48:7` (336 cores) | `cfd:192:1`, `intel:48:10`, `cpu:48:5` (912 cores) |
  | before the launch | no pilot (D-019) | a pilot of 960 runs |

  Everything else is n02's: MODE Neuronal, 350 um, 180 s, 1300 neurons/mm^2
  (Nn = 159), the refractory clamp, conn_prob U[0.01, 0.4], the five boxes of
  Block 18, the 13 free axes, Cm, I_inj, VA = -48 mV, DeltaA, VR = -58.2 mV,
  alpha_syn, O_G and Omega_G fixed, 32 topologies per task, target 1,000,000
  with 200 % headroom, walltime 24 h.
- Change scope (what an audit of the old against the new code must find, and
  nothing else):
  1. the settings of the table, as new defaults of `launch_LCDUP.sh` and
     `submit_LCDUP.sh`;
  2. the value `n03` of RANGES, with the row of x0 added to the ranges check
     of both scripts. [amendment 1] The x0 row is checked for n02 and n01
     too (box [0.05, 0.5], no marker of the x0 patch): a folder whose x0 row
     is missing, duplicated, patched or not the registry's is now refused
     for them as well (exit 2). This is the one exception to "behaves as
     before" below; the error text for a RANGES value that is none of the
     three now names n03;
  3. the launcher's check of the receptor rule and its banner and
     provenance line `async release`;
  4. the launcher's settings QUEUES_SPEC (in place of the fixed array) and
     PILOT, [amendment 1] with the provenance line `pilot` written by every
     launch, and the seed span that follows from the number of queues
     (100,000 seeds per queue: 300,000 with the three default queues);
  5. the patch of the x0 row and the tests and instructions that follow.
     [amendment 1] What "follow" covers, and nothing more:
     - `smoke_test_freeze.py --ranges n02` makes 57 checks: the 52 it had,
       with the same text and in the same order, and five on the x0 row
       (one in T7, one in T10, three in T11); T9 also requires the freeze
       list in the worker's call, in both modes;
     - `smoke_test_n02_ranges.py`: n02's settings given explicitly; no
       assertion changed;
     - `APPLY_LCDUP.txt`: the n03 text (steps 3b, 7c, 7d, the fourth patch of
       step 4, tags and freeze lists) and three corrections of older text
       that the new file list and patch output made visible: "four extended
       boxes" to "five"; the tauA and Omega_d ranges printed by the n02
       ranges patch; the number of files in the byte check of step 2
       ("twelve", where fourteen were listed, to "fifteen");
  6. [amendment 1] outside the folder: this entry, the coverage lines and the
     entry-point rows of `specs/SPEC.md`, and the block's stage in
     `specs/roadmap/` (I19 in `ANN.yaml`; `ANN.md` regenerated, which also
     shows the implementation colours recomputed from git at that moment).
  Not changed, and since this block no longer equal to the launcher's
  defaults [amendment 1]: the lcdup setup of the range check (Block 6,
  `hpc/range_check/submit_range_check.sh`) keeps n01/n02's freeze list, with
  `EC50_ampa` and `EC50_nmda` at their nominals. The range check is not run
  for n03 (the pilot takes its place, D-047); run on an n03 folder it needs
  the n03 list in FREEZE_ENC (it ignores FREEZE), as `APPLY_LCDUP.txt` says.
  Must not change: every other line of behaviour of the two scripts. With
  n02's settings given explicitly (`RANGES=n02`,
  `CAMPAIGN_TAG=lcdup15_rho1300_neur_n02`, n02's freeze list,
  `QUEUES_SPEC=intel:48:7`) the launcher's dry run on an n02 folder prints
  what the launcher of `main` 5e7cc07 prints there, line for line, apart
  from the launch id, the seed range and the one new line `async release`;
  the qsub arguments are the same. The worker with RANGES n02 or n01, or
  without RANGES, behaves as before.
- Change scope of amendment 1 (2026-12-23, D-048; base 156f07d):
  1. `launch_LCDUP.sh`, the lines that read QUEUES_SPEC: the items may be
     separated by any blank (space, tab, line feed, carriage return); a
     queue name given twice exits 4 with a message naming the queue;
  2. `smoke_test_n03.py`: the cases of item 1 in its contract test (a list
     of blanks; a queue named twice, two lists; the default list on three
     lines; an empty value);
  3. `APPLY_LCDUP.txt`: the sentence of step 4 on the n02 count, and the n03
     remark on the range check after step 7b (FREEZE_ENC);
  4. `specs/SPEC.md`: the passages of this entry marked "amendment 1", the
     n03 paragraph of Block 4, the note in Block 6, the row of
     `smoke_test_freeze.py` in section 6;
  5. new files: `specs/test_reports/2026-12-23_0930_incremental.md` and
     `specs/change_audits/2026-12-23_0930_block30.md`.
  Must not change: `submit_LCDUP.sh`, `smoke_test_freeze.py`,
  `smoke_test_n02_ranges.py`, `apply_n03_x0_patch.py`, `specs/roadmap/` and
  every file not named above. In the launcher: for every QUEUES_SPEC that
  names each queue once on one line, and for an unset or empty QUEUES_SPEC,
  the banner, the qsub lines, the seeds and the provenance file are those of
  156f07d (but for the line of the provenance file that holds the sha256 of
  `launch_LCDUP.sh` itself, which changed; second final check, S1); so are
  the default launch, the pilot and every other refusal. A list that
  repeats a queue is refused where the queues are read, so before the
  ranges check and before a later malformed item is reported (second
  change audit).
- The patch (`apply_n03_x0_patch.py`), on the folder's `HPC_main_sweep.py`
  after the freeze, box and n02 ranges patches (their order among
  themselves is Block 18's; this patch does not depend on them). In the
  block `PARAM_BOUNDS = np.array([ ... ])` the row with the comment
  `# 17 x0` is found exactly once and must hold the registry box
  (0.05, 0.5); its lower bound becomes 0.01 and the marker
  `[LindaColloDUP n03 x0 2026-12-23]` is appended to its comment. Nothing
  else changes: one line differs. The script follows `apply_box_patch.py`
  in every other respect: `--check`, `--file`, `--self-test`; a timestamped
  backup `.bak-n03x0-<stamp>`; written through a temporary file; re-read
  and compiled; the backup restored on failure; a second run is a no-op
  (`ALREADY PATCHED`); exit 0 = patched or already patched, 1 = refused.
  REFUSED with nothing written: CR bytes; invalid UTF-8; no or several
  `PARAM_BOUNDS` blocks; the row missing or duplicated; the row holding
  another box; the target box (0.01, 0.5) without the marker; the marker
  present while the row does not hold the target box.
- After the patch, on import of the patched module: `PARAM_BOUNDS[17]` =
  (0.01, 0.5); 17 is in `LOG_PARAMS` (0.5 / 0.01 = 50, and it was already:
  0.5 / 0.05 = 10); `PARAM_BOUNDS_THETA[17]` = (ln 0.01, ln 0.5); every
  other row of `PARAM_BOUNDS` and the set `LOG_PARAMS` equal those of the
  copy without this patch; `theta_to_natural` of a theta drawn by
  `sample_theta` lies inside `PARAM_BOUNDS` on every axis.
- The freeze list of n03 is
  `Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa=6.4,EC50_nmda=3.87,alpha_syn,O_G,Omega_G`
  (natural units: mV, mM). `_apply_freeze` (Block 4) overwrites
  `NOMINAL_PARAMS` with the two values, so they reach every run's parameter
  vector, the stored theta, `job_args.json` (`freeze`,
  `_axis_declaration.fixed_axes`) and the simulation. Both lie inside their
  registry boxes ([2, 150] and [0.5, 50] mM). Sent to the worker as
  `FREEZE_ENC=Cm:I_inj:VA@-48:DeltaA:VR@-58.2:EC50_ampa@6.4:EC50_nmda@3.87:alpha_syn:O_G:Omega_G`.
- Launcher (`launch_LCDUP.sh`).
  - Defaults: CAMPAIGN_TAG `lcdup15_rho1300_neur_n03`; FREEZE as above;
    RANGES `n03`.
  - RANGES is `n03`, `n02` or `n01` (anything else: exit 2). The five rows
    of Block 18 are read as before, n03 wanting n02's boxes, the 6 markers
    of the n02 ranges patch and the discard line. The row of x0 (found
    exactly once by `# 17 x0`, else exit 2) must hold [0.01, 0.5] with the
    marker of the x0 patch once in the file for n03, and [0.05, 0.5] with
    no such marker for n02 and n01; a mismatch exits 2 and names
    `apply_n03_x0_patch.py`. The `ranges` line of n03 is
    `ranges         : Sigma [1, 15] mV (linear); tauA [3, 20000] ms; Omega_d [0.02, 4.5] 1/s; g_nmda [0.01, 30] nS; delta_gA [0.005, 30] nS; x0 [0.01, 0.5] (RANGES=n03)`;
    those of n02 and n01 are unchanged (no x0 piece).
  - The receptor rule: the lines of the folder's `ASD_fun_BD_cpp.py`
    matching `^ASYNC_RECEPTOR_SCHEME = '<scheme>'` are counted; more than
    one exits 4. The banner and the provenance file get the line
    `async release  : <scheme>`, or `async release  : none (library without ASYNC_RECEPTOR_SCHEME)`.
    RANGES=n03 requires the scheme `ruleA-v1-2026-12-22` (exit 4
    otherwise, naming step 0 of `APPLY_LCDUP.txt`).
  - QUEUES_SPEC: the queues as `name:ncpus:concurrency` items, default
    `cfd:192:1 intel:48:10 cpu:48:5`. [amendment 1, D-048; this said
    "space-separated ... or an empty list, exits 4" and was silent on a
    repeated queue] Unset, or set to the empty string: the default, as for
    the launcher's other settings. The items are separated by blanks of any
    kind (space, tab, line break), so a list written on several lines is
    read whole. Exit 4: a list of blanks only; an item that does not match
    `^[A-Za-z0-9_]+:[1-9][0-9]*:[1-9][0-9]*$`; a queue name given twice
    (NODETAG is the queue name, so the two job arrays would write the same
    task folders `sweep_<name>_task<k>` and the later one would overwrite
    the earlier; the message names the queue). The split of the target over
    the queues, the seed bases and the qsub lines are computed as before
    from the list.
  - PILOT=1 (default 0; another value exits 4): unless given in the
    environment, QUEUES_SPEC is `intel:48:5`, N_TOPOLOGIES_WORKER 4, TARGET
    960, HEADROOM_PCT 100 and WALLTIME 08:00:00; `_pilot` is appended to
    CAMPAIGN_TAG; the banner gets a line `pilot          : yes (...)`,
    and the provenance file the line `pilot          : <PILOT>` in every
    launch.
    With the defaults: 5 tasks of 4 x 48 = 192 runs, `-J 0-4%5`, 960 runs
    of 20 networks.
  - Sizing of the default launch, from the launcher's own integer
    arithmetic (sims_q = TARGET * w_q / W with w_q = ncpus * concurrency
    and W their sum; tasks = ceil(sims_q * HEADROOM_PCT / 100 / (N_TOPOLOGIES_WORKER * ncpus * K_PARAMS))):
    W = 912; cfd 210,526 runs, 69 tasks (`-J 0-68%1`); intel 526,315 runs,
    686 tasks (`-J 0-685%10`); cpu 263,157 runs, 343 tasks (`-J 0-342%5`).
- The cores left over by whole nodes (2026-12-23, D-050; instructions only,
  no code): with 955 cores available the default launch uses 912, nineteen
  whole nodes (955 is not a multiple of 48; twenty nodes are 960). The other
  43 are used by a second launch of the same settings, step 8b of
  `APPLY_LCDUP.txt`: `QUEUES_SPEC=cpu:43:1 TARGET=45000
  CAMPAIGN_TAG=lcdup15_rho1300_neur_n03_c43`. It has its own tag because a
  launch takes a queue once (amendment 1) and refuses an existing campaign
  folder (Block 4). Its dry run gives 66 tasks of 32 x 43 = 1,376 runs
  (ceil(45000 * 200 / 100 / 1376) = 66), `-q cpu -l
  select=1:ncpus=43,walltime=24:00:00`, `-J 0-65%1` [SANDBOX 2026-12-23].
  TARGET 45000 is 43/955 of 1,000,000, rounded. Not verified: that davinci
  gives part of a cpu node to a job.
- Worker (`submit_LCDUP.sh`): its default tag follows; when RANGES is set
  it applies the launcher's ranges check, n03 included, and prints the same
  line; when RANGES is not set the check is skipped, as before.
  [amendment 1: this said "its behaviour is unchanged"; one thing differs
  without RANGES: a submission by hand that gives no CAMPAIGN_TAG now
  writes to `campaign_lcdup15_rho1300_neur_n03`. The launcher always passes
  the tag.] It does not check the receptor rule: every run's records carry
  `async_receptor_scheme` (Block 27). Known and left as it is (final check
  F5): the ranges check is written out in both scripts, because the worker
  is also submitted and probed by itself; the two copies agree on the
  3 x 4 matrix of RANGES against folder state, and the worker's hint still
  says "each of the four rows" where the launcher says "five" (older than
  this block; n02's messages are kept word for word).
- `smoke_test_freeze.py`: CAMPAIGN_FREEZE is n03's list (n02's is kept as
  `N02_FREEZE`); a setting `--ranges` (`n03`, default, or `n02`) says which
  copy it runs on; for n03, T9's worker stub gets the x0 row with its
  marker and RANGES=n03, T10 expects row 17 at (0.01, 0.5) and every other
  row as before, T7 expects x0 [0.01, 0.5] log among the swept axes, and a
  check T11 states the x0 patch as "After the patch" does; for n02 it makes
  57 checks, the 52 it had and five on the x0 row (registry box, no marker),
  and T9 requires the freeze list in the worker's call in both modes
  [corrected 2026-12-23, amendment 1: this said "its checks are the ones it
  had"]. `smoke_test_n02_ranges.py` gives n02's
  settings explicitly (RANGES, tag, QUEUES_SPEC, the freeze list) where it
  relied on the launcher's defaults, and calls `smoke_test_freeze.py` with
  `--ranges n02` and n02's freeze list; what it asserts is unchanged.
- Library calls relied on: re, py_compile, shutil, tempfile.
- Custom code: none (text patching and shell guards, as Blocks 4 and 18).
- Test oracles (`smoke_test_n03.py` and the script's `--self-test`):
  - the embedded fixture: patched; exactly one line differs; the marker
    once; idempotent; each refusal above;
  - on a scratch copy of the root pipeline with the freeze, box and n02
    ranges patches, then this one: every statement of "After the patch", by
    importing the module in a subprocess; exactly one line differs from the
    n02 copy; `smoke_test_freeze.py` passes with 0 failed;
  - reference: 2,000 draws of `sample_theta` (fixed seed) mapped by
    `theta_to_natural`: x0 within [0.01, 0.5]; the sample median of ln x0
    within 4 * W / (2 * sqrt(2000)) = 0.175 of the box midpoint in ln, with
    W = ln 50 (the standard error of the median of n draws of a uniform of
    width W is W / (2 sqrt(n))); the fraction of draws with x0 < 0.05
    within 0.044 of ln 5 / ln 50 = 0.4114 (4 binomial standard errors;
    a draw from the registry's box would give 0);
  - reference: `_apply_freeze(CAMPAIGN_FREEZE, group)` leaves the 13 free
    axes of Block 4 and sets the nominal values of `EC50_ampa` and
    `EC50_nmda` to 6.4 and 3.87; `job_args.json` of a run of `main()` with
    `--n_topologies 0` records them under `fixed_axes`;
  - reference, independent: the task counts and `-J` ranges of the dry run
    equal those computed in the test from the formula above, for the
    default queues and for the pilot;
  - launcher (stub `qsub`, a mock scan tree): the default dry run on an
    n03 folder prints the tag, the freeze list, the n03 `ranges` line, the
    line `async release  : ruleA-v1-2026-12-22`, the three queues and the
    encoded freeze list; an n02 folder with the default RANGES exits 2 and
    names `apply_n03_x0_patch.py`; an n03 folder with RANGES=n02 exits 2;
    a library without the scheme line exits 4 with RANGES=n03 and passes
    with RANGES=n02 on an n02 folder (banner `none ...`); two scheme lines
    exit 4; PILOT=1 prints the `_pilot` tag, one intel queue, `-J 0-4%5`
    and N_TOPOLOGIES=4; PILOT=2 and a malformed QUEUES_SPEC exit 4;
    [amendment 1] a QUEUES_SPEC of blanks only exits 4; a queue named twice
    (`cpu:48:5 cpu:24:4`; `cfd:192:1 intel:48:10 cfd:192:1`) exits 4 and
    names the queue; the default list written on three lines, and an empty
    QUEUES_SPEC, give the dry run of the default list; a
    launch with the stub qsub writes the `ranges` and `async release` lines
    into the provenance file; the worker with RANGES=n03 on an n02 folder
    exits 2 and passes its check on an n03 folder;
  - no other behaviour changed: on an n02 folder, the dry run of this
    launcher with n02's settings given explicitly equals, line for line,
    the dry run of the launcher of `main` 5e7cc07 (read with `git show`;
    skipped without git) once the launch id and the seed range are masked
    and the one line `async release` is removed; the qsub arguments of a
    launch with the stub qsub are equal after the same masking; the worker,
    run to its end with stub module, conda and python, prints the same
    banner and makes the same two calls of `HPC_main_sweep.py` as the
    worker of 5e7cc07, with RANGES=n02 and without RANGES, and refuses
    RANGES=n01 on an n02 folder in the same words;
  - invariants: idempotence on the file; pure ASCII and zero CR bytes in
    the block's .py and .sh files; `bash -n` on both scripts;
  - determinism: two fresh copies patched give byte-identical files;
  - with `--sim` (brian2, compiled): the real worker on a tiny network (2
    runs of 2 s, 120 um) with n03's freeze list: every run's parameter
    vector holds `EC50_ampa` 6.4 and `EC50_nmda` 3.87 and an x0 inside
    [0.01, 0.5]; the run records carry
    `async_receptor_scheme = ruleA-v1-2026-12-22`; no NaN;
  - convergence: not a discretisation (skip).
- Data flow: amends Block 4 (the launch package) and Block 18 (the ranges
  check); consumes the root pipeline with Blocks 26 and 27. The pilot is
  read with `LindaColloDUP_Full/pilot_report.py` (Block 22: shares of
  silent, active, high and saturated runs, by conn_prob third, and the
  wall time per network) and, for the full list of activity classes, with
  `submit_campaign_inspect.sh` (Block 14); neither is changed.
- Confirmed: yes, 2026-12-23 (D-046: the two constants; D-047: neurons
  only, Cm, VR and VA fixed, x0 on [0.01, 0.5], the queues, a pilot of
  about 1000 runs). The orchestrator's choices, each changeable by one
  setting: the tag; five cpu nodes for "the rest cpu" (912 cores); the
  pilot as 5 intel tasks of 4 networks; its walltime; the setting
  QUEUES_SPEC; the launcher's check of the receptor rule. Amendment 1
  (2026-12-23, D-048 [orchestrator]): what QUEUES_SPEC accepts and refuses,
  and the wording of this entry where the two independent checks found it
  untrue or silent.
- Status: smoke-tested 2026-12-23 [SANDBOX: Python 3.13.18, numpy 2.5.5,
  brian2 2.10.1]: `apply_n03_x0_patch.py --self-test` PASS;
  `smoke_test_n03.py --sim` 8 pass, 1 skip (convergence: not a
  discretisation), its compiled run included (2 runs of 2 s: the two
  constants at 6.4 and 3.87 in `params` and `theta`, the record key, no
  NaN); `smoke_test_freeze.py` 61 passed on an n03 copy and 57 with
  `--ranges n02` on an n02 copy; `smoke_test_n02_ranges.py` 6 pass, 1 skip;
  `smoke_test_replay.py`, which reads both scripts, 10 pass, 2 skip, as
  before. Skipped: davinci (PBS, the real queues, the 180 s runs at
  Nn = 159); the pilot itself.
  Independent checks of commit 156f07d (2026-12-23, Opus):
  `specs/test_reports/2026-12-23_0930_incremental.md`, PASS WITH ISSUES (no
  BLOCKER; F1 MAJOR off the default path, F2 and F3 MINOR, F4 and F5 NOTE);
  `specs/change_audits/2026-12-23_0930_block30.md`, UNDECLARED DIFFERENCES,
  all MINOR or NOTE, nothing lost (C1 to C7). Settled in amendment 1
  (D-048): F1 and F2b fixed in the launcher (a repeated queue refused; any
  blank separates); F2a, S1 to S4 and C1 to C7 by this entry's corrections;
  F3, F4, C3 in `APPLY_LCDUP.txt`; F5 left, as stated under Worker. After
  amendment 1 [SANDBOX, the same versions]: `smoke_test_n03.py --sim`
  8 pass, 1 skip, with the new QUEUES_SPEC cases;
  `smoke_test_freeze.py` 61 passed (n03) and 57 (`--ranges n02`);
  `smoke_test_n02_ranges.py` 6 pass, 1 skip; `smoke_test_replay.py` 10
  pass, 2 skip; `apply_n03_x0_patch.py --self-test` PASS; byte checks
  clean. The stage's page in `specs/roadmap/` reads the specification
  from `main`, so it shows Block 30 as planned until the branch is merged.
  Second round, on amendment 1 (156f07d to b291ac1, Opus):
  `specs/change_audits/2026-12-23_0945_block30_amendment1.md`, ONLY THE
  DECLARED CHANGE, no finding, nothing lost (77 launcher cases equal between
  the two versions); `specs/test_reports/2026-12-23_0945_incremental.md`,
  PASS WITH ISSUES with no BLOCKER, MAJOR or MINOR: one NOTE older than this
  block (F1: TARGET is not validated; a TARGET that is not an integer makes
  the launcher submit nothing, write a provenance file and exit 0; left, no
  command of `APPLY_LCDUP.txt` sets TARGET) and two gaps of wording, closed
  in this entry and in Block 18.

### Block 31: the register of identification codes and its tool (D-052)

- Modules: `specs/register/eqcodes.py`, `specs/register/smoke_test_eqcodes.py`
  (both new); the register's content, `specs/register/units/*.yaml`, and
  `specs/register/residues.yaml` are written by later blocks and are data of
  this tool. Python 3.9 or later, the standard library and PyYAML only (no
  numpy, no brian2: the tool reads source text, it imports none of it).
- Purpose. Every equation and every implementation of an algorithm has an
  identification code `<AREA>-<OBJECT>-<NN>` (D-052). The register ties each
  code to the exact text of its unit in the source. The tool checks that tie,
  so that a unit cannot change, appear or disappear without its code
  changing, and a change outside every unit is reported too.
- Definitions.
  - Code: matches `^[A-Z]{2,4}-[A-Z0-9]{2,6}-[0-9]{2}$`. Stem: the code
    without `-<NN>`. Revision: `<NN>`, from `01`. At most one code per stem
    is in force.
  - Normalised text N(t) of a text t: every maximal run of whitespace
    (spaces, tabs, line feeds, carriage returns) replaced by one space, then
    leading and trailing space removed. Nothing else is altered (case,
    comments and string contents are kept).
  - Scope text of a place: for `symbol: <module>`, the whole file; otherwise
    the source lines `lineno..end_lineno` of the function or class with that
    dotted qualified name (`ast`; nested names as `Outer.inner`; the first
    definition with that name at its level; decorators excluded). A file that
    is not Python has the single symbol `<module>`.
  - Fingerprint of a text: the first 16 hexadecimal digits of the SHA-256 of
    N(text) in UTF-8.
- Register file format (`specs/register/units/<part>.yaml`, UTF-8, one
  top-level key `units`, a list). Each unit:
  - `code` (required), `name` (required), `kind` (required; one of
    `equation`, `rule`, `algorithm`, `coupling`, `scheme`, `table`, `data`),
    `statement` (required: the equation or rule as implemented, or a pointer),
    `stated_in` (optional), `reach` (required: `both`, `full`, `neuronal`, or
    `option:<name>`), `mirrors` (optional list of stems), `label` (optional:
    the name of an existing identification constant), `status` (optional;
    `in force`, the default, or `retired`);
  - `places` (required unless retired; one or more). A place has `file`
    (path from the repository root) and either
    `symbol` + `text` (+ `count`, default 1): N(`text`) must occur exactly
    `count` times, as a substring, in N(scope text); occurrences are counted
    without overlap, left to right; or
    `whole_file: true`: the place is the whole file, compared by the SHA-256
    of its bytes, given as `sha256`;
  - `identical` (optional, default false): when true, N(`text`) of all the
    unit's text places must be equal;
  - `history` (required): a list of revisions in order, each with `rev`,
    `date`, `commit`, `decision`, `block`, `change`, and optional `evidence`
    and `results`. The revisions are `01`, `02`, ... without a gap, and the
    last equals the code's `<NN>`.
- Residue [superseded: amendment 4 restates what is compared]. For each
  file with at least one text place: take N(whole file
  text) and replace every occurrence of every registered N(`text`) of that
  file by `<<STEM>>`, longest text first, ties by stem; the residue
  fingerprint of the file is the fingerprint of the result. The same is done
  per symbol for each symbol that holds a place. `specs/register/residues.yaml`
  holds them (`files: {path: fingerprint}`, `symbols: {path: {symbol:
  fingerprint}}`); `freeze` writes it, `check` compares. Lines of the form
  `# codes: ...` (below) are removed before a residue is computed, so that
  annotating changes no residue.
- Code comments (Python files only). For each top-level statement of a scope
  (for `<module>`: of the module; otherwise of the function or class body)
  inside which at least one registered text of that scope starts, the line or
  lines immediately above the statement's first line read
  `# codes: <CODE> <CODE> ...` at the statement's indentation: the codes
  whose text starts in that statement, sorted, at most 79 columns per line,
  further lines again starting with `# codes:`. Only real comment tokens
  count (`tokenize`): the same characters inside a string are not a comment.
  `annotate` writes these lines and removes stale ones; it is idempotent and
  changes no other byte. `check` requires them to be exactly these.
- Command line (`python specs/register/eqcodes.py <command> [--root <repo
  root, default: two levels above the script>]`):
  - `check`: exit 0 and the line `REGISTER OK: <n> codes in force, <m>
    places, <f> files` when nothing is wrong; otherwise exit 1 and one line
    per problem, `<KIND>: <code or path>: <message>`, with KIND one of
    SCHEMA (format of a file or of a code; a stem in force twice; a revision
    gap; `mirrors` naming an unknown stem), MISSING (a text found fewer times
    than `count`, with the number found), AMBIGUOUS (found more often),
    IDENTICAL (texts of an `identical` unit differ), DATA (a `whole_file`
    hash differs or the file is absent), RESIDUE (a file or symbol residue
    differs from `residues.yaml`, or is absent from it), COMMENT (a
    `# codes:` line missing, stale or different), OVERLAP (two registered
    texts of one file overlap in the normalised file text). All problems are
    reported, not only the first.
  - `freeze`: writes `residues.yaml` from the present source; exit 1 without
    writing if `check` would report anything but RESIDUE.
  - `annotate [--dry-run]`: writes the `# codes:` lines; `--dry-run` prints
    the files it would change and exits 1 if any.
  - `list [--json]`: the codes in force, sorted, one per line.
  - `digest`: the first 12 hexadecimal digits of the SHA-256 of the sorted
    codes in force joined by line feeds, with a final line feed.
  - `render`: writes `specs/REGISTER.md` (deterministic): the header of
    `references/register_template.md` of the scientific-coding skill, the
    table of codes in force (code, name, kind, reach, places as
    `file`:`symbol`, fingerprint of each place), the history, the retired
    codes, and the residues.
  - `diff <commit_a> <commit_b>`: reads both registers and both sources with
    `git show`, without touching the working tree, and prints: stems revised
    (`A -> B`), added, retired; stems whose code is unchanged while the
    N(text) of a place changed; files and symbols whose residue, recomputed
    at each commit, differs. Exit 0 when there is no difference, 1 otherwise.
- Public API (importable as a module; pure functions except where a path is
  written): `normalise(text: str) -> str`; `fingerprint(text: str) -> str`;
  `load_register(root: Path) -> list[dict]`; `scope_text(path: Path,
  symbol: str) -> str`; `check(root: Path) -> list[tuple[str, str, str]]`
  (kind, subject, message; empty when all is right);
  `residues(root: Path) -> dict`; `codes_in_force(root: Path) -> list[str]`;
  `digest(codes: list[str]) -> str`.
- Parameters: none beyond `--root`. No configuration file.
- Library calls relied on: `ast`, `tokenize`, `hashlib`, `subprocess` (git,
  for `diff` only), `yaml.safe_load` / `yaml.safe_dump`.
- Custom code: the whole tool. Checked: no library ties text fragments inside
  functions to external identifiers with a residue (considered: `ast`
  hashing alone, which cannot see a unit that is part of a string; `git
  blame` and line markers, which cannot split one line into several units).
- Test oracles (`smoke_test_eqcodes.py`, on a temporary repository it
  builds; no network):
  - known answer: `normalise` and `fingerprint` on fixed strings (the SHA-256
    of the normalised bytes computed in the test with `hashlib`); `digest` of
    a fixed list;
  - reference: on a synthetic module with two functions, a model string
    holding three units on two lines, and a second copy of one unit, a
    correct register gives `REGISTER OK` with the counts expected;
  - each problem kind is produced by exactly one seeded defect and by no
    other: a character changed inside a unit (MISSING), a unit duplicated
    (AMBIGUOUS), a line added outside every unit (RESIDUE, naming file and
    symbol), an `identical` pair made to differ, a data file changed, a
    `# codes:` line removed, edited, and one placed inside a string (still
    COMMENT missing), two overlapping texts, a stem in force twice, a
    revision gap, a malformed code;
  - invariants: [superseded by amendment 4, item 1: only trailing
    whitespace and empty lines change no result] reformatting whitespace of
    the whole source changes no
    result; `annotate` then `check` is clean and a second `annotate` changes
    no byte; `annotate` leaves the residues equal; `freeze` then `check` is
    clean;
  - `diff` on two commits of the temporary repository: a revised stem, an
    added stem, a retired stem, a text changed under an unchanged code, and
    a residue change are each reported, and two identical commits give exit
    0;
  - contract: exit codes; every line of output starts with a KIND or
    `REGISTER OK`; `render` is byte-identical when run twice;
  - edge cases: an empty register (0 codes, exit 0); a unit whose text spans
    a line break; a nested function; a non-Python file with `<module>`;
    non-ASCII characters in a source file; a missing file (MISSING, not a
    traceback).
- Amendment 2 (2026-12-23, D-054 [orchestrator]; on the issues the block's
  implementer raised, each reproduced by it on a copy of the repository).
  Where it differs from the text above, this amendment holds.
  1. Line structure is checked. N(t) stays the way a registered text is
     FOUND, and nothing else: it cannot see a statement moved out of a loop
     by its indentation, or a line feed removed so that a declaration falls
     into a comment. Everything that is COMPARED uses the structural text.
     Structural text S(t): line ends CRLF and CR read as LF; each line has
     its tabs expanded to 8 columns, its trailing whitespace removed, and
     every run of spaces after its first non-space character replaced by one
     space, its leading spaces kept; empty lines are dropped; the lines are
     joined by LF.
     - Place fingerprint: for each occurrence of a text place, the
       fingerprint (16 hexadecimal digits of the SHA-256) of
       `<i>` + LF + S(slice), where the slice is the raw source from the
       first to the last character of the occurrence and `<i>` is the number
       of leading spaces (tabs expanded) of the raw line on which the
       occurrence starts. A place with `count` > 1 has one fingerprint per
       occurrence, in source order.
     - Residue of a file: the raw file text with its `# codes:` comment
       lines removed and every occurrence of every registered text replaced
       by `<<STEM>>`; then S of the result; then the fingerprint. Per symbol
       likewise, on the symbol's source lines, replacing every registered
       text of the file that lies inside them.
     - `residues.yaml` holds `files`, `symbols`, `places` (`{CODE: [list of
       place fingerprints, places in register order, occurrences in source
       order]}`) and `watched` (item 5). `freeze` writes all four.
     - New problem kind LAYOUT: the N(text) of a place is found the right
       number of times, but a place fingerprint differs from `residues.yaml`
       (or is absent from it): the unit's words are the same and its line
       breaks or indentation are not.
     - The whitespace oracle is narrowed: adding or removing trailing
       spaces, empty lines, and [superseded by amendment 4, item 1: spaces
       inside a line are compared] spaces inside a line after its first
       non-space character changes no result; changing a line's indentation,
       joining two lines or splitting one is reported (LAYOUT inside a unit,
       RESIDUE outside).
     - `diff` reports LAYOUT lines as well, from the place fingerprints
       recomputed at each commit.
  2. The oracle "each problem kind is produced by exactly one seeded defect
     and by no other" is withdrawn: it contradicted the definitions. The test
     asserts, for each seeded defect, the exact SET of kinds that follows
     from them (for example a character changed inside a unit: MISSING,
     RESIDUE and COMMENT; a unit duplicated: AMBIGUOUS and RESIDUE; a
     `# codes:` line moved into a string: COMMENT and RESIDUE), and that no
     other kind appears. Nothing is suppressed: a second, independent change
     in the same file must stay visible.
  3. `reach` also takes `none` (not reached from the main path). The plan
     registers no such unit at adoption; the value exists for a unit that
     stops being reached and is kept.
  4. A retired unit has `retired: {date, commit, decision, reason}` (all
     four required when `status: retired`; SCHEMA otherwise). The optional
     file `specs/register/areas.yaml` has `areas` (`{AREA: description}`),
     `adopted` (`{commit, date}`) and `watch` (item 5); `render` prints the
     area descriptions and the adoption from it, and without it the number
     of codes per area and the earliest first revision. An AREA in force
     that `areas.yaml` exists but does not describe is SCHEMA.
  5. Watched files: `watch` in `areas.yaml` is a list of paths of files that
     hold no registered text but belong to the pipeline. Each has a residue
     (S of the whole file, fingerprint) under `watched` in `residues.yaml`;
     a difference, or a watched file that is absent, is RESIDUE.
  6. Confirmed as the implementer chose them: texts are searched after the
     `# codes:` lines are removed; OVERLAP compares the occurrences of
     places within their own scopes; a symbol's residue replaces every
     registered text of the file inside it, and replaced text is not
     searched again; RESIDUE also for an entry of `residues.yaml` that no
     registered text or watched file answers to, and for an unreadable
     `residues.yaml`; COMMENT also for stale `# codes:` lines in Python
     files that no longer hold a unit; a missing symbol or a file that does
     not parse is MISSING; a missing `units` folder is SCHEMA; SCHEMA is
     strict (unknown or repeated keys, a `commit` that is not a string, a
     code registered twice); a text that starts in no top-level statement of
     its scope gets no `# codes:` line [corrected by amendment 6, item 6:
     the statement is found by line]; `# codes:` lines go above decorators
     and above the logical line; a name defined inside `if` or `try` belongs
     to the enclosing level; only `.py` files are Python; `annotate` refuses
     to write while there is a SCHEMA problem; the order is `annotate`, then
     `freeze`; `render` shows the stored residues; `list --json` prints an
     array; exit code 2 when a command could not run; `diff` prints
     REVISED, ADDED, RETIRED, TEXT, LAYOUT, RESIDUE and SCHEMA lines and may
     use `git ls-tree` and `git rev-parse`.
  A note for the blocks that write units: a short text can also occur in a
  comment of the same scope (the trial met `(unless refractory)` twice);
  take a longer text or state the `count`.
- Amendment 3 (2026-12-23, D-054 [orchestrator], on the implementer's
  second report). Where it differs from the text above, this amendment holds.
  1. In a residue (of a file, of a symbol), only the occurrences that a place
     registers within its own scope are replaced by `<<STEM>>`. A copy of a
     registered text that no place declares (in another function, or beyond
     the place's scope) stays as raw text in the residue, so a change of its
     words or layout is RESIDUE. This replaces "every occurrence of every
     registered text" in the entry and in amendment 2 (items 1 and 6).
     Reproduced by the implementer: two functions with the same loop, one
     registered; a statement moved out of the loop of the other was not
     reported.
  2. Confirmed as the implementer chose them: `freeze` refuses only when
     `check` would report something other than RESIDUE or LAYOUT; place
     fingerprints are taken after the `# codes:` lines are removed; LAYOUT is
     also reported when source and register text change together under an
     unchanged code, until `freeze`; re-indenting the first line of a unit
     gives LAYOUT and RESIDUE; SCHEMA also for `retired` on a unit in force,
     a watched file that holds a registered text, an unknown key in
     `areas.yaml`, an `areas.yaml` without `areas`; after a code is revised
     `check` is unclean until `freeze`; in `diff`, LAYOUT only for an
     unchanged code whose text is the same and found the registered number
     of times at both commits; `# codes:` lines of a watched file count in
     its residue; `render` shows the stored place fingerprints or "not
     frozen", and the first 16 digits of the SHA-256 of a `whole_file`
     place; the public `fingerprint()` works on N(t).
- Amendment 4 (2026-12-23, D-055 [orchestrator], on the final check of
  commit a9a0163: findings F1 to F4 and questions S1 to S4 of
  `specs/test_reports/2026-12-23_1610_incremental.md`). This amendment
  restates, whole, WHAT IS COMPARED; it replaces the bullet "Residue" of the
  entry, item 1 of amendment 2 and item 1 of amendment 3 where they differ,
  and it gives the definitions the property they are meant to have, with a
  test of that property.
  1. Structural text S(t), strict: line ends CRLF and CR read as LF; tabs
     expanded to 8 columns; the trailing whitespace of each line removed;
     empty lines dropped; nothing else altered. Spaces inside a line are
     kept (amendment 2 collapsed them; a change of spaces inside a string
     literal was then invisible, S1).
  2. Segments. In a file, after its `# codes:` comment lines are removed,
     every occurrence that a text place registers within its own scope is a
     segment, named `STEM#p.k`: p the number of the place within its unit
     (register order, from 1), k the number of the occurrence within the
     place (source order, from 1). Segments do not overlap (OVERLAP).
  3. Place fingerprint of a segment: the fingerprint (16 hexadecimal digits
     of the SHA-256) of `<i>` + LF + S(raw text of the segment), `<i>` the
     number of leading spaces, tabs expanded, of the raw line on which the
     segment starts.
  4. Residue of a file: the raw text with every segment replaced by
     `<<STEM#p.k>>`, then S, then the fingerprint. Residue of a symbol: the
     same on the symbol's source lines, for the segments that lie entirely
     inside them. The name of the segment is in the placeholder so that two
     texts of one unit cannot be exchanged unseen (F1).
  5. The property. For a file whose fingerprints are frozen, let E be any
     edit of the file and let T be the file without its `# codes:` lines. If
     S(T) after E differs from S(T) before E, `check` reports at least one
     problem. If S(T) is unchanged, `check` reports none, unless E touched a
     `# codes:` line (then COMMENT, when the lines are no longer the
     expected ones). So the only edits that pass unreported are of trailing
     whitespace and of empty lines.
     Test oracle of the property (added to the smoke test, fixed seed): on
     the synthetic module, with units in model strings, units of several
     places in one function, a unit with `count` 2 and an unregistered copy,
     at least 400 random edits, each applied alone to a fresh copy: a
     character replaced, inserted or deleted anywhere (inside units, between
     them, inside string literals and comments); a line deleted, duplicated,
     re-indented; two adjacent lines exchanged or joined; one line split; two
     segments of one unit exchanged; two segments of different units
     exchanged. For each edit the test computes S(T) itself and asserts the
     property in both directions; no escape is tolerated. The same test runs
     on a copy of a real source file when the environment variable
     `EQCODES_MUTATION_FILE` names one together with a register in
     `EQCODES_MUTATION_ROOT` (skipped otherwise, with the reason).
  6. `diff` (F2): for each of the two commits it also runs the placement of
     every unit and prints, prefixed by the commit, every DATA, MISSING,
     AMBIGUOUS and OVERLAP problem found there; a `whole_file` place is
     compared by the SHA-256 of the file's bytes at each commit (a DATA line
     when they differ under an unchanged code, whatever the register says);
     exit 1 when any problem or any difference is printed.
  7. `list` and `digest` (F3) exit 2, with a message on standard error and
     nothing on standard output, when the `units` folder is missing, the
     register cannot be read or `check` would report a SCHEMA problem.
  8. An entry of `units/` whose name ends in `.yaml` and is not a regular
     file is SCHEMA (F4). No command ends with a traceback: an unexpected
     error exits 2 with one line.
  9. `# codes:` lines go above the first line of the statement, its
     decorators included: for a decorated definition above its first
     decorator, whether or not the definition is on one line (S3).
  10. The header of `render` is a fixed text held in the tool; no file
      outside the repository is read (S2).
- Amendment 5 (2026-12-23, D-055 [orchestrator]; three escapes found by the
  mutation test of amendment 4 itself, each reproduced by the implementer).
  1. Tabs are expanded once, line by line, on the whole file text T (8
     columns, from the column where each tab stands), before anything else;
     segments, place fingerprints and residues are cut from that expanded
     text. (Expanding inside a cut segment restarted the columns at 0: a
     space retyped as a tab inside a unit passed unseen.)
  2. A file that holds a registered text and contains, literally, a string of
     the form `<<STEM#p.k>>` of a code in force is SCHEMA.
  3. The property of amendment 4, item 5, has one more exception, stated: an
     edit that leaves S(T) unchanged and makes the file stop parsing as
     Python (a space after a continuation backslash, tabs mixed with spaces)
     is reported, as MISSING. The test counts these apart.
  4. Confirmed as the implementer chose them: empty lines between a
     `# codes:` line and its statement are accepted, as are line ends and
     tabs that stand for the same indentation; any other change of a
     `# codes:` line, trailing spaces included, is COMMENT; `load_register`
     (and so `codes_in_force`, `residues`, `render`) raises when the `units`
     folder is missing; `diff` prints the kind first, then the commit; a
     changed `whole_file` place gives two DATA lines in `diff`; `p` counts
     every place of the unit, `whole_file` places included; S(T) is taken
     after decoding, so a byte-order mark is not compared.
- Amendment 6 (2026-12-23, D-056 [orchestrator]; the second final check,
  report `specs/test_reports/2026-12-23_1805_incremental.md`: PASS WITH
  ISSUES, no BLOCKER and no MAJOR; findings F1 to F5, S1, S2). No fingerprint,
  residue or digest of a file without tabs changes.
  1. The 79 columns of a `# codes:` line are counted with tabs expanded to 8
     columns from the column where each stands, as everywhere else in this
     entry (F1, S1). `annotate` and `check` use the same count, so that
     retyping an indentation tab as spaces, which leaves S(T) unchanged, is
     not reported.
  2. A register file that contains a YAML anchor or alias is SCHEMA, and no
     command runs without end on one (F2).
  3. `render` exits 2 with one line on standard error and writes nothing
     when the register has a SCHEMA problem or cannot be read, as `list` and
     `digest` do (F3).
  4. In `specs/register/units/`, every entry other than a regular file
     named `*.yaml` and the file `.gitkeep` is SCHEMA: a file `*.yml`, any
     other file, a subfolder (F4).
  5. A register file, `residues.yaml`, `areas.yaml`, or a file that holds a
     registered place or is watched, when it is a symbolic link, is SCHEMA,
     for `check` and for `diff` alike (F5).
  6. "The statement inside which a registered text starts" is decided by
     line: the top-level statement of the scope whose lines hold the line on
     which the text starts; for a text that starts on the line of the scope's
     own `def` or `class` (in its signature), the `# codes:` line stands
     above that definition, as the tool does (S2).
  7. Smoke test: each of items 1 to 5 gets a case (for item 1, the
     tester's: five codes of 13 characters under one tab; the tab retyped as
     8 spaces gives REGISTER OK), and the targeted edits of the mutation
     test include an indentation tab retyped as spaces under a `# codes:`
     line.
- Amendment 7 (2026-12-23, D-056 [orchestrator]; the implementer's issue on
  amendment 6, item 6, shown on three definitions: the tool wrote the line
  only when the body stood on the line of the `def`).
  1. Item 6 holds as written, and the tool is made to do it: a text that
     starts anywhere in the header of its own scope (from the line of the
     `def` or `class` to the line before the first statement of the body,
     continued signatures included) gets its `# codes:` line above that
     definition and above its decorators. One smoke-test case: a body on the
     next line, and a signature continued over two lines. No fingerprint,
     residue or digest changes.
  2. Confirmed as the implementer chose them: a symbolic link anywhere on
     the path below the root counts; a link is not followed (a linked source
     is SCHEMA and MISSING, a linked register file SCHEMA and its units are
     not read); `residues.yaml` or `areas.yaml` that exists and is not a
     regular file is SCHEMA; anchors and aliases are refused in `areas.yaml`
     (SCHEMA) and in `residues.yaml` (unreadable: RESIDUE); `load_register`
     raises for the forbidden entries of `units/`; a temporary file an
     editor leaves in `units/` is SCHEMA.
- Register content, first registration (2026-12-23, D-052, D-056
  [orchestrator]; the plan approved by the author on 2026-12-23). Source: the
  inventory drafts `specs/inventory/2026-12-23/` (taken at commit 88de37e;
  line numbers there are those of that commit, and `HPC_main_sweep.py` has
  changed since in `build_axis_declaration`, Block 32: a text is located by
  its words, never by its line number).
  1. Files: `specs/register/units/neuron_synapse.yaml` (inventory A),
     `astrocyte_couplings.yaml` (B), `network_geometry.yaml` (C),
     `drivers.yaml` (D1 and D2 together). One file has one writer.
  2. Registered: every unit of the inventory whose "Reached" is "Neuronal
     and Full", "Full only" or "Neuronal only" (`reach: both`, `full`,
     `neuronal`). A unit "not called from the main path" is not registered
     (amendment 2, item 3): its lines stay in the residues, so a change of
     them is still reported, and the list of these units goes to the author
     with the second step (D-051). A unit the inventory marks "doubtful" is
     registered, with the word in its `name`.
     A unit whose code is entered only with a command-line option that is
     off by default takes `reach: option:<name>` (the option's name without
     dashes); a unit that runs at the defaults and gives a null result there
     keeps its mode (final check, S4).
     Values are outside the register (final check, F2): a parameter value,
     a default, a nominal vector, a prior box or another table of values is
     not a unit (the inventory's rule; D-051: campaign settings are not
     versions). The rules and formulas that use them are units. A changed
     value is reported as RESIDUE of its file and symbol, so it does not
     pass unseen, and the codes and the digest stay what they were: the
     digest identifies equations and algorithms, the values are in each
     run's own record.
  3. Code: the inventory's stem with `-01`. One unit per stem. A stem whose
     lines stand in several places, or in both driver files, is one unit with
     several places (same text in one symbol: one place with `count`; equal
     texts in several symbols or files: several places and `identical:
     true`). A stem proposed twice for different things is reported, not
     registered twice.
  4. Text of a place: copied character for character from the file at the
     contract commit: the statement or statements, or the line or lines of a
     model string, that implement the unit and nothing more. Contiguous lines
     of one unit are one text; lines apart are separate places. Several units
     on one line take disjoint parts of the line (for example an equation and
     its `(unless refractory)` flag). A text must be found exactly `count`
     times in its symbol; where a short text also occurs with another meaning,
     it is extended until it does not, or the units are merged, and the
     report says so. No two texts overlap, within a file or between files.
  5. `symbol`: the innermost function or class that holds the text, by its
     dotted qualified name; `<module>` at module level.
  6. `name`, `kind`: from the inventory (kind by its form and role: a
     differential or algebraic equation `equation`; an event statement, a
     threshold, a reset, a clamp `rule`; a draw, an estimator, a procedure
     `algorithm`; a term by which one mechanism acts on another `coupling`;
     the integration method, the time step, the order of operations, the
     random-number scheme `scheme`; a table of data `table`).
     `statement`: the inventory's "As implemented", in ASCII, every symbol by
     its name in the code, units kept; read against the code, not completed
     from the literature. `stated_in`: the inventory's "Stated in", when it
     names a document. `label`: the inventory's "Existing label", when it
     names a constant of the code. `mirrors`: the stems the inventory names
     as written twice for the same mathematics.
  7. `history`: one revision, `rev: "01"`, `date: "2026-12-23"`, `commit`:
     the contract commit of this registration (short hash, as a string),
     `decision: "D-052"`, `block: 31`, `change: "first registration"`.
  8. The writers touch no source file. Each verifies its file on a temporary
     copy of the repository: `annotate`, `freeze`, `check` giving REGISTER
     OK, and the tool's mutation test on that copy for each source file it
     registers (1,000 edits, 0 escapes, 0 reports without cause).
     `annotate`, `freeze`, `areas.yaml` and `render` on the branch are the
     orchestrator's, after the four files are merged and checked together.
  9. Settled on the writers' reports (2026-12-23, [orchestrator]). The stem
     RNG-TOPO was proposed by the two driver inventories for two things
     (verified in the code): it stays with the three generators of the
     topology draws (`build_topology` in `HPC_single_run.py`:
     `np.random.default_rng` of `seed_neuron`, `seed_synapse`,
     `seed_astro`); the seed root of a topology in the sweep
     (`topo_seed_base` drawn from the master generator in `main` of
     `HPC_main_sweep.py`) is RNG-TROOT. Both `reach: both`, kind `scheme`;
     each names the other and RNG-TOPOFF in `mirrors` only if it is the same
     mathematics written twice, which it is not: no `mirrors` between them.
     Mirrors across register files, added once all four files exist:
     NEU-BIAS with RNG-BIAS and SWP-BIAS (the per-neuron bias draw);
     NET-XYLIB with TOP-NPOS and TOP-APOS (the positions the drivers
     overwrite). `mirrors` are written on both sides.
  10. Status (2026-12-23) [SANDBOX: python 3.13.18, PyYAML 6.0.3]: the four
     files are written, each by one independent agent, gated and merged:
     272 codes in force (55 neuron and synapse, 75 astrocyte and couplings,
     16 network, 126 drivers), 421 places in 3 source files, 435 frozen
     place fingerprints in 75 symbols; by reach 139 both, 118 full, 3
     neuronal, 12 by option [corrected 2026-12-23: 137 was the count before
     RNG-TOPO and RNG-TROOT were added; change audit F4]; digest `3a8dd97c3277`. Run by the orchestrator
     on the branch: `annotate` (275 `# codes:` lines added: 114 in
     `ASD_fun_BD_cpp.py`, 95 in `HPC_single_run.py`, 66 in
     `HPC_main_sweep.py`), `freeze`, `check` (REGISTER OK), `annotate
     --dry-run` (nothing), `render`; each of the three sources has an equal
     syntax tree before and after and is byte-identical once the added lines
     are removed; every stem is used once, every registered stem is a
     reached stem of the inventory or RNG-TROOT, every reached stem is
     registered, every `mirrors` entry is written on both sides; the smoke
     tests of the drivers and of the LindaColloDUP patch scripts pass on the
     annotated sources (kernel record 7 pass 1 skip; n02 ranges 6 pass 1
     skip; n03 7 pass 2 skip; the five patch self-tests). By the writers
     only: the mutation test on each source file with the writer's own
     register (1,000 edits each, 0 escapes, 0 reports without cause).
     Not registered: the 73 units [corrected 2026-12-23, final check S2: not
     74; REG-GROUP is reached in part and registered] the inventory found not reached
     (ANL 23, GEO 16, MEA 10, AST 8, SYN 4, AIC 3, NET 3, CPL 3, NEU 1,
     PRI 1, REC 1). `areas.yaml` describes the 16 areas and watches no file
     yet. The mathematical reading in each `statement` is the inventory's
     and its writer's: not confirmed by the author.
     Independent checks of the first registration (commit 5b1b952): final
     check PASS WITH ISSUES (`specs/test_reports/2026-12-23_1900_incremental.md`:
     codes, places, place fingerprints and residues recomputed by the
     tester's own code and equal; all 272 statements read against the code
     without a disagreement; compiled single run and sweep equal to the
     base; one MAJOR, the rule A blocks, settled in Block 27 amendment 4);
     change audit UNDECLARED DIFFERENCES
     (`specs/change_audits/2026-12-23_1900_register.md`: the same finding,
     settled the same way; the sources differ by the comment lines only
     and compiled runs give byte-equal arrays in both modes).
  11. Change scope of the first registration (for the change audit, D-049).
     Changes: in `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`,
     `HPC_single_run.py` and `HPC_main_sweep.py`, comment lines of the form
     `# codes: <CODE> <CODE> ...` are added, each on a line of its own at the
     indentation of the statement below it (114, 95 and 66 lines). New files:
     the four files of `specs/register/units/`, `specs/register/areas.yaml`,
     `specs/register/residues.yaml`, `specs/REGISTER.md`. The tool
     (`specs/register/eqcodes.py`, `smoke_test_eqcodes.py`) changed by
     amendments 4 to 7 and is checked against this entry by the integration
     tester, not by the change audit. `specs/SPEC.md`, the reports under
     `specs/test_reports/` and `specs/change_audits/` changed as documents.
     Must not change: every other byte of the three source files (no
     statement, no string, no other comment, no blank line, no line end);
     what any run computes, draws, records or prints; every other file under
     `hpc/`; no `# codes:` line inside a string.
     Declared after the change audit (report
     `specs/change_audits/2026-12-23_1900_register.md`, F3 and F5): the
     SHA-256 of each of the three files changes with the added lines, and
     with it every hash of them that a launcher or the replay plan records
     (`lib_sha256` and the like): a record made from this commit on differs
     in those hashes from one made before, for the same behaviour. No code
     found compares a recorded hash (the auditor's search; `replay_sets.py`
     writes it). The line numbers of the three files shift by up to 114, 95
     and 66: documents that cite them by line are corrected when this branch
     is merged, and new citations use the code of the unit instead. The
     comparison of rule A blocks by `apply_async_receptors.py` is amended in
     Block 27, amendment 4.
  12. Corrections after the review of 2026-12-24 (D-058, the author's
     request for a further check; D-062 [orchestrator]). Five independent
     reviewers read the 272 entries against the code; their reports are
     `specs/register_reviews/2026-12-24_*.md`. All five: HOLDS WITH
     CORRECTIONS; 2 entries WRONG (AIC-DUNIT, TOP-CALL), the others
     imprecise or not compliant in a field. No source file changes in this
     wave except the `# codes:` comment lines that `annotate` rewrites
     (item 13). Rules settled on their findings:
     a. A correction of the register that changes no source file keeps the
        code at its revision: revision 01 is the first registration as
        corrected, and each corrected unit gets `evidence: corrected after
        the review of 2026-12-24 (<report>, <finding IDs>)` in its
        revision 01, or the rule of this item when no finding names it.
        A new revision is for a change of the code.
     b. `reach` names the modes in which the unit's result is used by the
        run. A unit that is also executed in another mode without effect
        keeps the mode where it has effect, and its statement says so. A
        unit that is entered only with an option at a value other than its
        default has `option:<name>`, and its statement names the value.
     c. `mirrors` lists every other unit in force that implements the SAME
        quantity or step of the model again, so that a change of one for a
        reason of the model must be made in the other too: the same
        equation written once per mode or per code path; the copy of an
        equation used to compute an initial condition; the copy in a driver
        of a computation of the library. Two different mechanisms that
        share a functional form are not mirrors (two first-order decays or
        relaxations, two sums over links, two thresholds, two distance caps,
        the Hill functions of different receptors, the positions of two
        populations drawn by the same call). The relation is written on
        both sides, in any of the four files, and is complete within a
        group (if A mirrors B and B mirrors C, then A mirrors C), except
        through a unit that serves two populations or two mechanisms: the
        units that copy it for different populations do not mirror each
        other (NET-XYLIB is mirrored by TOP-NPOS and by TOP-APOS, which
        do not name each other; network review G8 is not applied).
        [narrowed 2026-12-24 on the writers' reports: the first wording,
        "the same formula or rule up to the names of its variables and
        parameters", made every unit of a common form a mirror of every
        other]
     b'. Added to rule b on a writer's question: a unit that is executed
        and whose result is overwritten before it is used, in every mode,
        keeps the modes in which it is executed, and its statement names
        the unit that overwrites it (NET-XYLIB, AST-POS, NEU-BIAS).
     d. `label` is one name: the constant of the code whose value changes
        when this unit's scheme changes. A name that only groups or holds
        something (LOG_BASE, RUN_SEED_HOLDER) is not a label; a unit with
        no such constant has no label; other constants a unit writes are
        named in its statement.
     e. A statement names parameters by their names in the code and does
        not quote their values (values are outside the register, item 2);
        a default that the statement needs is given as "the default of
        <name>".
     f. `kind`: a unit conversion or a selection between models is `rule`;
        a call that builds a group or an object of the model with given
        arguments is `algorithm`.
     g. Every draw states its distribution, its generator and its seed (by
        the unit that sets it); every quantity read within a time step
        states when it is read (Brian2's schedule: the slot and whether the
        state has been updated in that step).
     h. Plotting is not registered: TOP-VPOLY, which serves figures only,
        leaves the register (its lines go to the residue) and is kept
        there as `status: retired`, so that the code leaves a trace and
        its stem is not used again; copies of a registered computation
        inside figure code are not places.
     i. New units: SYN-MODE (the rule that selects the release model by the
        mode string); AST-PDEF and GLT-PDEF (the library defaults copied to
        each astrocyte and each release unit, as NEU-PDEF and SYN-PDEF do);
        REC-TMETA and REC-JARGS (the records `topology_meta.json` and
        `job_args.json`). The choice of the library file (`lib_dir`) and the
        check of a table's columns stay plumbing.
     j. Every finding of the five reports with severity WRONG, IMPRECISE,
        NON-COMPLIANT or MISSING UNIT is applied as its reviewer proposes,
        within rules a to i; of the NOTES, those that a rule above decides,
        and those that only add a condition or a definition to a statement.
        Left as they are: the text of NET-GJVOR and the imports left out of
        texts (network report N6, N7); the symbols reused across statements
        (neuron report F14). A finding that a writer cannot apply within
        these rules is reported, not worked around.
     Areas (the orchestrator's file): NET also covers the random cell
     positions of the library; AIC also covers the initial values of the
     release units.
  13. Result and change scope of the corrections (2026-12-24) [SANDBOX:
     python 3.13.18, PyYAML 6.0.3, numpy 2.5.5]. The four writers applied
     item 12 to their files (each confirmed the findings against the code
     before writing; their reports name every finding applied or not);
     gated and merged by the orchestrator: 276 codes in force (56 neuron
     and synapse, 77 astrocyte and couplings, 16 network, 127 drivers), 427
     places, 441 place fingerprints in 71 symbols; by reach 138 both, 122
     full, 3 neuronal, 13 by option; 275 codes at revision 01 and
     PRI-KERBOX at 02; every stem once; every `mirrors` entry on both
     sides; digest `6296f4a67976`. Added: SYN-MODE, AST-PDEF, GLT-PDEF,
     REC-TMETA, REC-JARGS. Removed: TOP-VPOLY (plotting). The link the
     project adopted the codes for is now written: SYN-KAMPA, SYN-KNMDA,
     SYN-RAA, SYN-RAN and SYN-AHILL mirror each other (the Hill increment
     of the receptors at a presynaptic spike and, by rule A, at an
     asynchronous release); its writer evaluated the registered texts on
     2,000 random inputs and found the two increments equal (0 in Python,
     at most 1.1e-16 with the C++ function compiled alone).
     [corrected 2026-12-24, item 14: the five do not all mirror each other.
     SYN-AHILL mirrors the four; SYN-KAMPA mirrors SYN-RAA and SYN-KNMDA
     mirrors SYN-RAN; the units of different receptors do not name each
     other (rule c).]
     `freeze` refused the corrected texts until the nine codes whose
     registered places changed were named (`--reregister SYN-XINI-01
     AST-GJLNK-01 AIC-LINK-01 AST-EXO-01 RNG-INST-01 RNG-APPLY-01
     STA-LINKS-01 REC-KASY-01 REC-MANIF-01`); then REGISTER OK and an empty
     `annotate --dry-run`. Run by the orchestrator after the merge: the
     kernel smoke tests, the n02 and n03 campaign smoke tests, the rule A
     patcher's report on a clone (REFERENCE 1, RULE A 2, exit 0), its smoke
     test (77 passed) and `smoke_test_async_receptors.py --no-sim` (38
     passed, 4 skipped). By the writers only: the mutation test on each
     source file with the corrected register (1,000 edits each, 0 escapes,
     0 reports without cause).
     Change scope (for the change audit). Changes: the four files of
     `specs/register/units/`, `specs/register/residues.yaml`,
     `specs/REGISTER.md`; in the three source files, `# codes:` comment
     lines only, rewritten by `annotate` for the units added, removed or
     delimited anew (`ASD_fun_BD_cpp.py` 114 lines before and 115 after,
     `HPC_single_run.py` 95 and 91, `HPC_main_sweep.py` 66 and 68). Must
     not change: every other byte of the three source files; what any run
     computes, draws, records or prints; every other file under `hpc/`.
     As after the first registration, the SHA-256 of the three files
     changes with the comment lines, and their line numbers shift (by up
     to +1, -4 and +2 lines).
     Declared after the change audit
     (`specs/change_audits/2026-12-24_1900_register_corrections.md`, ONLY
     THE DECLARED CHANGE): mirror pairs added by the writers under rule c
     and not named above: SYN-YS with SYN-YA and SYN-YSK with SYN-YAK (the
     same released amount enters both pools; the first is the weakest),
     SYN-RAA with SYN-RAN, SYN-INMDA with SYN-ISIC, STA-MFRN with STA-NRATE
     and STA-RATE, PRI-THBOX with PRI-TOTHET, and the groups of the live
     astrocyte equations with their initial-state copies; `reach` changed
     by rule b without a review finding: SYN-YA, SYN-YAK, KEEP-MIXAST,
     KEEP-OLDMAN and REC-GATE from both to full. TOP-VPOLY-01 is retired,
     not deleted. [corrected 2026-12-24, item 14: SYN-RAA with SYN-RAN is
     withdrawn.] The change scope above also holds
     `specs/register/areas.yaml`, changed as item 12 orders.
  14. Settlement of the final check of the corrected register
     (`specs/test_reports/2026-12-24_1900_incremental.md`, independent
     tester on Opus at dcb9ac8: PASS WITH ISSUES, no BLOCKER, no MAJOR;
     D-062 [orchestrator]). Applied to the register, with no change of the
     model's code:
     a. PRI-KERBOX-02 -> PRI-KERBOX-03 (its F2). Block 33 amendment 1
        moved the point of `main` at which the box is built, which changes
        what a refused sweep leaves behind; that is a change of the
        algorithm and gets its own revision (rule a: "a new revision is
        for a change of the code"). Revision 02 keeps commit be1c76e and
        the refusals; revision 03 names commit bf6643f and the move. The
        two `# codes:` lines of `HPC_main_sweep.py` are rewritten; no other
        byte of a source file changes (syntax tree equal; the two kernel
        smoke tests pass: 10 pass 1 skip, 7 pass 1 skip). 275 codes at
        revision 01, one at 03; digest `2a4c7229c907` (was `6296f4a67976`).
     b. Mirrors (its F3), by rule c as written. Added: SYN-ISYN with
        SYN-ISYNF and SYN-U0N with SYN-U0A (the same quantity written once
        per mode). Removed: the links between the units of different
        receptors (SYN-KAMPA, SYN-RAA on one side; SYN-KNMDA, SYN-RAN on
        the other); SYN-AHILL, the function both receptors call, keeps all
        four (the exception of rule c for a unit that serves two
        mechanisms). Kept as declared in item 13, each for one shared term
        that is the same quantity: SYN-YS with SYN-YA and SYN-YSK with
        SYN-YAK (the released amount), SYN-INMDA with SYN-ISIC (the
        magnesium block and the reversal potential `E_nmda`, which the
        code uses in both currents).
     c. Rules completed on its notes, with no change of the register.
        Rule c: the exception also covers a unit that joins in one place
        steps which the other driver registers apart (SWP-DEVICE, RNG-ICS,
        STA-TOPO, SWP-ARGNEU): the units it joins do not mirror each other
        (its S4). Rule f: the map of several entries of the parameter
        vector to model variables with their units is `table`; one entry
        applied under a mode or an option is `rule` (its F6: REG-MSYN,
        REG-MNEU, REG-MAST, SWP-ARGNEU, SWP-ARGAST stay `table`; REG-MIB,
        REG-MSIC, SWP-ARGEXO stay `rule`). Rule b: a unit that is executed
        in every mode, has no effect on the run in any and is not
        overwritten keeps `both`, and its statement says that nothing
        reads its result (SYN-BPOS; its S6). Item 7: a unit added after
        the first registration has, in its revision 01, the date, commit
        and decision of the change that added it (its S7).
     d. Left: `evidence` that names a rule and no finding (its F4; rule a
        allows it since 6a0874b). TOP-VPOLY-01 (its F7) is retired since
        6a0874b. `--reregister` passes a text changed together with its
        source as well as a correction of the register alone (its S5): the
        tool cannot tell the two apart, the person who freezes says which
        it is, and `diff` prints TEXT for either, which is what the change
        audit reads.
     e. For the tool, as amendment 9 below (its F1, F5, S1).
     f. Not of this block: `smoke_test_astro_drive.py` fails on the random
        failure of the 3-D figure drawn before the run (its F8; section 8,
        open with the author since 2026-11-04). Not completed by the
        tester: the mutation test on `HPC_single_run.py` with the real
        register (interrupted by a restart of the session; done on the
        other two files, 1,000 edits each, 0 escapes).
- Amendment 8 (2026-12-24, D-062 [orchestrator]; review of the register as
  a whole, findings G1 to G6 of
  `specs/register_reviews/2026-12-24_network_and_whole.md`).
  1. A registered text cannot change under an unchanged code without being
     said (G1). `residues.yaml` holds for each place, beside its
     fingerprint, the fingerprint of N(text) (`words`). `check` reports the
     new kind TEXT, and not LAYOUT, when the N(text) of a place differs from
     the frozen `words` while the unit's code is the one frozen. `freeze`
     refuses (exit 1, nothing written) while a TEXT problem stands, unless
     the code is named in `--reregister CODE [CODE ...]`, the form for a
     correction of the register with no change of the source. A
     `residues.yaml` without `words` is accepted and gets them at the next
     `freeze` [corrected 2026-12-27, amendment 9: it is refused unless
     `--first` is given]. `diff` keeps reporting a text changed under an unchanged
     code between two commits.
  2. A change of a description cannot pass unseen between two commits (G6):
     `diff` prints `DESCRIPTION: <code>: <fields>` for a unit whose `name`,
     `kind`, `statement`, `reach`, `stated_in`, `label` or `mirrors` differs
     while its code is unchanged, and exits 1. The digest is unchanged by
     it: the digest identifies the codes in force and their texts.
     [corrected 2026-12-24, final check S1: the digest is computed from
     the codes in force alone (amendment 2); a text registered again under
     its code with `--reregister` does not move it.]
  3. `render` (G2 to G5): the header says what the register covers (the
     units reached from the main path in the source files it lists) and
     what it does not (values; code the main path does not reach; plotting;
     files without a registered place), defines "fingerprint", "residue",
     "reach", `option:<name>` and "(doubtful)", describes the `# codes:`
     lines and their convention (a line names the codes whose text starts
     in the statement below it; a code whose text starts earlier is not
     repeated), and points to this entry; it cites no file outside the
     repository. For each code in force the page gives, after the table
     row, the `statement` in full, and `stated_in`, `label` and `mirrors`
     when present.
  4. Smoke test: a case for each of items 1 to 3 (TEXT reported and
     `freeze` refused; `--reregister` accepted for the named code only; a
     residues file without `words`; DESCRIPTION in `diff`; the rendered
     page holds a statement and the header's definitions), and the mutation
     test unchanged in its requirement (0 escapes, 0 reports without cause).
     No fingerprint of a place or of a residue changes.
  5. Confirmed at the gate as the implementer chose them (commit 537adb9):
     a place added to or removed from a frozen code is TEXT too, and so are
     reordered places with different texts (a corrected unit that gains or
     loses a place needs `--reregister`); `--reregister` with a code not in
     force exits 2 and writes nothing; a code present in only one of
     `places` and `words` is RESIDUE; the statements are a section of their
     own after the table of codes; the page leaves out the duplicate
     `<module>` rows of the residues table. Two limits, stated: a
     `whole_file` place has no N(text), so a data file changed together
     with its `sha256` under the old code is reported by `diff` only (the
     register has no such place); a registered text duplicated in the
     source with its `count` raised under the old code gives LAYOUT and
     RESIDUE, which `freeze` accepts, and TEXT in `diff`.
  6. Status (2026-12-24) [SANDBOX: python 3.13.18, PyYAML 6.0.3]: gate by
     the orchestrator: only the two files changed; `smoke_test_eqcodes.py`
     15 pass, 2 skip, the mutation test 1,000 edits with 0 escapes and 0
     reports without cause; on the real register the new tool gives
     REGISTER OK (272 codes, 421 places), digest `4e3b6e1efa45` and an empty
     `annotate --dry-run`, as the old one. By the implementer only: the
     mutation test on `HPC_main_sweep.py` with the real register (1,000
     edits, 0 escapes, 0 without cause); the reviewer's case of a text
     changed under its code (TEXT; `freeze` refused; `--reregister`
     accepted for the named code only; DESCRIPTION in `diff`). After the
     merge `residues.yaml` was frozen again to hold `words`, and the page
     rendered with the statements.
- Identification codes: the tool's own algorithms (normalisation,
  fingerprint, residue) are registered with the second inventory.
- Change scope: none (new files only).
- Data flow: consumed by the blocks that write the register's content, by
  the block that records the codes with each run, by the change auditor
  (`diff`) and by the integration tester's regression suite (`check`).
- Confirmed: yes 2026-12-23 (the plan approved by the author, D-052); the
  file format, the normalisation, the residue and the command line are the
  orchestrator's design.
- Status: smoke-tested 2026-12-23 [SANDBOX: python 3.13.18, PyYAML 6.0.3]:
  `smoke_test_eqcodes.py` 11 pass, 1 skip (convergence: nothing is
  discretised), run by the implementer (also on Python 3.11 and 3.12) and
  again at the gate. A trial by the implementer on a temporary copy of the
  repository, with 11 units of `ASD_fun_BD_cpp.py` and `HPC_single_run.py`
  and one watched file: `annotate`, `freeze`, `check` (REGISTER OK), `list`,
  `digest`, `render`, `diff` as specified, and six seeded changes each
  reported (RESIDUE or LAYOUT). Skipped: Python 3.9 (not installed here; the
  two files parse with its grammar). No register content exists yet.
  After amendments 4 and 5 (2026-12-23, commit 7784403, gate repeated):
  `smoke_test_eqcodes.py` 12 pass, 2 skip (convergence; the mutation test on
  a real file, which needs `EQCODES_MUTATION_ROOT` and
  `EQCODES_MUTATION_FILE`), run by the implementer (also on Python 3.11 and
  3.12) and again at the gate; the mutation test on the synthetic module,
  seed 12345: 1,000 edits, 0 escapes, 0 reports without cause (seen at the
  gate). By the implementer only, not repeated at the gate: three further
  seeds of 5,000 edits on the synthetic module, and 1,000 and 3,000 edits on
  a temporary copy of `ASD_fun_BD_cpp.py` with 45 units and 56 places, each
  with 0 escapes and 0 reports without cause. The four tests the independent
  tester left failing on a9a0163 (F1, F2a, F2b, F3) pass on this code; four
  other tests of the same file state the definition as it was before
  amendment 4 (the form of the placeholder, spaces inside a line) and are to
  be rewritten by the second final check. Accepted at the gate: a
  placeholder typed inside a `# codes:` line is SCHEMA and COMMENT; the
  placeholder check also reads a file that does not parse, as long as it can
  be decoded.

- Amendment 9 (2026-12-24, D-062 [orchestrator]; final check of the
  corrected register, F1, F5 and S1; rewritten 2026-12-27 on the author's
  word, D-065 [user]: "Fix this now"). Status: implemented 2026-12-27.
  The defect (reproduced by the tester on a copy): with `residues.yaml`
  absent, or without `words` for a code, `freeze` had no frozen text to
  compare with, wrote the file and reported nothing, so that a text changed
  under an unchanged code passed `freeze` and `check` (NET-WBKERN changed in
  source and register, `residues.yaml` deleted: `freeze` writes, REGISTER
  OK, the old digest). [The version of 2026-12-24 only had `freeze` print a
  note and exit 0; the author asked for the fix, so `freeze` now refuses.]
  1. Names. W: the frozen texts, the mapping `words` of `residues.yaml`
     ({code: [fingerprints of its registered texts]}). P: the frozen place
     fingerprints, the mapping `places`. A code "has a text" when it is in
     force and at least one of its places is not a whole file. W "does not
     exist" when `residues.yaml` is absent, cannot be read as amendment 8
     requires, or has no `words` (a file from before amendment 8).
  2. `freeze` when W does not exist and n >= 1 codes have a text: it writes
     nothing, prints on standard output the one line
     `TEXT: specs/register/residues.yaml: no frozen text to compare <n>
     codes with: restore the file from the repository and run freeze
     again, or give --first for a first freeze` and exits 1. (The line
     follows those of any other problem that blocks `freeze`.) With `--first`
     it goes on as before this amendment and, after the line `wrote ...`,
     prints `first freeze: <n> codes have no frozen text to compare with`.
     With n = 0 it goes on as before, with or without `--first`.
  3. `freeze` when W exists: a code that has a text, is a key of P and is
     not a key of W gets the problem `TEXT: <code>: residues.yaml holds its
     places and no frozen text, under an unchanged code`, which blocks like
     any TEXT problem and passes only for a code named in `--reregister`.
     A code that is a key of neither is new and is frozen as before.
     `--first` given while W exists is an error: exit 2, one line on
     standard error, nothing written.
  4. `check`, `annotate`, `list`, `digest`, `render` (apart from item 5)
     and `diff` do not change; in particular `check` still reports what it
     reported for a missing or incomplete `residues.yaml` (RESIDUE,
     LAYOUT), and `freeze` on a file with W for every code is unchanged in
     what it accepts, refuses, prints and writes.
  5. `render`: the header defines "Mirrors" by rule c of "Register
     content": the other codes (without revision) that implement the same
     quantity or step of the model again, so that a change of one for a
     reason of the model must be made in them too.
  6. Smoke test: a case for each of items 2 to 5 (refused and nothing
     written without the file, with an unreadable file and with a file
     without `words`; the tester's scenario refused, and refused as TEXT
     once the file is restored; `--first` accepted, with its line; n = 0;
     a code in P and not in W refused and accepted when named; `--first`
     with W present exits 2; the header's sentence), and the fixtures that
     freeze a new repository use `--first`. Mutation test unchanged in its
     requirement.
     Results [SANDBOX 2026-12-27]: 16 pass, 2 skip; on a copy of the
     repository's register with `residues.yaml` deleted, `freeze` prints
     the line of item 2 with n = 276, exits 1 and writes nothing. Change
     audit: as Block 34.
  7. Limit that remains, as item 3 defines a new code: a `residues.yaml`
     that can be read and from which a code was taken out of both `places`
     and `words` (or both emptied by hand) makes that code new, and its
     text is frozen without comparison. Deleting or damaging the file is
     closed by item 2; editing it by hand is not, and is seen in the diff
     of `residues.yaml` and by `diff` between two commits.
  8. Change scope (for the change audit). Changes: `specs/register/
     eqcodes.py` (`_command_freeze`, a helper beside it, the `--first`
     option, the header text of `render`, the docstring's command line);
     `specs/register/smoke_test_eqcodes.py`; `specs/REGISTER.md` (the
     header sentence); this entry. Must not change: every fingerprint, the
     digest, the problems `check` reports for any tree, the output of every
     other command, `residues.yaml` of the repository apart from what
     Block 34 changes in it. Declared consequence: a script or a person
     that freezes a repository without `residues.yaml` must now say
     `--first`.

### Block 32: the recorded box of the distance-kernel axes (D-053)

- Module: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`
  (`build_axis_declaration`); smoke test
  `hpc/Phenomenological_finalv1/smoke_test_kernel_record.py` (new).
- Public API: unchanged. `build_axis_declaration(args, active_idx) -> dict`.
- Statement. Under `args.conn_rule == 'weibull'`, for j = 0, 1, 2 and the
  axis names (`p0_conn`, `d0_conn`, `beta_conn`), the entry
  `swept[name]` of the declaration has `low = float(B[j][0])` and
  `high = float(B[j][1])` with `B = _apply_kernel_overrides(args)`, the
  3 x 2 array from which `main` draws the three axes
  (`sample_kernel_vector(master_rng, kernel_bounds)`); `level` and `log` are
  as before (`'topology'`, `False`). Before this block `B` was the module
  constant `KERNEL_BOUNDS`, whatever the options.
- Inputs: `args` with `conn_rule` and, optionally, `p0_lo`, `p0_hi`,
  `d0_lo`, `d0_hi`, `beta_lo`, `beta_hi` (float or None; an absent attribute
  counts as None, as in `_apply_kernel_overrides`); units: `d0` in um, the
  others dimensionless.
- Outputs: the declaration dict, unchanged in every other key.
- Library calls relied on: none new.
- Custom code: none.
- Test oracles (`smoke_test_kernel_record.py`; numpy and matplotlib, no
  brian2: the module is imported as `smoke_test_param_recording.py` imports
  it, with the Agg backend, and brian2 is imported lazily by the module)
  [corrected 2026-12-23 at the gate: this said "numpy only ... with the
  stubs"; that test has no stubs]:
  - known answer: with no option, `low` and `high` of the three axes equal
    the rows of `KERNEL_BOUNDS` exactly (float equality);
  - reference: for each of the six options alone and for all six together,
    with values inside and outside the default box, the recorded edges equal
    `_apply_kernel_overrides(args)` exactly, and an inverted pair raises the
    `ValueError` of `_apply_kernel_overrides`;
  - regression against the old code: the function of the base commit, read
    with `git show <base>:<path>` (skipped without git), and the new one
    return equal dicts for every combination of `conn_rule` in (flat,
    weibull), `mode` in (Neuronal, Full) and the sweep groups, when no
    option is given; and under `flat` also when options are given;
  - invariants: `consumed_axes`, `fixed_axes`, `inert_axes` and every key
    other than the six edges are equal with and without options;
  - determinism and contract: two calls give equal dicts; `low <= high`;
    Python floats.
  Tolerances: none; the values are copied, not computed.
- Identification codes: the unit is `REC-AXES` of the inventory of
  2026-12-23; it enters the register at revision 01 in its corrected form,
  with this correction in its history.
- Change scope. Changes: (1) in `build_axis_declaration`, the two edges
  recorded for each of the three kernel axes under the Weibull rule are read
  from `_apply_kernel_overrides(args)`; (2) the new smoke test; (3) this
  entry, its row in section 6 and its roadmap stage. Must not change: every
  other line of `HPC_main_sweep.py`; every draw (the box drawn from, the
  order of the draws from the master generator); the declaration under the
  flat rule; the declaration under the Weibull rule when none of the six
  options is given (reproducing setting: no option, equal dicts old and
  new); `smoke_test_param_recording.py` passes unchanged; the copies of the
  sweep driver in other folders are not touched (they are to be removed,
  D-051). A consequence of item 1, declared at the gate: under the Weibull
  rule an inverted pair of options (a low edge above its high edge) now
  raises the `ValueError` of `_apply_kernel_overrides` when the declaration
  is built, before the task's arguments file is written; before, the same
  error came a few lines later in `main`, after that file. Under the flat
  rule the options are not read here, as before.
  What goes with that earlier stop, found by the change audit (N1) and
  declared here: on such a launch, which fails either way, the axis lines
  are not printed, the scratch folder is not made, an earlier
  `job_args.json` in the same folder is left as it was, and if the contact
  gate's pair is inverted as well the kernel error is the one raised. Also
  changed with this block and Block 31, text only (N3): the two coverage
  bullets of section 0, the two rows of section 6 and the roadmap stages I20
  and I21.
- Data flow: `main` writes the declaration into each task's arguments
  (`_axis_declaration`) and the manifest; consumed by whoever reads the prior
  of a task.
- Confirmed: yes 2026-12-23 (D-053).
- Status: smoke-tested 2026-12-23 [SANDBOX: python 3.13.18, numpy 2.5.5]:
  `smoke_test_kernel_record.py` 7 pass, 1 skip (convergence: nothing is
  discretised), run by the implementer and again at the gate; run on the old
  module it fails three checks, so it sees the defect;
  `smoke_test_param_recording.py` unchanged, 5 groups, 123 checks pass.
  Skipped: a sweep through `main` with the options. The regression check
  executes the sweep module of the contract commit next to the present
  `HPC_single_run.py`: it is re-pinned or retired when the astrocyte options
  are removed (D-051).

### Block 33: an invalid distance-kernel box is refused (D-060)

- Module: `hpc/Phenomenological_finalv1/HPC_main_sweep.py`
  (`_apply_kernel_overrides`); smoke test
  `hpc/Phenomenological_finalv1/smoke_test_kernel_box.py` (new).
- Public API: unchanged. `_apply_kernel_overrides(args) -> numpy.ndarray`,
  shape (3, 2), float64: row j = (low edge, high edge) of the box of axis j,
  j = 0, 1, 2 for `p0_conn` (dimensionless, a probability), `d0_conn` (um),
  `beta_conn` (dimensionless); a copy, the module constant `KERNEL_BOUNDS` is
  not changed.
- Statement. Let B be the copy of `KERNEL_BOUNDS` in which each of the six
  options `p0_lo`, `p0_hi`, `d0_lo`, `d0_hi`, `beta_lo`, `beta_hi` that is
  not None (an absent attribute counts as None) has replaced its edge. For
  each row j in order, the function raises `ValueError`, before returning
  and before the next row is read, at the first of these that holds:
  1. an edge of row j is not finite (`numpy.isfinite` is False: NaN, +inf,
     -inf), the low edge tested before the high one;
  2. j = 0 and an edge of row 0 lies outside the closed interval [0, 1], the
     low edge tested before the high one;
  3. the low edge of row j is above its high edge (the refusal that existed
     before this block, with its message unchanged).
  The message of 1 and 2 names the row, the axis (`KERNEL_NAMES[j]`), the
  edge (`lo` or `hi`) and the value. Otherwise B is returned. A box that
  raised nothing before this block and satisfies 1 and 2 gives the same
  array as before.
- Not decided here (D-060 covers non-finite values and `p0`): a negative or
  zero `d0_conn` and a non-positive `beta_conn` are accepted as before.
- Inputs: `args`, any object with the six optional attributes (float or
  None). Outputs: as under Public API.
- Where it acts: `main` calls the function once, right after the
  rebuild-only branch: after the output folder is made and before anything
  is written into it (`job_args.json`, the scratch folder), before the pool
  is created and before any draw, whatever `conn_rule` is [amended
  2026-12-24 on the final check, F1: the call stood after `job_args.json`
  was written, so a refused relaunch into a folder that held a finished
  task overwrote that task's record]; `build_axis_declaration`
  calls it under `conn_rule == 'weibull'` (Block 32). The `ValueError` is not
  caught: the sweep ends with a traceback and a non-zero exit status.
- Library calls relied on: `numpy.isfinite`.
- Custom code: none.
- Test oracles (`smoke_test_kernel_box.py`; numpy and matplotlib, no brian2,
  the module imported as `smoke_test_kernel_record.py` imports it):
  - known answer: no option gives an array equal to `KERNEL_BOUNDS`, and a
    different object;
  - reference: for a grid of valid boxes (each option alone and all six,
    edges including 0.0 and 1.0 for `p0`), the array equals the one built
    independently in the test from `KERNEL_BOUNDS` and the options;
  - refusals: each of NaN, +inf and -inf on each of the six options raises
    `ValueError` whose message names the axis and the edge; `p0_lo` and
    `p0_hi` at -0.1, 1.0000001 and 1.5 raise, naming `p0_conn`; an inverted
    pair raises the message of before, character for character;
  - order: with two faults in different rows the lower row is named; with a
    non-finite and an out-of-range edge in row 0 the non-finite one is
    named;
  - regression against the old code (the function of the base commit, read
    with `git show`; skipped without git): for every valid box of the grid
    the two functions return equal arrays, and for every inverted pair equal
    messages; for a NaN the old one returns and the new one raises;
  - invariants and contract: `KERNEL_BOUNDS` is unchanged after every call,
    valid or refused; shape (3, 2), float64; determinism;
  - through `build_axis_declaration` under the Weibull rule: a refused box
    raises there too, a valid one is recorded (Block 32 unchanged).
  Tolerances: none; values are copied and compared exactly.
- Identification codes: PRI-KERBOX-01 -> PRI-KERBOX-02 (the rule that builds
  the box now includes the refusals; its `# codes:` line is rewritten by
  `annotate`). No other unit changes.
- Change scope. Changes: (1) in `_apply_kernel_overrides`, the refusals 1
  and 2 of the statement and the sentence of the docstring that states them;
  (2) the new smoke test; (3) in `smoke_test_kernel_record.py`, the value of
  `p0_hi` used as "outside the default box" (1.25, now refused) becomes 0.95,
  a second value inside the box, with its comment; (4) the register: the unit PRI-KERBOX at revision 02
  (`specs/register/units/drivers.yaml`), the `# codes:` line above the
  function's first statement, `specs/register/residues.yaml`,
  `specs/REGISTER.md`; (5) this entry, its coverage bullet, its row in
  section 6, its roadmap stage, and the open question of section 8, closed.
  Must not change: every other line of `HPC_main_sweep.py`; the array
  returned for any box that was accepted before and satisfies 1 and 2, hence
  every draw of a sweep that ran before with valid options or with none
  (reproducing setting: no option, or options inside [0, 1] for `p0` and
  finite: equal arrays old and new); the message of the inverted-pair
  refusal; `KERNEL_BOUNDS`; `build_axis_declaration`; the other units of the
  register and their fingerprints; every other smoke test. Declared
  consequences: a sweep given a NaN or an infinite kernel edge, or a `p0`
  edge outside [0, 1], now stops at once with this error, also under
  `conn_rule = flat`, where the box is not used and such a sweep ran before.
  Declared after the change audit
  (`specs/change_audits/2026-12-24_1500_block33.md`, N1 to N3): the unit has
  two `# codes:` lines and both are rewritten, the one above the function's
  first statement and the one above its call in `main`; a box that was
  refused before as inverted and also has a non-finite edge or a `p0` edge
  outside [0, 1] now gets the message of the earlier test (for example
  `--p0_hi -0.2`: before "lo=0.1 > hi=-0.2", now "hi=-0.2 is outside
  [0, 1]"), and is refused either way; under the flat rule a newly refused
  sweep stops after `job_args.json` is written and before the manifest, as
  an inverted pair already did [superseded by amendment 1: it now stops
  before anything is written].
- Amendment 1 (2026-12-24, D-060 [orchestrator]; final check
  `specs/test_reports/2026-12-24_1500_incremental.md`, F1 and F3, PASS WITH
  ISSUES, no BLOCKER and no MAJOR). Changes: in `main`, the statement
  `kernel_bounds = _apply_kernel_overrides(args)`, its comment and its
  `# codes:` line move from after the master generator to right after the
  rebuild-only branch, and the comment says why; the six options get a help
  text; the smoke test gains `test_refused_before_any_write` (through
  `main`, flat rule, three invalid boxes: non-zero exit, the `ValueError`
  on standard error, nothing written, an existing `job_args.json`
  unchanged); in the register, the `statement` and the history text of
  PRI-KERBOX-02 say where the box is built. Must not change: the box, the draws and every record of a
  sweep with a valid box (the function is pure and reads only `args`); the
  rebuild-only mode, which does not read the box; everything else in the
  file. Declared consequence: a sweep with an invalid box, inverted pairs
  included, now leaves the output folder as it found it, apart from
  creating it. Left open, put to the author (final check F2): a negative
  `d0_conn` runs to the end with no connection at all, and a `beta_conn` of
  0 runs. Declared after the change audit of this amendment
  (`specs/change_audits/2026-12-24_1830_block33_amendment1.md`, ONLY THE
  DECLARED CHANGE, N1 and N2): a refused sweep no longer prints its banner
  (settings, seed, job id) or the axis lines, so its log holds only the
  traceback, which names the axis, the edge and the value; with an invalid
  box and another refusal at once (for example mixed astrocyte models) the
  box is reported first.
- Status: implemented and verified by the orchestrator (a single block,
  written inline), 2026-12-24 [SANDBOX: python 3.13.18, numpy 2.5.5,
  matplotlib 3.11.2]; code commit be1c76e, register revision 14b8256.
  `smoke_test_kernel_box.py` 9 pass, 1 skip (convergence) [10 pass, 1 skip
  after amendment 1];
  `smoke_test_kernel_record.py` 7 pass, 1 skip, after its value of `p0_hi`
  was changed (it failed one check with 1.0, the default edge, and uses
  0.95); `smoke_test_param_recording.py` 123 checks, and
  `smoke_test_seed_allocation.py` 47 checks, pass unchanged; the n02 and n03
  campaign smoke tests pass (6 pass 1 skip; 7 pass 2 skip). Register: before
  the revision `check` reported MISSING for PRI-KERBOX-01, RESIDUE for the
  function (its docstring) and the file, and COMMENT for the two
  `# codes:` lines; after it REGISTER OK, 272 codes in force, digest
  `4e3b6e1efa45` (was `3a8dd97c3277`); `diff 77415e0 HEAD` prints REVISED:
  PRI-KERBOX-01 -> PRI-KERBOX-02 and the three residues. Not run: a sweep
  through `main` with an invalid option (the function is called directly)
  [run since amendment 1, by its smoke test and by the final check];
  davinci. Independent final check and change audit: see the reports of
  2026-12-24.

### Block 34: the 3-D topology figure of the single run no longer reads uninitialised memory (D-065)

- Status: implemented 2026-12-27. Confirmed: yes for the aim (the author,
  2026-12-27 13:32, on the failing `smoke_test_astro_drive.py`: "Fix it");
  the cause and the remedy are the orchestrator's, from the evidence below.
- Module: `hpc/Phenomenological_finalv1/HPC_single_run.py`,
  `_draw_voronoi_3d_at_z` (called by `plot_3d_layered_topology`, which
  `main` calls after the topology is saved and before the run). Plotting
  only: not registered (Block 31, rule h); the model, the topology, the
  run and every record are untouched.
- The defect (section 8, open since 2026-11-04): in Full mode the figure
  failed at random with "ValueError: Axis limits cannot be NaN or Inf",
  after overflow warnings in `mpl_toolkits.mplot3d`, and the driver exited
  1 before simulating.
- Cause [read in the installed source, matplotlib 3.11.2]. The Voronoi
  cells are polygons with different numbers of vertices. `Poly3DCollection`
  stores such a list in one array made with `numpy.empty` and filled only
  up to each polygon's length (`art3d.py`, `Poly3DCollection.get_vector`; the
  unused rows are marked in `_invalid_vertices`). `Axes3D.add_collection3d`
  with `autolim=True`, its default, then calls `auto_scale_xyz` on the
  whole array, unused rows included, so the data limits take whatever the
  memory held; when that is huge the margins overflow and the limits are
  NaN. Hence the dependence on the process and not on the seed.
- Remedy. The collection is added with `autolim=False`: the figure sets
  its three axis limits explicitly afterwards (`set_xlim`, `set_ylim`,
  `set_zlim` from `c_max`), so the autoscale was never needed. A
  matplotlib whose `add_collection3d` has no `autolim` parameter raises
  TypeError for the keyword; the call is then repeated without it (such a
  version does not autoscale a `Poly3DCollection` there [not checked on a
  version without the parameter; davinci's matplotlib not checked]). The
  two lines are in a helper, `_add_collection3d_fixed_limits(ax,
  collection)`. Nothing is wrapped in try/except for the figure as a
  whole: a figure that fails for another reason still stops the run, as
  before.
- Public API: unchanged. Inputs, outputs, file names: unchanged.
- Library calls: `Axes3D.add_collection3d(collection, autolim=False)`.
  Custom code: none.
- Test oracles (`smoke_test_topology_figure.py`; numpy, scipy and
  matplotlib only, no brian2; about 15 s). Whether the old code failed
  depended on what the freed memory of the process held, so repeating the
  figure does not test the fix (on the old code 8 fresh processes drawing
  the test's synthetic topology all passed, while the driver failed and a
  fresh process drawing a topology saved by the driver failed too
  [SANDBOX]). The test makes the memory's content explicit: in a fresh
  process `numpy.empty` is replaced by a version that fills every float
  array with a chosen value before returning it. (1) One synthetic
  Full-mode topology (48 neurons, 48 astrocytes) drawn in one fresh
  process for each of: `numpy.empty` left alone, filled with the largest
  finite double, with its negative, with 1e300, with NaN, with inf; each
  exits 0 and writes its file (on the old code the two with the largest
  double fail with "Axis limits cannot be NaN or Inf"); (2) the six files
  are byte-identical (the figure no longer depends on what the memory
  held); (3) the axis limits are the explicit ones; (4) Neuronal mode,
  which draws no polygons, three fresh processes, identical files; (5) the
  helper adds one collection without changing the limits, falls back to
  the call without the keyword on an axes that refuses it, and passes any
  other TypeError on; (6) `smoke_test_astro_drive.py` passes.
  [oracles 1, 2 and 4 rewritten 2026-12-27 after the change audit, F1: the
  entry was written before the test, for 8 plain repetitions, which proved
  not to discriminate.]
  Results [SANDBOX 2026-12-27, matplotlib 3.11.2]: the test 6 pass, 1 skip
  (on the code of before: 2 fail, 2 error); a topology saved by the driver,
  which failed in a fresh process before, drawn 6 of 6 times with
  identical files; the figure of the synthetic topology byte-identical
  before and after the fix; `smoke_test_astro_drive.py` 13 passed, 0
  failed. Change audit
  (`specs/change_audits/2026-12-27_1500_figure_and_first_freeze.md`,
  independent agent on Opus): ONLY THE DECLARED CHANGE; its compiled runs
  of both versions, Full and Neuronal, give bit-identical topologies,
  results and figures, the old one failing at the figure in 4 of 5 Full
  runs and the new one in 0 of 2.
- Change scope (for the change audit). Changes: in `HPC_single_run.py` the
  helper `_add_collection3d_fixed_limits` (new, above
  `_draw_voronoi_3d_at_z`) and the one call in `_draw_voronoi_3d_at_z`;
  the new `smoke_test_topology_figure.py`; `specs/register/residues.yaml`
  and `specs/REGISTER.md` (the residue fingerprints of `HPC_single_run.py`
  that cover those lines); this entry, its coverage and entry-point rows,
  its roadmap stage (the page `specs/roadmap/ANN.md` is generated: with
  the stage, its other rows are brought up to date, and on this branch it
  reads the statuses against `main`, so it is rendered again at the
  merge), the open question of section 8, closed. Must not
  change: every other line of `HPC_single_run.py`; every registered text
  and code; what a run builds, draws at random, computes, records or
  prints, apart from the figure no longer failing; the pixels of the
  figure when it is drawn (the limits were and are the explicit ones).
- Not done: the same call in the library's MEA figure
  (`ASD_fun_BD_cpp.py`, `add_collection3d(collection)`), whose polygons
  all have the same number of vertices, so no row is unused [read, not
  run]; the sweep worker draws no figure. The same call stands in three
  older copies of the driver (`hpc/Single Test Run/HPC_single_run.py`,
  `hpc/Single Test Run/TEST TIME/HPC_single_run_test.py`,
  `hpc/Multiple Sweeps/HPC_single_run.py`), which are not corrected: they
  are to be removed (D-051, D-059).

### Block 35: packing a campaign for a transfer carried by hand (D-022, D-067, D-068, D-069)

- Status: implemented 2026-12-28. Confirmed: yes for the aim and the route
  (the author, 2026-12-27 and 2026-12-28: no rclone; download to the Windows
  VDI with MobaXterm, upload on the OneDrive website, in chunks that are
  deleted after the upload); the unit, the batch and the checks are the
  orchestrator's design, put to the author in the chat of 2026-12-27.
- Module: `hpc/migration/pack_outbox.sh` (bash; GNU tar, find, sha256sum,
  gzip, xargs, stat, df), `hpc/migration/pack_job.sh` (PBS wrapper),
  `hpc/migration/README_MIGRATION.md` (the procedure). Not part of the
  model, of a run or of a record: an operations tool. It reads a campaign
  folder and writes only under `$OUTBOX` (default `$HOME/ANN/_outbox`).
- Contract.
  1. Unit: every folder of the campaign folder that matches `--unit-glob`
     (default `sweep_*_task*`) is one unit and becomes `<unit>.tar`, a
     plain tar whose members are the unit's paths relative to the campaign
     folder; every other entry of the campaign folder goes to `_root.tar`
     (absent when there is none). A folder named `_scratch`, at any depth,
     is left out of every tar and of every count.
  2. `plan <campaign> [--batch-gb G] [--quiet-min M] [--force]` writes
     `PLAN.tsv` (batch, unit, bytes, files): bytes and files are those of
     the unit's regular files; units in name order are assigned to batch
     1, 2, ... and a new batch starts when adding a unit would pass
     G x 2^30 bytes (a unit larger than that is a batch alone). It refuses
     (exit 2) when a plan exists, unless `--force` and nothing is packed
     yet, and when any path of the campaign changed in the last M minutes
     (default 30), unless `--force`.
  3. `pack <campaign> <batch>... | all [--jobs N] [--no-reread]` writes,
     per unit of the batch, `batch_NNN/<unit>.tar`; its sha256 is computed
     on the stream as it is written and, unless `--no-reread`, again from
     the file on disk, and the two must be equal; the number of entries of
     the tar must equal the number of paths of the unit. A unit changed in
     the last M minutes is skipped. A unit already packed is not packed
     again. When every unit of the batch is packed the batch gets
     `SHA256SUMS` (the format of `sha256sum`) and `BATCH_INFO.txt`;
     `MANIFEST.tsv` (batch, tar, bytes, sha256, entries, packed_utc) and
     `lists/<unit>.list.gz` (`tar -tvf`) are kept for the campaign. Exit 0
     only when every batch named is complete.
  4. `status`, `verify <batch>...` (`sha256sum -c` on the staged tars),
     `release <batch> --yes` (deletes the staged tars of one packed batch
     and nothing else; without `--yes` it deletes nothing and exits 3;
     the checksums and the manifest rows stay), `one <name> [--exclude
     PATTERN]... <path>...` and `logs <job_name>...` (one compressed tar
     of some paths, or of the PBS logs of a job name in `$HOME`, under
     `_extras/`, with a checksum; never overwritten).
  5. Invariants: no command writes to, changes or deletes anything in the
     campaign folder; the outbox may not lie inside the campaign folder,
     nor the campaign folder inside the outbox; extracting every tar of
     every batch into one folder rebuilds the campaign folder, `_scratch`
     apart.
- Library calls: none (shell tools). Custom code: the batching rule of
  item 2 and the bookkeeping; no numerical code.
- Test oracles (`hpc/migration/smoke_test_pack_outbox.sh`, about 10 s, a
  synthetic campaign under `mktemp -d`): the plan's bytes and file counts
  against `find`; the batch limit; the tars extracted side by side equal
  the source under `diff -r`, `_scratch` apart, an empty folder included;
  `sha256sum -c`; the manifest's hashes and sizes against the files; the
  source unchanged (sha256 of every file before and after, and no new
  file); a packed batch is not rewritten; a damaged tar is found; release
  with and without `--yes`; a folder still being written is refused by
  `plan`, skipped by `pack` and completed once quiet; the refusals; `one`
  and `logs`; the PBS wrapper run directly.
- Results [SANDBOX 2026-12-28, bash 5.2, GNU tar 1.35]: 48 pass, 0 fail.
  The Windows check line of `BATCH_INFO.txt` run in PowerShell 7.4.6 (on
  Linux): three OK on an intact batch; OK, BAD, MISS with one tar damaged
  and one removed. Not run: on davinci (its bash and tar, the speed of its
  file system on a real campaign), as a PBS job, in Windows PowerShell 5.1,
  the download with MobaXterm, the upload on the OneDrive website. No
  independent test was run.
- Limits: OneDrive's website gives no sha256, so after the upload only the
  item count and the size are compared (README, section 9); the campaign
  must have ended before it is packed.
- Amendment 1 (2026-12-30, [orchestrator], from the first real use; D-070).
  `pack_job.sh` passes `--quiet-min "${QUIET_MIN:-30}"` to `pack`, prints
  the status also when `pack` did not complete, then says NOT COMPLETE and
  exits with `pack`'s status. Before, the job always used the default of 30
  minutes, so a campaign planned with `--quiet-min 5` had its recently
  changed folders skipped (seen on davinci: the root folder with the new
  index, and the task cut by the stop); nothing was lost, a second `pack`
  completed the batches. `pack_outbox.sh` is unchanged. Smoke test: two
  cases added, 50 pass, 0 fail [SANDBOX]. Run on davinci [CLUSTER, the
  author's pastes of 2026-12-30, tool at 8939da9]: self-test 48 pass, 0
  fail; campaign n03 planned and packed, 26 batches, 286 tars, 939.13 GiB
  and 35.81 GiB staged; one batch downloaded to the VDI and checked with
  the Windows line, 15 OK. The run record is section 10 of the README.

## 6. Pipeline entry points

| Command | Purpose | Minimal configuration for testing | Expected runtime |
|---|---|---|---|
| `python smoke_test_refractory_scan.py` | Blocks 2 and 3 | none (synthetic campaigns) | seconds |
| `bash check_refractory_nan.sh --sample 300` | audit of existing campaigns | a campaign folder with `job_args.json` and `topo_*/iter_*.npz` | minutes (not timed on davinci) |
| `qsub -q cpu submit_refractory_scan.sh` | per-run tables for every run | -- | up to 12 h |
| `python apply_refractory_clamp.py --self-test` | Block 4 clamp patcher | embedded fixture | seconds |
| `python apply_freeze_patch.py --self-test` | Block 4 freeze patcher | embedded fixture | seconds |
| `python apply_box_patch.py --self-test` | Block 4 g box patcher | embedded fixture | seconds |
| `python specs/register/smoke_test_eqcodes.py` | Block 31, the register tool | none (standard library and PyYAML; it builds a temporary repository) | seconds |
| `python smoke_test_kernel_record.py` | Block 32, the recorded kernel box | `hpc/Phenomenological_finalv1/` (numpy) | seconds |
| `python smoke_test_kernel_box.py` | Block 33, the refusal of an invalid kernel box | `hpc/Phenomenological_finalv1/` (numpy) | seconds |
| `python smoke_test_topology_figure.py` | Block 34, the 3-D topology figure of the single run | `hpc/Phenomenological_finalv1/` (numpy, scipy, matplotlib) | ~15 s |
| `bash smoke_test_pack_outbox.sh` | Block 35, packing a campaign for a transfer by hand | `hpc/migration/` (bash, GNU tools) | ~10 s |
| `python smoke_test_freeze.py` | Block 4, the patches and the axis set | the LindaColloDUP folder after its four patches (freeze, box, n02 ranges, n03 x0); `--ranges n02` on a copy without the x0 patch (numpy, matplotlib) | seconds |
| `SIZING_CONFIRMED=1 REFRACTORY_CLAMP=yes DRYRUN=1 bash launch_LCDUP.sh` | Block 4 dry run | the LindaColloDUP folder on davinci | seconds |
| `python3 clamp_cadex_copies.py --self-test` and `python3 smoke_test_clamp_cadex_copies.py` | Block 5 | embedded fixtures; a repository clone for the mock tree | seconds |
| `python3 clamp_cadex_copies.py <repository root>` | the repository invariant of Block 1 | the repository | seconds |
| `python3 smoke_test_seed_allocation.py` | Block 7 (and the allocator's older groups) | numpy, the root pipeline | seconds |
| `python3 smoke_test_stoa_gate.py` | Block 8: the contact gate and the 38-D registry (42 checks) | the root folder | seconds |
| `python3 smoke_test_astro_model.py` (`--no-sim` skips M6 and M7) | Block 29: the astrocytes' default model, the former one as an option, the records, the two refusals of amendment 1 (43 checks) | the root folder; Brian2 and git; M6 and M7 also a C++ compiler | about 30 s with `--no-sim`; about 4 min with M6 and M7 |
| `python3 smoke_test_param_recording.py` | Block 8: axis declaration and records under the 38-D registry (123 checks; 119 before Block 29) | the root folder | seconds |
| `python3 seed_alloc.py --root . --ledger artifacts/seed_ledger.tsv --scan-tree /davinci-1/home/ldellamea/ANN --report` | Block 7 on davinci: what the guard sees | a launch folder | seconds (not timed on davinci) |
| `python3 smoke_test_range_check.py` | Block 6 | the repository pipeline, Brian2 and a C++ compiler | minutes |
| `qsub -v SETUP=...,LIB_DIR=...,OUT=... submit_range_check.sh` | Block 6 on a setup, one node | the setup's folder on davinci | hours (not timed on davinci) |
| `SETUP=lcdup bash launch_range_check.sh` (first with `DRYRUN=1`) | Block 6 on a setup: corners and interior on two nodes, then the analysis job | the setup's folder on davinci; `qsub` | seconds to submit; the jobs: 352 (corners) and 343 (interior) runs per worker, about 11 h per node at the sandbox core's speed (not timed on davinci; `claude/Prior_Range_Calibration_Standard.md` section 6) |
| `python3 range_check.py --rc-phase corners --rc-level 0 --rc-out X --rc-design-only <settings>` | Block 6: a level's design, nothing run | the setup's folder | seconds |
| `NODES=4 SETUP=giulia bash launch_range_check.sh` (first with `DRYRUN=1`) | Block 6 on GiuliaGate: corners split by conn_prob level on two intel nodes, interior split in two on two cpu nodes, then the analysis job | the GiuliaGate folder after `APPLY_GG.txt` steps 0-4; `qsub` | seconds to submit; the jobs about 1-2, 9-10, 4 and 6-7 h (estimate from MEAMA's davinci throughput, not measured) |
| `python3 smoke_test_gg.py` (`--sim` adds G8) | Block 9 | the repository; G8 needs Brian2 and a C++ compiler | 30 s; about 1 min with `--sim` |
| `python3 smoke_test_astro_drive.py` (`--no-sim` skips A3 and A4) | Block 10 (13 checks) | the root folder; A2 needs Brian2, A3 and A4 also a C++ compiler | seconds; about 1.5 min with A3, A4 and A4b |
| `SIZING_CONFIRMED=1 REFRACTORY_CLAMP=yes DRYRUN=1 bash launch_GG.sh` | Block 9 dry run | the GiuliaGate folder after steps 0-4 | seconds |
| `python3 smoke_test_sic.py` (`--no-sim` skips the compiled runs) | Block 12 (45 checks) [corrected 2026-12-22: 46; S11 runs with `--U_0_ar 0`, D-036] | the root folder; Brian2; S10 and S11 also a C++ compiler, S3 and S11 git | about 2-3 min on two cores; about 40 s with `--no-sim` |
| `python3 sic_demo.py --out DIR` then `python3 sic_demo_plots.py DIR` | Block 12: SIC on/off twins (regimes nominal, oscillating, quiet_strong, repeated) and their figures | the root folder, Brian2 and a C++ compiler | about 2.5 min per 40 s run on one core (sandbox): about 12-15 min for the four regimes (eight runs) with `--jobs 2` |
| `python3 smoke_test_astro_ic.py` (`--no-sim` skips A7) | Block 13 (32 checks) | the root folder; Brian2; A7 also a C++ compiler | about 15 s with `--no-sim`; about 2-3 min with A7 |
| `python3 smoke_test_campaign_inspect.py` | Block 14 | the root folder; numpy, pandas, matplotlib | seconds |
| `qsub -q cpu -v CAMPAIGN=<campaign folder> submit_campaign_inspect.sh` (first with `DRYRUN=1` given to `bash`) | Block 14 on a campaign: index refresh when stale, then the inspection | the root folder of the clone on davinci | minutes to tens of minutes for about 4.4e5 sidecars (not timed on davinci) |
| `python3 smoke_test_astro_inspect.py` | Block 25 | the root folder; numpy, pandas, scipy, matplotlib | seconds |
| `qsub -q intel submit_astro_inspect.sh` (first `DRYRUN=1 bash submit_astro_inspect.sh`) | Block 25 on the GiuliaGate campaign (another one with `-v CAMPAIGN=<campaign folder>`) | the root folder of the clone on davinci | minutes to tens of minutes (not timed on davinci) |
| `python3 smoke_test_replay.py` (`--sim` adds the compiled run) | Block 15 (10 pass, 2 skip; 11 and 1 with `--sim`) | the LindaColloDUP folder of the clone (the test builds its own patched copy from the parent folder's pipeline); numpy, pandas, Brian2 for the import; `--sim` also a C++ compiler | about 15 s; about 1 min with `--sim` |
| `REFRACTORY_CLAMP=yes DRYRUN=1 bash launch_replay.sh` (the steps: `LindaColloDUP/APPLY_REPLAY.txt`) | Block 15 dry run: the plan summary and the qsub line | the LindaColloDUP folder on davinci after `APPLY_LCDUP.txt` steps 0-5a, brian_final active | seconds |
| `python3 replay_sets.py verify --plan <campaign>/replay_plan.json` | Block 15: read every run back, write the index and the report | a replay campaign | seconds |
| `python3 smoke_test_ifr.py` | Block 16 | `hpc/replay_compare`; numpy, scipy, pandas | seconds |
| `python3 smoke_test_replay_plots.py` | Block 17 | `hpc/replay_compare`; numpy, pandas, matplotlib | seconds |
| `python3 make_replay_figures.py --campaign <campaign> --out <dir> [--mea <dir>] [--recordings <dir>]` | Blocks 16 and 17: Figures A and B and the statistics table | a replay campaign after `verify`; `python3 smoke_test_end_to_end.py` builds a synthetic one (files in the formats of Blocks 15 and 16) and runs the entry point on it | minutes for 60 set_ids (not timed on davinci) |
| `qsub -q cpu -v CAMPAIGN=<campaign>,MEA=<dir>,RECORDINGS=<dir> submit_replay_figures.sh` (first `DRYRUN=1` with `bash`) | the same as a job | `hpc/replay_compare` of the clone on davinci | minutes |
| `python3 apply_n02_ranges_patch.py --self-test` and `python3 smoke_test_n02_ranges.py` | Block 18 (6 pass, 1 skip) | embedded fixture; a scratch copy of the root pipeline (numpy, Brian2 for the import) | under a minute |
| `python3 smoke_test_simulate_windows.py` (`--sim` adds the compiled chain) | Block 19 (7 pass, 2 skip; 8 and 1 with `--sim`) | the LindaColloDUP folder of the clone (the test builds its own scratch folder); numpy, pandas, matplotlib, Brian2; `--sim` also a C++ compiler | about 35 s; about 2 min with `--sim` |
| `REFRACTORY_CLAMP=yes DRYRUN=1 bash simulate_windows.sh`, then without `DRYRUN=1` | Block 19: the replay job and the dependent post-processing job (verify, virtual MEA, figures) | the LindaColloDUP folder on davinci after `APPLY_LCDUP.txt` steps 0-5a, brian_final active | hours (not timed on davinci) |
| `python3 smoke_test_lcf.py` (`--sim` adds the compiled runs) [row added 2026-12-22, final check S3] | Block 22 (38 pass, 1 skip; 42 with `--sim`) | the LindaColloDUP_Full folder of the clone (the test builds its own patched copy); numpy, Brian2 for the import; `--sim` also a C++ compiler | about 30 s; about 1 min with `--sim` |
| `python3 smoke_test_async_receptors.py` (`--no-sim` leaves out the compiled checks; `--stat` adds A15 when it is not in the default run) | Block 26 | `hpc/Phenomenological_finalv1`; numpy, Brian2 2.10.1; the compiled checks also a C++ compiler and git | minutes |
| `python3 smoke_test_async_record.py` (`--no-sim` leaves out the compiled runs) | Block 27, the record key | `hpc/Phenomenological_finalv1`; numpy, Brian2, a C++ compiler | about two minutes |
| `python3 apply_async_receptors.py --self-test` and `python3 smoke_test_apply_async_receptors.py` | Block 27, the patcher | `hpc/async_receptors`; standard library; git for the checks on commit 5ce9071 | seconds |
| `python3 hpc/async_receptors/apply_async_receptors.py [PATH ...]`, then with `--apply` | Block 27: which copies of the library hold rule A, and the transplant | a clone (the reference is its root library) | seconds |
| `python apply_n03_x0_patch.py --self-test` | Block 30 x0 patcher | embedded fixture | seconds |
| `python3 smoke_test_n03.py` (`--sim` for the compiled run) | Block 30: the x0 patch, the n03 settings of the launcher and worker, the pilot, no other change against `main` 5e7cc07 | a clone (numpy; brian2 for the import of the registry; bash, sed, awk, grep) | about a minute; with `--sim` a few minutes |
| `PILOT=1 SIZING_CONFIRMED=1 REFRACTORY_CLAMP=yes DRYRUN=1 bash launch_LCDUP.sh` | Block 30 pilot dry run | the LindaColloDUP folder on davinci after the four patches | seconds |
| `python3 specs/roadmap/roadmap.py status --yaml specs/roadmap/ANN.yaml` | the roadmap (stages coloured from git, SPEC, reports, markers) | a clone with origin | seconds |

## 7. Not executable in the sandbox

- Anything on davinci: PBS submission, the 37-D pipeline files (`MEAMA/`,
  `LindaColloDUP/`), real campaign sizes, job-log naming, read speed.
  Substitutes used: 36-D `main` copies with no-op parser options for the
  37-D flags; a stub `qsub`; campaign trees built from real worker output.
  [corrected 2026-10-31] The root is the 37-D pipeline (Block 8): no
  substitute is needed for it, and LindaColloDUP's procedure was re-run on
  the cluster's own files.
- Runs at the campaigns' length (180-200 s); the checks used 5 s, and 30 s
  for false positives.

- Blocks 15 to 17 on davinci: the real sets file
  (`ann_parameter_sets.csv`, never read here: its columns are known from
  the handoff's description only), the 180 s runs at Nn = 159, the virtual
  MEA on them, the recorded windows (no file in that format exists yet).
  Substitutes: a synthetic sets file built as the handoff describes; a
  compiled replay at C_MAX 120 um and 2 s; synthetic window files.

## 8. Open questions

- The six options of the distance-kernel box are not validated beyond low <= high: a NaN passes the test, is recorded, and the draw then raises OverflowError; a negative `p0` box is accepted (final check of 2026-12-23, F5; the functions called directly, not through `main`). Older than Block 32. Refuse non-finite values and `p0` outside [0, 1]? (raised 2026-12-23) [closed 2026-12-24: the author's answer, D-060; Block 33]

- `astro_driven_state` (Block 13) does not return for some parameter draws
  (raised 2026-12-22, D-034; found while Block 27 was tested; present before
  that work). Example: O_beta 3.12, O_3K 1.19, Omega_5P 0.228, I_bias 0.909,
  F 0.285, I_Theta 0.786, omega_I 0.303, O_N 3.9e-4 with the reference
  glutamate drive (1700 uM): no return within 30 s, memory growing; with no
  drive it returns in 0.07 s. The sweep worker then never ends and its pool
  waits for ever. 600 draws of the LindaColloDUP_Full prior (which fixes
  O_beta, O_3K, Omega_5P, I_Theta and omega_I) all returned, the longest in
  3.0 s. What to do (a limit that discards the run, or a proper treatment
  of the switch at I = I_bias) is the author's to decide; nothing was
  changed. [2026-12-22, final check F2: with `--sweep_group all`, which is
  the default of the option, 7 of 60 draws took more than 20 s, none with
  `tripartite` (longest 4.6 s) or with the LindaColloDUP_Full axes (longest
  1.3 s); one of the seven, run alone, had not returned after 300 s, its
  memory growing by about 19 MB/s because the dense output is kept; a real
  sweep of 2 workers was stopped after 300 s with 1 of 2 runs written, and
  its orphaned worker reached 13.7 GB before the kernel killed it.
  Reproducer, in the root folder: `timeout 300 python -c "import
  ASD_fun_BD_cpp as M; M.astro_driven_state(dict(O_beta=1.208, O_3K=2.076,
  Omega_5P=0.01208, I_bias=0.3116, F=4.232, O_N=0.4477, I_Theta=0.4042,
  omega_I=0.1735), 0.0)"; echo $?` prints 124. Block 13 states a cost of
  0.04 to 0.4 s per run and no case without a result. Still the author's to
  decide.]
- The synapse variables are float32: in the compiled target the pool's
  update at a release carries a rounding error of up to about 1e-4 (the
  step goes through 1 - x0 k / (Omega_d dt)), which is why a compiled run
  and a numpy run are not bit-identical once a quantum is released (raised
  2026-12-22, D-033; not changed). [corrected 2026-12-22, D-036; final
  check S2, verified here: the error is in the numpy target, not in the
  compiled one, which agrees with the float64 step to about 3e-8. It grows
  as 1 / Omega_d: up to about 2e-4 in x_S at Omega_d = 2 /s and about 1e-2
  at 0.02 /s, the low end of Block 22's box (Block 26, A12). The two
  targets are still not bit-identical once a quantum is released.
  Consequence: a numpy run is not a reference for the pool at small Omega_d;
  campaigns, which are compiled, are not concerned. Not changed.]
- The older drivers (outside the coverage but for their record-key lines;
  raised 2026-12-22 by the implementer of Block 27's amendment 3, who left
  them alone): (1) `hpc/Multiple Sweeps/HPC_single_run.py`, its identical
  copy in `hpc/Single Test Run/` and `TEST TIME/HPC_single_run_test.py`
  import the library, in their default wallach mode, before `--lib_dir` is
  put on the Python path: with the library in another folder they stop with
  ModuleNotFoundError unless PYTHONPATH names it. (2) The same three with
  `--seed_run N` stop under Brian2 2.10.1: `CPPStandaloneDevice.run() got an
  unexpected keyword argument 'seed'`. (3) `Burst Tests/HPC_main_sweep.py`
  needs an `HPC_single_run.py` with a 36-parameter registry beside it and
  fails its own assertion with today's root and Giulia versions; it ran with
  the single-run driver and library of commit c0173b8. Not changed: whether
  these scripts are still used is the author's to say.
- A sweep cannot switch the asynchronous pathway off (raised 2026-12-22,
  final check S6): U_0_ar is a log axis and the freeze refuses a value that
  is not positive, while a single run accepts `--U_0_ar 0`. It matters only
  if a pathway-off campaign is wanted; not changed.
- The binomial sampler `Binomial_fun`, with its three implementations, is
  written out in both root drivers (raised 2026-12-22, final check F7), so a
  change has to be made twice, as its comment was in Block 27. Moving it to
  one place is a refactoring of Block 11's code; not done, the author's to
  order.

- Confirm Block 2's thresholds (t_early = 1 s; the late rule) (raised 2026-10-30).
- LindaColloDUP: the VA/VR option and I_inj (raised 2026-10-29).
  [closed 2026-10-30] VA -48 mV, VR -58.2 mV, I_inj 4.0 pA (section 4).
- MEAMA: a clamped campaign in a folder of its own, or not (raised 2026-10-30).
  [closed 2026-10-30] Superseded: the reruns are launched from folders of the
  git clone (section 4); MEAMA's folder there is chosen when it is prepared.
- LindaColloDUP at the low end of its conn_prob box (noted 2026-10-30, for
  the range check to answer). Under the flat rule each directed pair is
  wired independently, so a neuron's in-degree is Binomial(Nn - 1,
  conn_prob). At conn_prob 0.01 and Nn = 159: mean in-degree 1.58,
  20.4 % of the neurons (32.5 per network) receive no synapse, and the
  largest strongly connected group holds 37 % of the neurons (weakly
  connected: 95 %); at 0.02: 4.1 % without input, 91 % strongly connected;
  at 0.05: 0.05 neurons per network without input, 99.9 %. 8.2 % of the
  topologies drawn from U[0.01, 0.5] lie below 0.05. (Exact binomial values
  and a Monte Carlo of the flat rule, 2000 networks per value, sandbox.)
  Those networks may be driven mostly by the per-neuron bias and the noise
  rather than by recurrence; the oat level 0.01 shows it.
- The pipeline files of the LindaColloDUP folder in the clone are copies
  outside git until the author sends them; versioning them in a separate
  repository folder, matched to a campaign through the sha256 values in its
  PROVENANCE file, would bring them under this spec (raised 2026-10-30).
  [2026-10-31] They are now copies of the tracked root files (step 0),
  changed only by the tracked patchers; the PROVENANCE file's sha256 values
  tie a campaign to them.
- Block 6's `giulia` setup reads `LIB_DIR` = `Phenomenological/Main/Giulia_Astro`
  and its settings from that folder's `campaign_cadex_hhgap_v5`, both outside
  the clone; it is replaced by the new Giulia folder's own settings when that
  folder is built (section 4, raised 2026-10-31). [closed 2026-10-31] The
  giulia setup is GiuliaGate and reads its prior from `prior_config.tsv`
  (Block 6).
- Where this project's decision log lives (raised 2026-10-29).
- The cluster folder of each project in section 5.1 (inferred paths) and that
  Block 5's report lists them all as CLAMPED (raised 2026-10-30).
- The 37-D model files of `MEAMA/` (and so of LindaColloDUP) are not in the
  repository, so the tester cannot check them; committing them would bring
  them under this spec (raised 2026-10-29, still open). [closed 2026-10-31]
  They are the root pipeline now (Block 8).
- Astrocyte variables ending NaN in Full runs at nominal parameters: a
  separate failure, not investigated (raised 2026-10-29). [diagnosed
  2026-10-31; sandbox, root pipeline at fbc20f6 via `HPC_single_run.py`,
  108 + 108 cells, conn_prob 0.225, gate 0.6, seed 7, every astrocyte
  recorded at every 0.05 ms step] Mechanism: an astrocyte's `Y_extra` is the
  sum of `Y_A` over its contacts (`Y_extra_post = Y_A_pre : mole (summed)`
  in `Synapse_to_astro`); each presynaptic spike adds rho Y_T r_Sr to `Y_A`
  (rho Y_T = 0.005 x 6000 mM = 30 mM), which clears with tau 30 ms, so
  during the onset burst `Y_extra` reached 0.1-1.3 M. The receptor equation
  dGamma_A/dt = O_N (Y_bias + spill_over Y_extra)^n (1 - Gamma_A) - Omega_N
  (1 + zeta C/(C + K_KC)) Gamma_A is linear in Gamma_A with decay rate
  lambda_A = O_N (Y_bias + spill_over Y_extra)^n + Omega_N (1 + zeta C/(C +
  K_KC)); the group's explicit RK4 is stable for lambda_A dt < 2.785, so,
  with n = 1, dt = 0.05 ms and Y_bias = 0, only while spill_over Y_extra <
  2.785 / (dt O_N): 186 mM at the nominal O_N = 0.3 /(uM s), 18.6 mM at
  O_N's upper bound 3. Past it Gamma_A oscillated with growing amplitude
  (x15-20 per step) to -inf (float32, the group's dtype) at 26.7 ms in the
  first astrocyte (`Y_extra` had reached 483 mM), then NaN, and the NaN
  spread through `I_coupling_tot` (gap junctions) to all 108 astrocytes by
  30.6 ms. Effect: for the rest
  of the run no astrocyte event (C > C_osc is false for NaN) and so no
  gliotransmitter release; the neurons stay finite (no NaN path leads back
  to them) and run without astrocyte feedback. At nominal parameters every
  Full run is affected, MEAMA's campaigns included (same files, Block 8;
  not checked on their data). The project's reference implementation drives
  the astrocyte with the mean over its synapses, `Y_S_post =
  Y_S_pre/N_incoming : mmolar (summed)` (Stimberg et al. 2019, Computational
  Glioscience ch. 18, p. 498; project knowledge), where this model sums.
  Candidate fix, tested in scratch copies (not committed): (a) the mean,
  `Y_extra_post = Y_A_pre/N_incoming : mole (summed)`; (b) Gamma_A advanced
  once per step by its exact solution for Y_extra and C held over the step
  (the Rush-Larsen update), Gamma_A <- Gamma_inf + (Gamma_A - Gamma_inf)
  exp(-lambda_A dt) with Gamma_inf = O_N (Y_bias + spill_over Y_extra)^n /
  lambda_A, as a `run_regularly` before the state update, Gamma_A removed
  from the RK4 system. Results (5 s at nominal; 3 s at a high-drive corner:
  O_N 3, U_0_sr 1, g_ampa = g_nmda = 10 nS, Omega_d 4.5 /s, x0 0.5,
  conn_prob 0.4, gate 1): unchanged model, NaN from 27 ms and 0 astrocyte
  events; (a) alone finite at nominal but NaN from 7 ms at the corner
  (Y_extra up to 29.9 mM, beyond the 24.8 mM bound at O_N = 3); (b) alone
  finite in both, Y_extra up to 6 M; (a) + (b) finite in both, Y_extra up
  to 30 mM, Gamma_A in [0, 1], one calcium event per astrocyte in 5 s (C
  peaking at 0.6-0.9 uM about 2 s in). Decision pending with the author;
  until then Full-mode astrocyte outcomes carry no information. Also for
  the author: with either drive Gamma_A stays near saturation (mean 0.85-0.9)
  once the network is active, since O_N spill_over Y_extra >> Omega_N for
  Y_extra in the mM range, so O_N moves the astrocyte little; a calibration
  question for the receptor and for `spill_over`. [corrected 2026-10-31] The
  0.85-0.9 averaged in the astrocytes without any link (Gamma_A = 0 for all
  t; 15 of 108 here): over the linked astrocytes, t > 1 s, Gamma_A is 0.989
  at O_N 0.3 and 0.999 at O_N 3 (mean drive). [closed 2026-10-31] Fixed by
  option (a), Block 10, decided by the author; option (b) not adopted. Under
  the mean drive alone O_N must stay below about 2.2 per (uM s) (Block 10);
  GiuliaGate's O_N box is [0.0001, 1], which spans the receptor's curve at
  nominal activity (Gamma_A 0.035 to 0.997, Block 10). The saturation
  question remains for boxes that start at O_N >= 0.03 (MEAMA's registry
  box [0.03, 3], which also crosses the stability bound). [closed
  2026-10-31] The registry's box, and so MEAMA's, is [0.0001, 1] (section
  4, Block 8), and the drive is the median (Block 10): no setup crosses the
  bound, and every box spans the receptor's curve.
- Copies of the model outside Block 10 keep the summed drive: the
  repository's `Giulia/ASD_fun_BD_cpp.py` (37-D, synapse_astro), the
  Hodgkin-Huxley `hpc/ASD_fun_BD_cpp.py` and the top-level `ASN_fun*.py`
  (Y_S summed). If the cluster's `Giulia_Astro/` copy sums too, Giulia's
  earlier campaigns (`campaign_cadex_hhgap_v1`-`v5`) may have lost their
  astrocytes the same way; not checked on their data, and that copy is not
  in the repository (raised 2026-10-31). [closed 2026-10-31] The earlier
  simulations are to be eliminated (section 4), so they are not checked;
  the three copies stay as they are and run no rerun.
- GiuliaGate's range check (raised 2026-11-02; davinci,
  `~/ANN/range_check/giulia_20261102T092309Z/`, all 33,360 runs, the
  author's paste of `calibration_summary.txt`): (1) none of the astrocyte
  and gliotransmission axes (I_bias, F, U_A, G_T, O_N, O_G, Omega_G,
  alpha_syn) moves the neurons: main effects on the log10 neuron rate
  <= 0.002 and interior Spearman |rho| <= 0.015, also on bursting, and the
  contact gate p has rho 0.002 with the network median rate (65 networks);
  (2) astrocyte events: 47.4 % of the interior runs are astro-silent (fewer
  than 10 % of the astrocytes with a crossing of C_osc in [2 s, 20 s]),
  and more drive gives fewer events (interior Spearman with the log10
  astro rate: O_N -0.375, I_bias -0.277, Omega_d -0.134, conn_prob -0.102;
  O_N's bins 3-6 astro-silent). Sandbox probe (root model, nominal, 108 +
  108 cells, conn_prob 0.225, gate 0.6, seed 7, 20 s, window [2 s, 20 s]):
  at O_N 0.0001 all 108 astrocytes oscillate slowly (one new crossing each
  in the window, above C_osc for 64 % of it, back below by 20 s; C mean
  0.31 uM); at O_N 0.01 and 1, 103 and 106 of 108 sit in a plateau (above
  C_osc for more than 90 % of the window, the median astrocyte for all of
  it; C mean 0.42 and 0.45 uM, below C_Theta 0.5 uM), the unlinked
  astrocytes included. So the astro-silent
  share of the range check is mostly a calcium plateau, which a crossing
  count reads as silence. Decision pending with the author (launch as is,
  or narrow O_N and I_bias towards the oscillating range first).
  [2026-11-02] Why the astrocytes miss the neurons: their only pathway is
  U_0 = (1 - Gamma_S) U_0_sr + alpha_syn Gamma_S (the SIC parameters G_sic,
  tau_sic_r, tau_sic are defined but used in no equation), and release is
  depletion-limited at network rates (single synapse, nominal, Poisson
  input, 55 s: U_0_sr 0.1 -> 1 multiplies the synchronous release per
  second by 4.5, 1.8, 1.07 at 2, 10, 30 Hz, for Y_T 6000 or 600 mM).
  Where they do act (sandbox, 108 + 108 cells, seed 7, 60 s, gate 1): in
  a quiet corner (Sigma 3 mV, conn_prob 0.10, g_ampa = g_nmda = 0.3 nS,
  U_0_sr 0.1, O_N 1e-4, O_G 10, Omega_G 0.001, G_T 1000, U_A 0.9) the
  neuron rate is 0.52-1.82 Hz per 10 s window with alpha_syn 1 against
  0.08-0.12 Hz with alpha_syn 0.1 (= U_0_sr, no effect), the astrocytes
  oscillating (one event each per 10 s, C above C_Theta 4 % of the time);
  with conn_prob 0.05 and g 0.1 nS, 0.1 Hz either way. So the effect
  exists in a corner set jointly by several axes, which the range check
  (main effects and two-axis interactions only) cannot show.
  [corrected 2026-11-03] Not only in a quiet corner: at the registry
  nominal point they abolish the network's pause-rebound epochs (next
  item but one, the presynaptic-route study); "depletion-limited" holds
  for the steady release at network rates, not for low-rate epochs.
- A slow inward current (SIC) pathway from astrocytes to neurons (raised
  2026-11-02, the author asked how confident an implementation would be).
  Candidates from a survey (project knowledge, PubMed, ModelDB): (a) De
  Pitta & Brunel 2016, the origin of G_sic, tau_sic_r, tau_sic: a
  double-exponential kernel driven by G_A, voltage-independent, in mV for a
  current-based LIF (`astrocyte_models.py`, `synapse()`, branch
  `sic=='double-exp'`, in project knowledge); (b) an extrasynaptic NMDA
  conductance with Mg block driven by G_A, dm/dt = alpha G_A (1 - m) -
  beta m, I = B(V) g m (V - E_NMDA) (Vuillaume et al. 2021, Brian2 code
  on ModelDB 266794; its parameter values not re-checked here), the closer
  fit to the conductance-based CAdEx. Target from a full text in project
  knowledge: PPN, 1 mM Mg: 43.3 +- 10 pA, rise 220.1 +- 33.1 ms, decay tau
  706 +- 161 ms, 0.09 +- 0.05 per minute, in 40 % of the neurons (Kovacs &
  Pal 2017, Front Cell Neurosci 11:16). Open: which neurons an astrocyte reaches (one SIC per
  astrocyte-neuron pair, not per synapse), the SIC rate against the
  astrocytes' release rate (one per 10 s when oscillating, none in the
  plateau), and g calibrated to the pA targets. Not specified or
  implemented. [corrected 2026-11-03] (b)'s values re-checked in its code
  (ModelDB 266794, read 2026-11-02): alpha 0.072 per (mM ms) and beta
  0.0066 per ms, the synaptic NMDA rates; g 0.6 nS per synapse object
  standing for 50 spines; its astrocyte releases on every step while
  C > C_Theta (no refractory clause, unlike Stimberg et al. 2019).
  Kovacs & Pal measured at -60 mV holding, room temperature, 0-100 % rise
  and a single-exponential decay; Csemer et al. 2023 (mouse neocortex,
  -60 mV, magnesium-free, in project knowledge): 88.2 +- 8.1 pA, rise
  206 +- 12 ms, decay tau 754 +- 144 ms. Decided 2026-11-03 (section 4):
  (b), on the postsynaptic neuron. Plan proposed in chat 2026-11-03,
  pending the author's choices: the reach rule (proposed: each neuron to
  its nearest astrocyte within 70 um of the soma; alternatives: the
  astrocytes of its input synapses, or one per synapse); the calibration
  target (proposed: Kovacs & Pal at 1 mM Mg); g_sic fixed first or a
  registry axis; Full mode only, off by default. [closed 2026-11-04]
  Block 12: the author chose the synaptic scheme driven by G_A(t), fixed
  constants, always on in Full mode, and the reach rule by the literature
  (Voronoi adjacency); section 4.
- [2026-11-04] What the SIC does in the network (Block 12; `sic_demo.py`,
  sandbox: GiuliaGate geometry, 108 + 108 cells, conn_prob 0.10, gate 1,
  seed_topo 101, seed_run 7, 40 s; each regime run with the SIC on and as
  the SIC-off twin, same topology, seeds and noise). Releases are the
  upward jumps of G_A (the astrocyte events of the records are C > C_osc
  crossings, 0.2 uM, not releases).
  - Registry nominal (O_N 0.3) and O_N 1e-4: each of the 108 astrocytes
    releases once, 0.9-1.7 s and 1.3-2.4 s after the start, the same in
    both twins, and not again in 40 s (its
    later calcium peaks stay below C_Theta 0.5 uM). In the 2 s after these
    releases the partner neurons fire at 92 and 90 Hz (8.6 and 7.5 Hz in
    the twin); the mean rate over the run is 11.8 against 7.8 Hz and 12.2
    against 7.4 Hz, but from 3 s on 7.81 against 7.77 Hz and 8.7 against
    7.5 Hz. Under the registry values the SIC is an onset event.
  - C_Theta 0.3 uM with O_N 1e-4: the astrocytes' slow calcium oscillation
    is in phase across the well, so all of them release together about
    every 10 s (432 releases in 40 s, in the windows 0.9-1.6, 11-12, 21-22
    and 31-32 s); each wave gives a network burst of 140-160 Hz per neuron
    (50 ms bins) lasting about 2 s; mean rate 25.6
    against 7.7 Hz (22.6 against 7.7 from 3 s on).
  - G_T 1000 mM, U_A 0.9 (G0 585 uM) in the quiet corner (Sigma 3 mV,
    U_0_sr 0.1, O_G 10, Omega_G 0.001): mean rate 14.1 against 1.3 Hz, and
    5.7 against 1.4 Hz from 3 s on, after the SIC itself has decayed.
  - Size: each neuron sums the SICs of its partners, and the releases are
    synchronous, so the clamp-equivalent peaks (g_sic r_SIC B(-60 mV)
    60 mV) have medians of 86-118 pA and maxima of 198-237 pA at G0 78 uM,
    median 380 and maximum 928 pA at G0 585 uM; during firing the current
    reaches -0.35 to -0.44 nA (-1.68 nA at G0 585 uM). Single SICs in
    slices span 18-477 pA (Pal 2015 mini-review, in project knowledge).
  - Reading (own, not tested): (a) the onset release follows the start of
    the run, so with the SIC every Full-mode run has a synchronous network
    burst between about 1 and 5 s; an analysis window starting at 2 s (the
    range check's [2 s, 20 s]) includes most of it. (b) The calibration
    holds per pair and per release; synchronous releases onto about three
    partners per neuron, and saturation at high G0, take a neuron's SIC
    beyond the slice range. Decision pending with the author: the window
    start of Full-mode analyses; whether to keep g_sic per pair, scale it
    (for instance by the number of partners), or narrow the reach; whether
    the synchronous onset release is an artefact of the initial
    conditions to remove. [closed 2026-11-04] Decided (section 4): g_sic
    per pair and searched in GiuliaGate (registry axis 37, [4, 400] nS),
    no cap on the pairs, the onset release removed by Block 13, the range
    check run again with the SIC; the window start stays 2 s until the
    range check shows otherwise.
- The legacy Izhikevich model in the top-level `ASN_fun_pheno.py` has a 2 ms
  refractory period and no hold: during it the quadratic term can carry v
  past the threshold with no reset, as in the CAdEx runaway. Not used by any
  campaign; fix only if that code is revived (hold v at c, or drop the
  refractory period, as Izhikevich 2003 has none) (raised 2026-10-30).
- `launch_campaign.sh` and `launch_MEAMA.sh` still fall back to raw OS
  entropy, with a warning, when no seed allocator is found; the
  LindaColloDUP launcher refuses instead. Make them refuse too when their
  reruns are prepared (raised 2026-10-30).
- Retune the prior boxes of MEAMA and of the rho1300 family for the clamped
  model, after Block 6 has run on them (decided 2026-10-30, not started).
  [2026-10-31] MEAMA's O_N box is set, [0.0001, 1] (the registry box,
  section 4); its other boxes still wait for Block 6.
- Bring the Giulia setup onto GitHub: its 37-D pipeline with the new axis,
  the probability that a synapse is contacted by an astrocyte (the contact
  gate), which today exists only in the cluster's `Giulia_Astro/` (decided
  2026-10-30; files to come from the cluster). [2026-10-31] MEAMA's gate
  version is the default now (Block 8); whether `Giulia_Astro/` runs the
  same code is known only once its files arrive. [2026-10-31] Superseded by
  the decision to run everything from the clone (section 4): Giulia's new
  campaign runs the root pipeline. Its configuration is proposed in
  `hpc/Phenomenological_finalv1/GiuliaGate/` (`prior_config.tsv`,
  `campaign_config.tsv`, rendered in `CONFIG_SHEET.md`; read by no code
  yet): Giulia's design (Full; neurons fixed; the 22 axes of her group
  `synapse_astro` drawn) plus the contact gate and the hold. Open for the
  author: the cell (Giulia's Gorski adaptive-spiking cell, which needs a
  patch for El, t_ref, gl_ref and the frozen VT and gL rows, or the
  registry cell), Sigma, I_inj, the boxes, the gate box, the culture size,
  the folder and the tag. The launch package and its block follow the
  decisions. [closed 2026-10-31] Decided (section 4): the registry cell,
  Sigma free in [2, 10] mV, I_inj fixed at 4 pA, the boxes, the gate box
  [0.2, 1], 300 um at 1200 + 1200 per mm^2, the GiuliaGate folder, the tag
  `cadex_hhgap_clamp_v1`; the launch package is Block 9
  (`campaign_config.tsv` and `CONFIG_SHEET.md` removed, `prior_config.tsv`
  read by `apply_prior_patch.py`).
- Topology-level axes other than conn_prob (the contact gate of the new
  Giulia setup) are not design dimensions of Block 6 yet: with a gate box in
  EXTRA each topology draws its gate from the prior (raised 2026-10-30).
  [2026-10-31] The giulia setup reads the gate box from `prior_config.tsv`;
  the gate stays drawn per network as in the campaign (decided), and its
  effect is read across networks (`gate_networks.csv`).
- `HPC_single_run.py`'s standalone command line maps its 30 flags onto the
  first 30 slots of the 37-D vector by position: slots 1, 4, 12, 13 and 16
  carry the old names (`--g_AHP`, `--Tau_Ca`, `--g_na`, `--g_kd`,
  `--alpha_Ca`) of what are now gbarA, tauA, DeltaT, VT and delta_gA, and
  slots 30-36 (gL, VA, DeltaA, VR, I_inj, Cm, O_N) have no flag. The sweep
  does not use it (it builds run_args from the vector); only standalone
  single runs are affected (raised 2026-10-31).
- Block 6 for the 37-D setups: the driver uses only `main`, `sample_theta`,
  `resolve_sweep_group`, `_apply_freeze`, `_resolve_n_workers`,
  `NOMINAL_PARAMS`, `PARAM_BOUNDS_THETA`, `natural_to_theta`,
  `theta_to_natural`, `build_parser` (and its `conn_prob_lo`, `conn_prob_hi`,
  `conn_rule`), `PARAM_NAMES`, `LOG_PARAMS` and `N_DIMS` of the setup's module;
  checked on the 36-D root pipeline and the 37-D `Giulia/` copy, not on the
  cluster's gate version (raised 2026-10-30). [closed 2026-10-31] Checked on
  the gate version: Block 6's smoke test on the 37-D root, and a corners and
  an interior level on a LindaColloDUP folder built from MEAMA's files.
- `aggregate_sweep.py --write-index` puts `conn_prob` but not `stoa_gate_p`
  in its index table, so a gated campaign's index lacks the gate value (it is
  in every sidecar and npz). The cluster's `MEAMA/aggregate_sweep.py` was not
  in the zip of 2026-10-31 and may differ (raised 2026-10-31).
- `smoke_test_cadex.py` (root) checks a 35-D registry: its stage 1 failed on
  `main` before Block 8 (11 failures, 36-D) and fails after it (10, 37-D);
  its stage 2, a nominal Neuronal run, passes now that `synapse_pdist.csv`
  is in the root folder. Rewrite it for the 37-D registry or retire it
  (raised 2026-10-31).
- The model's equations (neuron, synapse with the BINV asynchronous release,
  receptors and cleft glutamate, astrocyte calcium and IP3,
  gliotransmission, gap junctions, the contact gate) and the rest of the
  sweep loop get spec entries, confirmed with the author, before the
  independent tester runs on Block 8 (decided 2026-10-31).
- [2026-11-03] The per-run seed is never applied. `HPC_main_sweep._worker_entry`
  (and `HPC_single_run.py`) build the binary, then call `device.seed(seed_run)`
  before `device.run(run_args=...)`. In Brian2 cpp_standalone `device.seed()`
  only appends a line to `main()` at build time (2.11.0,
  `devices/cpp_standalone/device.py`, `seed()` -> `main_queue`), so after
  `device.build()` it does nothing: every run starts from the build seed
  `seed_device` (50), and the recorded `seed_run` / `noise_mode='fresh'` are not
  what ran. With K_PARAMS 1 (GiuliaGate, LindaColloDUP, MEAMA) each binary runs
  once, so runs differ in noise only once their states consume random numbers
  differently (Binomial_fun draws nothing when floor(x_S/x0) = 0 or uar dt = 0);
  with several vectors per binary (Block 6) a chunk replays one stream; two runs
  with the same vector are always bit-identical. The sandbox probes' "seed 7"
  ran on seed 50. Checked [SANDBOX]: a minimal 10-neuron network (seeds 1 and 2
  after the build: identical traces); two GiuliaGate-sandbox OFF runs with seed_run
  656262075 and 1192758640: the same 32,326 spikes. Candidate fix, verified there,
  not applied: `device.insert_code('main', ...)` just before `net.run` reseeds
  every generator from an environment variable the worker sets before each
  `device.run` (distinct seeds give distinct streams, equal seeds equal ones,
  values initialised before it stay frozen, unset gives the old stream). Not
  checked: whether the build-time draws (V(0), bias_unit) are the same in every
  network of a campaign. Decision pending with the author. [closed 2026-11-04]
  Fixed by Block 11; they were the same in every network (a campaign-constant
  build seed), now per network.
- [2026-11-03] The presynaptic route alone (the author: "just see how the model
  behaves with just the pre-synaptic" route), sandbox study on the GiuliaGate
  setting (108 + 108 cells, 20 s; scripts and tables outside the repository).
  Exact ablation: a twin run with O_G = 0 (Gamma_S = 0, so U_0 = U_0_sr bit for
  bit), same topology, parameters and seed; smoke checks 8/8 (twins identical
  until the first release; Gamma_S of linked synapses equals an independent
  solution from the release times, up to float32 rounding of the slow decay).
  Joint prior sample, 24 vectors on 8 networks: astrocytes released in 20; the 4
  without release had O_N <= 1.1e-3 and I_bias <= 0.61. Every first release came
  0.78-1.63 s after the start, about one release per astrocyte in 20 s (3.3 % of
  2,092 events after 5 s). One release saturates Gamma_S (peak = 1 - exp(-E),
  E = O_G rho_e G_T U_A / Omega_e; E > 3 in 79 % of the prior; 1/Omega_G > 20 s
  in 85 %). Mean rate changed by -2 % to +14 % (|delta log10 r| > the 0.0026 floor
  of 8 fresh-seed controls in 13 of 24, sign = sign(alpha_syn - U_0_sr) in 13 of
  13); CV of ISIs fell beyond its floor in 2 of 24 (-0.42, -0.24). Corners around
  the nominal point, 2 fresh seeds each: nominal (U_0_sr 0.15, alpha_syn 1) rate
  +13 % / +25 %, CV of ISIs 1.25 / 1.62 -> 0.58 / 0.59, synchrony 0.55 / 0.68 ->
  0.37 / 0.39, the OFF twin's pauses with rebound bursts gone; U_0_sr 0.5 ->
  alpha_syn 1: +0.5 %; release-decreasing (U_0_sr 0.6, alpha_syn 0.1): -3 %;
  silent astrocytes: identical runs; weak network (0.1 Hz): +15 % / +27 %; strong
  network (96 Hz): +0.2 %. Single synapse at the nominal kinetics (Omega_d =
  Omega_f_sr = 2/s, Poisson): U_0 0.15 -> 0.97 multiplies the release per spike
  by 3.4 / 1.5 / 1.2 / 1.07 / 0.99 at 1 / 5 / 10 / 20 / 40 Hz, PPR at 50 ms 1.53
  -> 0.13 (facilitating -> depressing, as De Pitta et al. 2011, PLoS Comput Biol
  7:e1002293). Reading: the route acts as a switch set jointly by the release
  (O_N, I_bias, activity), the switched fraction (gate, release share) and the
  facilitation removed (U_0_sr small, alpha_syn large), and it changes the
  network only where activity has low-rate epochs.
- [2026-11-04] `HPC_single_run.py`'s 3-D topology figure
  (`plot_3d_layered_topology`, drawn before the simulation) fails at random,
  "ValueError: Axis limits cannot be NaN or Inf" after overflow warnings in
  mpl_toolkits.mplot3d, and the run exits 1 without simulating. Checked
  [SANDBOX] (matplotlib 3.11.2): on one and the same topology file it failed in
  4 of 7 fresh processes with the code before Block 11 and in 8 of 13 with
  Block 11 (PYTHONHASHSEED=0 included), and passed in the others;
  smoke_test_astro_drive.py A4 failed that way, then passed 10/10. Not
  seed-related, and the sweep worker draws no figure. Not checked: matplotlib
  on davinci. Candidate fix, not applied: draw that figure inside
  try/except so that a figure cannot stop a run. Decision pending with the
  author. [2026-12-22, final check F3: seen again, in 3 of 5 runs of
  `smoke_test_astro_drive.py` on unchanged code. Still pending.]
  [closed 2026-12-27, Block 34, D-065: the cause is matplotlib's autoscale
  reading the unused rows of an array made with `numpy.empty`; the
  collection is now added without autoscale. The try/except candidate was
  not applied.]
- [2026-11-04] Two self-consistent behaviours of the astrocyte-neuron loop
  (Block 13's evidence, [SANDBOX]: GiuliaGate geometry, gate 1, seed 7,
  20 s). At O_N 1e-4 with C_Theta 0.3 uM the driven start leaves every
  astrocyte at its fixed point (C 0.283 uM, below C_Theta) and the network
  at 2.66 Hz with no release in 20 s, while the onset release of the
  quiescent start leaves it releasing on (108 releases in 2-20 s, neuron
  rate 21 Hz): a release drives bursts through the SIC and the presynaptic
  switch, the bursts raise the glutamate drive, and the astrocytes cross
  C_Theta again. Where both exist, the start decides which one a run shows,
  and noise may switch it only over longer times (not seen in 20 s). Not
  mapped over the box; the old quiescent start selected the active one
  wherever it exists. Open: whether runs should start from the quiet state
  (Block 13 as implemented), from a perturbation that can reach both, or be
  long enough for noise to choose (raised 2026-11-04, for the author).
- Block 16: the SBI bank's boundary mode and kernel truncation for the IFR
  smoothing, and its two widths (0.01 s, 0.02 s), are to be confirmed from
  the real bank's sidecar (raised 2026-12-04; the handoff's section 1.4).
- Block 16: whether the first seconds of a simulation (the start-up
  transient the range check skips, 2 s) are left out of Figure B's
  statistics; default t_skip_s = 0, as the handoff's definition (raised
  2026-12-04).
- Block 16: the recorded windows in the format of its entry (the handoff's
  open item O1: bank well and batch to recording well_id, subregion to its
  9 electrodes) are to be exported by the SBI side (raised 2026-12-04).
- Block 15: the number of run seeds per vector, 2, is the handoff's value
  under the author's "just 1 topology"; to be confirmed (raised 2026-12-04).
- [2026-12-22] Do GiuliaGate's astrocytes release at all? Found while Block
  25 was tested; no decision taken. 24 draws of GiuliaGate's prior on 6
  networks (the runs of Block 25's status, 30 s each) were simulated a second
  time with the calcium of every astrocyte (every 20 ms) and every release
  recorded (`HPC_single_run.build_and_run(record=...)`, the network seeds
  keyed by the topology's `topo_seed_base` as in the sweep; scratch script);
  the spikes of neurons and astrocytes equal the stored ones in all 24
  [SANDBOX].
  - Releases (upward crossings of C_Theta = 0.5 uM): in 3 runs, 1, 4 and 6
    of them, all between 1.3 and 1.9 s after the start; none in [2 s, 30 s] in
    any run. One astrocyte alone, at a constant drive of 1.7 mM and at 1,000
    random points of the box of I_bias, F and O_N, reaches at most 0.462 uM
    once settled (D-026), so in the network a release needs a drive that
    changes in time or a gap-junction flux.
  - The 13 astro-silent runs: in 12 most astrocytes are in a plateau (calcium
    above C_osc for more than 90 % of [2 s, 30 s]), in 1 the calcium is low; in
    the 9 runs without any event all 108 astrocytes are in the plateau.
  - Consequence for a run without a release: G_A = 0 at all times, so
    Gamma_S = 0 and r_sic = 0 (Block 12), and the neurons depend neither on
    alpha_syn, O_G, Omega_G, U_A, G_T, g_sic nor on I_bias, F, O_N or the gate
    p: nine of the 16 free axes. Open with the author: how many of the
    campaign's 180 s runs release after the start (it takes a second
    simulation of a sample, with the releases recorded; the sweep does not
    save them), and what follows for an inference from the neurons' activity
    (D-001, D-002).
- [2026-12-22] The 10 % rule and the astrocytes without a synaptic contact.
  No decision taken. Block 25's report on the GiuliaGate campaign (798,768
  runs of 180 s, 108 astrocytes each, window from 2 s) [CLUSTER]:
  - astro-silent 51.31 % of the runs (no event at all 27.75 %), astro-active
    48.69 %. Quantiles (5, 25, 50, 75, 95 %) of p(n) over all runs: 0, 0,
    9.3, 81.5, 100 %; over the astro-active runs: 11.1, 17.6, 83.3, 98.1,
    100 %; of the events per astrocyte per minute over the astro-active runs:
    0.125, 0.509, 1.19, 5.71, 9.58.
  - From these: 1 to 19 of the 108 astrocytes have events in at least 35.7 %
    of the runs, 20 or more in at most 36.5 %. The class limit (11 of 108)
    lies inside the first group.
  - An astrocyte with no link from any synapse (StoA) has no glutamate drive.
    1,000 networks drawn as the sweep draws them, without simulating (the six
    stored networks of Block 25's status came out again link by link), hold
    11 such astrocytes in the median (5 to 95 %: 4 to 28); 53.7 % of them
    hold 11 or more, enough for p(n) >= 0.1 on their own [SANDBOX].
  - In the 5 of Block 25's 24 sandbox runs with 1 to 19 active astrocytes, 34
    of the 36 active ones have no link; in the 10 runs with 20 or more, linked
    astrocytes are active in each [SANDBOX]. The same in the campaign: likely,
    not measured. The report does not split p(n) by link; `topology.npz`
    (StoA_j) and the saved events are enough to do it for every run.
  - Open with the author: the same report over the linked astrocytes alone.
- [2026-12-22, 16:25] Why the astrocytes rarely release: the calcium set and
  the timing of the glutamate, more than its amount. Raised by the author's
  question whether less glutamate should reach the astrocytes. No decision
  taken.
  - What sets the glutamate an astrocyte receives: the release parameters of
    its synapses (U_0_sr, Omega_f_sr, Omega_d, x0) and the firing. O_N
    multiplies it in the receptor equation, so O_N x 0.1 equals the glutamate
    x 0.1, and the box of O_N spans a factor of 10^4. The number of links
    (gate p) hardly matters, the drive being their median: in 12 sandbox
    networks the third of the linked astrocytes with the most links sees 0.97
    times (median; 0.43 to 1.01) the glutamate of the third with the fewest.
    O_G acts only after a release.
  - get_Astroparam() holds two calcium sets: 'AM' (K_P 0.1 uM, O_delta 0.01
    uM/s), the default and what the Full-mode campaigns run, and 'FM' (0.05
    uM, 0.05 uM/s). De Pitta & Brunel 2016 use C_Theta = 0.5 uM together with
    the FM values (Table 1, appendix) [PUBMED-FT: PMC4852535]; Wallach et al.
    2014 chose FM to match the calcium signals of their neuron-astrocyte
    cultures [KB, full text]. No decision of the author for 'AM' was found in
    the log, in this file or in the project knowledge searched.
  - One uncoupled astrocyte with the campaign's equations (it follows the
    calcium recorded in two networks within 0.0015 uM over 15 s), at random
    points of the box of O_N, I_bias, F [SANDBOX:
    check_astrocyte_glutamate.py, seed 20261222, sent to the author].
    Shares by decade of O_N run from [1e-4, 1e-3] up to [0.1, 1].
    Constant glutamate of 1.7 mM, 800 points, 178 s: AM pulses in 12.0 %
    (45.7, 2.9, 1.1, 1.4 %) and releases in none (calcium at most 0.461 uM);
    FM releases in 50.9 % (94.1, 65.2, 32.6, 16.1 %).
    Glutamate recorded in 12 networks (runs 0 and 2 of each network of Block
    25's status, the median linked astrocyte), 300 points each, 2 to 30 s: AM
    pulses in 23.5 % (37.4, 36.1, 12.9, 7.8 %) and releases in 3.1 % (0, 2.1,
    5.2, 5.3 %; 95 % interval over the networks 0 to 9 %), all in the one
    network whose glutamate is absent 59 % of the time; FM releases in 60.1 %
    (60.6, 85.4, 59.8, 36.0 %; interval 56 to 65 %).
  - Full networks [SANDBOX]: run 0 of each of the six networks with 'FM' in
    place of 'AM' releases after 2 s in all six (181, 100, 20, 17, 169, 5
    releases), with 'AM' in none. At O_N 0.087 and 0.29 the linked astrocytes
    stay on the plateau with 'FM' too, and only astrocytes without a link
    release. With 'AM', the bursting network and O_N 0.3, I_bias 0.8, F 2
    give 64 releases after 2 s [added 17:00: one each by 64 astrocytes, all
    between 6 and 9 s].
  - So the campaign holds releasing runs, but few. With 'AM', less glutamate
    gives more pulses and fewer releases; with 'FM' it gives more of both,
    down to O_N of about 1e-3.
  - [2026-12-22, 17:00] The exogenous IP3 flux ("the bias", J_ex, dossier 04
    eq. A4). The author asked whether to just remove it. Tested in copies of
    the library with J_ex = 0 in the IP3 equation (`I_exogenous`) and in the
    driven start (`astro_driven_state`); the code of this repository is
    unchanged. F = 0 is not the same, since the gap junctions read the same
    F; nor is I_bias = 0, which leaves a flux that drains IP3.
    - Sources: Goldberg et al. 2010 and the ring of Stimberg et al. 2019 give
      the flux to one astrocyte, as an external stimulus; the IP3 equations of
      Wallach et al. 2014 (eq. 5) and De Pitta & Brunel 2016 (eq. A.4) have
      none [KB, passages read; PUBMED-FT: PMC4852535]. In the stimulated
      cultures of Wallach et al. 2014 the astrocytes' calcium activity
      disappeared under TTX and under mGluR1/5 antagonists [KB, full text].
    - One uncoupled astrocyte, the same 3,600 points with the recorded
      glutamate repeated to 198 s, counted from 30 s on [SANDBOX:
      check_astrocyte_glutamate.py, sha256 5309a64b...; computed with a
      compiled copy, equal to the script at 288 of 288 points compared].
      Share that releases, in brackets by decade of O_N as above:
      AM 3.3 % with the flux (0, 2.1, 5.7, 5.7), 6.6 % without (0, 4.8, 14.0,
      7.8), 79 % of the latter in the one network whose glutamate comes and
      goes; FM 59.8 % with (59.5, 85.6, 61.0, 34.3), 47.8 % without (39.3,
      87.4, 56.3, 10.7). With I_bias = 0: AM 1.6 %, FM 20.1 %. Over O_N below
      0.1 alone, FM without the flux releases in 60.5 %.
    - The same astrocyte without any glutamate (800 points, 178 s): with the
      flux it pulses in 27.0 % (AM) and releases in 32.5 % (FM); without the
      flux it does neither at any point.
    - Full networks [SANDBOX], run 0 of the six networks, 30 s, astrocytes of
      648 that release after 2 s: AM 0 with the flux, 68 without (3 networks,
      one release each); FM 337 with, 237 without (six networks both times).
      The network with O_N 0.88 goes from 100 releasing astrocytes to 4 with
      FM: without the flux 107 of 108 stay on the plateau. Of the 61
      astrocytes without a link 18 (AM) and 32 (FM) pulse with the flux, 22
      and 30 without: their gap-junction neighbours drive them.
    - So the flux is not what keeps the releases rare; the calcium set is.
      Without it the astrocytes are active only through the neurons and each
      other, and the top decade of O_N saturates them.
  - Open with the author: the calcium set of the next Full-mode campaign, the
    upper end of its O_N box, and the exogenous flux (without it I_bias leaves
    the free axes and F sets the gap junctions alone). [closed 2026-12-22,
    17:01] Decided: FM, no flux, O_N in [0.001, 0.1], as defaults (D-039,
    Block 29). The campaigns run before that keep the former model.
- [2026-12-22] After Block 29, open with the author: whether and where a
  campaign with the new default runs before the davinci contract ends (D-022);
  its range check, not run (GiuliaGate's of 2026-11-02 had the former
  astrocytes and no SIC); the box of F, which now sets the gap junctions
  alone; which model the paper's Methods and inference describe (the GiuliaGate
  campaign that ran is AM with the flux and 18 dimensions, a new one FM
  without it and 17; D-002).
- [2026-12-22] `hpc/Main_code_notebook.py` (second independent check of
  Block 27, F1): this export of a Colab notebook writes run records without
  `async_receptor_scheme`, and nothing in the repository says whether it is
  still used or with which library. Asked of the author: retire it (a line
  in Block 27 then says so), or give it the record-key lines of the other
  drivers (it cannot be run here: it needs Colab).
- [2026-12-22] The two older library copies, `hpc/ASD_fun_BD_cpp.py` and
  `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py`, have rule A
  (Block 26) and the former astrocytes (the 'AM' set with the exogenous
  flux, no option): Block 29 left them as they were. No campaign is meant to
  run that combination. Whether they get Block 29 or are retired is the
  author's (the handoff of 2026-12-22 on the astrocytes' defaults, section
  7). The older drivers beside them stop with the root library, which has
  no group variable `I_bias` any more (same handoff, section 1).
