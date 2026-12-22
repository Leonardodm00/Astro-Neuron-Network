# ANN model dossier 07 -- validation record: what was checked, what was found and fixed, what is still open

| Date | Change |
|---|---|
| 2026-12-18 | v1. Compiled from `specs/SPEC.md` (Blocks 1, 6, 8, 10-13, section 8), `specs/test_reports/2026-11-13_2146_full.md`, the decision log (D-004, D-005, D-007, D-011, D-019), the handoffs of 2026-11-17, 2026-12-12 and 2026-12-16, `docs/project/LindaColloDUP15_SBI_brief.md`, and project knowledge (`New_Synapse_Model_Report.md`). Re-run here: `scripts/check_model_numbers.py` (sections A-I). Everything else is reported from those records and was **not** re-run. |
| 2026-12-22 | Section 5 (last item) and section 11 (one row): what the astrocytes do in 24 sandbox draws of GiuliaGate's prior, calcium and releases recorded. Evidence: SPEC section 8 (2026-12-22), decision log D-026. |
| 2026-12-22 (15:48) | Section 3 (NaN check of the GiuliaGate campaign), section 10 (its astrocyte activity) and section 11 (its run count). Evidence: three davinci outputs pasted by the author between 15:34 and 15:42 (two log counts, the report of `astro_inspect.py`); sandbox checks of the same day, SPEC section 8. |
| 2026-12-22 (16:25) | Section 5 (last item) and section 11 (the row on $K_P$ and $O_\delta$): how often a connected astrocyte releases over GiuliaGate's prior, with the calcium set the campaigns run ('AM') and with the published one ('FM'). Evidence: sandbox checks of the same day, SPEC section 8, last item. |
| 2026-12-22 (17:00) | Section 5 (last item) and section 11 (the row on $K_P$ and $O_\delta$): what removing the exogenous IP3 flux does to the pulses and the releases, with either calcium set. Evidence: sandbox checks of the same day, SPEC section 8, last item. |
| 2026-12-22 (17:01) | Section 5 (a new last item) and section 11 (the row on $K_P$ and $O_\delta$, closed): the astrocytes' new default model and what it does (D-039, SPEC Block 29). Evidence: sandbox runs of the same day, SPEC Block 29. |
| 2026-12-22 | Section 11, row on asynchronous release: no longer "to confirm": not intended, correction requested by the author (D-029), rule pending. Nothing re-run for this file. |
| 2026-12-22 (12:47) | Section 11, row on asynchronous release: the rule is decided (D-030: rule A, both receptors, both increments in a shared step, outright replacement); not implemented, nothing re-run. |

Tags are defined in `00_README_index.md`. "Sandbox" = a run made in a cloud session of this project on small networks, recorded in the SPEC or the log at the date given; "cluster" = davinci.

## 1. Coverage: what has been tested independently, and what has not

| part | status | basis |
|---|---|---|
| the changes made since 2026-10-30 (refractory hold, median drive, seeds, SIC, driven astrocyte start, registry and gate, range check, launch packages) | specified in `specs/SPEC.md` as Blocks 1-13 and tested by an independent integration tester on 2026-11-13 at commit e86661b: 241 spec-derived tests, 234 pass, 7 fail, each failure a listed finding; verdict PASS WITH ISSUES | `[REPORT 2026-11-13]` |
| **the core equations** of the neuron (beyond the hold), of the synapse and of the astrocyte | **never specified in the SPEC, so never tested against a specification**: the tester lists this as its open point S9. The equations in files 02-04 of this dossier are read from the code and are the first complete written statement of them | `[REPORT 2026-11-13, "Problems in the spec"; SPEC: section 0]` |
| the synapse's receptor stage | validated at design time on a single synapse with standalone scripts that are not in the repository | `[KB: New_Synapse_Model_Report.md]`, section 9 |
| the virtual MEA | its own smoke tests; outside the integration test's scope | `[CODE]` |
| agreement of simulated activity with recordings | not a property established in this repository; the comparison is the purpose of the inference (SBI project) and of the replay figures | -- |

What the integration test verified by its own independent computation `[REPORT 2026-11-13, verdict]`: the refractory hold is exact in a compiled run ($V = V_R$ at each of the 60 steps after each checked spike); the median drive equals `numpy.median` on 30 random link structures under both implementations; the SIC calibration values follow from the specified equations integrated independently and the Brian2 group matches that solution; the network seeds follow the specified formula, two sweeps with one seed are bit-identical, and $g_{\mathrm{SIC}} = 0$ reproduces the SIC-off spike train exactly; the driven astrocyte start is stationary under the library's own equations. Findings: one major (F1: the 3-D topology figure of the standalone single run crashes at random before simulating; the sweep worker, which produced every campaign, draws no figure and is not affected), seven minor (record/spec disagreements, two silent-failure paths in tools around the simulator), six notes. None concerns an equation of the model.

Re-run in this session `[RUN]`: the derived constants, the noise amplitude, the SIC calibration, the astrocyte states and the topology statistics quoted in files 01-06 (`scripts/check_model_numbers.py`; output in `scripts/check_model_numbers_output.json`).

## 2. Refractory runaway and the refractory hold (2026-10-29/30)

- **Defect.** The CAdEx voltage equation was integrated during the refractory period while Brian2 skipped the threshold test, so a neuron pushed above the unstable point during $t_{\mathrm{ref}}$ diverged to infinity/NaN and never spiked again; the sweep kept such runs because only non-finite spike times were screened `[KB: claude/LindaColloDUP_Campaign_Operations.md section 3; SPEC: section 2]`.
- **Size.** Paired sandbox runs on the LindaColloDUP prior (4 runs of 5 s, seed 2026): 141, 159, 159 and 116 of 159 neurons lost without the hold, 0 with it; spike counts with the hold equal those of the patched copy exactly `[SPEC: Block 1]`. The integration test reproduced 118-159 of 159 neurons lost without the hold `[REPORT 2026-11-13]`.
- **Fix.** The hold (02, N5) in every CAdEx model file of the repository (2026-10-30), as the cited model defines it. A tool checks that every model copy carries it, and the launchers refuse a copy without it `[SPEC: Blocks 1, 5]`.
- **Consequence for data.** Every campaign run before the fix is kept apart from the reruns and is to be deleted; an audit tool classifies past runs by early-silenced neurons (`hpc/refractory_audit/`, `claude/Refractory_NaN_Audit.md` in project knowledge) `[SPEC: section 4]`. All four campaigns of this dossier ran with the hold.

## 3. Astrocyte NaN and the median glutamate drive (2026-10-29/31)

- **Defect.** An astrocyte's drive was the **sum** of the slow cleft glutamate over its linked synapses; during the onset burst it reached 0.1-1.3 M. The receptor equation (04, A2), integrated with explicit RK4, is stable only for $\lambda_A \Delta t < 2.785$, i.e. for $\varsigma Y^{\mathrm{ext}}$ below 186 mM at the nominal $O_N$; past it $\Gamma_A$ diverged (first astrocyte at 26.7 ms), and the NaN spread through the gap junctions to all 108 astrocytes by 30.6 ms. For the rest of the run no astrocyte event and no release occurred; the neurons stayed finite and ran without astrocyte feedback. At nominal parameters **every Full-mode run before the fix was affected** `[SPEC: section 8, diagnosed 2026-10-31 in the sandbox]`.
- **Fix.** The drive is the median over the linked synapses (author, 2026-10-31; first the mean, then the median the same day). With it the drive stays at or below about 30 mM and the registry box of $O_N$ stops at 1 /(uM s), inside the stability bound of about 2.2 `[SPEC: Block 10]`. An exact per-step update of $\Gamma_A$ was tested and not adopted.
- **Checks.** Known-value tests of both implementations of the median (odd, even, skewed, single, empty link sets; planted faults caught) and an end-to-end Full run without NaN `[SPEC: Block 10, 13 checks]`.
- **In the campaign** **[added 2026-12-22]**. None of the 352 error logs of GiuliaGate `cadex_hhgap_clamp_v1`, one per task (352 tasks), carries Brian2's NaN warning for an astrocyte variable `[CLUSTER: the author's counts of 15:34 and 15:41]`. The same search finds a NaN planted in one astrocyte of a small run of the same worker `[sandbox, 2026-12-22]`. The warning for the neurons was not counted.
- **Consequence for data.** Full-mode campaigns simulated with the summed drive (Giulia's earlier campaigns, MEAMA's first campaign) carry no astrocyte information and are excluded `[SPEC: section 4, 2026-10-31]`.

## 4. Per-run random seed (2026-11-03/04)

- **Defect.** In Brian2's standalone mode `device.seed()` called after the build has no effect, so the per-run seed never reached the compiled binary: every run started from the same build seed, and two runs with the same parameter vector were bit-identical `[SPEC: section 8, checked in the sandbox on Brian2 2.11.0]`.
- **Fix.** Two-level seeding (SPEC Block 11, scheme label `v2-2026-11-04`): network-level seeds derived per topology for the draws made before the run; a run seed passed as a run argument, applied by C++ inserted into the binary's `main()` before the run, written back by the binary and checked after every run (`seed_verified`). A run without its seed cannot produce results.
- **Consequence for data.** Campaign n01 ran with the defect (05 section 6); n02, GiuliaGate `cadex_hhgap_clamp_v1` and the full-model campaign ran after the fix.

## 5. Astrocyte start: the synchronous onset release (2026-11-04)

Evidence for starting every astrocyte at its driven state (04 section 5) `[SPEC: Block 13, sandbox: GiuliaGate geometry, 108 + 108 cells, connection probability 0.10, gate 1, seed 7, 20 s, SIC on]`:

| regime | start | astrocytes releasing in 0-5 s | releases in 2-20 s | neuron rate 0-2 s / 2-20 s (Hz) |
|---|---|---|---|---|
| registry nominal | driven | 0 of 108 | 0 | 4.38 / 2.66 |
| registry nominal | quiescent | 108 of 108 | 0 | 67.2 / 10.6 |
| $O_N$ = 1e-4 | driven | 0 | 0 | 4.38 / 2.66 |
| $O_N$ = 1e-4 | quiescent | 108 | 28 | 33.4 / 14.7 |
| $O_N$ = 1e-4, $C_\Theta$ = 0.3 uM | driven | 0 | 0 | 4.38 / 2.66 |
| $O_N$ = 1e-4, $C_\Theta$ = 0.3 uM | quiescent | 108 | 108 | 64.4 / 21.2 |
| $I_{\mathrm{bias}}$ = 0.3 uM, $C_\Theta$ = 0.3 uM (driven state is a cycle) | driven | 55 | 166 (98 astrocytes) | 22.6 / 26.3 |
| same | quiescent | 100 | 107 | 54.3 / 21.9 |

Readings recorded with it `[SPEC: Block 13 and section 8]`:
- With the quiescent start every astrocyte released once, synchronously, at the beginning of every run, and that one release raised the neurons' rate in [2 s, 20 s] four- to eightfold (the presynaptic switch decays with 120 s at the nominal point). With the driven start there is no onset release in any regime.
- **Where the driven state is a fixed point below $C_\Theta$, the astrocytes do not release at all in 20 s and then do not act on the neurons**: the three driven runs above give identical spikes. At the registry nominal point this is the case (04 section 5).
- **Two self-consistent behaviours.** At $O_N$ = 1e-4 with $C_\Theta$ = 0.3 uM the same network is quiet from the driven start and keeps releasing from the quiescent start (a release drives bursts, bursts raise the drive, calcium crosses the threshold again). Where both exist the start decides which one a 20-s run shows; this was not mapped over the parameter box and is an open question for the author.
- Status of the construction: proposed by Claude, **not yet reviewed by the author**; 32 checks pass `[SPEC: Block 13]`.
- **[added 2026-12-22] Releases over GiuliaGate's prior** `[SPEC: section 8, 2026-12-22; LOG: D-026; sandbox]`. In 24 draws of the prior on 6 networks (108 + 108 cells, 30 s each, driven start, SIC on) the astrocytes released in 3 runs, 11 releases in all, every one between 1.3 and 1.9 s after the start; none in [2 s, 30 s] in any run. In 12 of the 13 runs with events in fewer than 10 % of the astrocytes, most astrocytes sat on the calcium plateau between $C_{\mathrm{osc}}$ and $C_\Theta$. Not measured for the campaign's 180 s runs, whose files do not hold the releases.
- **[added 2026-12-22, 16:25] Releases with either calcium set** `[SPEC: section 8, last item; sandbox]`. A connected astrocyte at random points of GiuliaGate's box of $O_N$, $I_{\mathrm{bias}}$ and $F$, driven by the glutamate recorded in 12 networks of the prior, releases between 2 and 30 s at 3.1 % of the points with the set the campaigns run ('AM', $K_P$ = 0.1 uM; 95 % interval over the networks 0 to 9 %) and at 60.1 % with the values of De Pitta & Brunel 2016 ('FM', $K_P$ = 0.05 uM; 56 to 65 %). Six full networks with 'FM' release after 2 s in all six, with 'AM' in none. Less glutamate (a lower $O_N$) raises the share of astrocytes that pulse, with 'FM' down to $O_N$ of about 1e-3 /(uM s); it lowers the share that releases with 'AM' and raises it with 'FM' down to the same value.
- **[added 2026-12-22, 17:00] Without the exogenous IP3 flux** (equation A4 set to zero in copies of the code; the repository's code is unchanged) `[SPEC: section 8, last item; sandbox]`. The same connected astrocyte, counted from 30 to 198 s, releases at 6.6 % of the points with 'AM' (3.3 % with the flux) and at 47.8 % with 'FM' (59.8 % with the flux). Without the flux and with 'FM', the share is 10.7 % for $O_N$ between 0.1 and 1 /(uM s) and 87.4 % between 0.001 and 0.01. An astrocyte with no glutamate and no neighbours pulses at 27.0 % of the points ('AM') and releases at 32.5 % ('FM') because of the flux alone, and never without it. In the six full networks, of 648 astrocytes, 68 release without the flux and 0 with it ('AM'), 237 and 337 ('FM'). In the networks the astrocytes without a linked synapse stay about as active without the flux (22 of 61 pulse against 18, 'AM'), driven by their gap-junction neighbours.
- **[added 2026-12-22, 17:01] The new default model** (FM, no exogenous flux, $O_N$ on [0.001, 0.1]; D-039) `[SPEC: Block 29; sandbox]`. The same connected astrocyte, counted from 30 to 198 s, releases at 71.2 % of the points of the new prior (95 % interval over the 12 networks 59 to 84 %), against 3.3 % for the former model and prior. The nominal network (108 + 108 cells, connection probability 0.225, gate 0.6, 30 s): 107 of 108 astrocytes release after 2 s at the new nominal $O_N$ = 0.003, 29 at 0.01, none with the former model at its nominal 0.3. What stands above in this section is for the former model wherever it does not name 'FM' or the missing flux; the code still gives that model exactly when it is asked for (6 stored runs reproduced spike for spike). Not tested: 180-s runs, the prior range calibration of the new prior, and what the releases do to the neurons across it.

## 6. The slow inward current

- **Calibration**: reproduced here and by the integration test (04 section 4).
- **Effect in the network** `[SPEC: section 8, `sic_demo.py`, sandbox: GiuliaGate geometry, connection probability 0.10, gate 1, 40 s, each regime with the SIC and as its SIC-off twin; run with the quiescent start, before Block 13]`: at the registry nominal point the only releases were the onset ones, and in the 2 s after them the partner neurons fired at about 90 Hz against about 8 Hz in the twin; from 3 s on the two twins had the same rate (7.81 against 7.77 Hz). With $C_\Theta$ = 0.3 uM and $O_N$ = 1e-4 the astrocytes released together about every 10 s and each wave gave a network burst (mean rate 25.6 against 7.7 Hz). With a large release ($G_0$ = 585 uM) in a quiet corner: 14.1 against 1.3 Hz.
- **Size against slices**: because a neuron sums about three partners and releases were synchronous, the clamp-equivalent peak SIC per neuron had medians of 86-118 pA and maxima of 198-237 pA at the nominal $G_0$, against 43.3 pA for one calibrated event; single SICs in slices span 18-477 pA (a mini-review in project knowledge, as cited in the SPEC) `[SPEC: section 8; not re-read here]`. The author kept the conductance per pair, made it a free axis and removed the onset release (2026-11-04).
- **Not available**: a network study of the SIC with the driven start over the prior box (the GiuliaGate range check was to be rerun with the SIC; its result is not in the documents read here).

## 7. The presynaptic route alone (2026-11-03)

`[SPEC: section 8; sandbox study on the GiuliaGate setting, 108 + 108 cells, 20 s; scripts outside the repository; quiescent start]` Exact ablation by a twin run with $O_G = 0$ (so $\Gamma_S = 0$), same topology, parameters and seed.

- One release saturates the presynaptic receptors ($E = O_G \rho_e G_T U_A/\Omega_e > 3$ in 79 % of the prior) and the effect lasts ($1/\Omega_G > 20$ s in 85 % of the prior): linked synapses switch from $U_0^{\mathrm{sr}}$ to $\alpha$.
- Over 24 prior vectors on 8 networks the mean rate changed by -2 % to +14 %, with the sign of $\alpha - U_0^{\mathrm{sr}}$ in 13 of 13 cases beyond the seed-to-seed floor.
- At the registry nominal point ($U_0^{\mathrm{sr}}$ 0.15, $\alpha$ 1): rate +13 % / +25 % (two seeds), CV of inter-spike intervals from 1.25 / 1.62 to 0.58 / 0.59, synchrony from 0.55 / 0.68 to 0.37 / 0.39: the pauses with rebound bursts of the twin disappear. In a strong network (96 Hz): +0.2 %.
- Single synapse at the nominal kinetics: raising $U_0$ from 0.15 to 0.97 multiplies the release per spike by 3.4 / 1.5 / 1.2 / 1.07 / 0.99 at 1 / 5 / 10 / 20 / 40 Hz and turns paired-pulse facilitation into depression, the behaviour described by De Pitta et al. 2011.
- Reading recorded there: the route is a switch that changes the network only where activity has low-rate epochs. These numbers were obtained with the onset release of the quiescent start, which is what triggered the releases; with the driven start the nominal point has no release (section 5).

## 8. Prior range calibrations (the "range check")

Standard procedure (author, 2026-10-30): the corners of the prior box (a two-level design keeping all main effects and two-axis interactions) and as many interior cells of a 7-bin grid, 20-s runs, analysis window [2 s, 20 s] `[SPEC: Block 6]`.

**LindaColloDUP neurons-only, n01's box** (cluster, 2026-10-31, with connection probability up to 0.5 and $U_0^{\mathrm{sr}}$ in [0.1, 1] at the time) `[docs/project/LindaColloDUP15_SBI_brief.md section 6; KB]`:

- Main effects on $y = \log_{10}(\text{rate} + 0.01\ \mathrm{Hz})$, upper minus lower bound: $\sigma$ +1.73, $\bar g_A$ -1.24, $\delta g_A$ -0.90, $\Omega_d$ +0.51, $\tau_A$ -0.48, $g_{\mathrm{NMDA}}$ +0.46, connection probability +0.45, $g_{\mathrm{AMPA}}$ +0.32. Largest interactions: $\sigma \times \bar g_A$ +1.10, $\tau_A \times \delta g_A$ -0.75.
- Weak axes (below 0.05 on $y$ and 0.02 on the bursting share): $x_0$, $U_0^{\mathrm{sr}}$, $U_0^{\mathrm{ar}}$, $\Omega_f^{\mathrm{ar}}$, $\Omega_f^{\mathrm{sr}}$, $U_{\max}$.
- Interior: silent 1.0 %, bursting 44.8 %, above 20 Hz 49.2 %. Corners: silent 23.0 %, highest rate 328 Hz (98 % of $1/t_{\mathrm{ref}}$).

**GiuliaGate** (cluster, 2026-11-02, 33,360 runs, **before the SIC and with the quiescent start**) `[SPEC: section 8]`:

- None of the astrocyte and gliotransmission axes ($I_{\mathrm{bias}}$, $F$, $U_A$, $G_T$, $O_N$, $O_G$, $\Omega_G$, $\alpha$) moved the neurons as a main effect (effects on $\log_{10}$ rate at most 0.002; interior Spearman $|\rho|$ at most 0.015), nor did the contact gate. The author reads this as a single-axis result, not as evidence against an astrocyte effect `[SPEC: section 4, 2026-11-03]`; the presynaptic-route study (section 7) shows effects set jointly by several axes.
- 47.4 % of the interior runs were "astro-silent" by event count, and more drive gave fewer events; a sandbox probe showed that this is mostly a **calcium plateau** (calcium above $C_{\mathrm{osc}}$ throughout, below $C_\Theta$), which an event count reads as silence.

## 9. Synapse receptor stage (2026-05)

`[KB: New_Synapse_Model_Report.md sections 6-7; scripts not in the repository, not re-run]` Single synapse driven at 1-100 Hz: the chosen saturating scheme gives peak NMDA open fractions of 0.11 (1 Hz) to 0.60 (100 Hz) and stays below 1, where the earlier linear scheme reached 1.00 to 7.24 and a plain relaxation cascade 0.001 to 0.011; with the rescaled half-activation constants the model's dose-response overlays the curves of Pankratov & Krishtal 2003 at three transporter densities. Those tests used $U_0$ = 0.083; the registry nominal is 0.15 (03 section 6).

## 10. Behaviour of the running model at campaign scale

- **n01, activity classes** (475,439 kept runs, whole 180 s) `[handoff of 2026-12-16, section 2; LOG: D-004, D-005; CLUSTER inspection of 2026-11-20]`: silent 1.26 %, active (at most 20 Hz) 52.07 %, high (20-300 Hz) 46.40 %, saturated (at least 300 Hz) 0.27 %; median mean-rate 17.8 Hz, interquartile range 5.5-46.9 Hz, 95th percentile 190 Hz, maximum 321.2 Hz. n02's shares were not measured.
- **GiuliaGate, the astrocytes** **[added 2026-12-22]** (798,768 runs of 180 s, 108 astrocytes each; event = an upward crossing of $C_{osc}$ = 0.2 uM at $t \geq 2$ s) `[CLUSTER: astro_inspect report, job 2132714; SPEC: Block 25, section 8]`. Fewer than 10 % of the astrocytes have an event in 51.31 % of the runs (no astrocyte at all in 27.75 %). 1 to 19 of the 108 have one in at least 35.7 % of the runs, 20 or more in at most 36.5 %. In the runs above the 10 % limit an astrocyte has 1.19 events per minute (median over the runs; 5 to 95 %: 0.125 to 9.58). The small groups are, in the sandbox, almost only astrocytes that no synapse contacts (34 of 36 in 5 runs), and the median network holds 11 of these, about the 10 % limit itself: a run above the limit does not show that neurons drive its astrocytes. Not measured in the campaign: the split by contact, the calcium, the releases.
- **Failure records.** In n01, 1,381 runs left a failure record instead of a result, all in 12 of the 189 tasks on the large nodes; the cause was not established; topologies holding them are excluded as partial `[LOG: D-005]`.
- **Synaptic-dynamics sweep** (5,880 runs: 56 parameter vectors inferred from recorded wells x 7 synaptic axes x 5 levels x 3 seeds, neurons-only) `[LOG: D-015, D-019]`: $\Omega_d$ changed the rate in 93 % of vectors (median fold of the mean rate 9.9 over [0.1, 4.5] /s); $U_0^{\mathrm{sr}}$ second (77-82 % for rate); the asynchronous-release axes and $\Omega_f^{\mathrm{sr}}$ moderate; active fraction and the CV of inter-burst intervals barely moved. Limits stated there: one topology per vector; effect = corrected $q < 0.05$ and fold at least 1.2.
- **Slow-recovery pilot** (one vector, $\Omega_d$ 0.02-0.05 /s, 15 runs of 180 s): steady asynchronous firing, no alternation of dense and sparse epochs `[LOG: D-019]`.
- **Transient.** A synchronous event in the first second of several replayed runs; downstream tools discard 2 s (range check) or nothing (sidecar statistics, replay figures by default) `[handoff of 2026-12-16, section 11]`.

## 11. Open items at the date of writing

| item | where | status |
|---|---|---|
| core equations never specified or tested against a specification | section 1 | open (S9 of the integration report) |
| driven astrocyte start: construction not reviewed by the author; two self-consistent behaviours not mapped | section 5 | open |
| network effect of the SIC and of the presynaptic route with the driven start | sections 6, 7 | not measured **[added 2026-12-22: releases in 3 of 24 sandbox draws of GiuliaGate's prior, all in the first 2 s (section 5); their effect on the neurons was not measured]** |
| bouton-distance table does not follow the profile its documentation names | 01 section 4 | open, to settle before the paper describes the rule |
| `spill_over` = 0.75 multiplies the astrocyte's glutamate where De Pitta & Brunel 2016 use $(1 - \zeta)$ = 0.25 | 04 section 6 | open: the author's to settle; absorbed by the free axis $O_N$ |
| $K_\delta$ in place of $\kappa_\delta$; one $F$ for the gap-junction and the exogenous flux (both inherited from `astrocyte_models.py`); $K_P$ and $O_\delta$ differ from the published table of De Pitta & Brunel 2016 | 04 sections 2, 6, 8 | as coded; to be stated in the Methods **[added 2026-12-22: $K_P$ and $O_\delta$ decide whether the astrocytes release (section 5, the item of 16:25); whether to keep the exogenous flux: section 5, last item; both open, the author's to settle]** **[closed 2026-12-22 (17:01): the default has the published $K_P$ and $O_\delta$ and no exogenous flux (D-039); $K_\delta$ in place of $\kappa_\delta$ stays as coded]** |
| the 150 um gap-junction cap has no source in the paper its code comment names | 01 section 6 | to describe as this model's choice |
| asynchronous release opens no receptors at release time | 03 section 1 | as coded; to confirm as intended **[corrected 2026-12-22]** not intended: correction requested by the author (D-029); the rule and five other points pending; the four campaigns ran the code as it is **[corrected 2026-12-22 (12:47)]** rule A decided (D-030), the box of x0 open; not implemented |
| detection settings of the virtual MEA not aligned with the recordings | 06 sections 3, 8 | open since D-001 |
| n02's box and the full-model campaign's box were not range-checked | 05 section 7 | by decision (D-011, D-019) |
| run counts of GiuliaGate `cadex_hhgap_clamp_v1` and of the full-model campaign | 05 section 6 | GiuliaGate: 799,067 on 2026-12-22 **[corrected 2026-12-22]**; the full-model campaign: not measured |
| Brian2 version of each campaign on the cluster | `00_README_index.md` | printed in the task logs, not read here |
| F1: the standalone single run can exit before simulating (random figure crash) | section 1 | open; campaigns unaffected |
| $g_L$ taken from a GABAergic iPSC line (Halliwell et al. 2021), $E_L$ and $V_T$ from another paper, $C_m$ from a chosen $\tau_m$ | 02 section 3 | as coded; to be stated in the Methods |
| code comments: "Halliwell 2021" without a full reference; "Mossink et al. 2019" for a paper whose first author is Frega; "Tsodyks (2005)" | 08 section 3 | to correct in the code comments |
