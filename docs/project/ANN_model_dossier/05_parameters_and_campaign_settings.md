# ANN model dossier 05 -- parameters: the 38-axis registry, the fixed constants, and what each campaign varied

| Date | Change |
|---|---|
| 2026-12-18 | v1. Registry table generated from the code at `main` 23bce19 (`scripts/check_model_numbers.py`, section H; copy in `scripts/registry_table_from_code.md`). Campaign table generated from `GiuliaGate/prior_config.tsv`, `LindaColloDUP_Full/prior_config.tsv` and, for the two neurons-only campaigns, from `HANDOFF_2026-12-12_ANN_reply_to_SBI_n02_facts.md` section 2 (copy in `scripts/campaign_axes_table.md`). Counts and states from the decision log and `HANDOFF_2026-12-16_...md`. |
| 2026-12-22 (17:01) | The astrocytes' new defaults (D-039, SPEC Block 29): registry rows 23 (`I_bias`, in no sweep group) and 36 (`O_N`, nominal and box) and the group sizes in section 2; one row in section 3; in section 5 a row naming the astrocyte model of each campaign; in section 6 the state of the campaigns (all stopped, the author's message of 17:08). `scripts/registry_table_from_code.md` and `scripts/check_model_numbers_output.json` regenerated from the code of that day: these are the only registry rows that differ from 2026-12-18. |
| 2026-12-23 (08:53) | Section 5: a note under the table on campaign `lcdup15_rho1300_neur_n03`, prepared and not yet run (D-046, D-047; SPEC Block 30). No row of the tables changed: they describe the four campaigns that ran. |
| 2026-12-23 (10:19) | Section 5, the same note: the package is on `main` (merge d7d3cc7; D-048), and the cores it uses of the 955 available (912 in the launch, 43 in an optional second launch; D-050). Evidence: the merge; the dry run of step 8b. |
| 2026-12-23 (14:57) | Section 5, the same note: the pilot ran and campaign n03 is launched (D-047). Evidence: the davinci outputs pasted by the author at 14:48 and 14:57. |
| 2026-12-22 | Section 6, state of GiuliaGate: its run count, until now "not measured". Evidence: the report of `astro_inspect.py` on davinci (job 2132714), pasted by the author. |

Tags are defined in `00_README_index.md`. The equations that use each parameter are in files 02 (neuron), 03 (synapse), 04 (astrocyte, gliotransmission, SIC); this file is the lookup table.

## 1. Three kinds of parameter

| kind | where it lives | how it reaches a run |
|---|---|---|
| **registry axis** (38) | `PARAM_NAMES`, `PARAM_UNITS`, `NOMINAL_PARAMS` in `HPC_single_run.py`; `PARAM_BOUNDS`, `LOG_PARAMS` in `HPC_main_sweep.py` | every run receives all 38 values through Brian2 `run_args` (one compiled binary, parameters set at launch of the binary); a campaign draws its free axes from the prior box and holds the others at a fixed value |
| **network-level parameter** (2) | `conn_prob`, `stoa_gate_p` | drawn once per topology; they build the graph and are not in the 38-vector; stored with every run |
| **fixed constant** | `get_Neuronparam`, `get_Synparam`, `get_Astroparam`, `get_SICparam` in `ASD_fun_BD_cpp.py`; launch settings | compiled in, or set at launch for the whole campaign |

## 2. The registry (generated from the code)

`[RUN: section H]`. "box" = the registry's default prior box in natural units; a campaign may patch its own box (section 5). "scale": `log` = log-uniform prior (axis flagged when both bounds are positive and the box spans at least one decade), `lin` = uniform, `frozen` = point box, never sampled. "group": the sweep group the axis belongs to.

| idx | name | unit | nominal | box low | box high | scale | group | symbol and file |
|---|---|---|---|---|---|---|---|---|
| 0 | Sigma | mV | 4 | 3 | 15 | lin | neuron | $\sigma$, 02 |
| 1 | gbarA | nS | 0.9 | 0.01 | 10 | log | neuron | $\bar g_A$, 02 |
| 2 | EC50_ampa | mM | 8.6 | 2 | 150 | log | synapse | $\mathrm{EC50}_{\mathrm{AMPA}}$, 03 |
| 3 | EC50_nmda | mM | 3 | 0.5 | 50 | log | synapse | $\mathrm{EC50}_{\mathrm{NMDA}}$, 03 |
| 4 | tauA | ms | 200 | 10 | 2000 | log | neuron | $\tau_A$, 02 |
| 5 | U_0_ar | -- | 0.003 | 0.0001 | 0.05 | log | synapse | $U_0^{\mathrm{ar}}$, 03 |
| 6 | U_max | 1/ms | 0.5 | 0.1 | 1 | log | synapse | $U_{\max}$, 03 |
| 7 | U_0_sr | -- | 0.15 | 0.01 | 0.7 | log | synapse | $U_0^{\mathrm{sr}}$, 03 |
| 8 | Omega_f_sr | 1/s | 2 | 0.1 | 4.5 | log | synapse | $\Omega_f^{\mathrm{sr}}$, 03 |
| 9 | Omega_f_ar | 1/s | 1.42857 | 0.1 | 4.5 | log | synapse | $\Omega_f^{\mathrm{ar}}$, 03 |
| 10 | Omega_d | 1/s | 2 | 0.1 | 4.5 | log | synapse | $\Omega_d$, 03 |
| 11 | alpha_syn | -- | 1 | 0.1 | 1 | log | synapse | $\alpha$, 03 |
| 12 | DeltaT | mV | 2 | 2 | 2 | frozen | frozen | $\Delta_T$, 02 |
| 13 | VT | mV | -51 | -51 | -51 | frozen | frozen | $V_T$, 02 |
| 14 | g_ampa | nS | 0.3 | 0.01 | 5 | log | synapse | $g_{\mathrm{AMPA}}$, 03 |
| 15 | g_nmda | nS | 0.3 | 0.01 | 5 | log | synapse | $g_{\mathrm{NMDA}}$, 03 |
| 16 | delta_gA | nS | 0.135 | 0.005 | 10 | log | neuron | $\delta g_A$, 02 |
| 17 | x0 | -- | 0.2 | 0.05 | 0.5 | log | synapse | $x_0$, 03 |
| 18 | O_G | 1/(uM s) | 1.5 | 0.1 | 10 | log | synapse | $O_G$, 03 |
| 19 | Omega_G | 1/s | 0.00833 | 0.001 | 0.1 | log | synapse | $\Omega_G$, 03 |
| 20 | O_beta | uM/s | 1 | 0.1 | 5 | log | astro | $O_\beta$, 04 |
| 21 | O_3K | uM/s | 4.5 | 1 | 15 | log | astro | $O_{3K}$, 04 |
| 22 | Omega_5P | 1/s | 0.1 | 0.01 | 1 | log | astro | $\Omega_{5P}$, 04 |
| 23 | I_bias | uM | 0.8 | 0.3 | 1 | lin | none **[2026-12-22; astro before]**: read only with the exogenous IP3 flux switched on | $I_{\mathrm{bias}}$, 04 |
| 24 | F | uM/s | 2 | 0.1 | 10 | log | astro | $F$, 04 |
| 25 | I_Theta | uM | 0.3 | 0.1 | 1 | log | astro | $I_\Theta$, 04 |
| 26 | omega_I | uM | 0.05 | 0.01 | 0.5 | log | astro | $\omega_I$, 04 |
| 27 | C_Theta | uM | 0.5 | 0.1 | 2 | log | astro | $C_\Theta$, 04 |
| 28 | U_A | -- | 0.6 | 0.1 | 0.9 | lin | astro | $U_A$, 04 |
| 29 | G_T | mM | 200 | 50 | 1000 | log | astro | $G_T$, 04 |
| 30 | gL | nS | 1.15 | 1.15 | 1.15 | frozen | frozen | $g_L$, 02 |
| 31 | VA | mV | -48 | -73 | -38 | lin | neuron | $V_A$, 02 |
| 32 | DeltaA | mV | 5 | 0.1 | 15 | log | neuron | $\Delta_A$, 02 |
| 33 | VR | mV | -58.2 | -68.2 | -48.2 | lin | neuron | $V_R$, 02 |
| 34 | I_inj | pA | 4 | 4.5 | 7.5 | lin | neuron | $I_{\mathrm{inj}}$, 02 |
| 35 | Cm | pF | 17.25 | 9.2 | 34.5 | lin | neuron | $C_m$, 02 |
| 36 | O_N | 1/(uM s) | 0.003 **[2026-12-22; 0.3 before]** | 0.001 **[0.0001 before]** | 0.1 **[1 before]** | log | astro | $O_N$, 04 |
| 37 | g_sic | nS | 40.6 | 4 | 400 | log | astro | $g_{\mathrm{SIC}}$, 04 |

Facts read off the code `[RUN: section H]`: 38 axes; 28 of them log; sweep groups `neuron` 9 axes, `synapse` 14, `astro` 12, `neuron_synapse` 23, `tripartite` 33 (= all free axes minus `I_Theta` and `omega_I`), `all` 35 **[corrected 2026-12-22: `astro` 11, `tripartite` 32, `all` 34, without `I_bias`; D-039]**. One nominal lies outside its own box: `I_inj` (4.0 pA against [4.5, 7.5]); all four campaigns fix it at 4.0 pA, so stored rows must not be tested against the registry's full box. The order of the axes is historical (the vector grew from 14 to 38 axes; indices 0-37 are stable).

**Inference coordinate.** For each axis $k$ with value $v_k$ in the unit $u_k$ of the table: $\theta_k = \ln(v_k/u_k)$ if the axis is log, $\theta_k = v_k/u_k$ otherwise (natural log; `LOG_BASE='natural'`). The prior is uniform in $\theta$ on the box image `PARAM_BOUNDS_THETA`; each run stores both `theta` and `params` (natural units) `[CODE: HPC_main_sweep.py lines 458-653]`. The simulator always receives natural units.

## 3. History of the registry that the paper may need

| date | change | basis |
|---|---|---|
| before 2026-06 | Hodgkin-Huxley neurons (Pospischil-type), 14 then 30+ axes including sodium and potassium conductances; superseded, kept only as legacy files | `[CODE: hpc/ASD_fun_BD_cpp.py, top-level ASN_fun*.py; KB: past documentation]` |
| 2026-06 | CAdEx neurons; `DeltaT`, `VT`, `gL` frozen; `I_inj` and `Cm` added | `[CODE, comments]` |
| 2026-10-31 | 37 axes: `O_N` added (axis 36), box [1e-4, 1]; contact gate; this pipeline becomes the repository default | `[SPEC: Block 8]` |
| 2026-11-03 | `U_0_sr` box [0.1, 1] -> [0.01, 0.7] | `[SPEC: section 4]` |
| 2026-11-04 | 38 axes: `g_sic` added (axis 37) | `[SPEC: Block 12]` |
| 2026-12-22 | the astrocytes' default model: calcium set FM in place of AM, no exogenous IP3 flux; `O_N` box [1e-4, 1] -> [0.001, 0.1], nominal 0.3 -> 0.003; `I_bias` in no sweep group. No campaign has run with it yet | `[LOG: D-039; SPEC: Block 29]` |

## 4. Fixed constants (not registry axes)

Neuron: $E_L$ -58.2 mV, $E_A$ -70 mV, $V_D$ -40 mV, $t_{\mathrm{ref}}$ 3 ms, $g_L^{\mathrm{ref}}$ 1.15 nS, $E_{\mathrm{AMPA}} = E_{\mathrm{NMDA}}$ = 0 mV (02 section 2).
Synapse: $\rho$ 0.005, $Y_T$ 6000 mM, $\Omega_c$ 500 /s, $\Omega_A^{\mathrm{clear}}$ 33.3 /s, $n_{\mathrm{AMPA}}$ 1.4, $n_{\mathrm{NMDA}}$ 1.9, $\tau^{\mathrm{AMPA}}_{\mathrm{decay}}$ 5 ms, $\tau^{\mathrm{NMDA}}_{\mathrm{rise}}$ 2 ms, $\tau^{\mathrm{NMDA}}_{\mathrm{decay}}$ 100 ms, magnesium-block constants 0.062 /mV and 3.57 (03 section 5).
Astrocyte: every entry of 04 section 6 marked "fixed" ($\Omega_N$, $\zeta$, $K_{KC}$, $n_N$, $\varsigma$, $O_\delta$, $K_\delta$, $K_D$, $K_{3K}$, $C_T$, $\rho_A$, $\Omega_C$, $\Omega_L$, $O_P$, $K_P$, $d_1$, $d_2$, $d_3$, $d_5$, $O_2$, $C_{\mathrm{osc}}$, $\Omega_A$, $\rho_e$, $\Omega_e$).
SIC: $k_{\mathrm{on}}$ 3.596 /ms, $\tau_d$ 651.9 ms, $\tau_r$ 2 ms, $\mathrm{EC50}_{\mathrm{SIC}}$ 3 mM, $n_{\mathrm{SIC}}$ 1.9 (04 section 4).
Topology: bouton offset $\delta$ 15 um; link cutoff 70 um; gap-junction cap 150 um; no SIC cap; initial-state drive $Y_{\mathrm{ref}}$ 1.7 mM (01; 04 section 5).
Run: step 0.05 ms; duration 180 s in every campaign (section 5).

## 5. What each campaign varied

Four campaigns ran the model of this dossier (the root pipeline with the refractory hold). "free [a, b] log/lin" = drawn per run from that box on that scale; "fixed v" = held at v; "not read" = the axis exists in the vector at its nominal value but no object of a neurons-only network reads it.

| axis | unit | GiuliaGate `cadex_hhgap_clamp_v1` (Full) | `lcdup15_rho1300_neur_n01` (Neuronal) | `lcdup15_rho1300_neur_n02` (Neuronal) | `lcdup15_rho1700_full_f01` (Full) |
|---|---|---|---|---|---|
| **astrocyte model** (not an axis) **[added 2026-12-22]** | -- | calcium set AM, exogenous IP3 flux on | no astrocytes | no astrocytes | calcium set AM, exogenous IP3 flux on |
| Sigma | mV | free [2, 10] lin | free [3, 15] lin | free [1, 15] lin | free [1, 15] lin |
| gbarA | nS | fixed 0.9 | free [0.01, 10] log | free [0.01, 10] log | free [0.01, 10] log |
| delta_gA | nS | fixed 0.135 | free [0.005, 10] log | free [0.005, 30] log | free [0.005, 30] log |
| tauA | ms | fixed 200 | free [10, 2000] log | free [3, 20000] log | free [3, 20000] log |
| VA | mV | fixed -48 | fixed -48 | fixed -48 | fixed -48 |
| DeltaA | mV | fixed 5 | fixed 5 | fixed 5 | fixed 5 |
| VR | mV | fixed -58.2 | fixed -58.2 | fixed -58.2 | fixed -58.2 |
| I_inj | pA | fixed 4 | fixed 4 | fixed 4 | fixed 4 |
| Cm | pF | fixed 17.25 | fixed 17.25 | fixed 17.25 | fixed 17.25 |
| DeltaT | mV | fixed 2 | fixed 2 | fixed 2 | fixed 2 |
| VT | mV | fixed -51 | fixed -51 | fixed -51 | fixed -51 |
| gL | nS | fixed 1.15 | fixed 1.15 | fixed 1.15 | fixed 1.15 |
| EC50_ampa | mM | fixed 8.6 | fixed 8.6 | fixed 8.6 | fixed 8.6 |
| EC50_nmda | mM | fixed 3 | fixed 3 | fixed 3 | fixed 3 |
| U_0_ar | -- | fixed 0.003 | free [0.0001, 0.05] log | free [0.0001, 0.05] log | free [0.0001, 0.05] log |
| U_max | 1/ms | fixed 0.5 | free [0.1, 1] log | free [0.1, 1] log | free [0.1, 1] log |
| U_0_sr | -- | free [0.01, 0.7] log | free [0.1, 1] log | free [0.01, 0.7] log | free [0.01, 1] log |
| Omega_f_sr | 1/s | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.1, 4.5] log |
| Omega_f_ar | 1/s | fixed 1.42857 | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.1, 4.5] log |
| Omega_d | 1/s | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.02, 4.5] log | free [0.02, 4.5] log |
| alpha_syn | -- | free [0.1, 1] log | not read | not read | free [0.1, 1] log |
| g_ampa | nS | free [0.05, 10] log | free [0.01, 10] log | free [0.01, 10] log | free [0.01, 20] log |
| g_nmda | nS | free [0.05, 10] log | free [0.01, 10] log | free [0.01, 30] log | free [0.01, 20] log |
| x0 | -- | free [0.05, 0.5] log | free [0.05, 0.5] log | free [0.05, 0.5] log | free [0.05, 0.5] log |
| O_G | 1/(uM s) | free [0.1, 10] log | not read | not read | free [0.1, 10] log |
| Omega_G | 1/s | free [0.001, 0.1] log | not read | not read | free [0.001, 0.1] log |
| O_beta | uM/s | fixed 1 | not read | not read | fixed 1 |
| O_3K | uM/s | fixed 4.5 | not read | not read | fixed 4.5 |
| Omega_5P | 1/s | fixed 0.1 | not read | not read | fixed 0.1 |
| I_bias | uM | free [0.3, 1] lin | not read | not read | free [0.3, 1] lin |
| F | uM/s | free [0.1, 10] log | not read | not read | free [0.1, 10] log |
| I_Theta | uM | fixed 0.3 | not read | not read | fixed 0.3 |
| omega_I | uM | fixed 0.05 | not read | not read | fixed 0.05 |
| C_Theta | uM | fixed 0.5 | not read | not read | fixed 0.5 |
| U_A | -- | free [0.1, 0.9] lin | not read | not read | free [0.1, 0.9] lin |
| G_T | mM | free [50, 1000] log | not read | not read | free [50, 1000] log |
| O_N | 1/(uM s) | free [0.0001, 1] log | not read | not read | free [0.0001, 1] log |
| g_sic | nS | free [4, 400] log | absent (37-axis vector) | not read | free [4, 400] log |
| conn_prob (per topology) | -- | free [0.05, 0.4] lin | free [0.01, 0.4] lin | free [0.01, 0.4] lin | free [0.01, 0.4] lin |
| stoa_gate_p (per topology) | -- | free [0.2, 1] lin | not read | not read | free [0.2, 1] lin |
| **free dimensions** | | **16 + 2 = 18** | **13 + 1 = 14** | **13 + 1 = 14** | **22 + 2 = 24** |

**[added 2026-12-22]** The two `prior_config.tsv` in the repository now hold the prior of the next campaigns, with `I_bias` fixed and `O_N` on [0.001, 0.1] (D-039); the columns above are the campaigns that ran.

Sources: GiuliaGate and the full-model campaign from their `prior_config.tsv` `[CODE]`; n01 and n02 from the boxes printed by the two patched code versions, as recorded in the handoff of 2026-12-12 section 2 `[handoff, RUN there]`; decisions `[LOG: D-009, D-016, D-017; SPEC: section 4]`. The authoritative record of a campaign is its own `job_args.json` (`_axis_declaration`) and `manifest.json` on the cluster, which were not read here.

**[added 2026-12-23 (08:53)] The next neurons-only campaign, `lcdup15_rho1300_neur_n03` (prepared, not run; D-047, SPEC Block 30)** is n02 with four differences: rule A for asynchronous release (required by the launcher; D-030); `EC50_ampa` fixed at 6.4 mM and `EC50_nmda` at 3.87 mM (D-046; 8.6 and 3 in the table above); `x0` free on [0.01, 0.5] log ([0.05, 0.5] above; D-031). Its freeze string is `Cm, I_inj, VA=-48, DeltaA, VR=-58.2, EC50_ampa=6.4, EC50_nmda=3.87, alpha_syn, O_G, Omega_G` `[CODE: launch_LCDUP.sh on the branch sci/lcdup-n03]`. It is not poolable with n01 or n02. A column is added to the two tables when it has run. **[added 2026-12-23 (10:19), D-048, D-050]** The package is on `main` since the merge d7d3cc7 `[CODE: launch_LCDUP.sh at main]`, after two rounds of an independent integration test and an independent change audit. Its launch uses 912 cores (one cfd, ten intel and five cpu nodes); with 955 cores available, the 43 left over can run as a second launch with the same settings and the tag `lcdup15_rho1300_neur_n03_c43` (step 8b of `APPLY_LCDUP.txt`; that davinci gives part of a node to that job is not verified). A pilot of 960 runs, `lcdup15_rho1300_neur_n03_pilot`, comes first. **[added 2026-12-23 (14:57)]** The pilot ran (960 runs, 0 failed; its activity classes are in file 07, section 10) and the campaign was launched on davinci at 13:54:59 UTC `[CLUSTER: launcher output pasted by the author]`; the 43-core launch was submitted two minutes later and was still queued. A column is added to the tables when the campaign has ended.

Points that are easy to get wrong:
- **Sigma is linear in every campaign**, including n02 and the full-model campaign, whose box [1, 15] mV spans more than a decade: the patch takes it out of the log set explicitly `[LOG: D-009, D-017]`.
- In the two neurons-only campaigns `alpha_syn`, `O_G`, `Omega_G` are in the freeze list at their nominal values and are inert; the freeze string is `Cm, I_inj, VA=-48, DeltaA, VR=-58.2, EC50_ampa, EC50_nmda, alpha_syn, O_G, Omega_G` `[CODE: launch_LCDUP.sh]`.
- GiuliaGate holds the adaptation and the asynchronous release at their nominal values (`gbarA`, `tauA`, `delta_gA`, `U_0_ar`, `U_max`, `Omega_f_ar`): those six are not inferred there; the full-model campaign frees them `[CODE; LOG: D-017]`.
- `U_0_sr` differs in all three LindaColloDUP campaigns: [0.1, 1] (n01), [0.01, 0.7] (n02), [0.01, 1] (full).

## 6. Run settings and state of the four campaigns

| | GiuliaGate `cadex_hhgap_clamp_v1` | `lcdup15_rho1300_neur_n01` | `lcdup15_rho1300_neur_n02` | `lcdup15_rho1700_full_f01` |
|---|---|---|---|---|
| mode | Full | Neuronal | Neuronal | Full |
| patch, cells | 300 um; 108 + 108 | 350 um; 159 | 350 um; 159 | 350 um; 104 + 104 |
| simulated time, step | 180 s, 0.05 ms | 180 s, 0.05 ms | 180 s, 0.05 ms | 180 s, 0.05 ms |
| wiring | flat rule | flat rule | flat rule | flat rule |
| vector length | 38 | 37 | 38 | 38 |
| model features | refractory hold, median drive, two-level seeds, SIC, driven astrocyte start | refractory hold; **per-run seed not applied** (below) | refractory hold, two-level seeds | as GiuliaGate |
| runs per topology | 48 | 192 or 48 | 48 | 192 or 48 |
| launched | 2026-11-05 `[handoff 2026-12-16; KB]` | before 2026-11-19 | 2026-12-05 `[LOG: D-019]` | 2026-12-05 `[LOG: D-019]` |
| state | **[corrected 2026-12-22]** 799,067 runs saved by 2026-12-22, 15:34 (352 tasks; 16,641 complete networks and 15 partial ones) `[CLUSTER: astro_inspect report; SPEC: Block 25]`; whether tasks were still running then is not known here **[added 2026-12-22, 17:08: stopped by the author, D-039]** | stopped by the author; 475,439 kept runs `[LOG: D-005; CLUSTER]` | stopped 2026-12-14 at about 306,530 runs, 6,392 topologies `[LOG: D-020; CLUSTER]` | running as far as is known here; run count **not measured** **[corrected 2026-12-22, 17:08: stopped by the author, D-039]** |
| target at launch | 1,000,000 | 1,000,000 | 1,000,000 (dropped, D-020) | 600,000 |

- **n01's seed defect** `[SPEC: section 8, Block 11; docs/project/LindaColloDUP15_SBI_brief.md section 5]`: n01 was launched with code in which the per-run seed never reached the compiled binary, so every run started its in-simulation random stream (membrane noise, asynchronous release) from the same build seed, and $V_i(0)$ and the bias pattern were the same in every network. The recorded `seed_run` is not the seed that ran. Fixed by the two-level seeding of 2026-11-04; n02 records `seed_verified` per run.
- **n01 and n02 are draws from two different priors and are not poolable as they are**: 12.5 % of n02's prior mass lies inside n01's box on all thirteen axes and 84.5 % of n01's inside n02's `[handoff of 2026-12-12, RUN there]`.
- Measured cost of the neurons-only model: at most 0.239 core-hours per 180-s run (an upper bound from n02's elapsed time, cores and run count) `[handoff of 2026-12-16, section 5]`.
- Other campaigns exist on the cluster and are **outside this dossier**: Giulia's earlier campaigns `campaign_cadex_hhgap_v1`-`v5`, the `rho1300` family and MEAMA ran model versions before the refractory hold and/or the median drive; the author decided they are not pooled with the runs above and are to be deleted `[SPEC: section 4, 2026-10-30 and 2026-10-31]`.

## 7. Each campaign's prior against the calibration that was run

| campaign | range check run on its box? | basis |
|---|---|---|
| n01 | yes: the standard corners-and-interior calibration, 20-s runs (results: 07 section 8) | `[SPEC: Block 6, section 4]` |
| n02 | **no**: the author decided against a calibration of the widened box; four corner runs in the sandbox gave no NaN, the two $\sigma$ = 1 mV corners silent and the two high-drive corners near 300 Hz | `[LOG: D-011]` |
| GiuliaGate | yes, before the SIC (33,360 runs); a rerun with the SIC was decided on 2026-11-04, its result is not in the documents read here | `[SPEC: section 8 and section 4]` |
| full-model f01 | **no**: launched without its planned 192-run pilot | `[LOG: D-019]` |
