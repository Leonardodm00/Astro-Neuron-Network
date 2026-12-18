# ANN model dossier 02 -- the neuron model (CAdEx with noise, quenched bias and refractory hold)

| Date | Change |
|---|---|
| 2026-12-18 | v1. Written from the repository at `main` 23bce19 (`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, `HPC_single_run.py`, `HPC_main_sweep.py`), `specs/SPEC.md` section 2 and Block 1, the decision log, Gorski et al. 2021 (project knowledge, passage read), Gunhanlar et al. 2018, Halliwell et al. 2021 and Doorn et al. 2025 (PubMed Central, full text). Checks: `scripts/check_model_numbers.py`. |

Tags are defined in `00_README_index.md`. Symbols: neuron index $i \in \{0, \dots, N_n - 1\}$; time $t \ge 0$ in a run of length $T$; integration step $\Delta t = 0.05$ ms; step index $n$ with $t_n = n \Delta t$.

## 1. Equations as implemented

`Neuronal_Network` in `ASD_fun_BD_cpp.py` (lines 968-1012, 1242-1261, 1302-1305) `[CODE]`. Every neuron is the conductance-based adaptive exponential integrate-and-fire neuron (CAdEx) of Gorski, Depannemaecker and Destexhe 2021, with three additions made in this project: a diffusion noise term, a frozen per-neuron bias current, and synaptic currents from the model's own synapses and, in Full mode, from astrocytes.

**Membrane potential.** For each neuron $i$ and all $t$ outside the refractory windows of neuron $i$ (defined below):

$$C_m \frac{dV_i(t)}{dt} = g_L \big(E_L - V_i(t)\big) + g_L \Delta_T \exp\!\Big(\frac{V_i(t) - V_T}{\Delta_T}\Big) + g_{A,i}(t)\big(E_A - V_i(t)\big) + I_{\mathrm{inj}}\, b_i - I_{\mathrm{syn},i}(t) + C_m\, \eta_i(t) \tag{N1}$$

Reading: the left side is the capacitive current of neuron $i$ (pA). On the right, in order: the leak towards $E_L$; the exponential spike-initiation current, negligible below $V_T$ and self-amplifying above it; the adaptation current through the conductance $g_{A,i}(t)$ towards $E_A$ (hyperpolarising, since $E_A < E_L$); a constant bias, the scale $I_{\mathrm{inj}}$ times a per-neuron number $b_i$ that is drawn once per network and never changes during a run; the synaptic current, defined inward-negative so that it enters with a minus sign; and the noise (N3). The equation hides nothing but the unit conversions of Brian2.

**Adaptation conductance.** For each neuron $i$ and all $t \ge 0$, refractory windows included:

$$\tau_A \frac{dg_{A,i}(t)}{dt} = \frac{\bar g_A}{1 + \exp\big((V_A - V_i(t))/\Delta_A\big)} - g_{A,i}(t) \tag{N2}$$

Reading: $g_{A,i}$ relaxes with time constant $\tau_A$ towards a sigmoid of the membrane potential (half-activation $V_A$, slope $\Delta_A > 0$, maximum $\bar g_A$): the subthreshold part of adaptation. Its spike-triggered part is the jump $\delta g_A$ at each spike (N4). One conductance carries both roles.

**Noise.** For each neuron $i$ and each step $n$, for $t \in [t_n, t_{n+1})$:

$$\eta_i(t) = \sigma \sqrt{\frac{2\, g_L^{\mathrm{ref}}}{C_m}}\; \frac{\xi_{i,n}}{\sqrt{\Delta t}}, \qquad \xi_{i,n} \sim \mathcal N(0, 1) \ \text{independent over } i \text{ and } n \tag{N3}$$

Reading: a Gaussian white noise on $dV_i/dt$ (units V/s), drawn once per step and held over the step (`randn()/sqrt(dt)`, flag `constant over dt`). $\sigma$ (code `sigma`, registry axis `Sigma`, mV) sets its size; $g_L^{\mathrm{ref}} = 1.15$ nS is a fixed constant, deliberately not the per-neuron $g_L$, so that the noise does not change if $g_L$ is ever swept `[CODE, comment]`. For the passive membrane (no exponential term, no adaptation, no input) the stationary standard deviation of $V_i$ is $\sigma \sqrt{g_L^{\mathrm{ref}}/g_L}$, that is $\sigma$ itself at $g_L = g_L^{\mathrm{ref}}$ `[OWN, derivation: Ornstein-Uhlenbeck variance $D\tau_m/2$ with $D = 2\sigma^2 g_L^{\mathrm{ref}}/C_m$, $\tau_m = C_m/g_L$]`; a simulation of the code's own discretisation gives 4.002 mV for $\sigma$ = 4 mV (200 trajectories, 20 s, first 1 s dropped, seed 20261218) `[RUN: section B]`.

**Spike, reset, refractory hold.** A spike of neuron $i$ is emitted at step $n$ when $V_i(t_n) > V_D$ and neuron $i$ is not refractory. At that time:

$$V_i \leftarrow V_R, \qquad g_{A,i} \leftarrow g_{A,i} + \delta g_A \tag{N4}$$

and for every spike time $t_{s,i}$ of neuron $i$:

$$V_i(t) = V_R \quad \text{for all } t \in (t_{s,i},\ t_{s,i} + t_{\mathrm{ref}}] \tag{N5}$$

Reading: $V_D$ is a detection limit, not a biophysical threshold (the exponential term has already taken $V_i$ past $V_T$). During $t_{\mathrm{ref}}$ the potential is held at $V_R$ (Brian2 flag `(unless refractory)` on the dV/dt line); $g_{A,i}$, the synaptic variables and the noise generator keep evolving `[CODE; SPEC section 2]`. Brian2: `NeuronGroup(threshold='V > VD', reset='V = VR; gA += delta_gA', refractory=t_ref, method='exponential_euler', dtype=float64)`.

**Synaptic current of neuron $i$.** For all $t$:

$$I_{\mathrm{syn},i}(t) = I_{\mathrm{AMPA},i}(t) + I_{\mathrm{NMDA},i}(t) + I_{\mathrm{SIC},i}(t) \tag{N6}$$

with $I_{\mathrm{AMPA},i}$ and $I_{\mathrm{NMDA},i}$ in `03_synapse_model.md` (S10, S11) and $I_{\mathrm{SIC},i}$ in `04_astrocyte_gliotransmission_SIC.md` (A12). $I_{\mathrm{SIC},i}$ exists only in Full mode; in Neuronal mode the term is absent from the equations, not set to zero `[CODE]`.

**Initial conditions.** $V_i(0) \sim \mathcal U[E_L,\ E_L + 7.2\ \mathrm{mV})$ independently per neuron (the span is the library's $V_T - E_L$, a compile-time constant); $g_{A,i}(0) = 0$; $b_i \sim \mathcal U(-0.5, 0.5)$ independently per neuron `[CODE]`. Both draws are network-level: the same in every run on one topology, different between topologies (seeds: `00_README_index.md`, "Randomness"). The random $V_i(0)$ replaces an earlier start with every neuron at $E_L$, which made the whole population cross threshold together `[CODE, comment at line 1308]`.

**Not in the pipeline.** `I_cell` (the summed intrinsic currents, for a point-source field model) is defined in the equations and read by nothing the campaigns run. Neuron positions `x`, `y` are stored on the group for the topology only; the dynamics do not read them `[CODE]`.

## 2. Parameters

"Registry" = the 38-axis parameter vector of `HPC_single_run.py` / `HPC_main_sweep.py` (`05_parameters_and_campaign_settings.md`); every registry axis is set per run through `run_args`, so the library fallbacks of `get_Neuronparam()` are never used by the pipeline. Three fallbacks differ from the registry nominal and must not be quoted: `VA` -45 mV, `VR` -55 mV, `I_inj` 15 pA `[CODE]`.

| symbol | code name | value used | unit | status in the campaigns | basis |
|---|---|---|---|---|---|
| $C_m$ | `Cm` | 17.25 | pF | registry axis 35, box [9.2, 34.5]; fixed at 17.25 in all four campaigns | chosen so that $\tau_m = C_m/g_L$ = 15 ms `[CODE, comment; RUN: section A]` |
| $g_L$ | `gl` (`gL`) | 1.15 | nS | registry axis 30, frozen | the membrane resistance of 870 +- 80 MOhm (n = 95) that Halliwell et al. 2021 report for a commercial human iPSC-derived line of predominantly GABAergic neurons (iCell [GABA] neurons) `[FT: PMC8395001]`; 1/0.87 GOhm = 1.149 nS `[OWN, arithmetic]`. The code comment names only "Halliwell 2021"; the paper was identified by a PubMed search and its value read in the full text (08 section 3). Note the cell type (section 3) |
| $g_L^{\mathrm{ref}}$ | `gl_ref` | 1.15 | nS | fixed constant | equals the frozen $g_L$ `[CODE]` |
| $E_L$ | `El` | -58.2 | mV | fixed constant | resting potential -58.2 +- 1.0 mV in hiPSC-derived neurons, Gunhanlar et al. 2018 `[FT: PMC5984104]` |
| $V_T$ | `VT` | -51.0 | mV | registry axis 13, frozen | action-potential threshold -50.9 +- 0.5 mV, Gunhanlar et al. 2018 `[FT: PMC5984104]` |
| $\Delta_T$ | `DeltaT` | 2 | mV | registry axis 12, frozen | 2 mV for excitatory cells in Gorski et al. 2021, Table 4 `[KB, passage read]` |
| $E_A$ | `EA` | -70 | mV | fixed constant | -70 mV in Gorski et al. 2021, Table 4 `[KB, passage read]` |
| $V_D$ | `VD` | -40 | mV | fixed constant | detection limit -40 mV in Gorski et al. 2021, Sec. 2 `[KB, passage read]` |
| $t_{\mathrm{ref}}$ | `t_ref` | 3 | ms | fixed constant | author's decision of 2026-11-02 `[SPEC section 4]`; Gorski et al. use 5 ms `[KB]` |
| $\sigma$ | `sigma` (`Sigma`) | nominal 4 | mV | registry axis 0; free in every campaign | project choice |
| $\bar g_A$ | `gbarA` | nominal 0.9 | nS | registry axis 1 | project choice ("Doorn scale" in the code comment) |
| $\tau_A$ | `tauA` | nominal 200 | ms | registry axis 4 | project choice |
| $\delta g_A$ | `delta_gA` | nominal 0.135 | nS | registry axis 16 | project choice |
| $V_A$ | `VA` | -48 | mV | registry axis 31; fixed at -48 in all four campaigns | registry nominal, author 2026-10-30 `[SPEC section 4]` |
| $\Delta_A$ | `DeltaA` | 5 | mV | registry axis 32; fixed at 5 in all four campaigns | registry nominal |
| $V_R$ | `VR` | -58.2 | mV | registry axis 33; fixed at -58.2 in all four campaigns | registry nominal, author 2026-10-30; equals $E_L$ |
| $I_{\mathrm{inj}}$ | `I_inj` | 4.0 | pA | registry axis 34; fixed at 4.0 in all four campaigns | author 2026-10-30. **4.0 pA lies outside the registry box [4.5, 7.5] pA** `[RUN: section H; LOG]` |
| $b_i$ | `bias_unit` | $\mathcal U(-0.5, 0.5)$ | -- | drawn per neuron per network | `[CODE]` |
| $g_{\mathrm{AMPA}}$, $g_{\mathrm{NMDA}}$ | `g_ampa`, `g_nmda` | nominal 0.3, 0.3 | nS | registry axes 14, 15 (parameters of the neuron group) | see 03 |
| $g_{\mathrm{SIC}}$ | `g_sic` | nominal 40.6 | nS | registry axis 37 (Full mode only) | see 04 |
| $E_{\mathrm{AMPA}}$, $E_{\mathrm{NMDA}}$ | `E_ampa`, `E_nmda` | 0, 0 | mV | fixed constants | `[CODE]` |

Derived at the nominal point `[RUN: section A]`: $\tau_m$ = 15.0 ms; $V_T - E_L$ = 7.2 mV; with $E[b_i] = 0$ the bias adds dispersion across cells and no net drive: each neuron gets a constant current in [-2, +2] pA at $I_{\mathrm{inj}}$ = 4 pA, i.e. a shift of its resting potential in [-1.74, +1.74] mV ($I/g_L$) `[OWN, arithmetic]`.

## 3. What comes from the literature and what does not

- **Same as Gorski et al. 2021** `[KB, passage read: eqs 2.1-2.2 and the text below them]`: the membrane equation without noise and bias (their input current $I_s$ stands where this model has $I_{\mathrm{inj}} b_i - I_{\mathrm{syn},i}$), the adaptation equation, the reset rule (N4), $V_D$ = -40 mV, and the sentence that the voltage "remains at this value during a refractory period". Reference: Gorski T, Depannemaecker D, Destexhe A (2021) Neural Comput 33:41-66, [doi:10.1162/neco_a_01342](https://doi.org/10.1162/neco_a_01342).
- **Different from Gorski et al. 2021**: $t_{\mathrm{ref}}$ 3 ms instead of 5 ms; the noise term (N3) and the quenched bias are additions; the cell is far smaller than their network cells ($g_L$ 1.15 nS and $C_m$ 17.25 pF against 10 nS and 150 pF in their Table 4) `[KB]`.
- **The noise and the heterogeneous constant current have a counterpart in the Doorn model**: there too each neuron receives its own constant external current, so that excitability differs between cells, and the membrane potential is given random fluctuations standing for spontaneous release or channel noise `[FT: Doorn et al. 2025, PMC12092834, Methods, "Computational model"]`. That model is Hodgkin-Huxley; the present one is not (section 4).
- **Grounding of the passive values.** $E_L$ and $V_T$ equal the mean resting potential and action-potential threshold of Gunhanlar et al. 2018 `[FT]`. The same paper reports an input resistance of 1.28 +- 0.05 GOhm and a capacitance of 49.1 +- 2.9 pF `[FT]`: the model's 0.87 GOhm and 17.25 pF are **not** those values, and the paper must not present $g_L$ and $C_m$ as taken from Gunhanlar et al. Reference: Gunhanlar N et al. (2018) Mol Psychiatry 23:1336-1344, [doi:10.1038/mp.2017.56](https://doi.org/10.1038/mp.2017.56).
- **$g_L$ comes from a different cell line.** Its value is the reciprocal of the membrane resistance in Halliwell et al. 2021, who studied a commercial iPSC-derived line of predominantly GABAergic neurons over ten weeks in culture and report, in the same sentence, a membrane capacitance of 15.1 +- 0.5 pF `[FT: PMC8395001, Results]`. So the passive membrane mixes two sources: resting potential and threshold from Gunhanlar et al. (their cultures), input resistance from Halliwell et al. (another line, another transmitter phenotype), and a capacitance set by the choice $\tau_m$ = 15 ms (17.25 pF, of the order of Halliwell et al.'s 15.1 pF but not taken from it `[OWN]`). The Methods must say this as it is. Reference: Halliwell RF, Salmanzadeh H, Coyne L, Cao WS (2021) Cells 10(8):1953, [doi:10.3390/cells10081953](https://doi.org/10.3390/cells10081953).

## 4. Mechanisms the neuron does not have

CAdEx has no voltage-gated sodium conductance and no delayed-rectifier potassium conductance: spike initiation is the exponential term, repolarisation is the reset. $\Delta_T$, $V_T$, $V_R$ (in the campaigns) and $t_{\mathrm{ref}}$ are fixed, so nothing in the parameter vector stands for a sodium or a potassium channel `[CODE; handoff of 2026-12-16, section 6]`. What exists:

| biological mechanism | parameter(s) | note |
|---|---|---|
| slow after-hyperpolarisation, spike-frequency adaptation | $\delta g_A$, $\tau_A$ | spike-triggered part of $g_A$ |
| subthreshold adaptation | $\bar g_A$, $V_A$, $\Delta_A$ | sigmoid target of $g_A$ |
| excitability (rest-to-threshold distance) | fixed: $V_T - E_L$ = 7.2 mV | not an axis |
| membrane noise | $\sigma$ | stationary SD of the passive membrane |
| cell-to-cell heterogeneity | $I_{\mathrm{inj}} b_i$ | the only heterogeneity between neurons: every other neuron parameter is the same for all neurons of a run |

There are no inhibitory neurons: every neuron is excitatory and identical in type (`01_network_architecture.md` section 1).

## 5. Numerics

- Integration: Brian2 `exponential_euler`, $\Delta t$ = 0.05 ms, state in float64 `[CODE]`. Float64 was chosen for the neuron group because the exponential term overflows float32 for small $\Delta_T$ below the cutoff `[CODE, comment]`.
- Brian2 evaluates the threshold as `(V > VD) and not_refractory`. Without the hold (N5) the potential integrates during $t_{\mathrm{ref}}$ with no threshold able to stop it; a neuron pushed past the unstable point diverges to NaN and never spikes again. Every campaign in the dossier ran with the hold; the failure and its audit are in `07_validation_record.md` section 2.
- The noise draw per step and the asynchronous-release draws are the only random numbers consumed during a run (run-level seed); $V_i(0)$ and $b_i$ are network-level `[CODE: HPC_single_run.py, "Random-number seeding"]`.

## 6. Measured behaviour of the single neuron

- Isolated model neuron against the noise amplitude (no synapses, no adaptation, the campaigns' fixed values, 7,200 neuron-seconds per value; an own Euler-Maruyama re-implementation, not the Brian2 code): 0 Hz at $\sigma$ = 1 mV; 0 and 0.006 Hz at 1.5 mV (bias 0 and +2 pA); 0.004 and 0.18 Hz at 2 mV; 0.42 and 2.05 Hz at 3 mV `[LOG: D-007; sandbox of 2026-12-04, not re-run here]`. Consequence used for the priors: below about 1.5 mV an isolated neuron does not fire, so networks at the bottom of a $\sigma$ box are silent unless recurrence carries them.
- The reset equals rest ($V_R = E_L$ = -58.2 mV) in every campaign, so the after-spike trajectory starts at rest and adaptation, not the reset, shapes the inter-spike interval `[OWN]`.
