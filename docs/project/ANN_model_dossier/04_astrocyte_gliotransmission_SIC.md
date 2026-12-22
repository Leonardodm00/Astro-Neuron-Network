# ANN model dossier 04 -- astrocytes, gliotransmission and the slow inward current

| Date | Change |
|---|---|
| 2026-12-18 | v1. Written from the repository at `main` 23bce19 (`ASD_fun_BD_cpp.py`: `get_Astroparam`, `Astrocyte_Group`, `Gliotransmission`, `Synapse_to_astro`, `astro_median_function`, `Astro_to_Syn`, `Astro_to_Neuron_SIC`, `get_SICparam`, `astro_driven_state`, `astro_driven_ics`), `specs/SPEC.md` Blocks 10, 12, 13 and section 8, project knowledge (`astrocyte_models.py`; *Computational Glioscience* chapters 10 and 18, Goldberg et al. 2010, Wallach et al. 2014 supplement: passages read), De Pitta & Brunel 2016 (PubMed Central, full text: appendix and Table 1), De Pitta et al. 2009 (project knowledge, Table 1 and eqs 7-8 read), the SIC evidence digest `docs/project/ts1_digest/` (section 10). Checks: `scripts/check_model_numbers.py`. |
| 2026-12-22 (17:01) | **The defaults changed** (D-039, SPEC Block 29): calcium set FM, no exogenous IP3 flux, $O_N$ on [0.001, 0.1] with nominal 0.003. Marked in section 2 (A4), section 5 (a second table of states), section 6 (rows $O_N$, $O_\delta$, $F$, $I_{\mathrm{bias}}$, $K_P$ and the closing paragraph), section 7 and section 8 (two rows). The values without a mark hold for both models; the former ones are those of every campaign run so far. Evidence: the author's decision of 17:01; `scripts/check_model_numbers.py`, section E, run again; SPEC Block 29. |
| 2026-12-22 (17:00) | Section 8, row (A4): which cells carry the exogenous flux in the cited sources. Evidence: passages of Goldberg et al. 2010, Stimberg et al. 2019 (chapter 18) and Wallach et al. 2014 read again in project knowledge. |
| 2026-12-22 | Section 8, row (A4): how the chapter and the authors' code use the exogenous IP3 flux (captions of Figs 18.3 to 18.6 and `astrocyte_models.py` read), and what the flux does to an astrocyte without glutamate (run here). Written for the review's point on the tonic IP3 flux. No equation or value changed. |

Tags are defined in `00_README_index.md`. Everything in this file exists only in Full mode (`MODE=Full`); in Neuronal mode no astrocyte object is built. Symbols: astrocyte index $a \in \{0, \dots, N_a - 1\}$; neuron $i$; synapse $s$; $\mathcal J_a$ = the set of synapses linked to astrocyte $a$ after the contact gate, $\mathcal N_a$ = the set of astrocytes gap-junction-coupled to $a$, $\mathcal P_i$ = the set of astrocytes that are SIC partners of neuron $i$ (all three built in `01_network_architecture.md`); step $\Delta t$ = 0.05 ms.

## 1. The signalling loop in one table

| step | from -> to | variable carrying it | equation |
|---|---|---|---|
| 1 | synapse $s$ -> astrocyte $a$ | slow cleft glutamate $Y_{A,s}$, pooled as the median over $\mathcal J_a$ | A1, A2 |
| 2 | inside astrocyte $a$ | activated receptors $\Gamma_{A,a}$ -> IP3 $I_a$ -> calcium $C_a$ (with gate $h_a$) | A2-A7 |
| 3 | astrocyte $a$ <-> astrocyte $b \in \mathcal N_a$ | IP3 flux through gap junctions | A5 |
| 4 | astrocyte $a$ -> extracellular space | gliotransmitter $G_{A,a}$, released when $C_a$ crosses $C_\Theta$ upwards | A8-A10 |
| 5a | astrocyte $a$ -> its linked synapses (presynaptic route) | $\Gamma_{S,s}$, which shifts the release probability from $U_0^{\mathrm{sr}}$ to $\alpha$ | 03, S2 and S12 |
| 5b | astrocyte $a$ -> its partner neurons (postsynaptic route) | slow inward current $I_{\mathrm{SIC},i}$ through extrasynaptic NMDA receptors | A11, A12 |

## 2. The astrocyte: receptors, IP3, calcium

`Astrocyte_Group`, lines 1832-1884 `[CODE]`. Four state variables per astrocyte $a$: $\Gamma_{A,a} \in [0,1]$ (activated fraction of the astrocyte's metabotropic glutamate receptors), $I_a$ (cytosolic IP3, uM), $C_a$ (cytosolic calcium, uM), $h_a \in [0,1]$ (fraction of IP3 receptors not inactivated by calcium). This is the G-ChI model of De Pitta et al. 2009 in the Brian2 form of Stimberg et al. 2019, with the differences of section 8.

**Glutamate drive.** For each astrocyte $a$ and each step $n$:

$$Y^{\mathrm{ext}}_a(t_n) = \operatorname{median}\{\, Y_{A,s}(t_n) : s \in \mathcal J_a \,\} \ \text{ if } \mathcal J_a \neq \emptyset, \qquad Y^{\mathrm{ext}}_a(t_n) = 0 \ \text{ if } \mathcal J_a = \emptyset \tag{A1}$$

Reading: the astrocyte sees one glutamate concentration, the median of the slow cleft pools of its linked synapses (for an even count, the mean of the two middle values), set at the start of each step from the values left by the previous step and held over the step (code `Y_extra`, a `run_regularly` calling a custom C++ function) `[CODE; SPEC: Block 10]`. A median, not a sum: the sum reached 0.1-1.3 M during bursts and made the receptor equation unstable (07 section 3). The median is the author's choice of 2026-10-31.

**Receptors.** For each astrocyte $a$ and all $t$:

$$\frac{d\Gamma_{A,a}(t)}{dt} = O_N \big(Y^{\mathrm{bias}}_a + \varsigma\, Y^{\mathrm{ext}}_a(t)\big)^{n_N} \big(1 - \Gamma_{A,a}(t)\big) - \Omega_N \Big(1 + \zeta\, \frac{C_a(t)}{C_a(t) + K_{KC}}\Big) \Gamma_{A,a}(t) \tag{A2}$$

Reading: binding at rate $O_N$ times the glutamate seen ($\varsigma$ = `spill_over` = 0.75 scales the pooled cleft concentration; $n_N$ = 1; $Y^{\mathrm{bias}}_a$ = 0 in every pipeline run, it is an external-stimulation variable used only in the unused 'Astrocytic' mode); unbinding at rate $\Omega_N$, accelerated up to $(1 + \zeta)$-fold by calcium (the protein-kinase-C feedback).

**IP3.** For each astrocyte $a$ and all $t$:

$$\frac{dI_a(t)}{dt} = O_\beta\, \Gamma_{A,a}(t) + \frac{O_\delta}{1 + I_a(t)/K_\delta}\, \frac{C_a(t)^2}{C_a(t)^2 + K_\delta^2} - O_{3K}\, \frac{C_a(t)^4}{C_a(t)^4 + K_D^4}\, \frac{I_a(t)}{I_a(t) + K_{3K}} - \Omega_{5P}\, I_a(t) + J^{\mathrm{gj}}_a(t) + J^{\mathrm{ex}}_a(t) \tag{A3}$$

Reading, term by term: production by PLC-beta, proportional to the activated receptors (the only place where synaptic glutamate enters); production by PLC-delta, calcium-activated and inhibited by IP3; degradation by IP3 3-kinase, calcium-dependent (fourth-order Hill) and saturating in IP3; degradation by the 5-phosphatase, linear; the net gap-junction flux (A5); the exogenous flux (A4). **As coded, the IP3 inhibition of PLC-delta uses $K_\delta$ (0.5 uM), the same constant as the calcium affinity, not the separate inhibition constant $\kappa_\delta$** (`kappa_delta`, 1 uM, defined in the parameter dictionary and read by no equation) `[CODE: line 1838]`. The substitution is inherited: the equation string of `astrocyte_models.py`, the code file this group was ported from, already reads `O_delta/(1 + I/K_delta)` `[KB, passage read]`, whereas the published equations use $\kappa_\delta$ there (De Pitta & Brunel 2016, eq. A.5 `[FT: PMC4852535]`; Stimberg et al. 2019, code listing `[KB]`). With $K_\delta$ = 0.5 uM in place of $\kappa_\delta$ = 1 uM the inhibition by IP3 is twice as sensitive as in the published parameter set `[OWN]`.

**Exogenous IP3 flux.** For each astrocyte $a$ and all $t$:

$$J^{\mathrm{ex}}_a(t) = -\frac{F}{2} \Big(1 + \tanh\frac{|I_a(t) - I_{\mathrm{bias}}| - I_\Theta}{\omega_I}\Big)\, \operatorname{sgn}\big(I_a(t) - I_{\mathrm{bias}}\big) \tag{A4}$$

Reading: a flux that pulls $I_a$ towards the set-point $I_{\mathrm{bias}}$, switched on softly once the gap $|I_a - I_{\mathrm{bias}}|$ exceeds $I_\Theta$ (width $\omega_I$) and saturating at $F$. **Every astrocyte has this term**: it is a tonic drive of all cells, not the stimulation of one cell. With $I_{\mathrm{bias}}$ = 0.8 uM and $I_\Theta$ = 0.3 uM an undriven astrocyte settles near $I$ = 0.56 uM `[RUN: section E]`. **[corrected 2026-12-22]** By default this flux no longer exists: $J^{\mathrm{ex}}_a(t) = 0$ for every astrocyte $a$ and all $t$, so $I_{\mathrm{bias}}$ enters no equation and an undriven astrocyte without neighbours rests at $I$ = 0.0014 uM, $C$ = 0.026 uM `[RUN: section E]` (D-039; code option `--astro_exo_flux`, default off). (A4) describes the campaigns run before that date.

**Gap junctions.** For each astrocyte $a$ and all $t$:

$$J^{\mathrm{gj}}_a(t) = \sum_{b \in \mathcal N_a} -\frac{F}{2} \Big(1 + \tanh\frac{|I_a(t) - I_b(t)| - I_\Theta}{\omega_I}\Big)\, \operatorname{sgn}\big(I_a(t) - I_b(t)\big) \tag{A5}$$

Reading: IP3 flows from the higher to the lower concentration of each coupled pair, as a sigmoid of the concentration difference with threshold $I_\Theta$ and saturation $F$: the nonlinear gap-junction coupling of Goldberg et al. 2010 (their equation 5) `[KB, passage read]`. **The same three parameters $F$, $I_\Theta$, $\omega_I$ serve (A4) and (A5)** (the gap-junction group reads the astrocyte's own values) `[CODE: lines 1868-1870, 1954-1958]`; Stimberg et al. 2019 use two different constants there (section 8).

**Calcium and gating.** For each astrocyte $a$ and all $t$:

$$\frac{dC_a(t)}{dt} = \big(\Omega_C\, m_{\infty,a}(t)^3 h_a(t)^3 + \Omega_L\big)\big(C_T - (1 + \rho_A)\, C_a(t)\big) - O_P\, \frac{C_a(t)^2}{C_a(t)^2 + K_P^2} \tag{A6}$$

$$\frac{dh_a(t)}{dt} = \frac{h_{\infty,a}(t) - h_a(t)}{\tau_{h,a}(t)}, \quad m_{\infty,a} = \frac{I_a}{I_a + d_1}\, \frac{C_a}{C_a + d_5}, \quad Q_{2,a} = d_2\, \frac{I_a + d_1}{I_a + d_3}, \quad h_{\infty,a} = \frac{Q_{2,a}}{Q_{2,a} + C_a}, \quad \tau_{h,a} = \frac{1}{O_2 (Q_{2,a} + C_a)} \tag{A7}$$

Reading: calcium release from the endoplasmic reticulum through IP3 receptors (open probability $m_\infty^3 h^3$) plus a leak, both driven by the store-to-cytosol gradient, minus the uptake by the SERCA pumps: the Li-Rinzel calcium-induced calcium release core, deterministic (no noise on $h_a$).

**Two thresholds on $C_a$, two different events** `[CODE]`:

- *astrocyte event* (what the pipeline records as `spk_A_t`, `spk_A_i`): an upward crossing of $C_{\mathrm{osc}}$ = 0.2 uM by $C_a$, with the cell refractory while $C_a > C_{\mathrm{osc}}$. It is a marker of calcium activity, **not** a gliotransmitter release.
- *release*: an upward crossing of $C_\Theta$ (nominal 0.5 uM), section 3.

## 3. Gliotransmitter release

`Gliotransmission`, lines 2061-2085 `[CODE]`. For each astrocyte $a$ and all $t$ between its releases:

$$\frac{dx_{A,a}(t)}{dt} = \Omega_A \big(1 - x_{A,a}(t)\big), \qquad \frac{dG_{A,a}(t)}{dt} = -\Omega_e\, G_{A,a}(t) \tag{A8}$$

and at each time $C_a$ crosses $C_\Theta$ upwards (the unit is then refractory until $C_a \le C_\Theta$ again):

$$G_{A,a} \leftarrow G_{A,a} + \rho_e\, G_T\, U_A\, x_{A,a}, \qquad x_{A,a} \leftarrow x_{A,a} - U_A\, x_{A,a} \tag{A9}$$

Reading: $x_{A,a}$ is the releasable fraction of the astrocyte's gliotransmitter (recovers at $\Omega_A$, $1/\Omega_A$ = 1.67 s); a release empties the fraction $U_A$ of it into the extracellular space, where the concentration $G_{A,a}$ (uM) jumps by $\rho_e G_T U_A x_{A,a}$ and is cleared at $\Omega_e$ ($1/\Omega_e$ = 200 ms). One release from a full store gives $G_0 = \rho_e G_T U_A$ = 78 uM at the nominal values `[RUN: section A]`; over the prior box of $G_T$ and $U_A$, 3 to 585 uM `[SPEC: Block 12]`. The scheme is the gliotransmitter release of De Pitta & Brunel 2016 as coded in `astrocyte_models.py` `[KB]`.

The gliotransmitter seen by synapse $s$, for all $t$ (`Astro_to_Syn`):

$$G^{\mathrm{syn}}_{A,s}(t) = \sum_{a\,:\, s \in \mathcal J_a} G_{A,a}(t) \tag{A10}$$

Reading: under the nearest-astrocyte rule each synapse is linked to at most one astrocyte, so the sum has one term or none. It drives the presynaptic receptors (03, S12). A link removed by the contact gate is removed in both directions: that synapse neither feeds the astrocyte's median nor receives gliotransmitter.

## 4. The slow inward current (SIC)

`Astro_to_Neuron_SIC`, `get_SICparam`, and the SIC lines of `Neuronal_Network` `[CODE; SPEC: Block 12]`. Always on in Full mode (no pipeline switch). For each SIC pair (astrocyte $a$, neuron $i$) with $a \in \mathcal P_i$, and all $t \ge 0$:

$$\frac{dx_{ai}(t)}{dt} = k_{\mathrm{on}}\, H_{\mathrm{SIC}}\big(G_{A,a}(t)\big)\big(1 - x_{ai}(t)\big) - \frac{x_{ai}(t)}{\tau_d}, \qquad \frac{dr_{ai}(t)}{dt} = \frac{x_{ai}(t) - r_{ai}(t)}{\tau_r}, \qquad H_{\mathrm{SIC}}(G) = \frac{(G/\mathrm{EC50}_{\mathrm{SIC}})^{n_{\mathrm{SIC}}}}{1 + (G/\mathrm{EC50}_{\mathrm{SIC}})^{n_{\mathrm{SIC}}}} \tag{A11}$$

with $x_{ai}(0) = r_{ai}(0) = 0$, and for each neuron $i$ and all $t$:

$$I_{\mathrm{SIC},i}(t) = g_{\mathrm{SIC}} \Big(\sum_{a \in \mathcal P_i} r_{ai}(t)\Big) \big(V_i(t) - E_{\mathrm{NMDA}}\big)\, B\big(V_i(t)\big) \tag{A12}$$

Reading: each pair has its own population of extrasynaptic NMDA receptors on neuron $i$; $x_{ai}$ is the fraction with gliotransmitter bound, $r_{ai}$ the open fraction. Unlike the synaptic receptors, which are kicked once per presynaptic spike, the binding rate here follows the gliotransmitter concentration at every step, so the rise and size of the current depend on the peak of $G_{A,a}$ and on how long it lasts. The currents of several partner astrocytes add; $g_{\mathrm{SIC}}$ is the conductance of one pair's receptors when all are open, and is **per pair, not normalised by the number of partners** (author, 2026-11-04). $B(V)$ is the magnesium block of (S11) and $E_{\mathrm{NMDA}}$ = 0 mV. The SIC group draws no random number.

**Constants** (`get_SICparam`; all fixed except $g_{\mathrm{SIC}}$, registry axis 37):

| symbol | code | value | unit | basis |
|---|---|---|---|---|
| $k_{\mathrm{on}}$ | `k_on_sic` | 3.596 | 1/ms | fitted (below) |
| $\tau_d$ | `tau_d_sic` | 651.9 | ms | fitted (below) |
| $\tau_r$ | `tau_r_sic` | 2.0 | ms | set equal to the synaptic NMDA rise |
| $\mathrm{EC50}_{\mathrm{SIC}}$ | `EC50_sic` | 3.0 | mM | set equal to the synaptic NMDA nominal; a separate constant, not moved by the axis `EC50_nmda` |
| $n_{\mathrm{SIC}}$ | `n_sic` | 1.9 | -- | same |
| $g_{\mathrm{SIC}}$ | `g_sic` | nominal 40.6 | nS | fitted (below); box [4, 400] nS, log |

**Calibration** `[SPEC: Block 12; RUN: section C]`. Target: the slow inward currents of Kovacs & Pal 2017 in pedunculopontine neurons of mouse slices with 1 mM magnesium: amplitude 43.3 +- 10 pA, rise time 220.1 +- 33.1 ms, decay time constant 706 +- 161 ms from a single-exponential fit (mean +- SEM), seen in 40 % of 15 neurons at 0.09 +- 0.05 events per minute `[KB, passage read: Results, first subsection]`; holding potential -60 mV and the 0-100 % definition of the rise as recorded in the SPEC `[SPEC: section 8; not checked in the passage read]`. For one release of $G_0$ = 78 uM cleared at $\Omega_e$ = 5 /s, with $V$ clamped at -60 mV, the equations give: peak open fraction 0.2233, peak current -43.31 pA, 0-100 % rise 220.1 ms, single-exponential decay constant 706.0 ms (fitted from the peak down to 10 % of it) `[RUN: section C, independent SciPy integration; the same values in SPEC Block 12 and in the integration test of 2026-11-13]`. $k_{\mathrm{on}}$ and $\tau_d$ were fitted to the two times and $g_{\mathrm{SIC}}$ to the amplitude on 2026-11-04 with scripts that are not in the repository `[SPEC]`.

**The calibration holds for one pair, one release, the nominal $G_0$ and $\Omega_e$.** Over the prior range of $G_0$ (3-585 uM) the rise goes from 231 to 56 ms and the peak open fraction from 5.3e-4 to 0.984; with $\Omega_e$ = 1 or 25 /s instead of 5 /s the rise is 484 or 76 ms `[SPEC: Block 12, not re-run]`. A neuron sums about three partners (01 sections 7 and 8), and releases can be synchronous, so a neuron's total SIC can exceed the single-event range of slices (07 section 6).

Reference for the target: Kovacs A, Pal B (2017) Front Cell Neurosci 11:16, [doi:10.3389/fncel.2017.00016](https://doi.org/10.3389/fncel.2017.00016).

## 5. Initial conditions

`[CODE; SPEC: Block 13]` Scheme label recorded with every Full-mode run: `astro_ic = 'driven-v1-2026-11-04'`.

- For each run and each astrocyte $a$, the state $(\Gamma_{A,a}, I_a, C_a, h_a)$ at $t = 0$ is the **driven state** of a single astrocyte with that run's astrocyte parameters ($O_\beta$, $O_{3K}$, $\Omega_{5P}$, $I_{\mathrm{bias}}$, $F$, $I_\Theta$, $\omega_I$, $O_N$), the exogenous flux included, no gap-junction flux, and a constant glutamate drive: $Y_{\mathrm{ref}}$ = 1.7 mM if $\mathcal J_a \neq \emptyset$ (a linked astrocyte), 0 otherwise. It is found by integrating (A2)-(A7) for 600 s from $(0,\ 0.1\ \mathrm{uM},\ 0.05\ \mathrm{uM},\ 0.9)$ (SciPy `solve_ivp`, LSODA, rtol 1e-8, atol 1e-10).
- If $C$ varies by at most 1e-4 uM over the last 100 s, the state is a fixed point and every astrocyte of that kind starts exactly there (no jitter). Otherwise it is treated as a limit cycle: the last full cycle (trough to trough) is sampled at 1000 equally spaced times and astrocyte $a$ starts at sample $\lfloor 1000\, u_a \rfloor$, $u_a \sim \mathcal U[0,1)$ drawn once per network: starting phases spread uniformly over one period.
- Both the astrocyte group and the release group start refractory, so an astrocyte whose initial $C_a$ is above a threshold produces an event or a release only after $C_a$ has fallen below it and risen again.
- Release units: $G_{A,a}(0) = 0$; $x_{A,a}(0) = 1 - 0.05\, v_a$, $v_a \sim \mathcal U[0,1)$ per network. SIC pairs: $x_{ai}(0) = r_{ai}(0) = 0$. Presynaptic receptors: $\Gamma_{S,s}(0) = 0$.
- $Y_{\mathrm{ref}}$ = 1.7 mM is the median $Y^{\mathrm{ext}}$ of linked astrocytes measured at the registry nominal point (1.67-1.71 mM) `[SPEC: Block 13]`.

At the library nominal point `[RUN: section E, the library's own functions]`:

| state | $\Gamma_A$ | $I$ (uM) | $C$ (uM) | $h$ | kind |
|---|---|---|---|---|---|
| driven, linked ($Y_{\mathrm{ref}}$ = 1.7 mM) | 0.991 | 0.986 | 0.447 | 0.576 | fixed point; above $C_{\mathrm{osc}}$ (0.2), below $C_\Theta$ (0.5) |
| driven, unlinked ($Y$ = 0) | 0 | 0.556 | 0.278 | 0.631 | classified as a cycle by the 1e-4 uM rule: $C$ between 0.277 and 0.284 uM over the last 100 s, period 10.1 s |
| quiescent (no exogenous flux, no drive; the start used before Block 13) | 0 | 0.0011 | 0.052 | 0.736 | fixed point |

**[added 2026-12-22] With the default since D-039** (FM, no exogenous flux, nominal $O_N$ = 0.003 /(uM s)) `[RUN: section E]`:

| state | $\Gamma_A$ | $I$ (uM) | $C$ (uM) | $h$ | kind |
|---|---|---|---|---|---|
| driven, linked ($Y_{\mathrm{ref}}$ = 1.7 mM), at the trough of $C$ | 0.654 | 0.985 | 0.029 | 0.608 | cycle: $C$ between 0.029 and 1.109 uM, period 9.45 s; it crosses $C_{\mathrm{osc}}$ and $C_\Theta$ once per period, so the astrocyte releases about every 9.5 s |
| driven, unlinked ($Y$ = 0) | 0 | 0.0014 | 0.026 | 0.847 | fixed point: at rest |

The consequence that follows is that of the former model, the one of every campaign so far.

Consequence to state in the paper: at the nominal point a linked astrocyte rests on a calcium plateau just below the release threshold and does not release; releases need a parameter region where the driven state is a cycle crossing $C_\Theta$, or network activity that moves $C_a$ (07 section 5).

**Why the start matters.** From the quiescent state the exogenous and the glutamate drive switch on together at $t = 0$ and $C_a$ overshoots: every astrocyte released once, synchronously, 0.9-2.4 s after the start, in every Full-mode run; with the driven start none does where the driven state is a fixed point below $C_\Theta$ (evidence table: 07 section 5). The construction (driven state, $Y_{\mathrm{ref}}$, no jitter, phases, refractory start) was proposed by Claude and is recorded in the SPEC as **not yet reviewed by the author**; the aim (no artefactual onset release) is the author's.

## 6. Astrocyte parameters

`get_Astroparam()` with the default `oscillations='AM'` `[CODE: lines 563-647]`. "axis $k$" = registry axis, set per run. **[corrected 2026-12-22]** The default is now `oscillations='FM'` (D-039). The table gives the values of the former model, those of every campaign so far; a mark gives the new default where it differs.

| symbol | code | value | unit | status | meaning |
|---|---|---|---|---|---|
| $O_N$ | `O_N` | nominal 0.3 **[2026-12-22: 0.003]** | 1/(uM s) | axis 36, box [1e-4, 1] log **[2026-12-22: [0.001, 0.1] log]** | glutamate binding rate of the astrocyte receptors |
| $\Omega_N$ | `Omega_N` | 1.8 | 1/s | fixed | receptor deactivation rate |
| $\zeta$ | `zeta` | 2 | -- | fixed | maximal acceleration of deactivation by calcium |
| $K_{KC}$ | `K_KC` | 0.5 | uM | fixed | calcium affinity of that feedback |
| $n_N$ | `n` | 1 | -- | fixed | cooperativity of binding |
| $\varsigma$ | `spill_over` | 0.75 | -- | fixed | factor on the pooled cleft glutamate seen by the astrocyte. Not in `astrocyte_models.py`, whose receptor equation is driven by the glutamate itself `[KB, passage read]`: added in this project's code. De Pitta & Brunel 2016 have a parameter of the same value with the complementary role: $\zeta$ = 0.75 is the fraction of released glutamate that binds postsynaptic receptors, and the astrocyte is driven by the remainder, $(1 - \zeta)$ = 0.25 (their eq. A.3 and Table 1) `[FT: PMC4852535]`. **Here the astrocyte receives 0.75, three times that paper's share; whether 0.75 or 0.25 was intended is the author's to settle** (section 8). Because $n_N$ = 1, the factor only rescales the binding rate: the model depends on $\varsigma O_N$, and $O_N$ is a free axis over four decades `[OWN]` |
| $O_\beta$ | `O_beta` | nominal 1 | uM/s | axis 20 | maximal IP3 production by PLC-beta |
| $O_\delta$ | `O_delta` | 0.01 **[2026-12-22: 0.05]** | uM/s | fixed | maximal IP3 production by PLC-delta |
| $K_\delta$ | `K_delta` | 0.5 | uM | fixed | calcium affinity of PLC-delta; also used as its IP3 inhibition constant (section 2) |
| $O_{3K}$ | `O_3K` | nominal 4.5 | uM/s | axis 21 | maximal IP3 degradation by the 3-kinase |
| $K_D$ | `K_D` | 0.5 | uM | fixed | calcium affinity of the 3-kinase |
| $K_{3K}$ | `K_3K` | 1 | uM | fixed | IP3 affinity of the 3-kinase |
| $\Omega_{5P}$ | `Omega_5P` | nominal 0.1 | 1/s | axis 22 | IP3 degradation rate by the 5-phosphatase |
| $F$ | `F` | nominal 2 | uM/s | axis 24 | maximal IP3 flux: gap junctions and exogenous source **[2026-12-22: gap junctions only]** |
| $I_\Theta$ | `I_Theta` | nominal 0.3 | uM | axis 25 | IP3-gradient threshold of both fluxes |
| $\omega_I$ | `omega_I` | nominal 0.05 | uM | axis 26 | width of that threshold |
| $I_{\mathrm{bias}}$ | `I_bias` | nominal 0.8 **[2026-12-22: not read]** | uM | axis 23 **[2026-12-22: in no sweep group]** | IP3 set-point of the exogenous flux |
| $C_T$ | `C_T` | 2 | uM | fixed | total cell calcium per cytosolic volume |
| $\rho_A$ | `rho_A` | 0.18 | -- | fixed | store-to-cytosol volume ratio |
| $\Omega_C$ | `Omega_C` | 6 | 1/s | fixed | maximal calcium release rate through IP3 receptors |
| $\Omega_L$ | `Omega_L` | 0.1 | 1/s | fixed | calcium leak rate |
| $O_P$ | `O_P` | 0.9 | uM/s | fixed | maximal SERCA uptake rate |
| $K_P$ | `K_P` | 0.1 **[2026-12-22: 0.05]** | uM | fixed | calcium affinity of SERCA |
| $d_1$, $d_2$, $d_3$, $d_5$ | `d_1` ... | 0.13, 1.05, 0.9434, 0.08 | uM | fixed | IP3-receptor dissociation constants |
| $O_2$ | `O_2` | 0.2 | 1/(uM s) | fixed | calcium binding rate of IP3-receptor inactivation |
| $C_{\mathrm{osc}}$ | `C_osc` | 0.2 | uM | fixed | threshold of the recorded astrocyte event |
| $C_\Theta$ | `C_Theta` | nominal 0.5 | uM | axis 27 | calcium threshold of gliotransmitter release |
| $U_A$ | `U_A` | nominal 0.6 | -- | axis 28 | released fraction of the gliotransmitter store |
| $G_T$ | `G_T` | nominal 200 | mM | axis 29 | total vesicular gliotransmitter |
| $\Omega_A$ | `Omega_A` | 0.6 | 1/s | fixed | store recovery rate |
| $\rho_e$ | `rho_e` | 6.5e-4 | -- | fixed | vesicle-to-extracellular volume ratio |
| $\Omega_e$ | `Omega_e` | 5 | 1/s | fixed | gliotransmitter clearance rate |

Defined and unused: `kappa_delta`, `f_in`, `f_c`, `conn_dist`, `c_min`, `c_max` (positions come from the topology builder); the alternative set `oscillations='FM'` ($K_P$ 0.05, $O_\delta$ 0.05, $I_{\mathrm{bias}}$ 1.0) is never selected by the pipeline `[CODE]`. **[corrected 2026-12-22]** It is now the default of the library, the single run and the sweep; 'AM' is selected only by `--astro_set AM` (D-039). Its $I_{\mathrm{bias}}$ is not read.

Which astrocyte axes each campaign frees is in `05_parameters_and_campaign_settings.md`: GiuliaGate and the full-model campaign free $I_{\mathrm{bias}}$, $F$, $U_A$, $G_T$, $O_N$, $g_{\mathrm{SIC}}$ and fix the rest at the nominals above. **[added 2026-12-22]** In their next campaigns $I_{\mathrm{bias}}$ is fixed and read by nothing, and $O_N$ is free on [0.001, 0.1].

## 7. Operating points of the receptor and the drive

`[SPEC: Block 10 and section 8; sandbox of 2026-10-31 and 2026-11-02, GiuliaGate geometry, not re-run here]`

- Median glutamate drive of linked astrocytes at the nominal point: 1.67 mM (1.71 mM with the mean), for $t > 1$ s.
- Activated fraction of linked astrocytes against the binding rate (mean drive, gate 0.6): mean $\Gamma_A$ = 0.035, 0.262, 0.774, 0.910, 0.989, 0.997 at $O_N$ = 1e-4, 1e-3, 0.01, 0.03, 0.3, 1 /(uM s). The steady state $\Gamma_A^* = a/(a + b)$ with $a = O_N \varsigma Y^{\mathrm{ext}}$, $b = \Omega_N(1 + \zeta C/(C + K_{KC}))$, for $Y^{\mathrm{ext}}$ and $C$ held fixed, gives the same numbers. The receptor is saturated at the nominal $O_N$ = 0.3; the registry box [1e-4, 1] was chosen to span the curve. **[corrected 2026-12-22]** The box is [0.001, 0.1] and the nominal 0.003 since D-039: with FM and no exogenous flux, one connected astrocyte releases at 100 % of the tested points of the prior for $O_N$ between 0.0032 and 0.0056, at 37 % between 0.056 and 0.1 (SPEC Block 29); above, the saturated receptor holds calcium on a plateau.
- The contact gate changes which and how many synapses are linked, not the drive of a linked astrocyte: mean $\Gamma_A$ 0.774, 0.774, 0.775 at gate 0.2, 0.6, 1.0 ($O_N$ = 0.01, mean drive).
- Stability of the explicit integration: (A2) is linear in $\Gamma_A$ with rate $\lambda_A = O_N(\varsigma Y^{\mathrm{ext}})^{n_N} + \Omega_N(1 + \zeta C/(C + K_{KC}))$, and classical RK4 is stable for $\lambda_A \Delta t < 2.785$ `[TXT]`. A median is at most the largest $Y_{A,s}$, each release adds at most $\rho Y_T$ = 30 mM, so the bound is respected for $O_N$ below about 2.2 /(uM s) at $\Delta t$ = 0.05 ms; the box stops at 1 `[SPEC: Block 10, own derivation there]`.

## 8. What comes from the literature, and every known deviation

| element | source | relation |
|---|---|---|
| (A2)-(A7), structure | De Pitta et al. 2009 (G-ChI); Brian2 form of Stimberg et al. 2019, *Computational Glioscience* ch. 18 `[KB, passage read: the chapter's code listing and Table 18.2]` | same terms, except: no noise on $h$; $K_\delta$ in place of $\kappa_\delta$ in the PLC-delta inhibition; the glutamate argument is $\varsigma \times$ median of the slow cleft pool (the chapter's listing uses the synapse's own $Y_S$, and its network example the mean over incoming synapses) |
| parameter values | `astrocyte_models.py` in project knowledge, the code "used in" De Pitta & Brunel 2016, "Parameters from Tables 1-3" `[KB: file header]` | the values of section 6 are that file's 'AM' set. Against the published Table 1 of De Pitta & Brunel 2016 `[FT: PMC4852535]`: equal for $O_2$, $d_1$, $d_2$, $d_3$, $d_5$, $\rho_A$, $C_T$, $\Omega_L$, $\Omega_C$, $O_P$, $O_\beta$, $K_\delta$, $\kappa_\delta$ (1 uM, unused here), $\Omega_{5P}$, $K_D$, $K_{3K}$, $O_{3K}$, $C_\Theta$, $U_A$, $\rho_e$, $O_N$ (their $O_A$), $O_G$ (their presynaptic $O_P$), and, as reciprocals of their time constants, $\Omega_A$ (1.66 s), $\Omega_e$ (200 ms), $\Omega_G$ (120 s) and $\Omega_N$ (0.55 s, i.e. 1.82 /s against 1.8 here). **Different: $K_P$ 0.1 uM here against 0.05, and $O_\delta$ 0.01 uM/s here against 0.05**: the published values are those of the code file's 'FM' branch, and the pipeline runs the 'AM' branch. Not in that table: the calcium-dependent term of receptor deactivation ($\zeta$, $K_{KC}$; the paper's eq. A.3 has none), $G_T$, and the gap-junction and exogenous-flux constants (the paper's IP3 equation A.4 has neither flux). So the astrocyte's parameter set should be cited as that of the authors' code, 'AM' branch, not as the paper's Table 1 **[corrected 2026-12-22: this holds for the campaigns run so far. The default since D-039 has the 'FM' values, equal to Table 1 for $K_P$ and $O_\delta$ too; its $O_N$ (their $O_A$ = 0.3) is a free axis below that value]** |
| values against De Pitta et al. 2009, Table 1 `[KB, passage read]` | the paper that introduces the model and its two regimes | that table gives the SERCA affinity as 0.1 uM for amplitude-modulated ('AM') and 0.05 uM for frequency-modulated ('FM') calcium oscillations: the $K_P$ = 0.1 uM used here is its AM value. Several other values differ from that table: $O_\delta$ 0.01 here / 0.02 (AM) there; $K_\delta$ 0.5 / 0.1; $\kappa_\delta$ 1 (unused) / 1.5; $\Omega_{5P}$ 0.1 / 0.04 (AM); $O_{3K}$ 4.5 / 2; $K_D$ 0.5 / 0.7; $O_\beta$ 1 / 0.2 (AM); $\Omega_L$ 0.1 / 0.11; $\rho_A$ 0.18 / 0.185; $d_2$ 1.05 / 1.049; $d_5$ 0.08 / 0.08234. Its receptor is an instantaneous Hill function of glutamate, not the kinetic equation (A2). Its eq. 8 writes the PLC-delta inhibition with $\kappa_\delta$ |
| values that differ from Stimberg et al. 2019, Table 18.2 `[KB, passage read]` | -- | $K_P$ 0.1 here / 0.05 there; $O_\delta$ 0.01 / 0.6; $K_\delta$ 0.5 / 0.1; $\kappa_\delta$ unused / 1.5; $K_D$ 0.5 / 0.7; $\Omega_{5P}$ 0.1 / 0.05; $\Omega_N$ 1.8 / 0.5; $\zeta$ 2 / 10; $\Omega_e$ 5 / 60 per s; one $F$ = 2 uM/s for both fluxes here / $F_{ex}$ = 2 and gap-junction $F$ = 0.09 uM/s there. Equal in both: $C_T$, $\rho_A$, $d_1$-$d_5$, $O_2$, $\Omega_C$, $\Omega_L$, $O_P$, $O_{3K}$, $K_{3K}$, $K_{KC}$, $O_N$ 0.3, $I_\Theta$, $\omega_I$, $C_\Theta$, $G_T$, $\Omega_A$, $U_A$, $\rho_e$ |
| (A5), nonlinear gap junctions | Goldberg et al. 2010, eq. 5 `[KB, passage read]`; Lallouette et al. 2014 as cited by the chapter | same sigmoid; the supplement of Wallach et al. 2014 lists $F$ = 2 uM/s, threshold 0.3 uM, slope 0.05 uM `[KB, passage read]`, the values used here |
| (A4), exogenous flux on every cell | the chapter treats it as IP3 inflow from an external source `[KB]`; in the Goldberg/Wallach tables the "IP3 bias" is the imposed level of a stimulated cell `[KB]` | here every astrocyte carries it, with the gap-junction constants $F$, $I_\Theta$, $\omega_I$; the shared constants are inherited from `astrocyte_models.py`, whose exogenous flux is written with the same `F`, `I_Theta`, `omega_I` `[KB, passage read]`. **[added 2026-12-22]** The chapter introduces the term as IP3 production "by an exogenous source of stimulation" (its examples: IP3 uncaging, diffusion from parts of the cell far from the release site) and marks $I_{\mathrm{bias}}$ as simulation-specific: 0.8 and 1.25 uM for two stimulated astrocytes (Fig. 18.3), 1 uM for the open-loop and 0 for the closed-loop case (Fig. 18.4), 1 uM on the one stimulated cell of a ring (Fig. 18.5), and 0 in the recurrent neuron-glia network (Fig. 18.6) `[KB, text and captions read 2026-12-22]`. `astrocyte_models.py` gives `I_bias` = 0.8 uM ('AM') or 1 uM ('FM') to every astrocyte of a group, under the comment "Exogenous stimulation applied to the cell" `[KB, file read]`: the tonic term on every cell is inherited from that code; in the networks of the sources read here it is zero or confined to the stimulated cells. Its effect here: an astrocyte that receives no glutamate rests at $I$ = 0.555 uM and $C$ = 0.277 to 0.284 uM with the flux, and at $I$ = 0.0011 uM and $C$ = 0.052 uM without it; over the box of $I_{\mathrm{bias}}$ of the two Full campaigns (0.3 to 1.0 uM) its resting $C$ goes from 0.062 to 0.362 uM (other values nominal, 600 s from the start of SPEC Block 13) `[SANDBOX 2026-12-22: referee_checks_W5_IP3_async.py, sent to the author, not in the repository]`. **[added 2026-12-22]** In Goldberg et al. 2010 one "driving" cell gets the flux, from a virtual reservoir cell; in the ring of the chapter (Fig. 18.5) only the 25th of 50 astrocytes does; the IP3 equation of Wallach et al. 2014 (eq. 5) has no such flux `[KB, passages read]`. What the astrocytes do without it: 07 section 5, the item of 17:00. **[added 2026-12-22 (17:01)]** The author removed it from the default model (D-039). Without it the IP3 equation is that of De Pitta & Brunel 2016 (eq. A.4) plus the gap-junction flux, with $K_\delta$ in place of $\kappa_\delta$ (section 2) |
| (A8)-(A10), release and presynaptic route | De Pitta & Brunel 2016 code; De Pitta et al. 2011; chapter 10 eqs 10.13-10.14 `[KB, passage read]` | same; $\Omega_e$ = 5 /s as in `astrocyte_models.py` (comment there: "think about distributed release") |
| (A1), median pooling | project decision of 2026-10-31 | not in the literature read; the chapter uses the mean |
| (A11)-(A12), SIC | project design of 2026-11-04 | not a published scheme. De Pitta & Brunel 2016 model the SIC as a voltage-independent double-exponential kernel in mV (constants `G_sic`, `tau_sic_r`, `tau_sic`, still in `get_Synparam`, unused; the paper's Table 1 lists a SIC rise time, a SIC decay time and a SIC amplitude in mV `[FT: PMC4852535]`); a conductance with magnesium block driven by gliotransmitter was found in a ModelDB entry (266794, Vuillaume et al. 2021) during the survey of 2026-11-02 `[SPEC: section 8; the entry was not re-read here]` |
| SIC reach, section 01 | literature digest `docs/project/ts1_digest/TS1_SIC_evidence_digest.md` (20 full texts) | the receptors are extrasynaptic and spread over the arbour, one astrocyte reaching several neurons; no study tests whether ensheathment of the neuron's own synapses is needed `[SPEC: Block 12]` |

References with identifiers are in `08_references_and_attributions.md`. PubMed records a published correction to De Pitta et al. 2009 (J Biol Phys 36:221-2, 2010) `[PubMed record 19669422]`; its content was not read.

## 9. Numerics

Astrocyte, gap-junction and release groups: classical Runge-Kutta 4 (`rk4`), float32, $\Delta t$ = 0.05 ms (the neurons' step). SIC group: `exponential_euler`, float64. The median (A1) is computed once per step for all astrocytes with `std::nth_element`; it assumes a single-threaded build (the pipeline sets no OpenMP threads) `[CODE; SPEC: Block 10]`. Cost of the median against the mean: +5 % to +17 % wall time in a sandbox comparison `[SPEC, not measured on the cluster]`.

## 10. The SIC model against the experimental evidence collected for it

The repository holds a literature digest made for the two theory topics of the roadmap that concern the SIC (T1, its kinetic scheme; T2, the biology of astrocyte-mediated SICs): `docs/project/ts1_digest/TS1_SIC_evidence_digest.md`, 20 papers read in full on 2026-11-30, with one numerical check (`check_mg_block.py`). **Both topics are still open in the roadmap** (`specs/roadmap/ANN.yaml`): the study behind the SIC model has not been closed by the author. Tag `[DIGEST n]` = section n of that digest; its numbers were read there from PMC pages and PDFs, were **not** re-read here, and the digest itself asks that each be checked against the PDF before it is used as a constant. For the paper, the digest is the place to take the experimental numbers from; this table says what it implies for each assumption of sections 3 and 4.

| assumption of the model | what the digest reports | bearing on the paper |
|---|---|---|
| one calibration target (Kovacs & Pal 2017, mouse pedunculopontine slices, 1 mM magnesium) | amplitude, rise and decay of SICs differ several-fold between preparations, and the criteria defining an event differ between studies `[DIGEST 2, 12.1]` | the calibration reproduces one preparation, not a consensus SIC. Cultures, the system modelled, appear in the digest through Parpura & Haydon 2000 only, which gives no kinetics `[DIGEST 6]` |
| the current flows through NMDA receptors | SICs were abolished or strongly reduced by NMDA-receptor antagonists in the studies that tested it, and carried mainly by GluN2B-containing receptors in hippocampus, nucleus accumbens and thalamus; two spinal-cord studies disagree on the subunit `[DIGEST 3]` | supported; the subunit is region-dependent |
| magnesium block $B(V)$ of (A12): the Jahr-Stevens form at 1 mM, evaluated at the somatic $V_i$ | the form's half-blocking concentration follows the values of recombinant GluN2A-type receptors of one study over -115 to -15 mV and lies several-fold below those of GluN2D-type receptors `[DIGEST 5, computed there]`; against a review's value near -70 mV the form is a somewhat weaker block than GluN2A/2B receptors show `[DIGEST 12.5]`. In nucleus accumbens SIC amplitude grew less between -85 and -65 mV than the form predicts at 1 mM (magnesium condition to be confirmed in the PDF) `[DIGEST 5]` | a GluN2A/2B-type block, consistent with the dominant subunit; evaluating it at the somatic voltage may overstate how much a SIC grows with depolarisation |
| release is an event: one release at each upward crossing of $C_\Theta$ (A8) | in cultured astrocytes vesicular glutamate release after receptor stimulation is a brief burst of a few hundred milliseconds that stops while the agonist stays `[DIGEST 12.3, 12.6]`; in culture a small rise of astrocytic calcium above rest evoked SICs, with Hill coefficients of 2.1 to 2.7 `[DIGEST 6]`; how release follows neuronal activity is region-dependent (stimulus-locked in hippocampus and accumbens, integrating over tens of minutes in thalamus) `[DIGEST 6]` | the event form is supported; the threshold rule is one choice among region-dependent behaviours |
| a calcium rise above $C_\Theta$ always releases | one transgenic study found that agonist-evoked calcium rises restricted to astrocytes produced no SICs; another found that one receptor pathway evoked SICs and a second did not `[DIGEST 12.2, 6]` | contested in the literature: to be presented as a model assumption, not as established |
| no refractoriness of the SIC beyond the depletion of the gliotransmitter pool, which recovers with $1/\Omega_A$ = 1.67 s | in spinal cord an evoked SIC was depressed for up to 30 s after a previous one `[DIGEST 7]` | not in the model |
| every astrocyte is release-competent | in one study of rat dentate gyrus a minority of astrocytes carried vesicular glutamate transporters `[DIGEST 12.6]` | not in the model: every astrocyte releases (the contact gate of 01 acts on synapse-astrocyte links, not on release) |
| reach: the astrocyte's Delaunay neighbours among the neurons, about three partners, no distance cap | where SICs are synchronous in neighbouring neurons, the neurons lie within about 80-100 um and a domain holds two to four neurons `[DIGEST 8]` | the partner count is in that range and the median pair distance is 23-27 um; the model has no cap, and the longest pair of a network is about 190-220 um on average (01 section 8) |
| a SIC can make a neuron fire | SIC-evoked depolarisations triggered action potentials or bursts in three preparations `[DIGEST 9]` | consistent with the behaviour of 07 section 6 |

Papers the digest lists as **not** read include Jahr & Stevens 1990 and the anatomical papers on astrocyte territories `[DIGEST 10]`.
