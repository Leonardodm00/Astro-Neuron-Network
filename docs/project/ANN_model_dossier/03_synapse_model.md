# ANN model dossier 03 -- the synapse model (release with facilitation, depression and asynchronous release; cleft glutamate; bounded-Hill AMPA and NMDA receptors)

| Date | Change |
|---|---|
| 2026-12-18 | v1. Written from the repository at `main` 23bce19 (`ASD_fun_BD_cpp.py`: `Neuronal_Network`, `get_Synparam`; `HPC_single_run.py`: `build_and_run`, `Binomial_fun`), the project-knowledge report `New_Synapse_Model_Report.md`, Wang et al. 2016 and Doorn et al. 2025 (PubMed Central, full text), De Pitta's chapter 10 of *Computational Glioscience* (project knowledge, passage read). Checks: `scripts/check_model_numbers.py`. Kusick et al. 2020 and De Pitta & Brunel 2016 read in full text for the vesicle count and the cleft constants. |
| 2026-12-22 | Section 1, paragraph on asynchronous release: marked not intended, correction requested by the author (D-029); the commit that dropped the receptor drive named (97d8c5a). The equations of this file are unchanged: they describe the code on `main` and every campaign. |
| 2026-12-22 (12:47) | Section 1, paragraph on asynchronous release: the rule is decided (D-030: rule A, both receptors, both increments in a shared step, outright replacement); not implemented, nothing re-run. |
| 2026-12-22 (19:19) | Section 1, paragraph on asynchronous release: rule A is implemented on the branch `sci/async-receptors` (SPEC Blocks 26 and 27, D-032 to D-034, D-036, D-042), not yet on `main`; the box of x0 of the next full-model campaign is [0.01, 0.5] (D-031). Evidence: the smoke tests and the independent check of 2026-12-22 in the sandbox. |
| 2026-12-22 (22:38) | Rule A is on `main` (merge 462ffc3 of `sci/async-receptors`, the author's word, D-044), together with the astrocytes' default model of D-039; the 1 mark(s) of the row above say so. Evidence: the merge and the tests run on the merged branch. |
| 2026-12-22 (23:06) | Section 7: new entry on what the two half-activation constants are (doses in vesicles, not receptor affinities) and how the activation by one quantum compares with full texts read for the referee's point W5 (D-045); the two rows of section 5 point to it. No constant changed, nothing re-run. Evidence: `scripts/check_ec50_dose_response.py` (run 2026-12-22, its 4 checks pass) and the references added to file 08. Not read: the full text of Pankratov & Krishtal 2003. |

Tags are defined in `00_README_index.md`. Symbols: synapse index $s$; its presynaptic neuron $\mathrm{pre}(s)$ and postsynaptic neuron $\mathrm{post}(s)$; the spike times of $\mathrm{pre}(s)$ are $t_k$; $t_k^-$ and $t_k^+$ are the instants just before and just after the update at $t_k$; step $\Delta t$ = 0.05 ms.

Every synapse is excitatory and glutamatergic. The model has three stages per synapse $s$: presynaptic release (variables $x_s$, $u^{\mathrm{sr}}_s$, $u^{\mathrm{ar}}_s$), cleft glutamate (a fast pool $Y_{S,s}$ seen by the receptors and a slow pool $Y_{A,s}$ seen by the astrocyte), postsynaptic receptors (open fractions $r^{\mathrm{AMPA}}_s$, $r^{\mathrm{NMDA}}_s$). There is no synaptic delay, no long-term plasticity and no synaptic weight other than the two conductances shared by all synapses of a run `[CODE]`.

## 1. Presynaptic release

`Neuronal_Network`, lines 1045-1195 `[CODE]`. The scheme is the synchronous-plus-asynchronous release model of Wang et al. 2016 with deterministic synchronous release (their equations 6, 7, 9 and 10) `[FT: PMC4712311]`, an extension of the Tsodyks-Markram short-term-plasticity model; in Full mode the baseline release probability is modulated by the astrocyte as in De Pitta et al. 2011 (section 4).

**Between presynaptic spikes**, for each synapse $s$ and all $t$:

$$\frac{dx_s(t)}{dt} = \Omega_d \big(1 - x_s(t)\big) - q^{\mathrm{ar}}_s(t), \qquad \frac{du^{\mathrm{sr}}_s(t)}{dt} = -\Omega_f^{\mathrm{sr}}\, u^{\mathrm{sr}}_s(t), \qquad \frac{du^{\mathrm{ar}}_s(t)}{dt} = -\Omega_f^{\mathrm{ar}}\, u^{\mathrm{ar}}_s(t) \tag{S1}$$

Reading: $x_s \in [0, 1]$ is the fraction of releasable glutamate (code `x_S`); it recovers towards 1 at rate $\Omega_d$ (depression recovery, $\tau_D = 1/\Omega_d$) and is depleted by asynchronous release $q^{\mathrm{ar}}_s$ (S3). $u^{\mathrm{sr}}_s \in [0, 1]$ (code `usr`) is the release probability of the synchronous pathway; it decays to 0 at rate $\Omega_f^{\mathrm{sr}}$ (facilitation decay). $u^{\mathrm{ar}}_s$ (code `uar`, units 1/s) is the release probability **rate** of the asynchronous pathway, per vesicle per unit time; it decays at rate $\Omega_f^{\mathrm{ar}}$.

**At each presynaptic spike** $t_k$, in this order (the `on_pre` code):

$$\begin{aligned}
U_{0,s} &= U_0^{\mathrm{sr}} \quad \text{(Neuronal mode)}, \qquad U_{0,s} = \big(1 - \Gamma_{S,s}(t_k)\big) U_0^{\mathrm{sr}} + \alpha\, \Gamma_{S,s}(t_k) \quad \text{(Full mode)} \\
u^{\mathrm{sr}}_s &\leftarrow u^{\mathrm{sr}}_s + U_{0,s}\big(1 - u^{\mathrm{sr}}_s\big) \\
r^{\mathrm{sr}}_s &= u^{\mathrm{sr}}_s\, x_s \qquad \text{(released fraction, with the updated } u^{\mathrm{sr}}_s \text{ and the pre-spike } x_s) \\
x_s &\leftarrow x_s - r^{\mathrm{sr}}_s \\
u^{\mathrm{ar}}_s &\leftarrow u^{\mathrm{ar}}_s + U_0^{\mathrm{ar}}\big(U_{\max} - u^{\mathrm{ar}}_s\big)
\end{aligned} \tag{S2}$$

Reading: each spike raises the synchronous release probability by a fraction $U_{0,s}$ of what is left to 1 (facilitation), releases the fraction $r^{\mathrm{sr}}_s$ of the pool (code `r_Sr`), removes it from the pool (depression), and raises the asynchronous rate by a fraction $U_0^{\mathrm{ar}}$ of what is left to its ceiling $U_{\max}$. At a rested synapse ($u^{\mathrm{sr}}_s = 0$, $x_s = 1$) the first spike releases exactly $U_{0,s}$. $\Gamma_{S,s}$ is the activated fraction of presynaptic receptors bound by gliotransmitter (S12).

**Asynchronous release.** For each synapse $s$ and each step $n$:

$$n^{\mathrm{ar}}_{s,n} \sim \mathrm{Binomial}\Big(\big\lfloor x_s(t_n)/x_0 \big\rfloor,\ u^{\mathrm{ar}}_s(t_n)\, \Delta t\Big), \qquad q^{\mathrm{ar}}_s(t) = \frac{x_0\, n^{\mathrm{ar}}_{s,n}}{\Delta t} \ \text{ for } t \in [t_n, t_{n+1}) \tag{S3}$$

Reading: the pool holds $\lfloor x_s/x_0 \rfloor$ whole vesicles of size $x_0$ (the quantal size as a fraction of the pool: at most 5 vesicles at the nominal $x_0$ = 0.2); in one step each is released independently with probability $u^{\mathrm{ar}}_s \Delta t$. Dividing by $\Delta t$ turns the count into a rate, so that the integration of (S1) removes exactly $x_0 n^{\mathrm{ar}}_{s,n}$ from $x_s$ in that step (code: `r_Ar = x0*nar`, `nar = Binomial_fun(int(floor(x_S/x0)), uar*dt)/dt`). At the ceiling $U_{\max}$ = 0.5 /ms the per-vesicle probability per step is 0.025 `[OWN, arithmetic]`. `Binomial_fun` is an exact inverse-transform (BINV) sampler using one uniform draw per call, with Python, Cython and C++ implementations `[CODE: HPC_single_run.py lines 1019-1107]`.

**What asynchronous release does and does not do in this model** `[CODE; OWN reading -- to be confirmed by the authors as intended]`. It (i) depletes the pool $x_s$, shared with synchronous release; (ii) adds glutamate to both cleft pools continuously (S4, S5), so it reaches the astrocyte through $Y_{A,s}$. It does **not** open postsynaptic receptors at the time of release: the receptor variables are kicked only at presynaptic spikes (S8), where the Hill function reads the fast pool $Y_{S,s}$ including whatever asynchronous glutamate is left in it (clearance time constant 2 ms). The paper should not describe asynchronous release as producing asynchronous postsynaptic currents. **[corrected 2026-12-22]** Not intended: the author asks for the code to be corrected so that asynchronous release opens the receptors (D-029; handoff of 2026-12-22 from the paper project, which proposes the Hill increment of (S8) in every step with an asynchronous quantum). The linear scheme drove the receptors with asynchronous release (`ASN_fun_PRINCIPAL.py`: `dr_ampa/dt = -r_ampa/tau_decay_ampa + (rho * Y_T * r_Ar * Xi_ampa)`); commit 97d8c5a (2026-05-29), which introduced the Hill increment, removed that term `[REPO: git log -S on main 5ce9071]`, and `New_Synapse_Model_Report.md` does not list it among its deliberate omissions `[KB]`. The rule is not chosen yet; the four campaigns ran the behaviour described above, and the sentence before this mark holds for them. **[corrected 2026-12-22 (12:47)]** Decided (D-030): rule A (the Hill increment of S8 in every step with an asynchronous quantum), AMPA and NMDA, both increments when a quantum and a presynaptic spike share a step, outright replacement without a switch; the box of x0 is open. Not implemented yet. **[corrected 2026-12-22 (19:19)]** Implemented, not yet on `main` **[corrected 2026-12-22 (22:38), D-044: on `main` since the merge 462ffc3]**: rule A (D-030) is in `Neuronal_Network` of the three tracked copies that use the Hill scheme, on the branch `sci/async-receptors` (SPEC Block 26; on GitHub since 2026-12-22). In every time step in which a synapse releases at least one asynchronous quantum, its AMPA open fraction and its NMDA reservoir get the Hill increment of S8, read on the cleft concentration after the state update of that step; a quantum and a presynaptic spike in one step give both increments. Every run's records name the rule (`async_receptor_scheme` = `ruleA-v1-2026-12-22`, SPEC Block 27). A record without that key is the earlier behaviour only if its driver writes the key (Block 27, amendment 3, D-036: every driver in the repository does since 2026-12-22; the patcher names a folder whose driver does not as NO KEY); the four campaigns of 05 section 5 ran before the rule existed and ran the earlier behaviour. Checked in the sandbox: the smoke tests (rule A 55 checks, its record key 47, the patcher 77) and two independent checks by testers that wrote none of the code (`specs/test_reports/2026-12-22_1445_incremental.md` and `2026-12-22_1716_incremental.md` on the branch: PASS WITH ISSUES twice, the findings settled in D-036 and D-042); after the merge of the branch with `main` (the astrocytes' default model of D-039) the same tests pass on the merged code. The box of x0 for the campaign that follows `lcdup15_rho1700_full_f01` is [0.01, 0.5] (D-031); the registry's box is unchanged.

## 2. Cleft glutamate

For each synapse $s$ and all $t$ between spikes, and at each presynaptic spike $t_k$:

$$\frac{dY_{S,s}(t)}{dt} = -\Omega_c\, Y_{S,s}(t) + \rho\, Y_T\, q^{\mathrm{ar}}_s(t), \qquad Y_{S,s} \leftarrow Y_{S,s} + \rho\, Y_T\, r^{\mathrm{sr}}_s \ \text{ at } t_k \tag{S4}$$

$$\frac{dY_{A,s}(t)}{dt} = -\Omega_{A}^{\mathrm{clear}}\, Y_{A,s}(t) + \rho\, Y_T\, q^{\mathrm{ar}}_s(t), \qquad Y_{A,s} \leftarrow Y_{A,s} + \rho\, Y_T\, r^{\mathrm{sr}}_s \ \text{ at } t_k \tag{S5}$$

Reading: both pools (concentrations; the model's convention is mM) receive the same release, $\rho Y_T$ = 30 mM for a released fraction of 1 `[RUN: section A]`, and clear exponentially: the fast pool with $1/\Omega_c$ = 2 ms, the slow "spillover" pool with $1/\Omega_A^{\mathrm{clear}}$ = 30 ms. $Y_{S,s}$ drives the receptors of synapse $s$; $Y_{A,s}$ drives the astrocyte linked to synapse $s$ (04, equation A2). In Neuronal mode $Y_{A,s}$ is integrated and read by nothing. The split replaced a single cleft variable with a 25 ms clearance `[KB: New_Synapse_Model_Report.md section 4]`. The argument `Decay_type` of `Neuronal_Network` no longer selects anything `[CODE]`.

## 3. Postsynaptic receptors and currents

**Hill activation of the fast pool**, for receptor type $R \in \{\mathrm{AMPA}, \mathrm{NMDA}\}$ and any concentration $y \ge 0$:

$$H_R(y) = \frac{(y/\mathrm{EC50}_R)^{n_R}}{1 + (y/\mathrm{EC50}_R)^{n_R}} \in [0, 1) \tag{S6}$$

**Receptor kinetics**, for each synapse $s$ and all $t$ between spikes:

$$\frac{dr^{\mathrm{AMPA}}_s(t)}{dt} = -\frac{r^{\mathrm{AMPA}}_s(t)}{\tau^{\mathrm{AMPA}}_{\mathrm{decay}}}, \qquad \frac{dx^{\mathrm{NMDA}}_s(t)}{dt} = -\frac{x^{\mathrm{NMDA}}_s(t)}{\tau^{\mathrm{NMDA}}_{\mathrm{decay}}}, \qquad \frac{dr^{\mathrm{NMDA}}_s(t)}{dt} = \frac{x^{\mathrm{NMDA}}_s(t) - r^{\mathrm{NMDA}}_s(t)}{\tau^{\mathrm{NMDA}}_{\mathrm{rise}}} \tag{S7}$$

and at each presynaptic spike $t_k$, after the release of (S2) and (S4), with $Y_{S,s}(t_k^+)$ the fast pool just after the release:

$$r^{\mathrm{AMPA}}_s \leftarrow r^{\mathrm{AMPA}}_s + H_{\mathrm{AMPA}}\big(Y_{S,s}(t_k^+)\big)\big(1 - r^{\mathrm{AMPA}}_s\big), \qquad x^{\mathrm{NMDA}}_s \leftarrow x^{\mathrm{NMDA}}_s + H_{\mathrm{NMDA}}\big(Y_{S,s}(t_k^+)\big)\big(1 - x^{\mathrm{NMDA}}_s\big) \tag{S8}$$

Reading: each spike moves the AMPA open fraction a fraction $H_{\mathrm{AMPA}}$ of the way to 1 (instantaneous rise), then it decays with $\tau^{\mathrm{AMPA}}_{\mathrm{decay}}$. For NMDA the kick goes into a slow reservoir $x^{\mathrm{NMDA}}_s$ (code `x_r_nmda`, decay 100 ms) and the open fraction $r^{\mathrm{NMDA}}_s$ follows it with a 2 ms rise. All three variables stay in [0, 1] whatever the input rate: the increment $x \to H + (1 - H)x$ is a convex combination `[KB: New_Synapse_Model_Report.md section 5.2]`. The Hill term is written out inside `on_pre` because the named subexpressions `H_ampa`, `H_nmda` evaluate to 0 there in Brian2 2.10.1; they remain in the equations for monitoring only `[CODE, comment at line 1226]`.

**Summation and currents.** For each neuron $i$ and all $t$, with $\mathcal S_i = \{s : \mathrm{post}(s) = i\}$:

$$R^{\mathrm{AMPA}}_i(t) = \sum_{s \in \mathcal S_i} r^{\mathrm{AMPA}}_s(t), \qquad R^{\mathrm{NMDA}}_i(t) = \sum_{s \in \mathcal S_i} r^{\mathrm{NMDA}}_s(t) \tag{S9}$$

$$I_{\mathrm{AMPA},i}(t) = g_{\mathrm{AMPA}}\, R^{\mathrm{AMPA}}_i(t)\, \big(V_i(t) - E_{\mathrm{AMPA}}\big) \tag{S10}$$

$$I_{\mathrm{NMDA},i}(t) = g_{\mathrm{NMDA}}\, R^{\mathrm{NMDA}}_i(t)\, \big(V_i(t) - E_{\mathrm{NMDA}}\big)\, B\big(V_i(t)\big), \qquad B(V) = \frac{1}{1 + \exp(-0.062\, V/\mathrm{mV})/3.57} \tag{S11}$$

Reading: the open fractions of all input synapses of neuron $i$ add without bound across synapses (code `r_ampa_tot`, `r_nmda_tot`, Brian2 `(summed)` variables); $g_{\mathrm{AMPA}}$ and $g_{\mathrm{NMDA}}$ are the conductances of one fully open synapse and are parameters of the neuron group, the same for all neurons of a run. Currents are inward-negative ($V_i < 0 = E$). $B(V)$ is the voltage-dependent magnesium block in the form of Jahr and Stevens 1990, with the constants of 1 mM extracellular magnesium `[TXT; the 1990 paper was not re-read: 08 section 2]`; $B(-60\ \mathrm{mV})$ = 0.0796, $B(-40\ \mathrm{mV})$ = 0.230 `[RUN: section A]`. A summed variable is updated before the synapses' state in each step, so the current at step $n$ uses the open fractions of step $n - 1$ `[SPEC: Block 12]`.

## 4. Astrocytic modulation of release (Full mode only)

For each synapse $s$ and all $t$:

$$\frac{d\Gamma_{S,s}(t)}{dt} = O_G\, G_{A,s}^{\mathrm{syn}}(t)\, \big(1 - \Gamma_{S,s}(t)\big) - \Omega_G\, \Gamma_{S,s}(t) \tag{S12}$$

Reading: $\Gamma_{S,s} \in [0, 1]$ is the fraction of presynaptic receptors of synapse $s$ activated by gliotransmitter; $G_{A,s}^{\mathrm{syn}}(t)$ is the extracellular gliotransmitter concentration at synapse $s$, the sum of $G_{A,a}(t)$ over the astrocytes linked to $s$ (at most one under the nearest-astrocyte rule; 0 for an unlinked synapse); binding at rate $O_G$, unbinding at rate $\Omega_G$. It enters release only through $U_{0,s}$ in (S2): $\alpha$ (code `alpha_syn`) is the release probability at full receptor activation, so gliotransmission raises release where $\alpha > U_0^{\mathrm{sr}}$ and lowers it where $\alpha < U_0^{\mathrm{sr}}$. Both equations are those of De Pitta's gliotransmission model `[KB: Computational Glioscience ch. 10, eqs 10.13-10.14, passage read]`, first published in De Pitta et al. 2011.

At the nominal point one gliotransmitter release saturates the receptors: with $G_{A}$ jumping by $G_0$ = 78 uM and cleared at $\Omega_e$ = 5 /s, $\Gamma_S$ rises to $1 - e^{-E}$ with $E = O_G G_0/\Omega_e$ = 23.4, i.e. to 1 within numerical precision, and then decays with $1/\Omega_G$ = 120 s `[RUN: section A; OWN: the formula neglects the unbinding during the rise]`. The pathway therefore acts as a long-lasting switch of the linked synapses from $U_0^{\mathrm{sr}}$ to $\alpha$ (network consequences: 07 section 7).

## 5. Parameters

| symbol | code name | nominal | unit | status | basis |
|---|---|---|---|---|---|
| $U_0^{\mathrm{sr}}$ | `U_0_sr` | 0.15 | -- | registry axis 7, box [0.01, 0.7] log | inherited De Pitta value `[KB: New_Synapse_Model_Report.md section 3.1]`; box set by the author 2026-11-03 |
| $\Omega_f^{\mathrm{sr}}$ | `Omega_f_sr` | 2 | 1/s | registry axis 8 | project choice |
| $\Omega_d$ | `Omega_d` | 2 | 1/s | registry axis 10 | project choice |
| $U_0^{\mathrm{ar}}$ | `U_0_ar` | 0.003 | -- | registry axis 5 | inside the range [0, 0.005] of "U asyn" in Doorn et al. 2025, Table 1 `[FT]` |
| $U_{\max}$ | `U_max` (`Umax`) | 0.5 | 1/ms | registry axis 6 | 0.5 /ms in Doorn et al. 2025, Table 1 `[FT]` |
| $\Omega_f^{\mathrm{ar}}$ | `Omega_f_ar` | 1.42857 | 1/s | registry axis 9 | = 1/(0.7 s); 700 ms in Doorn et al. 2025, Table 1 `[FT]` |
| $x_0$ | `x0` | 0.2 | -- | registry axis 17 | project choice |
| $\alpha$ | `alpha_syn` | 1 | -- | registry axis 11 (not read in Neuronal mode) | project choice |
| $O_G$ | `O_G` | 1.5 | 1/(uM s) | registry axis 18 (Full) | code of De Pitta & Brunel 2016 `[KB: astrocyte_models.py]` |
| $\Omega_G$ | `Omega_G` | 0.00833 | 1/s | registry axis 19 (Full) | = 0.5/(60 s), same source |
| $\mathrm{EC50}_{\mathrm{AMPA}}$ | `EC50_ampa` | 8.6 | mM | registry axis 2; fixed in all four campaigns | Pankratov & Krishtal 2003 value 27.2 mM rescaled by 0.315 `[KB: report section 7.1]`. **[note 2026-12-22 (23:06)]** a dose of 3.44 vesicles, not a receptor affinity (section 7) |
| $\mathrm{EC50}_{\mathrm{NMDA}}$ | `EC50_nmda` | 3.0 | mM | registry axis 3; fixed in all four campaigns | 9.5 mM rescaled by 0.315 `[KB: same]`. **[note 2026-12-22 (23:06)]** a dose of 1.20 vesicles, not a receptor affinity (section 7) |
| $n_{\mathrm{AMPA}}$, $n_{\mathrm{NMDA}}$ | `n_ampa`, `n_nmda` | 1.4, 1.9 | -- | fixed constants | Pankratov & Krishtal 2003 `[KB: report section 5.1]` |
| $g_{\mathrm{AMPA}}$, $g_{\mathrm{NMDA}}$ | `g_ampa`, `g_nmda` | 0.3, 0.3 | nS | registry axes 14, 15 | inside Doorn's ranges [0.05, 1] and [0, 1] nS `[FT]` |
| $\rho$ | `rho` | 0.005 | -- | fixed | vesicle-to-cleft volume ratio, code of De Pitta & Brunel 2016 (`rho_c`) `[KB]`; the same value, 0.005, in that paper's Table 1 `[FT: PMC4852535]` |
| $Y_T$ | `Y_T` | 6000 | mM | fixed (per-synapse parameter, never changed) | 12 docked vesicles x 500 mM `[KB: report section 3.1]`. Kusick et al. 2020 report medians of 10, 12 and 11 docked vesicles per reconstructed active zone of unstimulated cultured mouse hippocampal synapses in 1.2, 2 and 4 mM external calcium, and speak of about 10 docking sites per active zone `[FT: PMC8054220]`: 12 is the 2 mM value. The 500 mM per vesicle is the total vesicular glutamate concentration of De Pitta & Brunel 2016, Table 1 `[FT: PMC4852535]` |
| $\Omega_c$ | `Omega_c` | 500 | 1/s | fixed | 2 ms cleft clearance `[KB: report section 4]`. De Pitta & Brunel 2016 use one cleft pool with a clearance time of 25 ms (Table 1) `[FT: PMC4852535]`; the two pools of 2 ms and 30 ms are this project's design |
| $\Omega_A^{\mathrm{clear}}$ | `Omega_Aclear` | 33.3 | 1/s | fixed | 30 ms spillover clearance `[KB: report section 4]` |
| $\tau^{\mathrm{AMPA}}_{\mathrm{decay}}$ | `tau_decay_ampa` | 5 | ms | fixed | `[CODE]` |
| $\tau^{\mathrm{NMDA}}_{\mathrm{rise}}$, $\tau^{\mathrm{NMDA}}_{\mathrm{decay}}$ | `tau_rise_nmda`, `tau_decay_nmda` | 2, 100 | ms | fixed | 2 ms and 100 ms also in Doorn et al. 2025, Table 1 `[FT]` |
| $E_{\mathrm{AMPA}}$, $E_{\mathrm{NMDA}}$ | `E_ampa`, `E_nmda` | 0, 0 | mV | fixed | `[CODE]` |

The rescaling 0.315 is $\kappa/\mu$: the model delivers $\kappa = \rho \times 500$ mM = 2.5 mM of cleft glutamate per vesicle, while the molecule-count convention of Pankratov & Krishtal gives $\mu \approx$ 7.93 mM per vesicle; their half-activation concentrations are divided by $\mu/\kappa$ = 3.17 so that half-activation is reached after the same number of vesicles `[KB: report section 7.1; the 2003 paper itself was not re-read here]`.

**Constants defined in `get_Synparam` that no equation of the pipeline reads** (do not cite them as model parameters) `[CODE]`: `E_Iper` (80 % excitatory), `tau_ampa`, `taus_nmda`, `taux_nmda` and their `_std`, `alpha_nmda`, `tau_d`, `U`, `STF`, `tau_f`, `w`, `tau_rise_ampa`, `G_sic`, `tau_sic_r`, `tau_sic`, the spike-timing-dependent-plasticity block (`Cpre`, `Cpost`, `Theta_d`, `Theta_p`, `gamma_d`, `gamma_p`, `W_0`, `tau_w`, `D`, `beta`, `b`), `slope`, `intercept`, `sigma_A`. The `synapse_type` argument ('facilitating' in the pipeline) selects an empty branch and changes nothing.

## 6. Numbers at the nominal point

`[RUN: section D]`, a rested synapse ($x_s = 1$, $u^{\mathrm{sr}}_s = 0$, empty cleft), first presynaptic spike, registry nominal values:

| quantity | value |
|---|---|
| released fraction $r^{\mathrm{sr}}_s$ | 0.15 |
| jump of $Y_{S,s}$ and $Y_{A,s}$ | 4.5 mM |
| $H_{\mathrm{AMPA}}$(4.5 mM), the AMPA open fraction after the spike | 0.288 |
| $H_{\mathrm{NMDA}}$(4.5 mM), the jump of the NMDA reservoir | 0.684 |
| peak NMDA open fraction, reached 7.98 ms after the spike | 0.631 |
| peak AMPA current at -60 mV ($g_{\mathrm{AMPA}}$ 0.3 nS) | -5.18 pA |
| peak NMDA current at -60 mV ($g_{\mathrm{NMDA}}$ 0.3 nS, magnesium block 0.0796) | -0.90 pA |

With $Y_T$ = 12 vesicles the nominal $U_0^{\mathrm{sr}}$ = 0.15 corresponds to 1.8 vesicles per spike at rest; the synapse report recommended $U_0^{\mathrm{sr}}$ = 0.083 (one vesicle per spike) and that recommendation was **not** adopted in the registry, whose nominal stayed 0.15 `[KB: report sections 3.1 and 9; CODE: NOMINAL_PARAMS]`.

## 7. Provenance of the design and what was validated

- **Release**: equations (S1)-(S3) match Wang et al. 2016, equations 6, 7, 9, 10, with $\Omega_f^{\mathrm{sr}} = 1/\tau_{sr}$, $\Omega_f^{\mathrm{ar}} = 1/\tau_{ar}$ `[FT: PMC4712311]`. Their final model also makes synchronous release and replenishment stochastic; this model keeps synchronous release deterministic. Doorn et al. 2025 state that their network model follows the Markram-Tsodyks model with the extension by "Wang et al." for asynchronous release `[FT: PMC12092834]`; the reference list is not part of the text retrieved, so that this is Wang et al. 2016 is an identification by content, not by reference number `[OWN]`. Reference: Wang T, Yin L, Zou X, Shu Y, Rasch MJ, Wu S (2016) Front Comput Neurosci 9:153, [doi:10.3389/fncom.2015.00153](https://doi.org/10.3389/fncom.2015.00153).
- **Receptors**: the saturating-increment Hill scheme (S6)-(S8) is this project's own design (2026-05), documented with its alternatives in `New_Synapse_Model_Report.md`: a linear receptor scheme was unbounded (open fraction above 1 at the first spike with $Y_T$ = 6000 mM), a plain relaxation cascade under-activated NMDA by about 50 times, the chosen form is bounded by construction `[KB]`. Its numerical validation (peak open fractions at 1-100 Hz; comparison with the dose-response curves of Pankratov & Krishtal 2003) was run with standalone scripts `syn_test.py` and `cmp.py`, which are not in the repository `[KB; not re-run here]`.
- **What $\mathrm{EC50}_{\mathrm{AMPA}}$ and $\mathrm{EC50}_{\mathrm{NMDA}}$ are, and how one quantum's activation compares with the literature [added 2026-12-22 (23:06), for the referee's point W5; `[LOG: D-045]`]**.
  - *What they are.* At each release the code adds the released glutamate to $Y_S$ and then adds $H_R(Y_S)\,(1 - r)$ to the open fraction (AMPA) or to the reservoir (NMDA), at once: the Hill function is evaluated on the value of $Y_S$ just after the release, and no binding is integrated over time `[CODE: ASD_fun_BD_cpp.py at main 603f396, on-pre code]`. One vesicle adds $\rho\,C_{ves}$ = 0.005 x 500 mM = 2.5 mM to $Y_S$ `[KB: report section 7.1]`. The two constants are therefore doses: the release that gives half of the largest possible increment is 8.6/2.5 = 3.44 vesicles for AMPA and 3.0/2.5 = 1.20 vesicles for NMDA, written in the model's concentration unit `[RUN-EC50: A]`. The report took them as 3.43 and 1.19 vesicles of 3000 molecules from the dose-response curves of Pankratov & Krishtal 2003 (their Fig. 6, transporter density 0.5 mM) `[KB: report section 7.1; the paper's full text has not been read]`. They are not the concentrations at which the receptors are half-activated by a concentration step, and a comparison with those concentrations compares two different quantities `[OWN]`.
  - *Increments at the nominal values* `[RUN-EC50: A]`: on an empty cleft, 1, 2 and 3 vesicles give $H_{\mathrm{AMPA}}$ = 0.151, 0.319, 0.452 and $H_{\mathrm{NMDA}}$ = 0.414, 0.725, 0.851 of the largest increment.
  - *Half-activation by a concentration step* (glutamate, peak response to rapid application, recombinant rat receptors): 0.4 to 7.7 uM across the NMDA receptor subtypes (GluN1/2A 1.8-7.7, GluN1/2B 0.9-4, GluN1/2C 1.0, GluN1/2D 0.4), 450 to 1970 uM for the AMPA receptor homomers GluA1 to GluA4, some of these values predicted from rate constants (GluA4-flop, recorded in cyclothiazide in oocytes, 56 uM) `[FT: PMC8626789, Hansen et al. 2021, Table 1]`; 482 +- 196 uM for AMPA receptors of hippocampal neurons as listed in Table 2 of Diamond & Jahr 1997, which gives Patneau & Mayer 1990 as its source `[FT-web; the primary: abstract only]`.
  - *Glutamate in the cleft after one vesicle* (cultured hippocampal neurons): peak 1.1 mM, decay time constant 1.2 ms, confidence ranges 1.0-1.5 mM and 0.7-2.0 ms (Clements et al. 1992) `[FT-web]`; peak 1.5 mM with 0.4 ms, or two components of 3.2 mM with 0.1 ms and 0.525 mM with 1.0 ms (Diamond & Jahr 1997, room temperature) `[FT-web]`. The model's $Y_S$ after one vesicle is 2.5 mM decaying with 2 ms (section 5).
  - *Activation by one quantum, AMPA receptors* (cultured hippocampal neurons, room temperature): the median miniature current is 0.41 of the saturating response to a 1 ms iontophoretic glutamate pulse at the same synapse (slope 0.41, r = 0.99, n = 11 in the text and 10 in the legend of their Fig. 4E; the 95th percentile 0.90) and the same conclusion, receptors far from saturation, holds for CA3-CA1 synapses in slices (Liu, Choi & Tsien 1999) `[KB: VariabilitSlices.pdf, whole text read]`; 39 % of the channels are open at the peak of the modelled miniature current against a measured maximal open probability of 0.57, "about two-thirds" of the receptors activated (Diamond & Jahr 1997) `[FT-web]`. The model's value is 0.151. With $n_{\mathrm{AMPA}}$ = 1.4, an activation of 0.41 by one vesicle corresponds to a half-activation dose of 1.30 vesicles (3.24 mM in the model's unit) and one of 0.39/0.57 = 0.684 to 0.58 vesicles (1.44 mM) `[RUN-EC50: C]`.
  - *Activation by one quantum, NMDA receptors*: 97 % of the channels bind two glutamate molecules after one vesicle, with binding and unbinding rates of 5 /(uM s) and 5 /s per site (Clements et al. 1992, cultures) `[FT-web]`; an occupancy of about 40 %, with earlier estimates of 30-60 % (Nimchinsky et al. 2004, slices of 16-18-day-old rats, 30 C) `[FT-web]`; the AMPA and NMDA components of miniature currents at single synapses co-vary (pooled r = 0.91), from which neither receptor type is saturated by one quantum (McAllister & Stevens 2000, cultures, 23-25 C) `[FT-web]`; in a Monte Carlo model with subunit-specific kinetics at 33 C, the probability that a receptor opens after one vesicle of 2000 molecules is 0.73 (NR2A) and 0.25 (NR2B), 0.87 and 0.52 after two (Santucci & Raghavachari 2008) `[FT: PMC2563690]`. The model's value is 0.414 for one vesicle and 0.725 for two (ratio 1.75). The two-to-one ratios of that Monte Carlo model, 1.19 and 2.08, correspond with $n_{\mathrm{NMDA}}$ = 1.9 to half-activation doses of 0.51 vesicles (1.28 mM) and 1.60 vesicles (4.00 mM) `[RUN-EC50: D]`; a vesicle there holds 2000 molecules, in the source of the model's constants 3000 `[KB: report section 7.1]`, so the correspondence is approximate `[OWN]`.
  - *Why a concentration-step value cannot be put into (S6)* `[RUN-EC50: B, E]`: with the rates above, a receptor with two independent sites is half doubly-occupied at equilibrium at 2.41 uM, but by a transient $c_0 e^{-t/\tau}$ only when $c_0$ = 0.215 mM for $\tau$ = 1.2 ms (0.627 mM for 0.4 ms, 0.132 mM for 2 ms): 89, 260 and 55 times more, because binding is limited by the time the glutamate stays. In the model's increment, which has no such time, 482 uM for AMPA gives 0.909 of the largest increment for one vesicle and 0.9 to 7.7 uM for NMDA give 1.000: every release would saturate both receptor types, against the two measurements above.
  - *Where this leaves the two constants* `[OWN]`: the NMDA value (0.414 per vesicle) lies inside what was read (about 40 % in slices; between the NR2A-like and NR2B-like doses of the Monte Carlo model; below the 97 % of Clements et al. 1992). The AMPA value (0.151 per vesicle) is 2.7 and 4.5 times below the two measurements in cultured hippocampal neurons (0.41, 0.684) `[RUN-EC50: C]`, which correspond to 3.24 and 1.44 mM in the model's unit, against the nominal 8.6 mM. Nothing was changed: the question is put to the author (00, section 8), and the full text of Pankratov & Krishtal 2003, the source of both constants, has still not been read.
- **What the model deliberately leaves out** `[KB: report section 8]`: the fast transient vesicle docking of Kusick et al. 2020 (10-14 ms); explicit glutamate diffusion and uptake (transporter density enters only through EC50); recruitment of extrasynaptic NMDA receptors by spillover.
- **In Neuronal mode the two code versions of campaigns n01 and n02 build identical neuron and synapse groups** (equations, threshold, reset, on-pre code and all 76 namespace constants) `[handoff of 2026-12-12, section 3, RUN there]`.

## 8. Numerics

Synapse state in float32, integration `exponential_euler` (`clock-driven`), $\Delta t$ = 0.05 ms; `on_pre` applied in the step of the presynaptic spike, no delay `[CODE]`. The asynchronous draw consumes one uniform random number per synapse per step whenever $\lfloor x_s/x_0 \rfloor > 0$ and $u^{\mathrm{ar}}_s \Delta t > 0$, and none otherwise `[CODE]`.
