# ANN model dossier 00 -- index: what the neuron-astrocyte network model is, where each fact is, and what the paper must not get wrong

| Date | Change |
|---|---|
| 2026-12-18 | v1. Dossier created at the author's request for the project in which the paper is written (decision D-021): nine files and a check script, written from the repository `Leonardodm00/Astro-Neuron-Network` at `main` 23bce19 (2026-12-16), `specs/SPEC.md`, the decision log, the handoffs, project knowledge and the literature (see file 08 for what was read). Scope fixed by the author: the model as it runs now with a table of what differed per campaign, the virtual-MEA readout, the validation record. |
| 2026-12-22 (16:25) | Item 5 of the list of points for the author: what the choice of the calcium set does to the releases. Evidence: SPEC section 8, last item. |
| 2026-12-22 (17:00) | Item 5 again: the exogenous IP3 flux. Evidence: SPEC section 8, last item. |
| 2026-12-22 | Section 7 (items 2 and 4) and section 8 (two rows) marked: the author asks for the asynchronous-release behaviour to be corrected (D-029) and decides to add inhibition (D-028). Neither is implemented: the model described in this dossier, and every campaign, is unchanged. Evidence: the user's messages of 2026-12-22; the handoff from the paper project; `git log -S` on `main` 5ce9071. |
| 2026-12-22 (17:01) | **The model changed.** The astrocytes' defaults are now the FM calcium set, no exogenous IP3 flux and $O_N$ on [0.001, 0.1] (D-039, SPEC Block 29): section 4 (astrocyte row and the count of axes), section 7 (items 5, 6, 9, 15), section 8 (a new row). Every campaign run so far had the former astrocytes, which files 04 and 05 keep describing beside the new default. Evidence: the author's message of 17:01; the runs of SPEC Block 29. |
| 2026-12-22 (12:47) | Section 7 (item 4) and section 8 (one row): the rule is decided (D-030: rule A, both receptors, both increments in a shared step, outright replacement); not implemented, nothing re-run. |
| 2026-12-22 (19:19) | Section 7 (item 4) and section 8 (one row): rule A is implemented on the branch `sci/async-receptors` (SPEC Blocks 26 and 27, D-032 to D-034, D-036, D-042), not yet on `main`; the box of x0 of the next full-model campaign is [0.01, 0.5] (D-031). Evidence: the smoke tests and the independent check of 2026-12-22 in the sandbox. |
| 2026-12-22 (22:38) | Rule A is on `main` (merge 462ffc3 of `sci/async-receptors`, the author's word, D-044), together with the astrocytes' default model of D-039; the 2 mark(s) of the row above say so. Evidence: the merge and the tests run on the merged branch. |
| 2026-12-22 (23:06) | Section 7, new item 18, and section 8, one new row: the two half-activation constants of the receptors are doses in vesicles, not receptor affinities, and the AMPA one gives a smaller activation per quantum than two measurements (03 section 7; the referee's point W5, D-045). A second check script, `scripts/check_ec50_dose_response.py`, with its output; two tags added (section 3). No statement about the model's equations or values changed. Evidence: that script's run of 2026-12-22 (4 checks pass) and the references added to file 08. |
| 2026-12-23 | Section 7, item 18, and section 8, the row on the two constants, marked with what was read on neocortical synapses, cultured cortical neurons and hiPSC-derived neurons (03 section 7, new sub-entry). The check script has a section I and 9 checks; its row in section 2 and its tag in section 3 marked. No statement about the model changed. Evidence: the texts added to file 08 and that script's run of 2026-12-23. |
| 2026-12-22 (23:20) | Section 7, item 18, and section 8, the row on the two constants, marked: their source has been read (doses in molecules; the report's millimolar values are a conversion), with Mainen et al. 1999 and Raghavachari & Lisman 2004 (03 section 7, last sub-entry). The check script now has sections A-H and 8 checks; a tag `[PDF]` added. No statement about the model's equations or values changed. |

## 1. What this is and how to use it

A reference for writing the Methods (and the model-related Results and limitations) of the paper on the neuron-astrocyte network framework. It states the model **as implemented**, equation by equation, with every parameter, its value and its source, every known deviation from the cited literature, what was validated and what is open. It is written to be searched: each file opens on a changelog, sections are named by their object, equations are numbered per file (N = neuron, S = synapse, A = astrocyte, T = topology, R = readout), and every statement carries a tag saying what it rests on (section 3).

Three rules for whoever writes from it:
1. Quote equations and values from files 01-06, not from the code comments or older reports: several of those are stale or mis-attributed (file 08, section 3).
2. A statement tagged `[NOT VERIFIED]`, `[OWN]` or listed in section 8 below is not yet a fact of the paper.
3. Numbers from the literature may be quoted through this dossier only where file 08 marks the source as read (classes FT and KB passage).

**Not covered here** (other project, other documents): the simulation-based inference itself (training, summary features, posteriors, results on recordings), the experimental recordings and their processing, campaign operations on the cluster. Pointers in section 9.

## 2. Files

| file | content | use it for |
|---|---|---|
| `00_README_index.md` | this index; the model in one table; simulator, numerics, randomness; caveats; open decisions | orientation, Methods overview |
| `01_network_architecture.md` | populations and modes, geometry, wiring rule, bouton placement, synapse-astrocyte links and the contact gate, gap junctions, SIC pairs, topology statistics, levels of randomness | Methods: network construction |
| `02_neuron_model.md` | CAdEx neuron with noise, quenched bias and refractory hold: equations N1-N6, parameters, literature and deviations, what the neuron lacks | Methods: neuron model |
| `03_synapse_model.md` | release with facilitation, depression and asynchronous release; two cleft pools; bounded-Hill AMPA and NMDA receptors; astrocytic modulation: equations S1-S12, parameters, nominal-point numbers | Methods: synapse model |
| `04_astrocyte_gliotransmission_SIC.md` | astrocyte calcium model, gap-junction coupling, gliotransmitter release, presynaptic route, slow inward current, initial state: equations A1-A12, parameters, literature and deviations, the SIC against experimental evidence | Methods: astrocyte model and neuron-glia coupling |
| `05_parameters_and_campaign_settings.md` | the 38-axis parameter registry, scale and inference coordinate, fixed constants, what each of the four campaigns varied and over which ranges, run settings and counts | Methods: parameters and priors; supplementary tables |
| `06_virtual_MEA_readout.md` | what a run stores; rate and burst summaries; the virtual electrode array (signal model, detection, defaults); firing-rate traces | Methods: simulated recordings and analysis |
| `07_validation_record.md` | what was tested and how, the four defects found and fixed, calibration results, behaviour at campaign scale, open items | Methods: verification; limitations |
| `08_references_and_attributions.md` | each reference with identifiers, what the model takes from it, whether it was read; wrong or unresolved citations of the code; attribution owed | reference list |
| `scripts/check_model_numbers.py` | standalone script recomputing the derived numbers quoted in files 01-06 (sections A-I); `scripts/check_model_numbers_output.json` is its output of 2026-12-18 | re-checking a number |
| `scripts/check_ec50_dose_response.py` | standalone script for 03 section 7: the model's increments per vesicle, the binding of two glutamate molecules during a brief transient, and the half-activation doses implied by published activations per quantum (sections A-E, 4 checks) **[corrected 2026-12-22 (23:20)]** sections A-H, 8 checks, with the constants as given by their source, two releases 10 ms apart and the dose implied by a third model; `scripts/check_ec50_dose_response_results.json` is its output of 2026-12-22. **[corrected 2026-12-23]** sections A-I, 9 checks (I: the candidate values against the summation of several vesicles at one synapse and the two-release measurement); the JSON is its output of 2026-12-23. Run: `python3 docs/project/ANN_model_dossier/scripts/check_ec50_dose_response.py` (NumPy, SciPy; writes the JSON into the current directory) | re-checking a number of 03 section 7 |
| `scripts/registry_table_from_code.md`, `scripts/campaign_axes_table.md` | the registry table as dumped from the code and the per-campaign axis table as generated | source of the tables in file 05 |

Run the check (about 10 s; needs numpy, scipy, pandas, brian2 and the plotting imports of the model module):

```bash
python3 docs/project/ANN_model_dossier/scripts/check_model_numbers.py --repo . --out /tmp/ann_check
```

## 3. Tags

| tag | the statement rests on |
|---|---|
| `[CODE]`, `[CODE: file or function]` | the repository's code at `main` 23bce19, read for this dossier |
| `[SPEC: Block n]`, `[SPEC: section n]` | `specs/SPEC.md`, the project's specification and record of sandbox studies |
| `[LOG: D-nnn]` | a decision of the author in `docs/project/ANN_decisions_and_ideas_log.md` |
| `[REPORT 2026-11-13]` | the independent integration-test report `specs/test_reports/2026-11-13_2146_full.md` |
| `[handoff of <date>]` | a handoff document under `docs/project/`; "RUN there" = computed for that handoff, not re-run here |
| `[KB: file]` | a document in the project's knowledge; "passage read" = the passage of a paper's PDF read for this dossier |
| `[FT: PMC id]` | full text retrieved from PubMed Central through the PubMed connector for this dossier |
| `[PubMed record n]` | the PubMed record only (identity of a paper), content not read |
| `[DIGEST n]` | section n of `docs/project/ts1_digest/TS1_SIC_evidence_digest.md` (papers read in full on 2026-11-30, not re-read here) |
| `[THEORY.md section n]` | `hpc/MEA Traces/THEORY.md`, the mathematical note of the virtual MEA |
| `[RUN: section X]` | computed for this dossier by `scripts/check_model_numbers.py`, section X |
| `[RUN-EC50: X]` | computed by `scripts/check_ec50_dose_response.py`, section X (2026-12-22); section I and the JSON as it stands, 2026-12-23 |
| `[FT-web]` | full text read through the web fetch tool on 2026-12-22 (class "FT (web)" of file 08, section 1): check the number against the PDF before the paper quotes it |
| `[PDF]` | read in the article's PDF supplied by the author in the chat of 2026-12-22 (class "PDF (author)" of file 08, section 1) |
| `[CLUSTER]` | measured on the cluster by the author's runs, as recorded in the document cited next to it |
| `[TXT]` | textbook-level knowledge stated from memory |
| `[OWN]` | reasoning of the writer of this dossier (Claude), not checked against a source |
| `[NOT VERIFIED]` | could not be verified here; do not use without checking |

"Sandbox" = a small-network run made in a cloud session of the project, recorded in the SPEC or the log.

## 4. The model in one table

A two-dimensional culture patch of $N_n$ point neurons and, in the full model, $N_a$ point astrocytes, simulated for 180 s. One compiled Brian2 program per network; every one of the 38 registry parameters is set per run.

| component | what it is | equations | free parameters (registry axes) | file |
|---|---|---|---|---|
| neuron | conductance-based adaptive exponential integrate-and-fire (CAdEx): leak, exponential spike initiation, a voltage-gated adaptation conductance with a spike-triggered increment; white membrane noise; a quenched per-neuron bias current; reset and voltage hold for 3 ms after a spike. All neurons excitatory and identical in parameters | N1-N6 | $\sigma$, $\bar g_A$, $\tau_A$, $\delta g_A$, $V_A$, $\Delta_A$, $V_R$, $I_{\mathrm{inj}}$, $C_m$ (9); $\Delta_T$, $V_T$, $g_L$ frozen | 02 |
| synapse | glutamatergic; deterministic synchronous release with facilitation and depression plus stochastic (binomial) asynchronous release from the same resource; released glutamate enters a fast cleft pool (receptors) and a slow pool (astrocyte); AMPA and NMDA receptors as saturating Hill increments at each presynaptic spike, NMDA with magnesium block; no delay, no long-term plasticity | S1-S11 | $U_0^{\mathrm{sr}}$, $U_0^{\mathrm{ar}}$, $U_{\max}$, $\Omega_f^{\mathrm{sr}}$, $\Omega_f^{\mathrm{ar}}$, $\Omega_d$, $x_0$, $\mathrm{EC50}_{\mathrm{AMPA}}$, $\mathrm{EC50}_{\mathrm{NMDA}}$, $g_{\mathrm{AMPA}}$, $g_{\mathrm{NMDA}}$ (11) | 03 |
| astrocyte | glutamate receptors -> IP3 -> calcium-induced calcium release (four variables), IP3 exchange with neighbours through nonlinear gap junctions **[corrected 2026-12-22: until then also an exogenous IP3 flux towards a set-point, in every astrocyte of every campaign run so far; off by default now, D-039]** | A1-A7 (A4: the former model only) | $O_N$, $O_\beta$, $O_{3K}$, $\Omega_{5P}$, $F$, $I_\Theta$, $\omega_I$ (7); in the former model also $I_{\mathrm{bias}}$ (8) | 04 |
| gliotransmission | when calcium crosses a threshold upwards the astrocyte releases a fraction of a recovering glutamate store into the extracellular space | A8-A10 | $C_\Theta$, $U_A$, $G_T$ (3) | 04 |
| astrocyte -> synapse | gliotransmitter binds presynaptic receptors of the astrocyte's linked synapses and moves their resting release probability from $U_0^{\mathrm{sr}}$ towards $\alpha$, for about $1/\Omega_G$ | S2, S12 | $\alpha$, $O_G$, $\Omega_G$ (3) | 03 |
| astrocyte -> neuron | slow inward current: gliotransmitter opens extrasynaptic NMDA receptors on the astrocyte's partner neurons (one two-variable kinetic scheme per astrocyte-neuron pair), with magnesium block | A11-A12 | $g_{\mathrm{SIC}}$ (1) | 04 |
| network | uniform random positions; neuron pairs connected independently with probability $p_{\mathrm{conn}}$, whatever their distance; each synapse placed near the postsynaptic soma and linked to the nearest astrocyte within 70 um, kept with probability $p_{\mathrm{gate}}$; astrocytes coupled when their regions touch in the joint Voronoi tessellation (at most 150 um apart); SIC pairs = astrocyte-neuron Voronoi neighbours | T1 | $p_{\mathrm{conn}}$, $p_{\mathrm{gate}}$ (per network, outside the 38) | 01 |

Two modes: **Neuronal** (neurons and synapses only) and **Full** (everything). Total: 35 free registry axes + 3 frozen = 38, plus two network-level parameters (05). **[corrected 2026-12-22]** 34 free axes since D-039: $I_{\mathrm{bias}}$ keeps its place in the vector and is read only when the exogenous flux is switched on.

State variables per object: neuron 2 ($V$, $g_A$); synapse 8 ($x$, $u^{\mathrm{sr}}$, $u^{\mathrm{ar}}$, $Y_S$, $Y_A$, $r^{\mathrm{AMPA}}$, $x^{\mathrm{NMDA}}$, $r^{\mathrm{NMDA}}$), plus $\Gamma_S$ in Full mode; astrocyte 4 ($\Gamma_A$, $I$, $C$, $h$) and its release unit 2 ($x_A$, $G_A$); SIC pair 2 ($x$, $r$) `[CODE; files 02-04]`.

## 5. Simulator and numerics

| item | value | basis |
|---|---|---|
| simulator | Brian 2 in C++ standalone mode (`cpp_standalone`), one build per network, parameters passed at launch of the binary (`run_args`) | `[CODE: HPC_main_sweep.py]` |
| Brian 2 version | the cluster environment is built by `hpc/Phenomenological_finalv1/MEAMA/make_brian_final.sh`, whose default profile is Python 3.12, NumPy 2.x, brian2 >= 2.10 and names the verified stack as brian2 2.10.1 with NumPy 2.4.4 and SciPy 1.17.1; the integration test of 2026-11-13 ran under brian2 2.11.0 (Python 3.13); the seeding mechanism was checked against the sources of 2.10.1 and 2.11.0 (SPEC Block 11); this dossier's check ran under 2.11.0. **The version each campaign actually ran is printed in its task logs on the cluster and was not read here** | `[CODE; REPORT 2026-11-13; SPEC: Block 11; RUN]` `[NOT VERIFIED for the campaigns]` |
| time step | $\Delta t$ = 0.05 ms for every object | `[CODE]` |
| simulated time | 180 s per run in all four campaigns; nothing is discarded by the simulator | `[CODE: launchers]` |
| integration | neurons, synapses and SIC pairs: exponential Euler; astrocytes, gap junctions and release units: classical fourth-order Runge-Kutta | `[CODE]` |
| precision | neurons and SIC pairs float64; synapses and astrocytes float32 | `[CODE]` |
| noise | the membrane noise is drawn once per step and held over the step, scaled by $1/\sqrt{\Delta t}$ (N3) | 02 section 1 |
| events | a neuron spikes when $V > V_D$ (-40 mV) outside its refractory period; spikes act on synapses in the same step, without delay; an astrocyte event is an upward crossing of $C_{\mathrm{osc}}$, a release an upward crossing of $C_\Theta$ | 02, 03, 04 |
| order within a step | summed variables (receptor totals, SIC totals) are updated before the states they are summed from, so currents use the open fractions of the previous step; the astrocyte's glutamate drive is set at the start of the step | `[SPEC: Blocks 10, 12]` |
| threads | single-threaded build, one run per core | `[CODE]` |
| cost | at most 0.239 core-hours per 180-s run of the neurons-only model (159 neurons) | 05 section 6 |

## 6. Randomness

Three levels (table in 01 section 9; mechanism in SPEC Block 11, scheme label `v2-2026-11-04`):

- **Topology**: positions, wiring, bouton positions, links, gap junctions, SIC pairs, $p_{\mathrm{conn}}$ and $p_{\mathrm{gate}}$, drawn once per network with NumPy generators before the simulator starts.
- **Network**: the initial potentials $V_i(0)$, the bias pattern $b_i$ and the astrocytes' initial state, drawn from seeds derived per network; the same in every run on that network.
- **Run**: the parameter vector, the membrane noise and the asynchronous-release draws, from the run's own seed, applied inside the compiled binary just before the run and read back afterwards; a run whose seed was not applied produces no result.

A run is therefore a deterministic function of (the network's arrays, the network's seeds, the parameter vector, the run seed). Campaign `lcdup15_rho1300_neur_n01` predates this scheme: its per-run seed was not applied (05 section 6; 07 section 4).

## 7. What the paper must not get wrong

Each item is established in the section named.

1. **The neuron is not a Hodgkin-Huxley model.** No sodium or potassium conductances; spikes are threshold crossings with a reset. Earlier versions of the project and the Doorn model are Hodgkin-Huxley; this one is CAdEx (02 section 4; 05 section 3).
2. **No inhibitory neurons, no synaptic delays, no long-term plasticity, no distance dependence of connection probability** in the campaigns (01 sections 1, 3; 03). **[added 2026-12-22]** The author decided to add inhibition (D-028); its form is open and nothing is implemented.
3. **The passive membrane mixes sources**: $E_L$ and $V_T$ from Gunhanlar et al. 2018; $g_L$ from Halliwell et al. 2021, a predominantly GABAergic iPSC line; $C_m$ from a chosen time constant of 15 ms (02 section 3).
4. **Asynchronous release does not open postsynaptic receptors when it occurs.** It depletes the resource and adds glutamate to both cleft pools; receptors are incremented only at presynaptic spikes, by the cleft concentration found then (03 section 1). As coded; to be confirmed as intended. **[corrected 2026-12-22]** Not intended: the author asks for the code to be corrected (D-029). The receptor drive by asynchronous release was dropped by commit 97d8c5a (2026-05-29), which introduced the Hill increment. Until a corrected version is on `main`, the sentence above describes the code and every campaign. **[corrected 2026-12-22 (12:47)]** Decided (D-030): rule A (the Hill increment of S8 in every step with an asynchronous quantum), AMPA and NMDA, both increments when a quantum and a presynaptic spike share a step, outright replacement without a switch; the box of x0 is open. Not implemented yet. **[corrected 2026-12-22 (19:19)]** Implemented, not yet on `main` **[corrected 2026-12-22 (22:38), D-044: on `main` since the merge 462ffc3]**: rule A (D-030) is in `Neuronal_Network` of the three tracked copies that use the Hill scheme, on the branch `sci/async-receptors` (SPEC Block 26; on GitHub since 2026-12-22). In every time step in which a synapse releases at least one asynchronous quantum, its AMPA open fraction and its NMDA reservoir get the Hill increment of S8, read on the cleft concentration after the state update of that step; a quantum and a presynaptic spike in one step give both increments. Every run's records name the rule (`async_receptor_scheme` = `ruleA-v1-2026-12-22`, SPEC Block 27). A record without that key is the earlier behaviour only if its driver writes the key (Block 27, amendment 3, D-036: every driver in the repository does since 2026-12-22; the patcher names a folder whose driver does not as NO KEY); the four campaigns of 05 section 5 ran before the rule existed and ran the earlier behaviour. Checked in the sandbox: the smoke tests (rule A 55 checks, its record key 47, the patcher 77) and two independent checks by testers that wrote none of the code (`specs/test_reports/2026-12-22_1445_incremental.md` and `2026-12-22_1716_incremental.md` on the branch: PASS WITH ISSUES twice, the findings settled in D-036 and D-042); after the merge of the branch with `main` (the astrocytes' default model of D-039) the same tests pass on the merged code. The box of x0 for the campaign that follows `lcdup15_rho1700_full_f01` is [0.01, 0.5] (D-031); the registry's box is unchanged.
5. **The astrocyte's parameter set is that of the code of De Pitta & Brunel 2016 ('AM' branch), not that paper's Table 1** ($K_P$ and $O_\delta$ differ), and differs in ten places from the Brian2 chapter of Stimberg et al. 2019 (04 section 8). **[added 2026-12-22]** This choice decides whether the astrocytes release: about 3 % of the prior against 60 % with the published values; removing the exogenous IP3 flux, which every astrocyte carries, changes that far less (07 section 5, last two items). **[corrected 2026-12-22 (17:01)]** The default is now the 'FM' branch, that is the values of Table 1 for $K_P$ and $O_\delta$, without the exogenous flux (D-039). A paper that uses `cadex_hhgap_clamp_v1` or the full-model campaign f01 describes the 'AM' values and the flux.
6. **Three coded details of the astrocyte differ from the published equations**: $K_\delta$ stands where $\kappa_\delta$ should (inherited from the authors' code); one constant $F$ serves both the gap-junction and the exogenous flux (the second only in the former model, D-039); the factor on the astrocyte's glutamate is 0.75 where De Pitta & Brunel 2016 give the astrocyte 1 - 0.75 (04 sections 2, 6, 8).
7. **The astrocyte sees the median, not the sum or the mean, of the slow cleft glutamate of its synapses**; with the sum the receptor equation was numerically unstable in every full-model run (04 section 2; 07 section 3).
8. **The slow inward current is this project's own scheme**, calibrated to one preparation (mouse pedunculopontine slices, Kovacs & Pal 2017) for one astrocyte-neuron pair; the study of its biology is still open in the roadmap, and several of its assumptions are contested or region-dependent in the literature (04 sections 4, 10).
9. **At the registry's nominal parameters the astrocytes do not release** with the driven initial state: calcium sits on a fixed point below the release threshold, and in the 20-s sandbox runs the neurons fired exactly as without astrocyte feedback. Where astrocytes act depends on the parameter region, and two self-consistent regimes can coexist (04 section 5; 07 section 5). **[corrected 2026-12-22]** True of the former astrocyte model, that of every campaign so far. With the default since D-039 (nominal $O_N$ 0.003) they do release: 107 of the 108 astrocytes of the nominal network between 2 and 30 s (07 section 5, last item).
10. **The initial state of the astrocytes was constructed by Claude and has not been reviewed by the author** (04 section 5).
11. **The 150 um gap-junction cap and the 70 um link cutoff are this model's choices**; the cap has no source in the paper its code comment names, and at these densities the 70 um cutoff hardly ever binds (01 sections 6, 8).
12. **The bouton-distance table does not follow the profile its documentation describes** (01 section 4).
13. **The core equations were never specified or tested against a specification**; what was independently tested are the changes since 2026-10-30. Files 02-04 are the first complete written statement of the equations (07 section 1).
14. **Simulated and recorded activity do not go through the same detection.** The virtual MEA has its own sampling rate, filter band, threshold and dead time; its amplitudes have no absolute scale; the burst metrics of `burst_metrics.py` are computed on all neurons, not on electrodes (06 sections 3, 8).
15. **Campaigns are not interchangeable**: n01 has a seed defect and a 37-axis vector; n01 and n02 have different priors and are not poolable; GiuliaGate fixes the adaptation and asynchronous-release axes; two of the four prior boxes were never range-checked (05 sections 5-7). **[added 2026-12-22]** A Full-mode campaign with the astrocytes' new default is a different model from the two that ran, with one free axis fewer (17 dimensions for GiuliaGate, not 18); its runs carry the keys `astro_set` and `astro_exo_flux`, the earlier ones do not (D-039).
16. **`Sigma` is sampled on a linear scale in every campaign**, although its box in n02 and in the full-model campaign spans more than a decade (05 section 5).
17. **Citations to correct**: "Mossink et al. 2019" is Frega et al. 2019; "Tsodyks (2005)" should be Tsodyks, Pawelzik & Markram 1998 with Wang et al. 2016; the Jahr-Stevens constants and the Pankratov-Krishtal values were not checked in the papers (08 sections 2, 3).
18. **`EC50_ampa` and `EC50_nmda` are doses, not receptor affinities [added 2026-12-22 (23:06)]**: 8.6 and 3.0 mM are 3.44 and 1.20 vesicles in the model's unit of 2.5 mM per vesicle, the releases that give half of the largest receptor increment; glutamate half-activates NMDA receptors at micromolar and AMPA receptors at sub-millimolar concentrations when applied as a step, and the paper must not present the two constants as such concentrations. One vesicle gives 0.414 of the largest NMDA increment, inside what was read, and 0.151 of the largest AMPA increment, below two measurements in cultured hippocampal neurons (0.41 and about two-thirds) (03 section 7). **[corrected 2026-12-22 (23:20)]** Their source, read since, states them as doses in molecules (10,300 and 3580, at its lowest transporter concentration) and gives the receptors' half-activating concentrations separately, in the micromolar to millimolar range; the 27.2 and 9.5 mM of the report and of the code's comments are the report's conversion and must not be attributed to that paper. For AMPA, two models (the source; Raghavachari & Lisman 2004) support the constant's order of magnitude and the two measurements do not; for NMDA, the constant satisfies the occupancy bound of Mainen et al. 1999 and sits at the saturating end of their measurement. **[added 2026-12-23]** Everything above is from hippocampal synapses. For neocortex, cultured cortical neurons and hiPSC-derived neurons no text read fixes either value: AMPA receptors are not saturated by one vesicle in cultured cortical neurons; two studies of layer 2/3 pyramidal pairs disagree (near one quantum per contact with possible saturation, against several release sites per synapse without saturation, the latter read as a preprint), and the second is met by 8.6 mM, less well by 6.4 mM, not by 3.24 mM; NMDA receptors of hiPSC-derived neurons are GluN2B-dominated, which corresponds to about 4 mM, nearer to 3.87 than to 3.0 mM (03 section 7).

## 8. Decisions the author still has to take before the corresponding paragraph is written

| question | where |
|---|---|
| Is `spill_over` = 0.75 intended, or should the astrocyte receive 0.25 as in De Pitta & Brunel 2016? (absorbed by $O_N$ either way) | 04 section 6 |
| Is $K_\delta$ in the PLC-delta inhibition kept and described as such, or corrected to $\kappa_\delta$ for future runs? | 04 section 2 |
| How is the bouton placement described: by the table actually used, or is the table to be regenerated from the documented profile? | 01 section 4 |
| Is the absence of a direct postsynaptic effect of asynchronous release intended? **[answered 2026-12-22: no, to be corrected (D-029); open instead: the rule and five other points, section 6 of the handoff of 2026-12-22]** **[corrected 2026-12-22 (12:47)]** five points answered (D-030: rule A, both receptors, both increments in a shared step, outright replacement, the full-model campaign run again); open: the box of x0 | 03 section 1 **[corrected 2026-12-22 (19:19)]** Implemented, not yet on `main` **[corrected 2026-12-22 (22:38), D-044: on `main` since the merge 462ffc3]**: rule A (D-030) is in `Neuronal_Network` of the three tracked copies that use the Hill scheme, on the branch `sci/async-receptors` (SPEC Block 26; on GitHub since 2026-12-22). In every time step in which a synapse releases at least one asynchronous quantum, its AMPA open fraction and its NMDA reservoir get the Hill increment of S8, read on the cleft concentration after the state update of that step; a quantum and a presynaptic spike in one step give both increments. Every run's records name the rule (`async_receptor_scheme` = `ruleA-v1-2026-12-22`, SPEC Block 27). A record without that key is the earlier behaviour only if its driver writes the key (Block 27, amendment 3, D-036: every driver in the repository does since 2026-12-22; the patcher names a folder whose driver does not as NO KEY); the four campaigns of 05 section 5 ran before the rule existed and ran the earlier behaviour. Checked in the sandbox: the smoke tests (rule A 55 checks, its record key 47, the patcher 77) and two independent checks by testers that wrote none of the code (`specs/test_reports/2026-12-22_1445_incremental.md` and `2026-12-22_1716_incremental.md` on the branch: PASS WITH ISSUES twice, the findings settled in D-036 and D-042); after the merge of the branch with `main` (the astrocytes' default model of D-039) the same tests pass on the merged code. The box of x0 for the campaign that follows `lcdup15_rho1700_full_f01` is [0.01, 0.5] (D-031); the registry's box is unchanged. |
| Review of the driven initial state of the astrocytes; which of the two self-consistent regimes the paper reports | 04 section 5; 07 section 5 |
| Which campaigns the paper reports, and whether n01 (seed defect) is used at all | 05 section 6 |
| **[added 2026-12-22]** Which astrocyte model the paper describes: that of the Full-mode campaigns that ran (AM, exogenous IP3 flux) or the new default (FM, no flux; no campaign yet). It follows from the row above | 04 sections 2, 6; D-039 |
| How the comparison with recordings is described, given that detection is not aligned | 06 section 8 |
| Do the cultures contain inhibitory neurons? (needed to justify a purely excitatory model) **[added 2026-12-22: the author's statement of 2026-06-18 says Ngn2 glutamatergic neurons with glia, to be confirmed per culture; inhibition is to be added to the model (D-028)]** | 01 section 1 |
| Closing roadmap topics T1 and T2 (SIC kinetic scheme and biology) | 04 section 10 |
| **[added 2026-12-22 (23:06)]** The two receptor half-activation constants (the referee's point W5): are they kept at 3.44 and 1.20 vesicles and described as doses; is the AMPA one lowered towards the 0.58-1.30 vesicles that two measurements correspond to; are they freed in a campaign (registry boxes [2, 150] and [0.5, 50] mM, fixed so far)? Needs the full text of Pankratov & Krishtal 2003, asked of the author **[corrected 2026-12-22 (23:20)]** read; the question stands with the evidence of 03 section 7: AMPA anywhere from 1.4 to 21 mM in the model's unit depending on the source, NMDA 3.0 to about 6.6 mM **[added 2026-12-23]** the author asked which values are closer to cortical synapses: on what was read, AMPA 8.6 or 6.4 mM (not 3.24 mM, unless the receptors of small synapses are near saturation), NMDA 3.87 mM for a GluN2B-dominated culture and 3.0 mM for a mature synapse with both subunits; not decided | 03 section 7 |

## 9. Where the excluded material lives

| topic | where |
|---|---|
| simulation-based inference, summary features, results on recordings | the SBI project; handoffs `docs/project/HANDOFF_*_ANN_reply_to_SBI_*.md` and `LindaColloDUP15_SBI_brief.md` record what was exchanged |
| campaign operations on the cluster, paths, launch packages | project knowledge: `claude/GiuliaGate_Campaign_Operations.md`, `claude/LindaColloDUP_Campaign_Operations.md`, `claude/MEAMA_Campaign_Operations.md`, `HPC_Campaign_Reference.md`, `HPC_Repository_Hierarchy.md`; `specs/SPEC.md` Blocks 3-9 and 14-22 |
| prior range calibration procedure | `claude/Prior_Range_Calibration_Standard.md`; `hpc/range_check/` |
| the specification of the changes since 2026-10-30 and all sandbox studies | `specs/SPEC.md` |
| decisions and their reasons | `docs/project/ANN_decisions_and_ideas_log.md` (D-001 to D-039) |
| superseded model versions (Hodgkin-Huxley and Izhikevich neurons, the culture-growth topology `Culture_growth*`, the distance-dependent wiring option, the MEAMA campaigns) | legacy files under `hpc/` and the repository root; not described here because no campaign of section 05 used them |
| the mathematical note of the virtual MEA | `hpc/MEA Traces/THEORY.md` |
| experimental evidence on slow inward currents | `docs/project/ts1_digest/TS1_SIC_evidence_digest.md` |
