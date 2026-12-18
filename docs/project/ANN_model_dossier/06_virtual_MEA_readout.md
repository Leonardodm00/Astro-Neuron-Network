# ANN model dossier 06 -- from simulated spikes to an MEA-like readout: virtual electrodes, detection, bursts, firing-rate traces

| Date | Change |
|---|---|
| 2026-12-18 | v1. Written from the repository at `main` 23bce19 (`hpc/MEA Traces/`: `THEORY.md`, `mea_probe.py`, `mea_synthesis.py`, `mea_detection.py`, `eap_template_library.py`, `process_campaign.py`; `hpc/Phenomenological_finalv1/burst_metrics.py`, `campaign_inspect.py`; `hpc/replay_compare/`), project knowledge `MEA_Analysis_Reference.md`, the handoffs of 2026-11-17 and 2026-12-16, the decision log. Radii recomputed in `scripts/check_model_numbers.py`, section I. Frega et al. 2019 (project knowledge, Methods passage read) for the burst criteria and recording settings. |

Tags are defined in `00_README_index.md`. Nothing in this file changes the network model: every readout is computed after the run from the stored spike times and positions.

## 1. What a run stores, and the three readouts built on it

Per run (`iter_<n>.npz`, with a JSON sidecar) `[CODE: HPC_main_sweep.py]`: neuron spike times `spk_N_t` (float32, seconds from $t = 0$) and indices `spk_N_i` (int32); in Full mode the astrocyte events `spk_A_t`, `spk_A_i` (upward crossings of $C_{\mathrm{osc}}$, 04 section 2); the parameter vector (`params`, `theta`), `conn_prob`, the seeds. No membrane potential, calcium or gliotransmitter trace is stored by a campaign. No leading transient is discarded by the simulator: the record covers the whole 180 s `[handoff of 2026-12-16, section 11]`.

| readout | computed from | where |
|---|---|---|
| A. whole-raster summaries: mean rate, active fraction, burst metrics | all neurons' spike trains | sidecar, `burst_metrics.py`, `campaign_inspect.py` (sections 2, 3) |
| B. virtual MEA: detected spikes per electrode | spike trains + neuron positions + a model of the extracellular signal | `hpc/MEA Traces/` (sections 4-8) |
| C. instantaneous firing rate per electrode, for simulation-versus-recording figures | detected spikes of readout B, or recorded spikes | `hpc/replay_compare/` (section 9) |

The summary features used for inference are computed on the SBI side from readout B and are outside this dossier.

## 2. Whole-raster summaries stored with each run

For a run with $K$ spikes, $N_n$ neurons and duration $T$ `[CODE: HPC_main_sweep.py lines 1347-1389]`:

$$\texttt{mean\_FR\_Hz} = \frac{K}{T\, N_n}, \qquad \texttt{frac\_active} = \frac{\#\{i : \text{rate of neuron } i > 0.1\ \mathrm{Hz}\}}{N_n} \tag{R1}$$

Reading: the population mean rate per neuron over the whole run, and the share of neurons firing above 0.1 Hz over the whole run. Activity classes used to describe a campaign (author's thresholds, `[LOG: D-004]`): silent if `frac_active` < 0.1; otherwise saturated if the mean rate is at least 300 Hz (0.9/$t_{\mathrm{ref}}$), high if between 20 and 300 Hz, active if at most 20 Hz.

## 3. Network-burst metrics on the full raster (`burst_metrics.py`)

Two detectors, both on the fully observed population `[CODE]`:

- **Population-rate detector** (keys `pr_*`): spikes binned on a 5 ms grid into a per-neuron population rate, Gaussian-smoothed with standard deviation 15 ms; threshold = mean + 3 standard deviations of that rate; supra-threshold epochs closer than 100 ms are merged; epochs shorter than 20 ms or with fewer than 5 spikes are dropped. **The module docstring describes the threshold as median + k x MAD; the code deliberately uses mean and standard deviation** (comment at line 234: on a 5 ms grid a sparse rate has median and MAD equal to 0) `[CODE: lines 113-120, 234-240]`. Quote the code, not the docstring.
- **Participation (log-ISI) detector** (keys `li_*`, the default scoring detector): per neuron, single-cell bursts are runs of at least 5 spikes with all inter-spike intervals below a threshold taken at the minimum of the $\log_{10}$(ISI) histogram between its two peaks, capped at 100 ms (the cap is used when the histogram is not bimodal; a simplification of the full log-ISI method, flagged in the code); a network burst is an epoch in which at least 80 % of the active neurons are inside one of their bursts; same merge and minimum-duration rules `[CODE: lines 123-133]`.
- Metrics per run, conditional on the detected bursts: burst rate per minute, mean and CV of burst duration, mean and CV of the inter-burst interval (offset to next onset), spikes per burst, within-burst rate, fraction of spikes outside bursts, mean participation; plus detector-independent descriptors: mean CV of the inter-spike intervals, the adaptation index of Gorski et al. 2021 (their equation 6.1 as cited in the docstring), the CV of rates across cells `[CODE: docstring]`.

**Attribution error in the code to fix before citing.** The docstring attributes the burst criteria (100 ms, at least 5 spikes, more than 80 % of channels) to "Mossink et al. 2019, Nat Commun 10:4928". PubMed resolves Nat Commun 10:4928 (2019) to Frega M, Linda K, Keller JM, ... (Mossink B is a co-author), "Neuronal network dysfunction in a model for Kleefstra syndrome mediated by enhanced NMDAR signaling", [doi:10.1038/s41467-019-12947-3](https://doi.org/10.1038/s41467-019-12947-3) `[PubMed record 31666522]`. Cite it as Frega et al. 2019. The three criteria are those of that paper's Methods ("MEA recordings and data analysis"): bursting channels need at least 5 spikes per burst with a minimal inter-spike interval of 100 ms (and more than 0.4 bursts/s), and a network burst is a burst occurring in more than 80 % of the active channels `[KB, passage read]`. The paper applies them to **channels of an array** (12 electrodes per well, 80 um in diameter, 300 um apart; 10 kHz sampling, 100 Hz high-pass Butterworth filter, threshold at +-4.5 standard deviations) `[KB, same passage]`; `burst_metrics.py` applies them to **every simulated neuron**, which is not the same measurement.

**Target values stored in the code.** `burst_metrics.py` holds a dictionary `MOSSINK_CONTROL_DIV28` of (mean, SD) targets for six metrics, described in its own comment as read off the axes of that paper's Figure 2, not taken from its source data `[CODE: lines 543-560]`. They are not measurements and must not be cited as the paper's values; they were used only by the burst-scoring plots of earlier campaigns (`burst_plots.py`, `Burst_Topology Paper/`), which are outside the model described here.

These metrics describe the raster of all neurons. They are not what an electrode array sees and were not aligned with the experimental burst definitions: for the co-culture paper the experimental settings are spike detection at 8 SD, bursts of at least 10 spikes, network bursts with at least 30 % of channels `[LOG: D-001, from the draft Main_V1]`, and the author dropped from the Methods the sentence that simulated and recorded activity go through the same detection `[LOG: D-003]`.

## 4. Virtual MEA: purpose and structure

`hpc/MEA Traces/` turns the spike times and neuron positions of a run into synthetic extracellular traces on a small electrode grid, then detects spikes on them, so that a simulation is read through the same kind of bottleneck as a recording (few electrodes, each seeing nearby neurons, a threshold detector, a dead time). Astrocyte activity is not read `[KB: MEA_Analysis_Reference.md; CODE]`.

| module | role |
|---|---|
| `eap_template_library.py` | library of extracellular-spike waveform shapes, built once |
| `mea_probe.py` | electrode geometry and the per-(neuron, electrode) amplitude weight |
| `mea_synthesis.py` | traces = weighted templates at spike times + noise |
| `mea_detection.py` | band-pass filter, robust threshold, event formation, match to the true spikes |
| `process_campaign.py` | walks a campaign folder and writes `mea_iter_<n>.npz` per run |

`THEORY.md` in that folder is the full mathematical account (915 lines, every claim tagged); what follows is the content a Methods section needs.

## 5. The signal model

**Waveform library** `[CODE; THEORY.md section 3]`. Each template is the shape of one extracellular spike, obtained from a single-compartment Hodgkin-Huxley model of a regular-spiking cortical neuron (the minimal model of Pospischil et al. 2008, sodium, delayed-rectifier potassium and M-type potassium currents), driven by a current step of 7 uA/cm$^2$. For template $\ell$ the five parameters (two maximal conductances, the threshold shift, the M-current conductance and its maximal time constant) are drawn independently from normal distributions with the means and standard deviations of that paper's Table 1 for regular-spiking excitatory cells (50 +- 10 mS/cm$^2$, 4.8 +- 1.4 mS/cm$^2$, -61.5 +- 3.2 mV, 0.13 +- 0.05 mS/cm$^2$, 1123.5 +- 500.5 ms), clipped to plausible ranges `[THEORY.md section 3.3, tagged there "KB, full text"; not re-read here]`. The waveform is the capacitive current $-C_m\, dV/d\tau$, cut from 0.8 ms before to 1.6 ms after its trough, averaged over the last 3 spikes and normalised to a trough of -1. Default library: 30 templates, seed 0; each network neuron is assigned one template uniformly at random `[KB: MEA_Analysis_Reference.md section 3.4]`. Independent sampling of the five parameters discards their correlation across cells, and the capacitive current is a qualitative stand-in for the extracellular waveform, not a derivation: both are flagged as simplifications in `THEORY.md`.

**Amplitude law.** For neuron $n$ at position $\mathbf r_n$ and a point $\mathbf r_s$ of an electrode face, with $d(n, s) = \lVert \mathbf r_s - \mathbf r_n \rVert$:

$$A(n, s) = A_{\mathrm{ref}} \left(\frac{r_{\mathrm{ref}}}{\max(d(n, s),\ r_{\min})}\right)^{n_{\mathrm{dec}}}, \qquad A_{\mathrm{ref}} = \mathrm{SNR}_{\mathrm{ref}}\, \sigma_{\mathrm{noise}} \tag{R2}$$

Reading: the trough amplitude (uV) that a spike of neuron $n$ produces at point $s$: a power-law decay with distance (exponent $n_{\mathrm{dec}}$ = 2, the radial decay of a dipole far field), floored at $r_{\min}$ = 10 um, and scaled so that a neuron at the reference distance $r_{\mathrm{ref}}$ = 30 um has $\mathrm{SNR}_{\mathrm{ref}}$ = 15 times the target noise level $\sigma_{\mathrm{noise}}$ = 5 uV, i.e. $A_{\mathrm{ref}}$ = 75 uV. **This is a phenomenological law, not a solution of a volume-conductor problem**: no conductivity, no dipole moment, no orientation; only the signal-to-noise ratio matters for detection, which is why the absolute scale is set relative to the noise `[THEORY.md sections 4.2-4.3]`.

**Electrodes.** An $n_{\mathrm{side}} \times n_{\mathrm{side}}$ grid of square electrodes of side $\epsilon$, centre-to-centre pitch $\Delta$, centred on the patch; each face is tiled by $n_{\mathrm{sub}} \times n_{\mathrm{sub}}$ points and the electrode signal is the mean over them:

$$W(n, e) = \frac{1}{n_{\mathrm{sub}}^2} \sum_{s \in S_e} A(n, s) \tag{R3}$$

Reading: one weight per (neuron $n$, electrode $e$), computed once per topology; $S_e$ is the set of sub-sites of electrode $e$. Only a square grid scaled onto the patch is supported; true device coordinates cannot be passed, and a circular face is approximated by the square of equal area (26.59 um for a 30 um disc, 44.31 um for a 50 um disc) `[CODE: mea_probe.make_probe; RUN: section I; KB]`.

**Trace.** For electrode $e$ and sample time $t$ on the $f_s$ grid, with $(t_k, i_k)$ the spikes of the run and $w_{\mathrm{tpl}(n)}$ the template of neuron $n$ resampled to $f_s$:

$$x_e[t] = \sum_{n} W(n, e) \sum_{k\,:\, i_k = n} w_{\mathrm{tpl}(n)}[t - t_k] + \eta_e[t], \qquad \eta_e[t] \sim \mathcal N(0, \sigma_{\mathrm{pre}}^2) \ \text{i.i.d. over } t \text{ and } e \tag{R4}$$

Reading: every spike of every neuron within reach adds its template, scaled by the weight; white Gaussian noise stands for the electronics and for all sources not resolved. Neurons farther than the reach radius $r_{\max} = r_{\mathrm{ref}} (A_{\mathrm{ref}}/(\gamma \sigma_{\mathrm{noise}}))^{1/n_{\mathrm{dec}}}$ from every sub-site (amplitude below $\gamma$ = 0.5 of the noise) are left out. $\sigma_{\mathrm{pre}}$ is calibrated so that the noise **after** the detector's band-pass filter has the robust level $\sigma_{\mathrm{noise}}$ (the filter's gain on unit white noise is measured once with the detector's own estimator). The noise is seeded per simulation from the run's seed `[THEORY.md section 6; handoff of 2026-11-17, section 4.3]`.

## 6. Detection

`[CODE: mea_detection.py; THEORY.md section 7]`

1. Band-pass 300-3000 Hz, Butterworth order 4, zero-phase (`scipy.signal.sosfiltfilt`).
2. Per-channel noise estimate $\hat\sigma_e = \mathrm{median}(|x_e|)/0.6745$ on the filtered trace (the median-based estimator commonly attributed to Quiroga et al. 2004; `THEORY.md` records that the attribution was not checked in that paper, and it was not checked here either).
3. Threshold: a sample is supra-threshold if $x_e[t] < -k\, \hat\sigma_e$, $k$ = 5, negative polarity.
4. Events: supra-threshold samples closer than the lockout $\rho$ = 2 ms are merged into one event, placed at the most negative sample of the group. No two events on a channel are closer than 2 ms; two true spikes of different neurons within 2 ms on one electrode become one event.
5. Each event is matched to the nearest true spike within +-2 ms (ties to the neuron with the larger weight); events with no true spike in the window are labelled false positives. The match is a nearest-neighbour heuristic.

No spike sorting: a channel's events pool all neurons it sees, as on a real array analysed by threshold crossings.

## 7. Defaults, and the preset used for the LindaColloDUP simulations

| parameter | default | note |
|---|---|---|
| grid | 3 x 3 = 9 electrodes | `n_side` 3 |
| pitch $\Delta$ | 60 um | |
| electrode side $\epsilon$ | 25 um, square | |
| sub-sites | 4 x 4 per electrode | |
| $r_{\mathrm{ref}}$, $r_{\min}$, $n_{\mathrm{dec}}$ | 30 um, 10 um, 2 | |
| $\mathrm{SNR}_{\mathrm{ref}}$, $\sigma_{\mathrm{noise}}$, $\gamma$ | 15, 5 uV, 0.5 | $A_{\mathrm{ref}}$ = 75 uV |
| sampling rate $f_s$ | 10110.09 Hz | a value given by the author when the pipeline was written, not a device figure `[THEORY.md section 3.5]` |
| band, order | 300-3000 Hz, 4 | |
| threshold $k$, lockout $\rho$ | 5, 2 ms | |
| templates | 30, seed 0 | |

Derived `[RUN: section I]`: detection threshold 25 uV at the target noise; **detection radius** (distance at which a point-electrode amplitude equals the threshold) 52.0 um; **reach radius** 164.3 um.

The preset used for the LindaColloDUP simulations and the replay figures is this default: `--n_side 3 --pitch 60 --edge 25 --fs 10110.09`, nine electrodes, matching the 9-electrode subregions into which the recordings are partitioned on the SBI side `[handoff of 2026-11-17, section 4.3; LOG: D-012]`. On a 350 um patch the electrodes sit at 115, 175 and 235 um on each axis, every neuron lies within the reach radius, and 55 to 67 of the 159 neurons (mean 59.5 over twenty topologies) lie within detection range of at least one electrode `[handoff of 2026-11-17, RUN there]`. In busy networks the robust noise estimate rises, so fewer neurons are detected `[OWN, stated there]`. An earlier configuration for a 300 um patch used a 2 x 2 grid at 200 um pitch with the 26.59 um equal-area side `[KB: MEA_Analysis_Reference.md section 4]`; which configuration is applied to the GiuliaGate runs is not fixed in the documents read here.

Output per run (`mea_iter_<n>.npz`): `det_ch`, `det_t` (s), `det_amp` (uV), `det_src_neuron` (-1 for a false positive), `sigma` per channel, `electrode_centers`, and the run's `params`, `theta`, `conn_prob`, seeds. Raw traces are kept only on request for the first run of a topology `[KB: MEA_Analysis_Reference.md section 5.2]`.

## 8. What the virtual MEA is not

- Not a calibrated forward model of extracellular recording; amplitudes are relative to the noise level by construction `[THEORY.md section 9]`.
- Not a device model: sampling rate, band, threshold rule and dead time are the pipeline's own, not those of the recording systems. For comparison, the systems named in the handoff of 2026-12-16 filter at 100-3500 Hz and threshold at 4 to 6 standard deviations `[handoff, PUBMED-FT there]`. **The detection settings of simulation and recording are not aligned**; this is an open item since decision D-001 and the paper must not claim identical detection `[LOG: D-001, D-003]`.
- No device file format is written (no raw-data format of any MEA system) `[handoff of 2026-12-16, section 9]`.
- Electrode positions are a centred square grid scaled to the patch; with true device geometry a 350 um patch would hold only 4 electrodes of a 300 or 350 um pitch array `[handoff of 2026-12-16, section 4, RUN there]`.
- Its own smoke tests exist (`smoke_test_mea_*.py`, `smoke_test_eap_library.py`); their results are not in the integration report, whose scope stops at the simulator (07 section 1).

## 9. Instantaneous firing rate per electrode (the simulation-versus-recording figures)

`hpc/replay_compare/` (`ifr.py`, `config.py`) `[CODE; SPEC: Block 16; LOG: D-007, D-008]`. For one 180-s window (a simulation read through the virtual MEA, or a recorded window of 9 electrodes), spikes of all 9 electrodes are pooled and counted in bins of width 0.01 s; the counts are smoothed with a Gaussian of standard deviation 2 bins (0.02 s; `scipy.ndimage.gaussian_filter1d`, boundary mode 'reflect', truncation at 4 standard deviations: SciPy's defaults, assumed to match the SBI side) and divided by the bin width and by the 9 electrodes, giving Hz per electrode. Statistics of that trace (quantiles, peaks) are compared between simulated and recorded windows; no leading span is skipped by default. The definition follows the SBI handoff of 2026-12-04 so that both sides compute the same quantity.

Used for: the replay of 56 parameter vectors inferred from recorded wells (one topology per vector, 2 run seeds) and the paired figures of each recorded window with its simulations `[LOG: D-006, D-012, D-013]`. Those figures and their reading belong to the SBI project; the replay machinery (`replay_sets.py`, `simulate_windows.sh`) is in SPEC Blocks 15 and 19.
