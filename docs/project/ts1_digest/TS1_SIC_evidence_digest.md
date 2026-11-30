# TS1 evidence digest: astrocyte-mediated SICs and extrasynaptic NMDA receptors

| Date | Change |
|---|---|
| 2026-11-30 | Created. Full texts of 11 of the 25 PMC articles whose links the user supplied, read through their PMC pages, plus Pirttimaki & Parri 2012 through the PubMed connector. The other 14 pages returned a PMC browser check (section 10). One numerical check of the Mg2+ block (section 5, `check_mg_block.py`). |
| 2026-11-30 (later) | Section 12 added: seven PDFs supplied by the user (Parri 2001, Kang 2005, Navarrete 2013, Fiacco 2007, Santello 2011, Papouin 2012, Paoletti 2013), read from the PDF text. Section 5 qualified by Paoletti's Mg2+ values. Section 10 updated. |
| 2026-11-30 (10:20) | Section 12.6 added: Bezzi et al. 2004 (PDF supplied by the user). Section 10 updated. |
| 2026-11-30 (10:35) | Moved into the repository as `docs/project/ts1_digest/TS1_SIC_evidence_digest.md` with `check_mg_block.py`, at the user's request; named in the notes of roadmap topics T1 and T2. From now on this copy is the one written. |

**What this is.** Extracts for roadmap group TS1: T1, the SIC kinetic scheme of Block 12; T2, the biology of astrocyte-mediated SICs. The papers are ones the PubMed connector cannot return. Every number is quoted from the paper's full text as the web fetch of its PMC page returned it. The fetch tool paraphrases around its quotes, so check a number against the PDF before it becomes a constant of Block 12.

**Tags.** `[FT]` full text, PMC page; `[FT-API]` full text, PubMed connector; `[CHECK]` computed here; `[OWN]` my inference, not in the paper.

## 1. Papers and status

| Paper | PMC | Read | For |
|---|---|---|---|
| Angulo et al. 2004, J Neurosci 24:6920 | PMC6729611 | yes | T2 synchrony, T1 kinetics |
| Shigetomi et al. 2008, J Neurosci 28:6659 | PMC2866443 | yes | T2, T1 kinetics in low Mg2+ |
| Nie, Zhang, Weng 2010, J Neurophysiol 104:713 | PMC2934930 | yes | T2 extrasynaptic origin, T1 refractoriness |
| Bardoni et al. 2010, J Physiol 588:831 | PMC2834942 | yes | T2 subunits, synchrony |
| D'Ascenzo et al. 2007, PNAS 104:1995 | PMC1794302 | yes | T2 subunits, T1 voltage dependence |
| Pirttimaki, Hall, Parri 2011, J Neurosci 31:7637 | PMC3118423 | yes | T2 roles, T1 release drive |
| Harris & Pettit 2007, J Physiol 584:509 | PMC2277145 | yes | T2 extrasynaptic pool |
| Tovar & Westbrook 1999, J Neurosci 19:4180 | PMC6782704 | yes | T2, cultured neurons |
| Papouin & Oliet 2014, Phil Trans R Soc B 369:20130601 | PMC4173287 | yes | T2 review |
| Qian, Buller, Johnson 2005, J Physiol 562:319 | PMC1665508 | yes | T1 Mg2+ block |
| Parpura & Haydon 2000, PNAS 97:8629 | PMC26999 | yes | T1 release threshold |
| Pirttimaki & Parri 2012, Neuroscience 205:18 | PMC3314995 | yes (connector) | T1 release drive |
| 14 others | section 10 | no | |

## 2. SIC properties by preparation

All values mean ± SEM as printed `[FT]` (Pirttimaki & Parri 2012 `[FT-API]`).

| Paper | Preparation | T | [Mg2+]o | Vh | Event criterion | Amplitude | Rise | Decay | Frequency |
|---|---|---|---|---|---|---|---|---|---|
| Angulo 2004 | rat P11-P40, CA1 and subiculum slices, TTX | 34 °C (most) | 0 | +40 mV for many current measurements | 10-90 % rise > 10 ms | 104.9 ± 13 pA (121 events, n = 18; range 10.1-1122.9) | 135.5 ± 20.1 ms (range 11.6-2058) | 608.2 ± 216.45 ms (range 92.7-7021.8, at +40 mV) | 0.82 ± 0.15 /min (91 neurons) |
| Angulo 2004, P24-40 | same | | | | | 100 ± 27.4 pA (n = 17) | 102 ± 18 ms (n = 17) | | 0.41 ± 0.11 /min (n = 24) |
| Shigetomi 2008 | mouse P11-P19, CA1 stratum radiatum | not reported | 0.13 mM | -60 mV | slow rise and decay, low frequency, NMDAR-sensitive | -29 ± 1 pA (n = 132) | 46 ± 18 ms (10-90 %) | τ = 196 ± 92 ms | 0.03 ± 0.005 Hz |
| Nie 2010 (in 100 µM TBOA) | rat, young adult, spinal dorsal horn L4-L5 | 35 °C | 1.2 mM | -70 mV | rise > 50 ms | 477.00 ± 43.42 pA (n = 29) | 332.46 ± 31.46 ms | 1,630.61 ± 153.87 ms | 0.04 ± 0.003 Hz |
| Bardoni 2010, spontaneous | rat P8-P14, spinal lamina II, TTX | room | 0 | -60 mV | 20-80 % rise > 10 ms, peak > 20 pA | -80.3 ± 12.8 pA (n = 22) | 83.5 ± 16.1 ms (n = 21) | τ 423.1 ± 65.9 ms (n = 18) | 14/112 cells with SICs |
| Bardoni 2010, BzATP | same | | | | | -78.1 ± 10.1 pA (n = 21) | 89.6 ± 23.3 ms | τ 341.9 ± 75.7 ms | 0.27 ± 0.03 /min vs 0.01 ± 0.01 (n = 13) |
| Bardoni 2010, low [Ca2+]o | same | | | | | -179.7 ± 42.9 pA (n = 32) | 47.9 ± 6.6 ms | τ 364.7 ± 127 ms | 0.56 ± 0.15 /min vs 0.02 ± 0.01 (n = 11) |
| D'Ascenzo 2007 | mouse 2-6 wk, nucleus accumbens | 32 °C | ~0 (1 mM in up-state experiments) | -85 / -65 mV | rise > 10 ms (20-80 %), decay > 50 ms, > 10 pA | -42.0 ± 7.1 pA at -85 mV, -73.7 ± 12.4 pA at -65 mV (n = 19) | histograms only | histograms only | rose with DHPG (n = 15), no value in text |
| Pirttimaki 2011 | rat P6-P23, VB thalamus | room (VC) | 0 (VC) | -60 mV | > 20 pA, time to peak > 20 ms | 124.7 ± 0.5 pA (range 24.5-685.9) | 128.4 ± 0.5 ms (range 20.3-1597.4) | 831.4 ± 336.8 ms (control group of the LTE comparison, n = 77) | 0.07 ± 0.01 /min (n = 39) |
| Pirttimaki & Parri 2012 | rat P12-P23, VB thalamus | room | 0 | -60 mV | > 20 pA, time to peak > 20 ms | | | | 0.16 ± 0.03 /min (in 40/76 recordings) |

- The event criteria differ (rise > 10, > 20 or > 50 ms; amplitude > 10 or > 20 pA), so event statistics are not comparable one-to-one `[OWN]`.
- Nie's SICs were recorded with glutamate uptake blocked (100 µM TBOA) and are the largest and slowest in the table. In Angulo 2004, TBOA raised STC frequency and produced a tonic current of 377.6 ± 54.9 pA (n = 17, +40 mV) `[FT]`. Both fit uptake shaping SIC size and time course `[OWN]`.
- Bardoni 2010: in inflamed animals the mean amplitude was -214.2 ± 113.6 pA (n = 30), which the authors attribute to "a single very large SIC (-3470 pA)" (-102 ± 17.6 pA without it) `[FT]`.

## 3. NMDA receptor subunits behind SICs

| Paper | GluN2B blocker on SICs | Other |
|---|---|---|
| Shigetomi 2008 | "ifenprodil, or APV, reduced or abolished spontaneous SICs (n = 8)"; PAR-1-evoked SICs abolished by ifenprodil | |
| Nie 2010 | Ro 25-6981 (1 µM) reduced evoked SIC amplitude by 76.13 ± 7.93 % (n = 7), spontaneous by 73.27 ± 8.36 % (n = 10) | D-AP5 abolished SICs (n = 7); intracellular MK-801 (1 mM) abolished them in 6/6 neurons |
| D'Ascenzo 2007 | ifenprodil: SIC amplitude to 40 ± 15 % of control (n = 6) | NVP-AAM077 did not reduce SICs (n = 6); synaptic NMDA EPSCs were ifenprodil-insensitive and NVP-AAM077-sensitive |
| Pirttimaki 2011 | ifenprodil: LTE SIC charge 44.3 ± 20.8 % of control (n = 6); spontaneous SICs 11.02 ± 8.3 % (n = 3) | D-AP5: 9.3 ± 6.5 % (n = 6) and 4.6 ± 4.6 % (n = 5); EPSCs unaffected by ifenprodil (101.3 ± 7.8 %, 106.5 ± 25.5 %) |
| Bardoni 2010 | ifenprodil: frequency 0.40 ± 0.07 (n = 8) vs 0.46 ± 0.12 /min (n = 6); amplitude -169 ± 53 vs -106 ± 22.6 pA, not significant | NBQX had no effect (n = 27); D-AP5 blocked SICs |
| Angulo 2004 | not tested | D-AP5 abolished STCs and a tonic conductance of 378.9 ± 87.8 pS; NBQX alone did not abolish STCs (n = 4) |

All `[FT]`.
- Hippocampal, accumbal and thalamic SICs are carried mainly by GluN2B-containing receptors.
- In NAc, SICs and synaptic NMDA currents use different subunits (D'Ascenzo).
- **The two spinal studies disagree.** Nie 2010 (young adult rats, 35 °C, in TBOA) found SICs reduced by about three quarters by Ro 25-6981. Bardoni 2010 (ifenprodil tested at P21-P28, room temperature, no uptake block) found no ifenprodil effect, and Pál 2024 reads this as possible GluN2D. Age, temperature, uptake block and the antagonist differ between the two.

**Extrasynaptic does not equal GluN2B everywhere.**
- Harris & Pettit 2007, rat CA1 slices, P14-P22, 25 °C: extrasynaptic NMDARs were "36 ± 4% (N= 12)" of the dendritic pool (proximal 32 ± 6 %, distal 38 ± 4 %, not different). Ifenprodil block was extrasynaptic 38.2 ± 5.8 % (N = 6) vs synaptic 46.6 ± 7.7 % (N = 7), not different. Field-potential block by GluN2B antagonists fell with age: 45 % at P5, 20 % in juveniles, 0 % in adults. Recovery after MK-801 washout was 1.8 ± 4 % (N = 4), so the pools do not exchange `[FT]`.
- Papouin & Oliet 2014: GluN2B enrichment of extrasynaptic receptors "is still open for debate" `[FT]`.
- Cultured hippocampal neurons (Tovar & Westbrook 1999, microisland cultures, room temperature):
  - at 5-7 DIV, 74.5 ± 2.1 % of the whole-cell current remained after MK-801 block of EPSCs (n = 4): "extrasynaptic receptors outnumbered synaptic receptors by 3:1";
  - extrasynaptic receptors "are largely NR1/NR2B heteromers".
  - Current remaining in 3 µM ifenprodil `[FT]`:

    | Measurement | DIV | Current remaining | n |
    |---|---|---|---|
    | whole-cell current | 1-3 | 11.6 ± 0.9 % | 10 |
    | whole-cell current | 5-7 | 21.2 ± 2.1 % | 17 |
    | EPSC | 5-7 | 30.2 ± 2.2 % | 22 |
    | EPSC | ≥ 13 | 43.1 ± 3.6 % | 14 |
    | recombinant NR1/NR2B | (HEK cells) | 17.5 ± 2.2 % | 14 |

  - NMDA EPSC decay: τ1 = 252.2 ± 21.4 ms, τ2 = 43.7 ± 4.5 ms at ≤ 7 DIV; 303.3 ± 31.4 and 52.4 ± 2.1 ms at ≥ 13 DIV `[FT]`.
- For our co-cultures `[OWN]`: in culture, extrasynaptic receptors dominate early and are NR1/NR2B, the class whose Mg2+ block the Block 12 B(V) describes (section 5).

## 4. Where extrasynaptic receptors are, and evidence that SICs use them

- **Definition and location** (Papouin & Oliet 2014, citing refs 22-23): extrasynaptic receptors are "often considered extrasynaptic if they lie more than 100 nm away from the post-synaptic density"; they are clustered, "perisynaptic zone (45%) and dendritic shaft (55%)" (ref 22). The co-agonist is D-serine at synaptic and glycine at extrasynaptic NMDARs (review ref. 19). GLT1 "mediates 95% of glutamate transport" (refs 58, 60). The review gives SICs as "infrequent (approx. 0.05 Hz)" `[FT]`.
- **Nie 2010, use-dependent block** `[FT]`:
  - after synaptic NMDARs were blocked with MK-801 (40 µM, at +40 mV), TBOA-evoked SICs still appeared in 6 of 12 neurons;
  - those SICs (n = 6): amplitude 137.15 ± 21.43 pA, latency 233.50 ± 103.22 ms, rise 392.00 ± 130.80 ms, decay 2,293.00 ± 794.66 ms;
  - evoked SIC latency was 336.44 ± 86.03 ms at threshold stimulus (n = 12), against 2.29 ± 0.14 ms for EPSCs.
- **Angulo 2004** `[FT]`: MK-801 (20 µM) abolished STCs (n = 4); bafilomycin A1 or concanamycin A abolished synaptic currents but STCs remained in 12 of 14 cells.

## 5. Mg2+ block: the Block 12 B(V) against the data

Block 12 uses B(V) = 1 / (1 + exp(-0.062 V/mV) / 3.57), the Jahr & Stevens 1990 form at [Mg2+]o = 1 mM, i.e. 1 / (1 + [Mg2+]o exp(-0.062 V/mV) / 3.57 mM). The Jahr & Stevens full text was not read (section 10).

**Recombinant receptors** (Qian et al. 2005: HEK cells, room temperature, Mg2+ 1 µM to 10 mM) `[FT]`:
- the Mg2+ IC50 was "at least 4-fold higher in NR1/2D than in NR1/2A receptors" at every voltage; the IC50 ratio (2D/2A) was "5.4 ± 0.4 (n = 11)";
- NR2A and NR2B "form receptors that exhibit similar Mg2+o sensitivity" (introduction, citing Monyer et al. 1994 and Kuner & Schoepfer 1996);
- Hill coefficients were 0.87 ± 0.04 (NR1/2A) and 0.86 ± 0.01 (NR1/2D);
- Mg2+ "unbinds much more rapidly from NR1/2D receptors" and may permeate them.

**IC50 of the Block 12 form against Qian's Table 1** `[CHECK]`, `check_mg_block.py`. Under the Jahr-Stevens form, IC50(V) = 3.57 mM exp(0.062 V/mV).

| V (mV) | IC50, Block 12 form (µM) | NR1/2A (µM) | NR1/2D (µM) |
|---|---|---|---|
| -85 | 18.4 | 11.8 | 60 |
| -65 | 63.5 | 40 | 191 |
| -45 | 219.3 | 198 | 863 |
| -25 | 757.7 | 773 | 5790 |

From -115 to -15 mV the Block 12 IC50 stays within 0.79-1.86 times the NR1/2A value, while NR1/2D sits 3.0-9.6 times above it. So B(V) describes a GluN2A/2B-type block. If the SICs of a region are GluN2D-mediated (the reading of Bardoni 2010, against Nie 2010, section 3), their block is several-fold weaker `[OWN]`.

**Voltage dependence of SICs in situ** (D'Ascenzo 2007) `[FT]`, `[CHECK]`:
- SIC amplitude went from -42.0 ± 7.1 pA at -85 mV to -73.7 ± 12.4 pA at -65 mV (n = 19). The fetch places this with the up-state experiments in 1 mM Mg2+; confirm the Mg2+ condition in the PDF.
- At 1 mM, the Block 12 form predicts I(-65)/I(-85) = 2.53; the observed ratio is 1.75.
- The form gives 1.75 only for an effective [Mg2+] between 0.05 and 0.1 mM.

Candidate reasons `[OWN]`:
- receptors on dendrites under imperfect space clamp, whose local voltage moves less than the somatic holding potential;
- a weaker block of the extrasynaptic receptors;
- different event populations at the two potentials.

Bearing on T1: a B(V) evaluated at the somatic voltage may overstate how much SICs grow with depolarisation.

## 6. Astrocytic Ca2+ and glutamate release

- **Parpura & Haydon 2000** (rat hippocampal neurons grown on astrocyte microislands, 5-25 DIV, 20-23 °C, Mg2+-free, -60 mV) `[FT]`:
  - raising astrocytic Ca2+ by photolysis "from a resting level of 84 ± 1 nM to 140 ± 15 nM" evoked SICs of -391 ± 139 pA (n = 7); a six-pulse train gave a peak of -475 ± 128 pA (n = 8);
  - "Hill coefficients of 2.1 to 2.7" (3 of 7 graded astrocytes);
  - 50 µM agonists raised astrocytic Ca2+ to 2.0 µM (glutamate, n = 7), 3.5 µM (dopamine, n = 7) and 1.8 µM (norepinephrine, n = 8);
  - neurons on islands without astrocytes gave -2 ± 2 pA (n = 5); CNQX + D-AP5 attenuated the SIC (n = 4, P < 0.05);
  - SIC latency and kinetics: not reported;
  - fluo-3 calibration: [Ca2+]i = 87 nM × exp(0.0094 × ΔF/F0).
  - For T1 `[OWN]`: a release threshold near 140 nM with Hill coefficient 2.1-2.7, in a culture preparation like ours, to compare with C_Θ and the release rule of Block 12.
- **Ventrobasal thalamus: release integrates activity over tens of minutes**
  - Pirttimaki & Parri 2012 `[FT-API]`: afferent trains of 1-500 Hz, 2 ms-10 s or 0.1-3 mA did not raise SIC frequency above spontaneous. After sustained stimulation it rose: 0.32 ± 0.09 /min after 60 min (n = 19) and 0.427 ± 0.2 /min after 120 min (n = 4), against 0.116 ± 0.02 /min unstimulated (n = 26).
  - Pirttimaki 2011 `[FT]`, long-term enhancement (LTE): 0.086 ± 0.01 /min (n = 77) rose to 0.33 ± 0.06 /min (n = 61) and continued "for >1 h". It was mGluR-dependent and reduced by BAPTA in astrocytes (1.26 ± 0.35 vs 0.39 ± 0.11 /min).
- **Hippocampus and nucleus accumbens: release follows stimulation** `[FT]`
  - D'Ascenzo 2007: afferent stimulation raised SIC frequency in 9 of 21 MSNs, and gliotransmission "persisted for several minutes after the stimulus".
  - Angulo 2004: mechanical stimulation of a glial cell raised STC frequency in the following 5 s; DHPG and PGE2 raised STC frequency.
- **Which Ca2+ signal releases** (Shigetomi 2008) `[FT]`:
  - PAR-1 activation evoked 7.3 ± 1.5 SICs per neuron (9/15 cells); P2Y1 activation did not (1.8 ± 0.3 vs 1.5 ± 0.3 /min, n = 8);
  - fluoroacetate or BAPTA-AM abolished SICs (n = 5 and 5); BAPTA dialysis left 0.1 ± 0.1 per neuron (8/8).
- For T1 `[OWN]`: Block 12 releases at each crossing of C_Θ. The thalamic data show a release rate that integrates afferent activity over tens of minutes rather than following single stimuli, while hippocampal and accumbal data show stimulus-locked increases. The release rule is region-dependent.

## 7. Refractoriness after a SIC

Nie 2010 (spinal cord, 35 °C, 1.2 mM Mg2+, in TBOA) `[FT]`:
- the amplitude of an SIC evoked 30, 15 and 5 s after a previous SIC was reduced by 17.50 ± 12.13, 68.20 ± 5.41 and 95.00 ± 3.11 % (n = 13);
- SICs could not be elicited in 28.57 % of neurons at 15 s and 66.67 % at 5 s;
- the authors state that SICs produce "an SIC-refractory period of ≤30 s".

`[OWN]` This is a direct anchor for a recovery term after release (receptor desensitisation or depletion of the releasable pool). Compare with the repeated uncaging in Kovács & Pál 2017 (project file).

## 8. Synchrony and reach

| Paper | Distance | Synchrony |
|---|---|---|
| Angulo 2004 (CA1, TTX) | somata < 100 µm | 53 % of 19 pairs showed ≥ 1 synchronized event (< 100 ms apart) |
| Angulo 2004 | > 100 µm | 1 of 15 pairs |
| D'Ascenzo 2007 (NAc) | < 80 µm | 16 of 55 SICs (29.1 %) synchronized within 200 ms (11 pairs, 7 with SICs) |
| Bardoni 2010 (spinal, Ca2+ imaging) | up to about 100 µm | "two or three non-contiguous neurons"; "the majority of domains are composed of two to four neurons" |
| Pirttimaki 2011 (VB thalamus) | neighbouring, not reported | 3.6 ± 3.6 % (7 pairs) control, 7.6 ± 4.6 % (11 pairs) after LTE |

All `[FT]`. For the Voronoi reach rule of T1 `[OWN]`: where SICs synchronize, the domain reaches about 80-100 µm and 2-4 neurons; in VB thalamus synchrony is rare. The anatomical papers on astrocyte territories (Halassa 2007, Bushong 2002, Oberheim 2009) were not read (section 10).

## 9. SICs drive firing

All `[FT]`.
- **D'Ascenzo 2007**: at -65 mV, 46 % of gliotransmission-evoked depolarisations fired action potentials, 15.0 ± 5.6 per event (n = 6); at -85 mV, 38.4 %, 3.0 ± 1.1 per event (n = 5).
- **Pirttimaki 2011**:
  - SIC-like depolarisations in TTX were 5.0 ± 0.28 mV (117 events, 5 neurons);
  - SIC-driven bursts were "distinct from" T-type bursts;
  - ifenprodil reduced APs per burst from 4.5 ± 0.5 to 2.5 ± 0.2.
- **Nie 2010**: the TBOA-induced, D-AP5-sensitive slow depolarisation "induced a burst of action potentials in all six neurons recorded".

## 10. Not read yet

PMC returned a browser check for these pages; retry later or use PDFs:

| Paper | PMC |
|---|---|
| Jahr & Stevens 1990 | PMC6570236 |
| Innocenti, Parpura, Haydon 2000 | PMC6772903 |
| Halassa et al. 2007 | PMC6672436 |
| Kozlov et al. 2006 | PMC1502505 |
| Fellin et al. 2006 | PMC6674496 |
| Fiacco & McCarthy 2018 | PMC5761435 |
| Savtchouk & Volterra 2018 | PMC6705815 |
| Le Meur et al. 2007 | PMC2075557 |
| Herman & Jahr 2007 | PMC2670936 |
| Pasti et al. 2001 | PMC6763795 |
| Marchaland et al. 2008 | PMC2846455 |
| Bushong et al. 2002 | PMC6757596 |
| Oberheim et al. 2009 | PMC2819812 |
| Clasadonte et al. 2013 | PMC3808607 |

Still needing PDFs (no PMC record): Araque 1998, Fellin 2004, Gómez-Gonzalo 2018, Thomas 2006 (priority 1); Monyer 1994, Vicini 1998, Nadkarni & Jung 2003 (priority 2); Wu 2018, Cull-Candy 2001, Volman 2007 (optional).

## 11. Sources

Read in full through PMC (links supplied by the user), records from PubMed:
- Angulo MC et al. 2004 [10.1523/JNEUROSCI.0473-04.2004](https://doi.org/10.1523/JNEUROSCI.0473-04.2004)
- Shigetomi E et al. 2008 [10.1523/JNEUROSCI.1717-08.2008](https://doi.org/10.1523/JNEUROSCI.1717-08.2008)
- Nie H, Zhang H, Weng HR 2010 [10.1152/jn.00282.2010](https://doi.org/10.1152/jn.00282.2010)
- Bardoni R et al. 2010 [10.1113/jphysiol.2009.180570](https://doi.org/10.1113/jphysiol.2009.180570)
- D'Ascenzo M et al. 2007 [10.1073/pnas.0609408104](https://doi.org/10.1073/pnas.0609408104)
- Pirttimaki TM, Hall SD, Parri HR 2011 [10.1523/JNEUROSCI.5783-10.2011](https://doi.org/10.1523/JNEUROSCI.5783-10.2011)
- Harris AZ, Pettit DL 2007 [10.1113/jphysiol.2007.137679](https://doi.org/10.1113/jphysiol.2007.137679)
- Tovar KR, Westbrook GL 1999 [10.1523/JNEUROSCI.19-10-04180.1999](https://doi.org/10.1523/JNEUROSCI.19-10-04180.1999)
- Papouin T, Oliet SH 2014 [10.1098/rstb.2013.0601](https://doi.org/10.1098/rstb.2013.0601)
- Qian A, Buller AL, Johnson JW 2005 [10.1113/jphysiol.2004.076737](https://doi.org/10.1113/jphysiol.2004.076737)
- Parpura V, Haydon PG 2000 [10.1073/pnas.97.15.8629](https://doi.org/10.1073/pnas.97.15.8629)

Read in full through the PubMed connector:
- Pirttimaki TM, Parri HR 2012 [10.1016/j.neuroscience.2011.12.049](https://doi.org/10.1016/j.neuroscience.2011.12.049)

Check source: `check_mg_block.py` (next to this file; numpy only; it prints the IC50 table and the D'Ascenzo ratio of section 5).

## 12. Added from the user's PDFs (2026-11-30)

Tag `[PDF]`: read in the PDF's extracted text; figure-only values are not quoted.

### 12.1 SIC recordings

| Paper | Preparation | T | [Mg2+]o | Vh | Amplitude | Kinetics | Frequency |
|---|---|---|---|---|---|---|---|
| Parri 2001, Mg-free | rat VB thalamus slices, TTX | 20-24 °C | 0 | | 159 ± 35 pA (range 40-435; n = 17 in 15 neurons); in 19/27 neurons | | |
| Parri 2001, physiological | same | 33 °C | 1 mM | -50 mV | 100 ± 30.3 pA; in 6/8 neurons | τact 145.1 ± 48 ms, τdecay 580 ± 356 ms (n = 12) | |
| Kang 2005 (IP3 dialysed into one astrocyte) | rat P14-P20, CA1 | 23-24 °C | 2 mM | -60 mV | 145 ± 38 pA (n = 15 cells) | decay 454 ± 34 ms; rise "large variation" | 1.62 ± 0.35 /min |
| Navarrete 2013 | human cortex and hippocampus, epilepsy surgery | slices kept at 21-24 °C | 0 | -70 mV | 23.3 ± 4.3 pA (n = 46 from 6 neurons; check which events in the PDF) | τon 8.9 ± 1.4 ms, τoff 84.6 ± 13.8 ms (n = 35) | raised by ATP; value in figure only |
| Fiacco 2007, hypo-osmotic only | mouse P10-P17, CA1 | room | 0, + 10 µM D-serine | | 107.9 ± 25.5 pA (20 events, 3 neurons) | 10-90 % rise 55 ± 13.8 ms, decay τ 179.8 ± 45.8 ms | |

All `[PDF]`.
- **Parri 2001**: currents abolished by APV 100 µM (4/4), with astrocytic Ca2+ unaffected. Neuron and correlated astrocyte were 34.51 ± 3.5 µm apart (n = 33); TC dendrites extend 70.2 ± 9.3 µm (n = 10). Astrocytic transients: half-maximal duration 15 ± 1 s (n = 56), one every 333 ± 32 s over all active astrocytes, every 98.9 ± 4 s in oscillating ones; they persisted in TTX (92 ± 11 % of control). Inter-astrocyte wave speed 3.67 ± 0.92 µm/s. Active astrocytes per field fell from 24 ± 3 at P9 to 6 ± 1 after P14.
- **Kang 2005**: STCs unaffected by TTX; "fully blocked by APV and CNQX" together (n = 7 pairs), so an AMPA component is not excluded; sEPSC τ = 15.3 ± 0.9 ms for comparison. These are SICs of about 145 pA in 2 mM Mg2+ at -60 mV `[OWN]`: large for a strongly blocked NMDA conductance, which again points to a mixed current or to poor voltage control of the site.
- **Navarrete 2013**: SIC criterion τoff at least twice the slow τoff of mEPSCs (24.9 ± 3.1 ms). SICs insensitive to TTX (n = 3), abolished by 50 µM AP5. These human SICs are an order of magnitude faster than the human SICs of Csemer 2023 (project file); the criterion and the tissue (epileptic) differ `[OWN]`.

### 12.2 The negative result (Fiacco 2007)

`[PDF]` Transgenic mice expressing the Gq-coupled MrgA1 receptor in 80-90 % of astrocytes only. Agonist-evoked Ca2+ rises in these astrocytes "do not increase neuronal Ca2+, produce neuronal slow inward currents, or affect excitatory synaptic activity", tested in Mg2+-free solution with D-serine, TTX and picrotoxin. DHPG (15 µM) and Ca2+ uncaging in single astrocytes produced no SICs either. SIC-like NMDA currents appeared only in hypo-osmotic solution (table), were blocked by DL-AP5 (n = 6), and persisted in IP3R2-knockout slices treated with bafilomycin and TTX (65.5 ± 15.3 pA).

For T2 `[OWN]`: this is the direct counter-evidence to "astrocytic Ca2+ rise implies SIC". With Shigetomi 2008 (PAR-1 yes, P2Y1 no) and Parpura & Haydon 2000 (yes, in culture), the supported statement is that only some Ca2+ signals, in some preparations, release glutamate; swelling releases it without Ca2+.

### 12.3 Time course of astrocytic glutamate exocytosis (Santello 2011)

`[PDF]` Cultured astrocytes, VGLUT1-pHluorin, P2Y1 receptor stimulation (2MeSADP 10 µM, 2 s):
- with TNFα present (wild type, or Tnf-/- after 30 pM TNFα): a biphasic burst, 181.6 ± 60 events/s, "first peak: 200-300 ms; second peak: 400-600 ms" (n = 7);
- without TNFα: 30 ± 9.2 events/s, a small peak at 3.8-4.2 s, spread over 8 s;
- submembrane Ca2+ events rose from 0.33 ± 0.13 to 4.5 ± 0.16 /s/ROI within 300 ms, identically without TNFα;
- TBOA (25 µM) raised detected release ten-fold (0.058 ± 0.008 to 0.56 ± 0.1 nmol/mg protein);
- in slices (mouse P18-P23, dentate gyrus) P2Y1 activation raised mEPSC frequency by 37 ± 11 % (n = 14) through presynaptic NR2B-containing NMDARs.

For T1 `[OWN]`: an exocytosis burst lasting about 0.2-0.6 s after the Ca2+ signal is the measured counterpart of the G_A release event, and uptake competes with it strongly. The same Ca2+ signal gives a ten-fold slower release without TNFα, so release kinetics is not set by Ca2+ alone.

### 12.4 Extrasynaptic receptors: subunit and co-agonist (Papouin 2012)

`[PDF]` Rat CA1 slices.
- Tonic NMDAR current (shift on D-AP5 at +40 mV): 26.8 ± 3.1 pA. It was reduced by Ro25-6981 (15.7 ± 3.0 pA, n = 14) and by the glycine-degrading enzyme BsGO (12.1 ± 2.9 pA, n = 20; "reduced by 54.8%"), and unaffected by zinc (23.2 ± 2.4 pA, n = 11) or the D-serine-degrading enzyme RgDAAO (23.8 ± 4.0 pA, n = 20).
- Synaptic NMDAR responses in adults: unaffected by Ro25-6981 (2 µM), strongly reduced by 250 nM zinc, so mainly GluN2A; at P25, Ro25-6981 left 80.8 ± 5.9 % (n = 6).
- LTP and NMDA neurotoxicity "rely on synaptic NMDARs only"; LTD "requires both synaptic and extrasynaptic receptors".

So in adult CA1 the tonically active extrasynaptic receptors are GluN2B-containing and glycine-gated, against Harris & Pettit 2007 at P14-P22 (section 3): the two differ in age and in the definition of the pool `[OWN]`.

### 12.5 Subunit properties (Paoletti 2013, review)

`[PDF]`
- GluN2A- or GluN2B-containing diheteromers: conductance about 50 pS, Mg2+ IC50 "~15 µM at -70 mV", pCa/pCs about 7.5.
- GluN2C- or GluN2D-containing: 37 pS, IC50 80 µM, pCa/pCs 4.5.
- Deactivation "spans a 50-fold range", "GluN1/GluN2A having the fastest decay (40 ms) and GluN1/GluN2D the slowest (2 s)".
- Triheteromeric GluN1/GluN2A/GluN2B receptors: "15% to >50% of the total receptor population" in hippocampus and cortex.
- Peri- and extrasynaptic sites "are enriched in GluN2B-containing receptors", but strict segregation "is an over-simplification".

**Qualification of section 5** `[CHECK]`: at -70 mV the Block 12 form gives IC50 = 3.57 mM × exp(-0.062 × 70) = 46.5 µM. That is three times Paoletti's 15 µM for GluN2A/2B and below the 80 µM for GluN2C/2D; Qian's Table 1 gives 40 and 18.4 µM at -65 and -75 mV for NR1/2A. Near rest, the Block 12 form is therefore a somewhat weaker block than recombinant GluN2A/2B receptors show, and stronger than GluN2D. Section 5's "within 0.79-1.86 times NR1/2A" holds against Qian's table only.

For T1 `[OWN]`: SIC decays of 200-600 ms (section 2) fall between the GluN2A (40 ms) and GluN2D (2 s) deactivation times, in the range expected for GluN2B-containing receptors; the GluN2B value itself is in the review's figure and is not quoted here.

Sources of this section: Parri HR et al. 2001 [10.1038/90507](https://doi.org/10.1038/90507); Kang N et al. 2005 [10.1152/jn.00448.2005](https://doi.org/10.1152/jn.00448.2005); Navarrete M et al. 2013 [10.1093/cercor/bhs122](https://doi.org/10.1093/cercor/bhs122); Fiacco TA et al. 2007 [10.1016/j.neuron.2007.04.032](https://doi.org/10.1016/j.neuron.2007.04.032); Santello M et al. 2011 [10.1016/j.neuron.2011.02.003](https://doi.org/10.1016/j.neuron.2011.02.003); Papouin T et al. 2012 [10.1016/j.cell.2012.06.029](https://doi.org/10.1016/j.cell.2012.06.029); Paoletti P et al. 2013 [10.1038/nrn3504](https://doi.org/10.1038/nrn3504).

### 12.6 The astrocytic vesicles and their release burst (Bezzi 2004)

`[PDF]` Adult rat hippocampus (immunogold electron microscopy) and cultured rat astrocytes (TIRF imaging).
- **Which astrocytes.** VGLUT transcripts in "almost 25%" of the astrocytes tested by single-cell PCR; by immunofluorescence in the dentate molecular layers, 32 % of GFAP-labelled cells were positive for VGLUT1 and 8 % for VGLUT2; the discussion gives 25-40 % positive cells. VGLUT1 signal in about 27 % of astrocytic processes, VGLUT2 in about 8 %.
- **The vesicles.** Mean diameter 27.6 ± 12.3 nm (n = 49), against 26.9 ± 8.6 nm (n = 45) for synaptic vesicles; they carry the SNARE cellubrevin (colocalised with VGLUT in 85 ± 7 %, n = 222 vesicles) and sit in small groups next to neuronal structures bearing glutamate receptors.
- **The release burst** (2 s pulse of DHPG, 20 frames/s, n = 9):
  - fusion rate 0.5 ± 0.07 /s before the stimulus, rising about 500-fold "within 100-150 ms";
  - peak 360 ± 22 /s in the next 50 ms, back to the prestimulus rate "after a total of 600 ms", and no further fusion during the rest of the application;
  - "The burst lasted 500-600 ms, but most fusions occurred within the first 200 ms";
  - the burst precedes the cell-averaged Ca2+ rise, which peaks 1.4 s after the start of DHPG.
- **How much is released.** Over 3 min of DHPG, 34 ± 5 (10 µM, n = 4), 106 ± 12 (100 µM, n = 10) and 120 ± 18 (1,000 µM, n = 6) fusion events per astrocyte (mean surface 1,165 ± 220 µm2); only 34 ± 10 % of the vesicles in the TIRF field fused at 1,000 µM.
- **Dependence.** BAPTA-AM reduced the fusion events by 88 ± 6 %, tetanus toxin by 95 ± 10 %.
- **It is glutamate, and it reaches NMDA receptors.** In astrocyte-sensor cell pairs (17 pairs), each burst was followed by a Ca2+ rise in the NMDAR-expressing sensor cell, 680 ± 56 ms from flash peak to Ca2+ peak, reduced by AP5 (-75 ± 9 %, n = 6 pairs) and abolished by tetanus toxin although astrocytic Ca2+ still rose. A second DHPG pulse 3 min later that evoked fewer fusions gave a smaller sensor response (n = 3 pairs).

For T1 `[OWN]`:
- Two independent measurements (this paper with mGluR stimulation, Santello 2011 with P2Y1 stimulation, section 12.3) give a release burst of about 0.2-0.6 s that then stops although the agonist stays. Release is a brief, self-terminating event per activation, the form Block 12 uses, and its duration can be compared with the release kernel of G_A.
- Only a quarter to 40 % of dentate astrocytes carry the vesicular machinery, and a third of the docked vesicles fuse: a fraction of release-competent astrocytes below 1 is supported for the network model.

Source: Bezzi P et al. 2004 [10.1038/nn1246](https://doi.org/10.1038/nn1246).
