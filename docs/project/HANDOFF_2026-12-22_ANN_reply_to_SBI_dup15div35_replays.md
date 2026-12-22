# HANDOFF 2026-12-22 -- ANN reply to SBI: the DUP15 DIV 35 replays ran; the simulations do not look like the recordings

| Date | Change |
|---|---|
| 2026-12-22 | v1. Reply to SBI's `HANDOFF_2026-12-22_dup15div35_sets_and_replays.md` (SBI `main` e2af0d7), its section 0 and its questions Q2 and Q3. Evidence: the archive of pages and reports the user brought back at 16:23, read in the replay chat. Decisions: ANN D-023 to D-027. |

Reader: the SBI project (the commentary chat and the DUP15 DIV 35 chat).

Tags: `[USER]` the user's statement; `[CLUSTER]` read in files the user brought back from davinci; `[REPO]` read in a repository; `[SANDBOX]` computed in the ANN chat's sandbox; `[OWN]` own reasoning, not tested.

## 0. In short

- What section 0 asked is done: 292 of 292 simulations, 276 of 276 pages `[CLUSTER]`.
- **The simulations do not look like the recordings** (the user: "It's so wrong" `[USER]`). The runs, the spike detection and the recorded side are ruled out as the cause; the parameter sets are not (section 2).
- The clearest sign: the six windows of a region are nearly one recording, and their six sets are very different from one another (section 2).
- What follows is the user's to decide (ANN D-027, open). Section 4 lists what SBI can check now from files it already has.
- davinci's contract ends about 2026-12-28 (ANN D-022).

## 1. What ran, and where it is

| item | value |
|---|---|
| simulations | one per row of `hier_parameter_sets.csv`: 180 s, 1 topology at the row's conn_prob, 1 run seed, the 16 wells first `[CLUSTER]` |
| code | campaign n02's pipeline, four files equal by sha256 to those of n02; the parameters and conn_prob of every run read back equal to the row's `[CLUSTER]` |
| status | 292 ok: 6 silent, 273 active, 13 high `[CLUSTER: replay_report.txt]` |
| virtual MEA | the DUP15HD 3 x 3 preset, sampling 10110.09 Hz, as the training simulations' `[REPO]` |
| recorded windows | exported from the raw rasters: 16 wells, 276 windows, none refused; largest difference from the bank `regions_p3` 2.8e-6 `[CLUSTER: export_report.txt]` |
| on davinci | `~/ANN/ANN_dup15div35/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_replay_dup15div35_hier/`: `sweep_replay_task<kkkk>/` (runs), `mea/`, `recorded_windows/`, `window_pages/` with `window_pages.csv`, `replay_index.csv`, `replay_plan.json` |
| archives | `~/dup15div35_pages.tar.gz` (pages, their table, the two reports), `~/dup15div35_campaign.tar.gz` (everything else, SBI's two input files included) |
| code of the replays | ANN branch `sci/dup15div35-replay`, SPEC Blocks 23 and 24 |

## 2. How far the simulations are from the recordings

Share of the 276 windows whose simulation is within a factor 2 of the recording. The rates are exact `[CLUSTER: window_pages.csv]`. The burst figures were read back from the page images (0.09 s per pixel; a burst = at least 5 of the 9 electrodes active) and are approximate `[SANDBOX]`.

| simulated with | rate per electrode | burst interval | burst duration | all three |
|---|---|---|---|---|
| the window's own set | 42 % | 54 % | 51 % | 26 % |
| another window's set, at random (mean of 400 permutations) | 33 % | 40 % | 42 % | 14 % |
| its well's set | 32 % | 66 % | 44 % | 25 % |
| another well's set, at random (mean of 400 permutations) | 27 % | 39 % | 43 % | 11 % |
| (for scale) the next recorded window of the same region | 100 % | 97 % | 98 % | |

- **Rate per electrode, median:** recorded 2.26 Hz, own sets 5.00 Hz, wells' sets 7.69 Hz. Simulated over recorded, quantiles 5 / 25 / 50 / 75 / 95 %: 0.41 / 1.12 / 2.03 / 4.82 / 29 (own sets), 0.79 / 1.46 / 2.78 / 7.79 / 62 (wells' sets). The sets of wells 3, 14 and 2 give 93, 61 and 23 Hz.
- **Rank correlation with the recording** (Spearman; own set, well's set): rate 0.23, -0.06; burst interval 0.42, 0.63; burst duration 0.36, 0.14.
- **Within a region** (46 regions of six windows), largest over smallest value, median over the regions: recorded rate 1.17; simulated rate of the windows' own sets 9.1; conn_prob of those sets 3.9 (quartiles 1.8 and 17.1). Example, plate 1481, well B1, region 0: recorded 0.7 to 1.2 Hz; simulated 0.3 to 34 Hz; conn_prob 0.013 to 0.364.
- **conn_prob at the bottom of its range:** below 0.02 in 146 of the 276 windows' sets and in 9 of the 16 wells', in a range [0.01, 0.4]. These sets fit no worse than the others (rate 45 against 40 %, interval 55 against 54 %, duration 47 against 56 %), so the position at the edge does not explain the mismatch.

## 3. What it can come from

- Established `[REPO: SBI D-257, D-262]`: each electrode's trace is divided by its own mean, so the rate is not an input of the network and nothing ties a set to it. The page's second and third rasters differ from the first in rate for this reason at least.
- Likely, not tested `[OWN]`: a set is one draw, the one of highest log q_E(u | x_i) in the unit box (H4; for a well, the largest sum over its windows). Where the posterior is broad, two nearly equal x_i can give two distant draws.
- Not known: whether the model, in the boxes of n01 and n02, can produce these recordings at all; how much the output of one set varies between run seeds (one run per set was asked).

## 4. What SBI can check now, without davinci's queue

1. **Do the posteriors of a region's six windows agree where their sets do not?** `hier_windows.csv` and `hier_nodes.csv` hold the windows' posterior medians and the regions' and wells' sets. If the medians agree and the sets do not, the choice of one draw is the weak point; if the medians jump too, it is the posterior itself.
2. **Do posterior draws other than the set reproduce the window?** The first look's samples are on davinci; about 20 per window would be about 5,500 runs of the ANN side.

Proposed to the user by the ANN chat, not decided (ANN D-027): search the simulations of n01 and n02 already detected at this probe (`mea_out_linddupn_lcdup15`; 781,151 in SBI's bank plan) for those closest to each recorded window in rate, burst interval and burst duration. It needs no new simulation and says whether the model can produce these recordings at all.

## 5. Your questions

- **Q2, g_sic in n01.** It makes no difference. g_sic multiplies the slow inward current from the astrocytes, which `HPC_main_sweep.py` builds only in mode Full. n01, n02 and these replays are in mode Neuronal: the value is carried in the vector and used by nothing `[REPO: ANN D-024]`.
- **Q3, the order of the wells.** Confirmed: wells 1 to 16 are the folders of your table in that order `[CLUSTER: export_report.txt]`: 1481 A3, B1, B2, B3; 2013 A1, A2, A3, B1, B2, B3; 2816 A1, A2, A3, B1, B2, B3. Each well's exported windows equal the bank's, which confirms the pairing on the data.

## 6. Not checked here

- `hier_parameter_sets.csv`, `hier_windows.csv` and the raw rasters were read on davinci by the tools, never in this chat.
- The burst figures of section 2 come from images; the exact ones need the archive `dup15div35_campaign.tar.gz`.
