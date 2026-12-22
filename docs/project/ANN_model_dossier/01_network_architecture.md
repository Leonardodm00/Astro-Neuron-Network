# ANN model dossier 01 -- network architecture: populations, geometry, wiring, astrocyte links

| Date | Change |
|---|---|
| 2026-12-18 | v1. Written from the repository at `main` 23bce19 (`HPC_single_run.py`: `build_topology`, `resolve_population_from_density`; `ASD_fun_BD_cpp.py`: `voronoi_astro_gj_pairs`, `sic_pairs`, `nearest_astro_for_synapse`, `weibull_connections`; `HPC_main_sweep.py`; the launchers of the four campaigns), `specs/SPEC.md` Blocks 8 and 12, project knowledge `Report5_Topology_Wallach.md`. Statistics: `scripts/check_model_numbers.py`, section F (the library's own builder, 50 random networks per geometry). Wallach et al. 2014 (project knowledge, pages on the network model and Fig. 2 read) and Lallouette et al. 2014 (PubMed Central, full text) read for the gap-junction rule and its cap. |
| 2026-12-22 | Section 1, last paragraph: the author's statement of 2026-06-18 on the cultures, what Mossink et al. 2022 report for Ngn2-only networks (full text read), and the decision to add inhibition (D-023). Nothing implemented; the table of section 1 still describes every campaign. |

Tags are defined in `00_README_index.md`. All positions and distances are in micrometres in the plane of the culture.

## 1. Populations and modes

| item | value | basis |
|---|---|---|
| neurons | one population of $N_n$ identical excitatory CAdEx neurons (02); no inhibitory neurons | `[CODE]`: the only synaptic currents are AMPA and NMDA with reversal 0 mV; the constant `E_Iper` (80 % excitatory) is defined and read by nothing |
| astrocytes | $N_a$ identical astrocytes (04), present only in Full mode | `[CODE]` |
| `MODE=Neuronal` | neurons and synapses only; no astrocyte, gap-junction, release or SIC object exists; every astrocyte axis and the contact gate are not read | `[CODE: build_and_run, build_axis_declaration]` |
| `MODE=Full` | neurons, synapses, astrocytes, gap junctions, release units, synapse-astrocyte links in both directions, SIC pairs | `[CODE]` |
| a third mode 'Astrocytic' | astrocytes driven by Poisson glutamate pulses; exists in the library, used by no campaign | `[CODE]` |
| ratio of neurons to astrocytes | not a model parameter: set at launch by the two densities and constant within a campaign; 1:1 in both Full campaigns | `[CODE: launchers; handoff of 2026-12-16, section 12]` |

The absence of inhibition is a modelling choice. For comparison, the network model of Doorn et al. 2025 is also purely excitatory, and the cultures it describes are hiPSC-derived excitatory neurons `[FT: PMC12092834]`. Whether the cultures this project compares with contain inhibitory neurons is not recorded in the repository or in the documents read here: the paper needs that statement from the experimental side `[NOT VERIFIED]`. **[added 2026-12-22]** The author stated on 2026-06-18: "my in vitro cultures uses NGN2 pure glutamatergic with glia at div 40-70" `[CHAT: "Grounding model parameters to patch clamp findings", the user's turn]`; to be confirmed for each culture a campaign targets (GiuliaGate, LindaColloDUP), which the repository does not record. Neurons induced by Ngn2 are glutamatergic; in the study that builds excitatory-inhibitory human networks on MEAs the GABAergic neurons are induced separately (Ascl1 with forskolin) and mixed in at chosen ratios, the Ngn2-only network being its "E/I ratio 100:0", and picrotoxin at DIV 49 left the network burst duration of 100:0 networks unchanged while it lengthened that of 65:35 networks `[PUBMED-FT: Mossink et al. 2022, Mol Psychiatry 27:1-18, PMC8960401, doi:10.1038/s41380-021-01117-x]`. On 2026-12-22 the author decided to add inhibition to the model (D-023); its form is open and nothing is implemented.

## 2. Geometry and cell numbers

Cells are points in a square patch $[0, c_{\max})^2$. Neuron positions are drawn independently and uniformly on the square; astrocyte positions likewise, independently of the neurons; no minimum distance, no grid, no margin `[CODE: build_topology, lines 665 and 779]`. Cell numbers follow from areal densities: $N = \mathrm{round}(\text{density} \times (c_{\max}/1000)^2)$ `[CODE: resolve_population_from_density]`.

| campaign | mode | $c_{\max}$ (um) | density (per mm$^2$) | $N_n$ | $N_a$ | basis |
|---|---|---|---|---|---|---|
| GiuliaGate, tag `cadex_hhgap_clamp_v1` | Full | 300 | 1200 neurons + 1200 astrocytes | 108 | 108 | `[CODE: GiuliaGate/launch_GG.sh]` |
| LindaColloDUP neurons-only, `lcdup15_rho1300_neur_n01` and `_n02` | Neuronal | 350 | 1300 neurons | 159 | 0 | `[CODE: LindaColloDUP/launch_LCDUP.sh]` |
| LindaColloDUP full, `lcdup15_rho1700_full_f01` | Full | 350 | 850 neurons + 850 astrocytes | 104 | 104 | `[CODE: LindaColloDUP_Full/launch_LCF.sh; LOG: D-017]` |

The simulated patch is a small piece of a culture: 0.09 mm$^2$ or 0.1225 mm$^2$. The model's densities are launch settings chosen by the author; the GiuliaGate density (1200 + 1200 per mm$^2$) differs from the plating density stated in that paper's draft (1200 cells per mm$^2$ in total), and the density of the cultures on the recording day was not compared with it `[LOG: D-003]`. Mean nearest-neighbour distance between neurons: 15.1 um (GiuliaGate), 14.4 um (neurons-only), 17.8 um (full) `[RUN: section F, finite square, 50 networks each]`.

## 3. Neuron-to-neuron wiring

**Rule used by all four campaigns: flat (distance-independent) Bernoulli wiring** (`CONN_RULE=flat`) `[CODE: launchers]`. For each ordered pair of distinct neurons $(j, i)$, $j \neq i$, a synapse from $j$ to $i$ exists with probability $p_{\mathrm{conn}}$, independently of every other pair and of the positions; no autapses; at most one synapse per ordered pair `[CODE: build_topology, lines 672-678]`.

- $p_{\mathrm{conn}}$ (code `conn_prob`) is a **network-level** parameter: drawn once per topology, uniformly on the campaign's interval, shared by all runs on that topology, stored with every run. Intervals: GiuliaGate $\mathcal U[0.05, 0.4]$; the three LindaColloDUP campaigns $\mathcal U[0.01, 0.4]$ `[CODE: prior_config.tsv files, launch_LCDUP.sh]`.
- The in-degree of each neuron is Binomial($N_n - 1$, $p_{\mathrm{conn}}$), with mean $p_{\mathrm{conn}}(N_n - 1)$ `[OWN]`. At the low end the network is barely recurrent: at $p_{\mathrm{conn}}$ = 0.01 and $N_n$ = 159 the mean in-degree is 1.58 and 20.4 % of the neurons receive no synapse `[SPEC: section 8, exact binomial and a Monte Carlo of the rule]`.
- No synaptic delay, no distance-dependent delay, no weight heterogeneity: every synapse has the same parameters within a run (03).

A distance-dependent alternative exists and is **not** used by these campaigns: `--conn_rule weibull`, $p(d) = p_0 \exp(-(d/d_0)^{\beta})$ with $(p_0, d_0, \beta)$ drawn per topology, optionally with periodic boundaries `[CODE: weibull_connections]`.

## 4. Position of each synapse (bouton)

Each synapse $s$ gets a position, used only to choose its astrocyte (section 5): the dynamics of the synapse do not depend on it `[CODE]`. The bouton lies on the straight segment between the two somata, at distance $d_s$ from the **postsynaptic** soma towards the presynaptic one:

$$d_s = \delta + D_s, \qquad \delta = 15\ \mathrm{um}, \qquad D_s \sim \text{the table } \texttt{synapse\_pdist.csv} \tag{T1}$$

Reading: $D_s$ is drawn from a tabulated probability over the radii 0, 1, ..., 218 um (weights `Syn_prob` normalised to 1); $\delta$ (`displ_bias`) keeps the bouton off the soma centre. A draw with $d_s$ larger than the soma-to-soma distance is redrawn, up to 50 times, after which the bouton is put at the midpoint; somata closer than $\delta$ also get the midpoint `[CODE: build_topology, lines 698-753]`.

What the table gives `[RUN: sections F and G]`: the tabulated distribution has its mode at 0 um, median 2 um, mean 6.7 um, 95th percentile 30 um; 78.9 % of its mass lies below 10 um. So the distance from the postsynaptic soma to the bouton has median 17.0 um, 5th percentile 15.0 um and 95th percentile about 43 um in all three geometries: **boutons sit perisomatically, 15 to about 45 um from the postsynaptic soma**.

**Discrepancy to settle before the paper describes this rule.** The docstrings call the table the "chi-squared(4) Sholl distribution" of dendritic length, peaking 40-50 um from the soma (morphometry of hiPSC-derived neurons, the two DOIs cited in `get_dendrite_prob`). The table actually stored is the output of `get_dendrite_prob`: the dendritic volume in a 1-um shell divided by the **volume of that spherical shell**, which falls steeply with radius, so its mass sits next to the soma and only 2.3 % of it lies at or beyond 40 um `[CODE: lines 4027-4127; RUN: section G]`. The paper can state the rule as implemented (T1 with the measured quantiles); it should not state that bouton distances follow the Sholl profile.

## 5. Synapse-to-astrocyte links and the contact gate (Full mode)

`topology_mode='wallach'` in every campaign (the pipeline default) `[CODE]`.

1. **Viable link.** Each bouton is assigned to its **nearest astrocyte**, if that astrocyte's soma lies within $r_{\mathrm{StoA}}$ = 70 um of the bouton (`stoa_cutoff`); otherwise the synapse has no astrocyte. A synapse has at most one astrocyte; an astrocyte may have any number of synapses `[CODE: nearest_astro_for_synapse]`.
2. **Contact gate.** Each viable link is kept independently with probability $p_{\mathrm{gate}}$ (code `stoa_gate_p`), a network-level parameter drawn once per topology: $\mathcal U[0.2, 1]$ in both Full campaigns. The draws come from a generator of their own, not from the position or wiring streams; $p_{\mathrm{gate}} = 1$ makes no draw `[CODE: build_topology, lines 841-860; SPEC: Block 8]`.
3. **Both directions use the same kept list**: synapse $s$ contributes its slow cleft glutamate to the astrocyte's median (04, A1) and receives the astrocyte's gliotransmitter on its presynaptic receptors (04, A10; 03, S12). A dropped link is dropped in both directions.

The set $\mathcal J_a$ of 04 is the set of synapses kept for astrocyte $a$. The gate thins the tripartite synapses; it does **not** thin the SIC pairs (section 7) `[SPEC: Block 12, confirmed by the author 2026-11-04]`.

## 6. Gap junctions between astrocytes (Full mode)

Astrocytes $a$ and $b$ are coupled (in both directions) iff (i) they are joined by an edge of the Delaunay triangulation of the **joint** point set of neuron and astrocyte somata, i.e. their cells in the joint Voronoi tessellation share a border, and (ii) their somata are at most $d_{\mathrm{gj}}$ = 150 um apart (`gj_max_dist`) `[CODE: voronoi_astro_gj_pairs]`. A neuron lying between two astrocytes removes their adjacency: this is the construction of Wallach et al. 2014, who coupled every pair of astrocytes whose regions share a border in the Voronoi diagram of all cells of a culture `[KB, pages read: their section on experimental-based network modelling and Fig. 2]`, adopted in 2026-05 in place of an all-pairs-within-200-um rule `[KB: Report5_Topology_Wallach.md]`. Three differences from that paper `[KB, same pages; OWN]`: (1) their cell positions are those of imaged cultures and include a third class of unclassified cells, whose regions also separate astrocytes; here positions are uniform random and only neurons and astrocytes exist; (2) with their cell mix most model astrocytes had very few coupled neighbours, many none (their Fig. 2D); here, with as many astrocytes as neurons, the mean is 2.9 partners (section 8); (3) **the 150 um cap is this project's addition**: the pages read state no distance limit, and the code comment that points to Lallouette et al. 2014 for it is not borne out by that paper's text, where no 150 um distance appears and the linking distance of its distance-based networks is varied between 5 and 120 um `[FT: PMC3997029]`. The cap should be described as a choice of this model. The coupling strength is not a property of the edge: every edge carries the flux (A5) with the astrocyte parameters $F$, $I_\Theta$, $\omega_I$.

## 7. SIC pairs: which astrocytes reach which neurons (Full mode)

Astrocyte $a$ and neuron $i$ form a SIC pair iff they are joined by an edge of the same joint Delaunay triangulation; **no distance cap** (author, 2026-11-04), so the long edges at the boundary of the patch are pairs too `[CODE: sic_pairs, max_dist = inf; SPEC: Block 12]`. No random draw; independent of the synapses and of the contact gate. $\mathcal P_i$ of 04 is the set of astrocytes paired with neuron $i$. The rule rests on the reading that the receptors carrying slow inward currents are extrasynaptic and spread over the neuron's arbour (literature digest `docs/project/ts1_digest/TS1_SIC_evidence_digest.md`); the author's alternative, the astrocytes of the neuron's own input synapses, was not adopted `[SPEC: section 4 and Block 12]`.

## 8. Topology statistics of the three geometries

`[RUN: section F]`: 50 random networks per geometry built with `HPC_single_run.build_topology` itself (flat rule, gate 1, seeds 20261218 + 1000 k), at one mid-box connection probability per geometry. Entries are the mean over the 50 networks, with the range over networks in brackets.

| quantity | GiuliaGate (108 + 108, 300 um, $p_{\mathrm{conn}}$ 0.225) | neurons-only (159, 350 um, $p_{\mathrm{conn}}$ 0.205) | full (104 + 104, 350 um, $p_{\mathrm{conn}}$ 0.205) |
|---|---|---|---|
| synapses per network | 2604 [2495, 2675] | 5153 [5033, 5318] | 2198 [2108, 2284] |
| mean in-degree | 24.1 | 32.4 | 21.1 |
| bouton distance from the postsynaptic soma: 5 % / median / 95 % (um) | 15.0 / 17.0 / 42.7 | 15.0 / 17.0 / 43.1 | 15.0 / 17.0 / 43.2 |
| synapses with an astrocyte within 70 um (viable links / synapses) | 100 % | -- | 100.0 % (lowest network 99.95 %) |
| synapses per astrocyte at gate 1 (mean) | 24.1 | -- | 21.1 |
| astrocytes with no synapse at gate 1 | 7.3 % [0.9, 13.0] | -- | 9.0 % [1.9, 18.3] |
| gap-junction partners per astrocyte (mean) | 2.92 [2.63, 3.19] | -- | 2.91 [2.58, 3.25] |
| astrocytes with no gap junction | 2.6 % [0, 6.5] | -- | 2.7 % [0, 6.7] |
| median gap-junction length (um) | 22.5 | -- | 26.7 |
| SIC pairs per network | 316 [292, 341] | -- | 304 [280, 331] |
| partner astrocytes per neuron (mean) = partner neurons per astrocyte | 2.93 [2.70, 3.16] | -- | 2.92 [2.69, 3.18] |
| neurons with no SIC partner (count per network) | 2.7 [0, 6] | -- | 2.7 [0, 7] |
| median SIC pair distance (um) | 22.6 | -- | 27.0 |
| longest SIC pair (um), mean over networks [range] | 191 [98, 289] | -- | 222 [104, 337] |

Notes for the paper:
- With boutons perisomatic and astrocytes at these densities, essentially every synapse has an astrocyte within 70 um: the 70 um cutoff is not what limits the tripartite synapses in these geometries, the contact gate is `[RUN; OWN]`.
- A synapse's astrocyte is the one nearest to its bouton, hence close to the postsynaptic soma; an astrocyte with no synapse at gate 1 is one that is nearest to no bouton `[OWN]`.
- The numbers of SIC pairs agree with the earlier measurement on five GiuliaGate layouts (302-326 pairs, 2.8-3.0 partners per neuron, median 22 um) `[SPEC: Block 12]`.
- At a different $p_{\mathrm{conn}}$ only the synapse counts change (in proportion); gap junctions and SIC pairs depend on positions alone `[OWN; CODE]`.

## 9. What a network realisation consists of, and what is random at which level

| level | drawn | when | shared by |
|---|---|---|---|
| topology | neuron and astrocyte positions, the synapse list, bouton positions, gap junctions, viable links and the gate's kept list, SIC pairs; $p_{\mathrm{conn}}$ and $p_{\mathrm{gate}}$ | once per topology (pure NumPy, before the simulator starts) | all runs on the topology |
| network (build) | $V_i(0)$, $b_i$; astrocyte starting phases; the 5 % spread of the release stores | once per topology, from seeds derived per topology | all runs on the topology |
| run | the parameter vector; membrane noise; asynchronous-release draws | once per run, from the run's own seed, applied inside the compiled binary and read back | -- |

`[CODE: HPC_single_run.py, "Random-number seeding"; SPEC: Block 11]`. The number of runs per topology equals the number of workers of a cluster task (48 on the 48-core nodes: all of n02 and of GiuliaGate; 192 on the 192-core nodes that n01 and the full-model campaign also used), each with its own parameter vector, so the independent sample size along $p_{\mathrm{conn}}$ and $p_{\mathrm{gate}}$ is the number of topologies, not the number of runs `[CODE: build_axis_declaration; handoffs of 2026-11-17 and 2026-12-12]`.

## 10. Files that hold a realisation

`topology.npz` per topology: `N_pos`, `S_i`, `S_j` (pre, post), `S_x_syn`, `S_y_syn`, `A_pos`, `GJ_i`, `GJ_j`, `StoA_i`, `StoA_j` (kept links: synapse, astrocyte), `StoA_viable_i`, `StoA_viable_j` (before the gate), `SIC_i` (astrocyte), `SIC_j` (neuron); `topology_meta.json` holds $c_{\max}$, the seeds, `conn_prob`, `stoa_gate_p`, the link counts `[CODE; SPEC: Blocks 8, 12]`. A figure of the layout with the joint Voronoi tessellation is written per topology (`spatial_layout.png`) `[KB: Report5]`: a ready source for a schematic of the architecture.
