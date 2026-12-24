# Register of identification codes -- Astro-Neuron-Network

Every equation and every implementation of an algorithm in this repository
has an identification code (`scientific-coding`, section 12). The codes and
their history are kept in `specs/register/units/*.yaml`; this file is written
from them by `python specs/register/eqcodes.py render` and is not edited by
hand. It is updated in the commit that changes the code it describes. History
rows are appended, never edited or deleted.

Format of a code: `<AREA>-<OBJECT>-<NN>` (capitals and digits; `<NN>` is the
revision, two digits, from `01`).

Areas:

| Area | What it covers |
|---|---|
| AIC | Astrocyte initial conditions: the quiescent and the driven state and their integration, and the initial values of the release units (ASD_fun_BD_cpp.py) |
| AST | Astrocyte model (G-ChI): receptor activation, IP3, calcium, gating variable, gap-junction and exogenous fluxes, events, numerical scheme (ASD_fun_BD_cpp.py) |
| CPL | Couplings between synapses, astrocytes and neurons: glutamate seen by the astrocyte, gliotransmitter on the synapse, slow inward currents (ASD_fun_BD_cpp.py) |
| GLT | Gliotransmission: release of gliotransmitter by the astrocyte and its resources (ASD_fun_BD_cpp.py) |
| KEEP | What the sweep keeps: discard of a run, abort of a chunk, seed verification, refusal of an inconsistent campaign folder (HPC_main_sweep.py) |
| NET | Network construction in the library: random cell positions, distance-dependent connection, gap-junction, SIC and synapse-astrocyte pair rules (ASD_fun_BD_cpp.py) |
| NEU | Neuron model (CAdEx): membrane and adaptation equations, noise, bias, threshold, reset, refractory rule, initial values, numerical scheme (ASD_fun_BD_cpp.py) |
| PRI | Priors of the sweep: the scale rule, the transforms and the draws of the swept parameters; the values of the boxes are not units (HPC_main_sweep.py) |
| REC | Records written by the drivers: what is stored for a run and how it is identified (HPC_single_run.py, HPC_main_sweep.py) |
| REG | Parameter registry of the drivers: axes, groups, mappings from registry names to model variables (HPC_single_run.py, HPC_main_sweep.py) |
| RNG | Random-number scheme: seeds, generators, what each draw is made from and in which order (HPC_single_run.py, HPC_main_sweep.py) |
| RUN | Assembly and run of one network in the single-run driver: device, time step, groups, order of construction (HPC_single_run.py) |
| STA | Summary statistics computed by the drivers from a run (HPC_single_run.py, HPC_main_sweep.py) |
| SWP | Assembly and run of one network in the sweep's worker, and the sweep's arguments that reach the model (HPC_main_sweep.py) |
| SYN | Synapse model: resources, synchronous and asynchronous release, receptor activation, synaptic and slow inward currents on the neuron, numerical scheme (ASD_fun_BD_cpp.py) |
| TOP | Topology built by the drivers: positions, connection rules, pair lists, bouton placement (HPC_single_run.py) |

Adopted at commit: 37fd747, 2026-12-23.

## 1. Codes in force

| Code | Name | Kind | Reach | Places | Fingerprint |
|---|---|---|---|---|---|
| AIC-ASREF-01 | Astrocytes start refractory | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `2cf3bcf66b1fe4e4` |
| AIC-DCA-01 | Driven state: calcium balance | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `8de3786c85b2c748` |
| AIC-DCYC-01 | Driven state: sampled cycle | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state` | `fa1fd1fc5a078e53`<br>`64a4697d85cbc2a0` |
| AIC-DDRV-01 | Driven state: glutamate drive | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state` | `b8235388d1ed1d3c`<br>`b80e8aa3081c3293` |
| AIC-DEXO-01 | Driven state: exogenous flux | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `a519a97e6508bf87` |
| AIC-DGAMA-01 | Driven state: receptors | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `f3ceb7af565e6af2` |
| AIC-DHGAT-01 | Driven state: inactivation gate | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `d5a96979b2dfea81` |
| AIC-DHINF-01 | Driven state: h_inf | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `0465416de4314dd9` |
| AIC-DINT-01 | Driven state: integration | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state` | `abc40636ad9c2ee7`<br>`843610b30fccef2c` |
| AIC-DIP3-01 | Driven state: IP3 balance | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `f1b2ca83fdea8ed6` |
| AIC-DMINF-01 | Driven state: m_inf | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `990bf913c3f3f243` |
| AIC-DOSC-01 | Driven state: fixed point or oscillation | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state` | `5c12dc8db7075c6d` |
| AIC-DPAR-01 | Driven state: which constants follow the run | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:<module>`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state` | `c3514dabaa392d3b`<br>`9c80236d187c62fa` |
| AIC-DQ2-01 | Driven state: Q_2 | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `97110ed21bf2a85a` |
| AIC-DSTAT-01 | Driven state: state returned without a cycle | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state` | `7e164df4cb94dff4` |
| AIC-DTAUH-01 | Driven state: tau_h | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state.rhs` | `4d5e4372efb25a14` |
| AIC-DTRGH-01 | Driven state: troughs and period | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_state` | `ec61a1a955c6f65f` |
| AIC-DUNIT-01 | Driven state: constants in uM and s (doubtful) | table | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astro_constants_um` | `bf0012979ef5d9c4` |
| AIC-FIXPT-01 | Start at the common state | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_ics` | `2a565038eb716f39` |
| AIC-GA0-01 | Initial gliotransmitter | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `b393ebbf6a09a374` |
| AIC-GLREF-01 | Release units start refractory | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `3d43ff36e572d095` |
| AIC-JIT-01 | Per-cell jitter factors | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_ic_jitter` | `7451484eb9cd2d0d` |
| AIC-LINK-01 | Drive of linked and unlinked astrocytes | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:<module>`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_ics` | `ad831e1967d6ca20`<br>`0d7691fcb08f3cd8` |
| AIC-PHASE-01 | Phase of each astrocyte on the cycle | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_ic_phases` | `97e5a8ea30ab5828` |
| AIC-PHIDX-01 | Start on a cycle at the own phase | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_driven_ics` | `d7cf05d483db4034` |
| AIC-QCA-01 | Quiescent state: calcium balance | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `b811ba728e869603` |
| AIC-QGAMA-01 | Quiescent state: receptors | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `68db5ef2d1d08786` |
| AIC-QHGAT-01 | Quiescent state: inactivation gate | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `d5a96979b2dfea81` |
| AIC-QHINF-01 | Quiescent state: h_inf | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `1bf205ba7263fda4` |
| AIC-QINT-01 | Quiescent state: integration and final value | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state` | `c8d6a2aea72118d5`<br>`a0b1c59650b1b29e`<br>`965d9f077faeed3c` |
| AIC-QIP3-01 | Quiescent state: IP3 balance | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `091cece938c4b849` |
| AIC-QMINF-01 | Quiescent state: m_inf | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `8043abf91796e127` |
| AIC-QQ2-01 | Quiescent state: Q_2 | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `4ff44dffbc1e73cf` |
| AIC-QTAUH-01 | Quiescent state: tau_h | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state.rhs` | `a29e31ef79cbbc99` |
| AIC-QUNIT-01 | Quiescent state: constants without units (doubtful) | table | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:_astrocyte_steady_state` | `22bde17e47cd7d04` |
| AIC-STEAD-01 | Start from the quiescent state with jitter | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `9dd0ab1ec1ad57e3` |
| AIC-XAJIT-01 | Initial gliotransmitter reserve with jitter | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `86f75bcb53d38a7e` |
| AST-CA-01 | Calcium balance | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `7a7abdab29186b9b` |
| AST-EVRF-01 | Astrocyte calcium event: refractory rule | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `d5fe5a0909835c1d` |
| AST-EVTH-01 | Astrocyte calcium event: threshold | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `0330f30cbbaeee1d` |
| AST-EXO-01 | Exogenous IP3 flux toward a set-point | equation | option:astro_exo_flux | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `e3cd4c8f3b367e4e`<br>`b8c866293082b71b` |
| AST-GAMMA-01 | Activated fraction of the astrocyte receptors | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `62b59c7ae0c9b654`<br>`13f6c6ca7e4b16ee` |
| AST-GJFLX-01 | IP3 flux through one gap junction | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `35c7841e437e481e` |
| AST-GJLNK-01 | Gap-junction link table | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `37bd78cd3aaff1fc` |
| AST-GJNUM-01 | Numerical setting of the gap-junction group (doubtful) | scheme | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `b7827618b6d1596d` |
| AST-GJSUM-01 | Sum of the gap-junction fluxes onto an astrocyte | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `fc1ad613ac55afc1`<br>`866897deb662a0b2` |
| AST-HGATE-01 | Inactivation gate of the IP3 receptor | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `05fb763476f8cbdf` |
| AST-HINF-01 | Steady value of the inactivation gate | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `27914890460cec19` |
| AST-IP3-01 | IP3 balance | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `c7cf66ffa01a68a3` |
| AST-MINF-01 | Steady activation of the IP3 receptor | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `22325bbef21f1951` |
| AST-NUM-01 | Numerical scheme of the astrocyte group | scheme | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `516fae08b48809a4`<br>`9328e06146fa8b96`<br>`74a81e1eece95efa` |
| AST-POS-01 | Random astrocyte positions | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `9ac38edab2e8be70` |
| AST-Q2-01 | Effective calcium affinity of inactivation | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `901e029bd93ebef1` |
| AST-TAUH-01 | Time constant of the inactivation gate | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `18ced69cfb0ef3be` |
| CPL-ASLNK-01 | Astrocyte-to-synapse link table | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Syn` | `2b993fb0b782b9bf` |
| CPL-ASNUM-01 | Numerical setting of the astrocyte-to-synapse group (doubtful) | scheme | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Syn`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Syn` | `c925fd4800161e37`<br>`6daec3f29c55349d` |
| CPL-GASYN-01 | Gliotransmitter seen by a synapse | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Syn` | `b65aa8f42c0205f6` |
| CPL-MEDC-01 | Median of the linked synapses, C++ version | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:<module>`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_median_function`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:astro_median_function` | `28649785746e66f6`<br>`cfaced364a7ae81a`<br>`26d7cc38c3bff2b2` |
| CPL-SALNK-01 | Synapse-to-astrocyte link table given as a list | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Synapse_to_astro` | `52b6f61a945f1f8d` |
| CPL-SICI0-01 | SIC: initial state | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC` | `9dc6effd32b8f7bd` |
| CPL-SICLK-01 | SIC: link table | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC` | `3037a562fceb059f`<br>`e95b0e56ef5c1a6d` |
| CPL-SICNM-01 | SIC: numerical scheme | scheme | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC` | `ec7e3ffec030a9bc`<br>`cb6a4217e83614e5` |
| CPL-SICR-01 | SIC: open receptors | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC` | `530494d1ec2ba39a` |
| CPL-SICSM-01 | SIC: sum over the partner astrocytes | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC` | `6f10c0636a756819` |
| CPL-SICX-01 | SIC: receptors with gliotransmitter bound | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astro_to_Neuron_SIC` | `08e053589e99581e` |
| CPL-SPILL-01 | Glutamate concentration that drives the receptors | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group` | `1cbdd19f7b7e7244` |
| CPL-YEXT-01 | Writing the pooled glutamate to the astrocyte | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Astrocyte_Group`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Synapse_to_astro` | `892fbe8856e9734e`<br>`1ec8e5c74da79362` |
| GLT-CLINK-01 | Calcium read by the release unit | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `2e7a54fbe3c3fbce`<br>`b91bf854f1569015` |
| GLT-DEP-01 | Depletion at a release | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `961bb31689c28ef2` |
| GLT-GA-01 | Clearance of the released gliotransmitter | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `cebb336517efaac6` |
| GLT-NUM-01 | Numerical scheme of the release group | scheme | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `82fff22a4a63d63e`<br>`6390490637a36de4` |
| GLT-REL-01 | Gliotransmitter released at an event | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `17a417316f2cad21` |
| GLT-RFR-01 | Refractory rule of the release | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `ec56b81648da5fc7` |
| GLT-THR-01 | Release threshold | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `9f1ea3dec5875dfa` |
| GLT-XA-01 | Recovery of the releasable gliotransmitter | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Gliotransmission` | `165456cc6a612a68` |
| KEEP-ABORT-01 | Abandonment of a chunk after consecutive failures | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `ca6381d907c01ecf` `6f15f0a78354ed28`<br>`28f9b114b6fb3c3c`<br>`9ecf4998860d1c4b` |
| KEEP-CRASH-01 | Loss of a chunk when the worker itself fails | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry_wrapped` | `bd1772c03c1ef6f5` |
| KEEP-DISC-01 | Discard of a failed run | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `ac1c206d99058580`<br>`c774ecf1e03fee4a` |
| KEEP-MIXAST-01 | Refusal of a campaign folder with another astrocyte model | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_job_astro_model`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:refuse_mixed_astro_models`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `1a19794995d1c6f9`<br>`64c9bea20b660801`<br>`6103d47213168bb2` |
| KEEP-NONFIN-01 | Discard of runs with non-finite spike times | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `447bc8cc51452441` |
| KEEP-OLDMAN-01 | Refusal to rebuild the manifest of an older Full task | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:rebuild_manifest` | `23d55ff0f5091d6e` |
| KEEP-SEED-01 | Refusal of a run whose seed was not applied, and stop of the sweep | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `af8e97b1bfb85165`<br>`d229306c529c6af5`<br>`6f6de9f1b3a2b9c1`<br>`33aa83b75900b467` |
| KEEP-TOPO-01 | Skipping of a topology that fails to build | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `0957f18abe92e94e` |
| NET-GJBID-01 | each gap junction in both directions | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs` | `b58ee2bcfea91edd` |
| NET-GJCAP-01 | distance cap on the gap junctions | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs` | `4b219e2f771544a9` |
| NET-GJDEG-01 | degenerate point sets give no gap junctions | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs` | `0df3163ee4dd7172`<br>`c69d521bf67205bb` |
| NET-GJVOR-01 | gap-junction candidates: astrocyte pairs adjacent in the joint tessellation | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:voronoi_astro_gj_pairs` | `2568531ebcd0fd92`<br>`bcaaf8c61ab638e5`<br>`552ba2fda74ea7ca`<br>`305701d819939d8d` |
| NET-SICCAP-01 | distance cap on the SIC pairs | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs` | `759e7e5d763181da`<br>`f9fd6ae22eca2619` |
| NET-SICDEG-01 | degenerate point sets raise | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs` | `9e6b7be943fcf17d` |
| NET-SICTWO-01 | two cells only: one neuron and one astrocyte | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs` | `dcc759ff9b826b85` |
| NET-SICVOR-01 | slow-inward-current pairs: astrocyte and neuron adjacent in the joint tessellation | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:sic_pairs` | `198aa475ef626a1a`<br>`bcaaf8c61ab638e5`<br>`552ba2fda74ea7ca`<br>`654d404361ed08d2`<br>`c34e9330115ced54` |
| NET-STANN-01 | each synapse to its nearest astrocyte | algorithm | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:nearest_astro_for_synapse` | `28e0fb27eae9e396` |
| NET-STCUT-01 | cutoff on the synapse-astrocyte distance | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:nearest_astro_for_synapse` | `e9125bb817b26843` |
| NET-WBAUT-01 | no autapses in the Weibull rule | rule | option:conn_rule | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections` | `99c326a48892d04b` |
| NET-WBDIST-01 | pair distance for the Weibull rule | equation | option:conn_rule | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections` | `6138b3bcb7a804b3`<br>`e322fffd19a9efff`<br>`2050bba01cf46c53` |
| NET-WBDRAW-01 | Bernoulli draw of the Weibull rule and the edge list | algorithm | option:conn_rule | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections` | `33566ff85f491f2f`<br>`e54a9a31621c88da`<br>`cf5c1146ff8b0c72` |
| NET-WBKERN-01 | Weibull (stretched-exponential) connection probability | equation | option:conn_rule | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections` | `d751ef9d746de766` |
| NET-WBWRAP-01 | minimum-image wrap on the flat torus | equation | option:conn_periodic | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:weibull_connections` | `0062b83fc4389df7` |
| NET-XYLIB-01 | uniform random positions, library version | algorithm | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:get2D_rnd_coordinates` | `b421cb70f674e8b3` |
| NEU-BIAS-01 | frozen per-neuron bias draw | algorithm | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `d1d491c8cd800e83` |
| NEU-GA-01 | adaptation conductance equation | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `4fe0baa4ac2cdb7f` |
| NEU-GAINC-01 | spike-triggered adaptation increment | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `54b7c8287b090a4d` |
| NEU-GAINI-01 | initial adaptation conductance | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `ae7eb6540aea7141` |
| NEU-HOLD-01 | refractory hold of V | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `7f75f81dad7cf66e` |
| NEU-INT-01 | numerical scheme of the neuron group | scheme | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `464f45ac1a929bfd`<br>`faa490c6be447b1e` |
| NEU-NOISE-01 | membrane noise draw | algorithm | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `884163d95e2b949d` |
| NEU-PDEF-01 | library values written to the per-neuron parameters (doubtful) | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `a011b3dd0aa3c117` |
| NEU-POS-01 | neuron positions | algorithm | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `92a8a9b7f3db952b` |
| NEU-REFR-01 | refractory period | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `b7fa31d81b00fb19` |
| NEU-RESET-01 | reset of V | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `01759972f33c303b` |
| NEU-THR-01 | spike detection threshold | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `15af0407e11fc555` |
| NEU-VINIT-01 | initial membrane potential draw | algorithm | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `d1c507b7e0d5c973` |
| NEU-VM-01 | membrane potential equation (CAdEx) | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `c27cb74aaaca10e0` |
| NEU-VSPAN-01 | span of the initial potential | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `189f7519a03d731b` |
| PRI-CONNP-01 | Draw of the connection probability | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `fef94e1fa0939e97` |
| PRI-DRAW-01 | Draw of the parameter vectors | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:sample_theta`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `4192592c710e26b6`<br>`62b06338ba1c78b1` |
| PRI-FREEZE-01 | Freezing of the axes outside the sweep group | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `cc3c7b792d9e225f`<br>`38c7935d8bd8da2b` |
| PRI-GATEP-01 | Draw of the astrocyte contact gate | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `966618c5f8f1936e` |
| PRI-KERBOX-02 | Overrides of the kernel box | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_apply_kernel_overrides`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `ff5dcf14f2e5b0d7`<br>`9fd7f1e0080af5e9` |
| PRI-KERDRW-01 | Draw of the distance-kernel parameters | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:sample_kernel_vector`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `8210bf80436e8a02`<br>`aef672b0bf9c8b80` |
| PRI-LOGAX-01 | Rule that decides which axes are log-sampled | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>` | `65c28159f26cab89`<br>`b35ec448e3f52db9` |
| PRI-THBOX-01 | Prior box in theta coordinates | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_compute_param_bounds_theta`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>` | `a188d91cddd89ceb`<br>`3447cd21f83aa216`<br>`71e2ff264930f8c9` |
| PRI-TONAT-01 | Transform theta to natural units | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:theta_to_natural`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `bf39d14c23200dcc`<br>`3ec68218ab124c27`<br>`01437a797e6b830f` |
| PRI-TOTHET-01 | Transform natural units to theta | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:natural_to_theta` | `6542b8f7c772b8e7` |
| REC-AXES-01 | Declaration of swept, consumed, fixed and inert axes | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:build_axis_declaration` | `cf61e9f44ffe5a65` |
| REC-CONN-01 | Connectivity keys written with a run | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:conn_record_keys` | `854f6a2aef59dfc7`<br>`d5fa859bac83c330` |
| REC-GATE-01 | Contact-gate key written with a run | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:stoa_gate_record_keys` | `af7f4cd3e6e6254a` |
| REC-KAST-01 | record key: astrocyte model | rule | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:astro_model_record_keys` | `b8c3a9f7cb8135e6` |
| REC-KASY-01 | record key: receptor rule of asynchronous release | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:async_receptor_record_keys` | `3af903db78a655c8` |
| REC-KIC-01 | record key: initial state of the astrocytes | rule | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:astro_ic_record_keys` | `ea0267208df9c027` |
| REC-KSIC-01 | record key: slow inward current | rule | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:sic_record_keys` | `c2db8d39b1690229` |
| REC-MANIF-01 | Content of the manifest (doubtful) | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:rebuild_manifest`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:rebuild_manifest` | `619da93790a1bfcc`<br>`0237fd462460fa10` |
| REC-NPZ-01 | content of the npz of a run (doubtful) | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `144c1871f0a215c4`<br>`7e1b343ef869f288`<br>`974ee088ab209cf9` |
| REC-RUN-01 | fields returned by a run | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `0e990921e40321c0` |
| REC-SIDE-01 | Content of the run sidecar (json) (doubtful) | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `c4473133c7a7888f`<br>`79a5d5d5d984a3ec`<br>`2bf0de6e9eef220e` |
| REC-SPK-01 | events recorded: neuronal spikes and astrocyte events | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `ac7429aab5682326`<br>`3bd01cdfcdf52279`<br>`7df213061f9371c5` |
| REC-TOPO-01 | content of topology.npz | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:save_topology` | `a453524494450455`<br>`82cad7d77ea4f851` |
| REG-ASTRO-01 | the two astrocyte-model options turned into library arguments | rule | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:astro_model_kwargs`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `203d0743c7b7d646`<br>`e5b165ac8ceb462f`<br>`ee70fe7c86092d99` |
| REG-AXES-01 | parameter registry: axis order and unit of each axis | table | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:<module>` | `f34ceb5dd977227e`<br>`6cf90649b00158e3` |
| REG-CLI-01 | parameter vector of a single run: options laid over the nominal vector | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:resolve_params` | `d18c5255d948d39e` |
| REG-GROUP-01 | sweep groups: which axes are free, and their look-up | table | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_grp_idx`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_grp`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:resolve_sweep_group` | `e914ccb15317d117`<br>`0a924cbad28735e8`<br>`dcbed85ac26ece20`<br>`859ad375346f5073`<br>`51fd2f64a9d42d9a`<br>`31ae579eb24e907c`<br>`f343828cae67b033`<br>`da9792f580ceeb98`<br>`ce33911a66cd3cf7`<br>`eae8591a15fe67e7`<br>`96637cd217f35abc` |
| REG-MAST-01 | registry vector to astrocyte and gliotransmission parameters | table | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `4d436969c7b72716` |
| REG-MIB-01 | registry axis 23 to the exogenous IP3 set-point | rule | option:astro_exo_flux | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `9256f64eee0265b3` |
| REG-MNEU-01 | registry vector to neuron parameters | table | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `a464ce94c4e40b6d` |
| REG-MSIC-01 | registry axis 37 to the SIC conductance | rule | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `6eec2f4d1700163b` |
| REG-MSYN-01 | registry vector to synapse parameters | table | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `ff5da66b84426b1e` |
| REG-REPAIR-01 | Repair of a short registry imported from HPC_single_run | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:<module>` | `6359b9955aa173a1` |
| RNG-APPLY-01 | run seed given to the run through run_args, and checked after it | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:check_run_seed`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `d307d53926347e4a`<br>`cf515581ad5264f7`<br>`412bc6b30becdfbb`<br>`ab872a3a982d68fc`<br>`504f9d0fc15588ea` |
| RNG-BIAS-01 | per-neuron bias pattern | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `d1d491c8cd800e83` |
| RNG-BINOM-01 | Binomial sampler of asynchronous release (inversion of the CDF) | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run._binom_py`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `e4bfea8f104d9756`<br>`381256ef14012ded` |
| RNG-BUILD-01 | build seed of the network-level draws, with network key 0 | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `c7fb5902cf225a7c`<br>`766416daeeaf4dd1` |
| RNG-GATE-01 | generator of the contact gate | scheme | option:stoa_gate_p | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `5e7551b36d5406ba` |
| RNG-ICS-01 | seeds passed to the library for the initial state | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `9e821ff771b8d9bb`<br>`22af14478df0318b`<br>`faeea0278b2cc7f6`<br>`23b4f9a957b5f785` |
| RNG-INST-01 | holder of the run seed and place of the reseed in main() | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:install_run_seed`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `fcd968499f7c3573`<br>`061b732b704fe51a`<br>`1d82dd07807e5d52` |
| RNG-MASTER-01 | Master seed and master generator | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_resolve_seed_master`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `8d554d72cd1e4951`<br>`81463a2ad142b453`<br>`bd9a16e14ad0f8ea` |
| RNG-NET-01 | Network-level seeds of the worker | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `f2499f06f0a721f8`<br>`766416daeeaf4dd1` |
| RNG-NETS-01 | network-level seeds from (seed_device, network key) | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:<module>`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:derive_network_seeds` | `e60a2c1db19b7968`<br>`772c659382fb2df1`<br>`af805fec72d67076` |
| RNG-RESEED-01 | reseeding of every generator inside the binary | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:<module>` | `b845416d181964f5` |
| RNG-RUN-01 | Draw and validation of the run seeds | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `888569882eb41ef5`<br>`94c49d2fecd6e6fb` |
| RNG-TOPO-01 | generators of the topology draws | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `4e4297af191c42a4` |
| RNG-TOPOFF-01 | Seeds of the topology builder | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `f2c13b79310487aa` |
| RNG-TROOT-01 | Seed root of a topology | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `644eec692d192f41` |
| RNG-VALID-01 | admissible range of the run seed | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:validate_run_seed`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `80e1a076b4086e9b`<br>`b56a0e9961991a07` |
| RUN-ASTIC-01 | initial state of the astrocytes for this run's parameters | algorithm | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `20c78caa3fb9afc5`<br>`13b3c4b3218171df` |
| RUN-ASTRO-01 | astrocyte group and gap junctions: library call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `8f0af9e91dd70afb`<br>`bc5d981a42b94c19` |
| RUN-ATOS-01 | coupling astrocyte to synapse: library call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `e9f51b36b6270d57` |
| RUN-DEV-01 | simulator back end | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `77f75e6aa1d01673`<br>`8ab70d96c0adf941` |
| RUN-DT-01 | time step | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `f4d07aa3beb8ba5d` |
| RUN-GLIO-01 | gliotransmitter release group: library call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `397bd1992f362fcd` |
| RUN-NET-01 | objects of the network | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `c2b7e3cf60a73465`<br>`4b104389442e3b04`<br>`74be6faabaa1e596` |
| RUN-NEUNT-01 | neuron and synapse groups: library call | coupling | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `7981acf291d7cc78`<br>`a466b0c087340b0b`<br>`0c75b10092ca3c0e` |
| RUN-POS-01 | positions of cells and boutons handed to the groups | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `a9e8a8cf4b470c6b`<br>`3d7d91320c74907f`<br>`ac16bcccf2682788` |
| RUN-SIC-01 | coupling astrocyte to neuron, slow inward current: library call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `58f7fbe68db12384` |
| RUN-STOA-01 | coupling synapse to astrocyte: library call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `9ee3e82505db05a4` |
| RUN-TIME-01 | duration, compilation and execution of the run | scheme | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_and_run` | `d0fea0e6ae09190f`<br>`48d1a22ef3c510fe`<br>`3f835c7ce07c871d` |
| STA-ACTIVE-01 | Fraction of active neurons | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `b3fae6fb6e8d5e1a` |
| STA-ASTRO-01 | Mean astrocyte event rate | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `6d415d999e994d97`<br>`4f1ba0160bd89a2c` |
| STA-GJU-01 | number of distinct gap-junction pairs (doubtful) | algorithm | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:_count_undirected_pairs` | `e2b4fbb39b160f3a` |
| STA-ISICV-01 | Mean variability of the inter-spike intervals | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `f858861f12dca74a` |
| STA-LINKS-01 | kept links, and SIC pairs per neuron (doubtful) | algorithm | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:_log_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_log_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:write_summary`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:write_summary` | `65fd0d47aaa74f50`<br>`f8176d3c1409da37`<br>`65fd0d47aaa74f50`<br>`75f773cb396bdde6` |
| STA-MFRA-01 | mean event rate of the astrocytes | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:plot_astrocyte_raster`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:write_summary` | `69ad5bbe2392e7ee`<br>`f5fd047910a0f0b4` |
| STA-MFRN-01 | mean firing rate of the neurons | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:plot_neuronal_raster`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:write_summary` | `1dc6fd2c8789a41c`<br>`49816ec835710c0b` |
| STA-NRATE-01 | Rate of each neuron | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `f69d629d6e39744e` |
| STA-NSPK-01 | Numbers of spikes and events | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `331b2f765242c82e` |
| STA-PEFF-01 | realised connection probability | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:_log_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_log_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:write_summary`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:write_summary` | `b6747092c2d35c58`<br>`8ea8a253889588b5`<br>`b6747092c2d35c58`<br>`8fd1eb4d33864616` |
| STA-RATE-01 | Mean firing rate | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `3d6ca22e1a1d6693`<br>`0f3303bf7b6616fe` |
| STA-RATECV-01 | Dispersion of the rates across neurons | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `0c1b02a35031e76a` |
| STA-SPIKES-01 | Spike trains taken from a run | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `65b64bc2ba95eab3` |
| STA-TOPO-01 | Counts and realised connection density of the topology | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `981e21c2ad76b315`<br>`3836882085ead893` |
| STA-TRACE-01 | population rate in time bins (doubtful) | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:_add_rate_trace` | `ffa90a7e572a988d` |
| SWP-ARGAST-01 | Mapping parameter vector to astrocyte, release and SIC variables | table | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `bfd9239b3a16afed` |
| SWP-ARGEXO-01 | Set-point of the exogenous IP3 flux | rule | option:astro_exo_flux | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `1f3d28e2d8e1c9be` |
| SWP-ARGNEU-01 | Mapping parameter vector to neuron and synapse variables | table | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `3f6eb05ed88dccfb` |
| SWP-ASTIC-01 | Initial state of the astrocytes per run | algorithm | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `8b75aaff030721f7` |
| SWP-ASTMOD-01 | Choice of the astrocyte model and build of the astrocytes | coupling | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `4db4b2a2af0efb25`<br>`38f09780d30f0e54` |
| SWP-ATOS-01 | Coupling astrocyte to synapse: link table | coupling | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `e9f51b36b6270d57` |
| SWP-BIAS-01 | Per-neuron bias pattern | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `d1d491c8cd800e83` |
| SWP-BINOM-01 | Binomial sampler of the asynchronous release (three implementations) | algorithm | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry._binom_py`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `e4bfea8f104d9756`<br>`9d80078929877ea8` |
| SWP-CHUNK-01 | Assignment of runs to workers | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `67e37db108a7a830`<br>`6dc450f613543bda` |
| SWP-DEVICE-01 | Brian2 standalone device, one build per worker and topology | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `ce4019ad520c6dc8`<br>`8ab70d96c0adf941`<br>`48d1a22ef3c510fe` |
| SWP-DT-01 | Time step | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `f4d07aa3beb8ba5d` |
| SWP-GLIO-01 | Build of the gliotransmitter release units | coupling | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `7d4e8b72a706543b` |
| SWP-LINKED-01 | Linked astrocytes and their phases | rule | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `8d6ef0a31f89ea3a` |
| SWP-NET-01 | Objects of the network | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `cfc143aefffe2b79`<br>`a06fc6f588b6602d` |
| SWP-NEUR-01 | Call that builds neurons and synapses | coupling | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `964f4a781f81fdd3` |
| SWP-NWORK-01 | Number of workers and simulations per topology | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_resolve_n_workers`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `5425c41c3fb6ab01`<br>`2056cbe3a298264a`<br>`33c03e12fe69ab49` |
| SWP-POP-01 | Population sizes from the density | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `d3d4506902269b11` |
| SWP-POS-01 | Positions taken from the topology | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `a9e8a8cf4b470c6b`<br>`3d7d91320c74907f`<br>`ac16bcccf2682788` |
| SWP-RUN-01 | Simulated duration and execution of a run | scheme | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `bd560b09299fbea8`<br>`f0748966f2a753ae` |
| SWP-SIC-01 | Coupling astrocyte to neuron: slow-inward-current pairs | coupling | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `d1318b799c185e0e` |
| SWP-STOA-01 | Coupling synapse to astrocyte: link table | coupling | full | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:_worker_entry` | `9ee3e82505db05a4` |
| SWP-TOPO-01 | Build of one topology | rule | both | `hpc/Phenomenological_finalv1/HPC_main_sweep.py:main`<br>`hpc/Phenomenological_finalv1/HPC_main_sweep.py:main` | `ce5c5320b043f5ad`<br>`b985e7828503ab02` |
| SYN-AHILL-01 | gated Hill function of rule A | algorithm | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:async_hill_function`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `a3f4455a98ea51ce`<br>`58c351526f66e657` |
| SYN-AMPA-01 | AMPA open fraction decay | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `67435b57e5aa4431` |
| SYN-BPOS-01 | bouton positions copied onto the synapses (doubtful) | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `8fffb64dfc80b272` |
| SYN-DEPL-01 | depletion by synchronous release | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `472165916f2c2f9b` `472165916f2c2f9b` |
| SYN-EDGE-01 | link table neuron -> neuron | coupling | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `68dfb18f5462fa33`<br>`13259f19e7cd4ca0` |
| SYN-FACIL-01 | facilitation at a presynaptic spike | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `7a13b74ad8dff303` `7a13b74ad8dff303` |
| SYN-GAMMA-01 | activated fraction of presynaptic receptors | equation | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `cd1eb7e864ac419f` |
| SYN-GSICD-01 | library value of the SIC conductance (doubtful) | rule | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `3940b3d227d7eaeb` |
| SYN-IAMPA-01 | AMPA current | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `ffecfdbd06ee5363` `e829533b2d14918e` |
| SYN-INMDA-01 | NMDA current with magnesium block | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `3265137f2bd7effd` `72d4c86343a61702` |
| SYN-INT-01 | numerical scheme of the synapse group | scheme | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `fecb0aaefe37df18`<br>`d62b2bf9090e6d5d` |
| SYN-ISIC-01 | slow inward current on the neuron | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `c67ddfeee3b3405e` |
| SYN-ISYN-01 | total synaptic current without the SIC | coupling | neuronal | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `d266ee5491422bbc` |
| SYN-ISYNF-01 | total synaptic current with the SIC | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `4b12c1ce8b319257` |
| SYN-KAMPA-01 | AMPA increment at a presynaptic spike | coupling | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `0a29e4fba0ee7946` |
| SYN-KNMDA-01 | NMDA reservoir increment at a presynaptic spike | coupling | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `f17c3f13913da339` |
| SYN-NAR-01 | asynchronous quanta draw | algorithm | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `59415b85a32ecbc1` `59415b85a32ecbc1` |
| SYN-NMDAR-01 | NMDA open fraction | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `43082f7bbcd202d4` |
| SYN-NMDAX-01 | NMDA reservoir decay | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `cb980eb00bd9d9b7` |
| SYN-PDEF-01 | library values written to the per-synapse parameters (doubtful) | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `54230fbc6edb4b89` |
| SYN-PREORD-01 | order and timing of the presynaptic-spike code | scheme | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `f01f630d97fbf647` `f01f630d97fbf647`<br>`8b986072ef80b1ab` `8b986072ef80b1ab`<br>`91cc272e71f46032` `91cc272e71f46032`<br>`e448c7b85713058e` |
| SYN-RAA-01 | rule A on AMPA | coupling | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `346f3870a2e43f15` |
| SYN-RAN-01 | rule A on the NMDA reservoir | coupling | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `6212d535a88f21e6` |
| SYN-RAR-01 | asynchronous release rate of resource | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `4a606eb86911301d` `4a606eb86911301d` |
| SYN-RASLOT-01 | place of rule A within the step | scheme | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `8a484331b1e83ed8`<br>`35162cafdfc1da89` |
| SYN-REL-01 | synchronous release | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `3b37c40798de65b6` `3b37c40798de65b6` |
| SYN-SICON-01 | rule that turns the SIC on | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `388fc12d3c6fbab1`<br>`b479421ff3074d05`<br>`a7ffd68722c6ecb5` |
| SYN-SUMA-01 | sum of AMPA open fractions on the neuron | coupling | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `652c80b6429e7fb0` |
| SYN-SUMN-01 | sum of NMDA open fractions on the neuron | coupling | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `855a360513aaf75b` |
| SYN-U0A-01 | release increment modulated by the astrocyte | coupling | full | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `fe87dd2d22a292b4` |
| SYN-U0N-01 | release increment without astrocytes | rule | neuronal | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `5ba43e686ee139b7` |
| SYN-UAR-01 | decay of the asynchronous release rate | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `0c0c16c3f128d701` `0c0c16c3f128d701` |
| SYN-UARK-01 | increment of the asynchronous rate at a spike | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `6196dc06e8193929` `6196dc06e8193929` |
| SYN-USR-01 | decay of the synchronous release probability | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `afe6c7934390be0e` `afe6c7934390be0e` |
| SYN-XINI-01 | initial resource | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `6c0eb9a1358890db` |
| SYN-XS-01 | available glutamate resource | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network`<br>`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `3df9f82de5968e25`<br>`7826a44434bf4781` |
| SYN-YA-01 | slow spillover glutamate: clearance and asynchronous source | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `16d4974e567c828d` |
| SYN-YAK-01 | synchronous release into the spillover pool | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `69623e50c88c1e13` |
| SYN-YS-01 | fast cleft glutamate: clearance and asynchronous source | equation | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `3a6c563de1aeadfa` |
| SYN-YSK-01 | synchronous release into the fast cleft pool | rule | both | `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py:Neuronal_Network` | `67d63a084d46b2da` |
| TOP-APOS-01 | astrocyte positions | algorithm | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `02810da061e4f3da` |
| TOP-BMID-01 | bouton position for somata closer than the bias | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `2afca6b9fecd9015`<br>`7987bf1686879962` |
| TOP-BPOS-01 | bouton position on the line between the somata | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `43f69dce05c598d2`<br>`9def627d506b9897`<br>`7d0514242802083a`<br>`311fa351eb382e50` |
| TOP-BREJ-01 | bouton distance: rejection within the pre-post segment | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `5b9afa45cf1c2e74`<br>`272559a581dd8464` |
| TOP-CALL-01 | mode rule on the astrocyte number and arguments of the topology (doubtful) | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:main`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:main` | `d3d4506902269b11`<br>`531519832c09a85e` |
| TOP-FLAT-01 | distance-independent neuron-to-neuron wiring | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `bc2679981c049396` |
| TOP-GATE-01 | astrocyte contact gate | algorithm | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `10672ecdd02d1448`<br>`ced4d486581c7cb5`<br>`ce9bf236c302fdf3` |
| TOP-GJDST-01 | gap-junction pairs, distance rule | coupling | option:topology_mode | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `291b96cec457c6e3` |
| TOP-GJVOR-01 | gap-junction pairs, joint Voronoi rule: call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `9d15fbbce2b19a69` |
| TOP-NEUR-01 | Neuronal mode: no astrocyte object in the topology | rule | neuronal | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `27f65c3e317c0830` |
| TOP-NPOS-01 | neuron positions | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `7a9eb58de32494d3` |
| TOP-PDIST-01 | normalised distribution of bouton distances | algorithm | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology._sample_distance` | `6b3eb890cdef87f5`<br>`d09229c01b31fc58` |
| TOP-PSRC-01 | which bouton-distance table is used (doubtful) | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:_syn_pdist_candidates`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_find_syn_pdist_csv`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_resolve_syn_pdist_csv` | `e8bc513869a1f769`<br>`79fc3cd84a603cee`<br>`b7b3dbc793e686a3` |
| TOP-SAGAU-01 | synapse-to-astrocyte link, Gaussian acceptance | coupling | option:topology_mode | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `2d0ac2955119a2a8` |
| TOP-SANEA-01 | synapse-to-astrocyte link, nearest astrocyte: call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `47c67307f4612b31` |
| TOP-SIC-01 | astrocyte-neuron pairs of the slow inward current: call | coupling | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `6a2a38172ae6cbef` |
| TOP-SIZEA-01 | number of astrocytes from the areal density or the ratio | rule | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:resolve_population_from_density` | `5d9774daffe77154` |
| TOP-SIZEN-01 | number of neurons from the areal density | rule | both | `hpc/Phenomenological_finalv1/HPC_single_run.py:resolve_population_from_density` | `c218465bb7ae3958` |
| TOP-VPOLY-01 | finite Voronoi polygons clipped to the arena (doubtful) | algorithm | full | `hpc/Phenomenological_finalv1/HPC_single_run.py:_voronoi_finite_polygons_2d`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_clip_polygon_to_rect`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_inside`<br>`hpc/Phenomenological_finalv1/HPC_single_run.py:_intersect` | `7313635fdca27674`<br>`6f28038da25e910f`<br>`aabdddf57db14d60`<br>`e42de0f1f07a648f` |
| TOP-WEIB-01 | distance-dependent wiring: call of the library kernel | coupling | option:conn_rule | `hpc/Phenomenological_finalv1/HPC_single_run.py:build_topology` | `04831e48bb070998` |

## 2. History

| Code | Date | Commit | Decision | Block | What changed from the previous revision, and why | Evidence | Results produced with it |
|---|---|---|---|---|---|---|---|
| AIC-ASREF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DCA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DCYC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DDRV-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DEXO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DGAMA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DHGAT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DHINF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DINT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DIP3-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DMINF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DOSC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DPAR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DQ2-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DSTAT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DTAUH-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DTRGH-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-DUNIT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-FIXPT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-GA0-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-GLREF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-JIT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-LINK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-PHASE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-PHIDX-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QCA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QGAMA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QHGAT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QHINF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QINT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QIP3-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QMINF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QQ2-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QTAUH-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-QUNIT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-STEAD-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AIC-XAJIT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-CA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-EVRF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-EVTH-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-EXO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-GAMMA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-GJFLX-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-GJLNK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-GJNUM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-GJSUM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-HGATE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-HINF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-IP3-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-MINF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-NUM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-POS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-Q2-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| AST-TAUH-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-ASLNK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-ASNUM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-GASYN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-MEDC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SALNK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SICI0-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SICLK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SICNM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SICR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SICSM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SICX-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-SPILL-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| CPL-YEXT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-CLINK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-DEP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-GA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-NUM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-REL-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-RFR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-THR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| GLT-XA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-ABORT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-CRASH-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-DISC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-MIXAST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-NONFIN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-OLDMAN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-SEED-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| KEEP-TOPO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-GJBID-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-GJCAP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-GJDEG-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-GJVOR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-SICCAP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-SICDEG-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-SICTWO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-SICVOR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-STANN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-STCUT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-WBAUT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-WBDIST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-WBDRAW-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-WBKERN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-WBWRAP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NET-XYLIB-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-BIAS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-GA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-GAINC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-GAINI-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-HOLD-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-INT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-NOISE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-PDEF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-POS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-REFR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-RESET-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-THR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-VINIT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-VM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| NEU-VSPAN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-CONNP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-DRAW-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-FREEZE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-GATEP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-KERBOX-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-KERBOX-02 | 2026-12-24 | be1c76e | D-060 | 33 | refuses an edge that is not finite and an edge of p0_conn outside [0, 1] | SPEC Block 33; smoke_test_kernel_box.py |  |
| PRI-KERDRW-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-LOGAX-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-THBOX-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-TONAT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| PRI-TOTHET-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-AXES-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration | The unit enters the register in the form corrected by specs/SPEC.md Block 32 (D-053): the edges recorded for p0_conn, d0_conn and beta_conn are those of _apply_kernel_overrides(args), the box main draws from; before, and in the inventory of 2026-12-23, they were those of KERNEL_BOUNDS whatever the options. |  |
| REC-CONN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-GATE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-KAST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-KASY-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-KIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-KSIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-MANIF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-NPZ-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-RUN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-SIDE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-SPK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REC-TOPO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-ASTRO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-AXES-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-CLI-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-GROUP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-MAST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-MIB-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-MNEU-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-MSIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-MSYN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| REG-REPAIR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-APPLY-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-BIAS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-BINOM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-BUILD-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-GATE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-ICS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-INST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-MASTER-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-NET-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-NETS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-RESEED-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-RUN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-TOPO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-TOPOFF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-TROOT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RNG-VALID-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-ASTIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-ASTRO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-ATOS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-DEV-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-DT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-GLIO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-NET-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-NEUNT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-POS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-SIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-STOA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| RUN-TIME-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-ACTIVE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-ASTRO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-GJU-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-ISICV-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-LINKS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-MFRA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-MFRN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-NRATE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-NSPK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-PEFF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-RATE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-RATECV-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-SPIKES-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-TOPO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| STA-TRACE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-ARGAST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-ARGEXO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-ARGNEU-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-ASTIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-ASTMOD-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-ATOS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-BIAS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-BINOM-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-CHUNK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-DEVICE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-DT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-GLIO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-LINKED-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-NET-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-NEUR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-NWORK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-POP-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-POS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-RUN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-SIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-STOA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SWP-TOPO-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-AHILL-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-AMPA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-BPOS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-DEPL-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-EDGE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-FACIL-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-GAMMA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-GSICD-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-IAMPA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-INMDA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-INT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-ISIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-ISYN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-ISYNF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-KAMPA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-KNMDA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-NAR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-NMDAR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-NMDAX-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-PDEF-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-PREORD-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-RAA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-RAN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-RAR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-RASLOT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-REL-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-SICON-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-SUMA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-SUMN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-U0A-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-U0N-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-UAR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-UARK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-USR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-XINI-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-XS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-YA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-YAK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-YS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| SYN-YSK-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-APOS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-BMID-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-BPOS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-BREJ-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-CALL-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-FLAT-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-GATE-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-GJDST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-GJVOR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-NEUR-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-NPOS-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-PDIST-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-PSRC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-SAGAU-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-SANEA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-SIC-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-SIZEA-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-SIZEN-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-VPOLY-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |
| TOP-WEIB-01 | 2026-12-23 | 37fd747 | D-052 | 31 | first registration |  |  |

## 3. Retired codes

| Code (last revision) | Name | Retired on | Commit | Decision | What replaced it, or why it went |
|---|---|---|---|---|---|

## 4. Residues

As frozen in `specs/register/residues.yaml`.

| File | Symbol | Residue |
|---|---|---|
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | whole file | `85f249fba5ab672c` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `<module>` | `85f249fba5ab672c` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `Astro_to_Neuron_SIC` | `e10d9205630cc658` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `Astro_to_Syn` | `b1d0ea7556eeb5b2` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `Astrocyte_Group` | `f6804dab51e2abf4` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `Gliotransmission` | `853535abbc0ba6aa` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `Neuronal_Network` | `2e4cb4e32c218822` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `Synapse_to_astro` | `f8614960175745ae` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `_astro_constants_um` | `942324c864d128a2` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `_astrocyte_steady_state` | `60b074a29b9da09e` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `_astrocyte_steady_state.rhs` | `9df32aa5304b8b11` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `astro_driven_ics` | `4e66be14a677ad25` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `astro_driven_state` | `362d003e6fc2e624` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `astro_driven_state.rhs` | `90e465c554f6e565` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `astro_ic_jitter` | `af613cc3edfc564d` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `astro_ic_phases` | `ae359ad70c686c5e` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `astro_median_function` | `369d6915428bd62b` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `async_hill_function` | `b5f73e04c83f92ea` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `get2D_rnd_coordinates` | `570582d82eb735e8` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `nearest_astro_for_synapse` | `3873df6be3ff39ba` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `sic_pairs` | `12aa6c49e380df62` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `voronoi_astro_gj_pairs` | `ad47dad66acd1730` |
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | `weibull_connections` | `7bdec4b402e7a178` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | whole file | `baf15df04abf1cf0` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `<module>` | `baf15df04abf1cf0` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_apply_kernel_overrides` | `7ee6e1646aaacc20` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_compute_param_bounds_theta` | `f944b42eb1a20076` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_grp` | `74f29aa794a04abf` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_job_astro_model` | `1f29b1f0da117e51` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_resolve_n_workers` | `da4e90f2234f37d9` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_resolve_seed_master` | `38df98fdf4eb01a8` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_worker_entry` | `927b9214d68f2b33` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_worker_entry._binom_py` | `405fdbe56749909a` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `_worker_entry_wrapped` | `30005dc5e5b296c0` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `build_axis_declaration` | `9c580e5d5e7b649b` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `conn_record_keys` | `b65ff2ce4c04f523` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `main` | `aa03a2d94cd301b3` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `natural_to_theta` | `832f81ff6d361ae4` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `rebuild_manifest` | `ab7ee1fd60253c8f` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `refuse_mixed_astro_models` | `8f41fb743d9c0298` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `resolve_sweep_group` | `6a68710c5f289db0` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `sample_kernel_vector` | `6c8358df412bc233` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `sample_theta` | `ef083b7399ffe63d` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `stoa_gate_record_keys` | `3ab7ee832c5b0986` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `theta_to_natural` | `88022ec5f8a65091` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | whole file | `4c11a4a9be799817` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `<module>` | `4c11a4a9be799817` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_add_rate_trace` | `1a9def544850c907` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_clip_polygon_to_rect` | `7c19919abd732b97` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_count_undirected_pairs` | `04ae3e6788ff87ed` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_find_syn_pdist_csv` | `74a8a0e18cf03ebd` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_grp_idx` | `06f6813fed9fb82f` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_inside` | `6e30250926a5284b` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_intersect` | `890ea05c8db863b9` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_log_topology` | `cde9a721a9f029ce` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_resolve_syn_pdist_csv` | `7f998b9796b260fb` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_syn_pdist_candidates` | `300cf4107bc6d808` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `_voronoi_finite_polygons_2d` | `070ff1744b298feb` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `astro_ic_record_keys` | `363e5b29b39a180a` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `astro_model_kwargs` | `5ce0fa0af0ed5f30` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `astro_model_record_keys` | `4558ac4a3f25d993` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `async_receptor_record_keys` | `8d9c7babf064d665` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `build_and_run` | `5e395b26920a3627` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `build_and_run._binom_py` | `d1ed32f3bea57f41` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `build_topology` | `200206388fd89aab` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `build_topology._sample_distance` | `45daffe1ac3dcafb` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `check_run_seed` | `71b5998089a4e18e` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `derive_network_seeds` | `a2f53af7d22e6e8b` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `install_run_seed` | `0ff361b1c8684c8d` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `main` | `70bf77b10515abd1` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `plot_astrocyte_raster` | `8ae18f24d045fe9b` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `plot_neuronal_raster` | `d9e8aa50ebb59b3a` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `resolve_params` | `1978ef0f2170115d` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `resolve_population_from_density` | `1825f07424a3f7cf` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `save_topology` | `dc51d0f24d3ea643` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `sic_record_keys` | `d5b2c476f0932cd3` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `validate_run_seed` | `fcb974218fc86f78` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | `write_summary` | `13062617f643423d` |
