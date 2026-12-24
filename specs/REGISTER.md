# Register of identification codes -- Astro-Neuron-Network

What a code is. An equation, or an implementation of an algorithm, has an
identification code `<AREA>-<OBJECT>-<NN>` (capitals and digits). `<NN>` is
the revision, two digits, from `01`: when the equation or algorithm changes
in the source, the code goes to the next revision. A correction of this
register that changes no source file keeps the code.

What the register covers. The units (one equation, rule or algorithm each)
that the main path of the pipeline reaches, that is, the building, simulation
and record of a network by the single run or by the sweep, in these source
files:

- `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`
- `hpc/Phenomenological_finalv1/HPC_main_sweep.py`
- `hpc/Phenomenological_finalv1/HPC_single_run.py`

What it does not cover: the values of the parameters (defaults, prior boxes,
tables of values); code that the main path does not reach (a unit that
stopped being reached may be kept, with reach `none`); plotting; every file
without a registered place, whose changes are not seen here unless section 5
lists the file as watched. A change of such code or values inside the files
above gives no new code, but it changes a residue.

How to read it:

- Section 1 lists the codes in force; section 2 states each of them in full,
  as it is implemented. *Stated in* names where else it is written down,
  *Label* the constant in the code whose value changes with this unit's
  scheme, *Mirrors* the other codes (without revision) that write the same
  mathematics again.
- *Place*: the file and the function or class that hold the text;
  `<module>` is the level of the file itself.
- *Reach*: the modes in which a run uses the unit's result. `both`: with and
  without astrocytes (modes Full and Neuronal); `full`, `neuronal`: in that
  mode only; `option:<name>`: only when the option `<name>` has another value
  than its default, which the statement names; `none`: not reached from the
  main path.
- *(doubtful)* in a name: it was doubtful, when the unit was registered,
  whether these lines are an equation or algorithm or only plumbing.
- *Fingerprint*: 16 hexadecimal digits that identify the text of the unit at
  one place, its line breaks and indentation included; one for each
  occurrence. It differs when the text differs.
- *Residue* (section 5): the same for all the rest of a file, or of a
  function that holds a unit, once the registered texts are taken out. It
  differs when something outside every unit differs.

In the source, a comment line `# codes: <CODE> ...` above a statement names
the codes whose text starts in that statement. A code whose text starts
earlier and goes on into the statement is not repeated there.

This page is written by `python specs/register/eqcodes.py render` from
`specs/register/units/*.yaml` and is not edited by hand. `python
specs/register/eqcodes.py check` compares the register with the source. The
exact definitions are in `specs/SPEC.md`, entry "Block 31".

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

## 2. Statements

### AIC-ASREF-01

Astrocytes start refractory

```text
not_refractory(0) = False for every astrocyte: an event needs C to be at or
below C_osc first.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-DCA-01

Driven state: calcium balance

```text
dC = (Omega_C * m_inf^3 * h^3 + Omega_L) * (C_T - (1 + rho_A) * C) - O_P *
C^2/(C^2 + K_P^2) (uM/s)
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-CA, AIC-QCA

### AIC-DCYC-01

Driven state: sampled cycle

```text
cycle[k] = state(t0 + period * k/n_cycle), k = 0 .. n_cycle - 1, from the dense
output; the returned state is cycle[0].
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-DDRV-01

Driven state: glutamate drive

```text
drive = O_N * (Y * spill_over)^n (1/s), Y = Y_uM constant in time (uM); Y_bias
= 0.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: CPL-SPILL, AST-GAMMA

### AIC-DEXO-01

Driven state: exogenous flux

```text
if exo_flux: dI_b = I - I_bias, I_exo = -F/2 * (1 + tanh((|dI_b| -
I_Theta)/omega_I)) * sign(dI_b) (uM/s); otherwise I_exo = 0.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-EXO, AST-GJFLX

### AIC-DGAMA-01

Driven state: receptors

```text
dG = drive * (1 - G) - Omega_N * (1 + zeta * C/(C + K_KC)) * G (1/s), with G =
Gamma_A and drive from AIC-DDRV
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-GAMMA, AIC-QGAMA

### AIC-DHGAT-01

Driven state: inactivation gate

```text
dh = (h_inf - h)/tau_h (1/s)
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-HGATE, AIC-QHGAT

### AIC-DHINF-01

Driven state: h_inf

```text
h_inf = Q2/(Q2 + C) (1)
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-HINF, AIC-QHINF

### AIC-DINT-01

Driven state: integration

```text
integrate from (Gamma_A, I, C, h) = (0, 0.1 uM, 0.05 uM, 0.9) over [0, T] = 600
s: scipy solve_ivp, LSODA, rtol 1e-8, atol 1e-10, max_step 0.5 s, dense output.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-DIP3-01

Driven state: IP3 balance

```text
dI = O_beta * G + O_delta/(1 + I/K_delta) * C^2/(C^2 + K_delta^2) - O_3K *
C^4/(C^4 + K_D^4) * I/(I + K_3K) - Omega_5P * I + I_exo (uM/s), with G =
Gamma_A; no gap-junction flux
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-IP3, AIC-QIP3

### AIC-DMINF-01

Driven state: m_inf

```text
m_inf = I/(I + d_1) * C/(C + d_5) (1)
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-MINF, AIC-QMINF

### AIC-DOSC-01

Driven state: fixed point or oscillation

```text
on 20001 equally spaced times of the last tail = 100 s: osc is true iff max C -
min C > 1e-4 uM.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-DPAR-01

Driven state: which constants follow the run

```text
the eight names O_beta, O_3K, Omega_5P, I_bias, F, I_Theta, omega_I, O_N take
the run's values; every other constant keeps the value of the set.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-DQ2-01

Driven state: Q_2

```text
Q2 = d_2 * (I + d_1)/(I + d_3) (uM)
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-Q2, AIC-QQ2

### AIC-DSTAT-01

Driven state: state returned without a cycle

```text
not oscillating: the state at T; oscillating: the state at the sampled minimum
of C over the tail (replaced by the first sample of the cycle if AIC-DCYC finds
one).
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-DTAUH-01

Driven state: tau_h

```text
tau_h = 1/(O_2 * (Q2 + C)) (s)
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: AST-TAUH, AIC-QTAUH

### AIC-DTRGH-01

Driven state: troughs and period

```text
troughs = scipy.signal.find_peaks(-C) with prominence at least 0.25 * (max C -
min C); with two or more: t0, t1 = the last two, period = t1 - t0 (s).
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-DUNIT-01

Driven state: constants in uM and s (doubtful)

```text
each constant of get_Astroparam(oscillations) divided by its unit (uM, uM/s,
1/s, 1/(uM s)), as a float; rho_A, zeta, n and spill_over are taken as they
are.
```

- Stated in: specs/SPEC.md Block 13
- Label: ASTRO_IC_SCHEME
- Mirrors: AIC-QUNIT

### AIC-FIXPT-01

Start at the common state

```text
every astrocyte of a kind (linked or not) without a cycle starts exactly at the
state returned; no jitter.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-GA0-01

Initial gliotransmitter

```text
G_A(0) = 0 mole.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5

### AIC-GLREF-01

Release units start refractory

```text
not_refractory(0) = False: a release needs C to be at or below C_Theta first.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-JIT-01

Per-cell jitter factors

```text
three arrays 1 + 0.05 * (2u - 1), u ~ U[0,1) per astrocyte, in the order I, C,
h, from numpy.random.default_rng(seed_astro); so factors in [0.95, 1.05).
```

- Stated in: specs/SPEC.md Block 13

### AIC-LINK-01

Drive of linked and unlinked astrocytes

```text
an astrocyte with at least one synapse link starts from the driven state at Y =
Y_ref_uM (default ASTRO_IC_Y_REF_UM = 1700 uM), one without from that at Y = 0.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-PHASE-01

Phase of each astrocyte on the cycle

```text
phase of each astrocyte ~ U[0,1), from default_rng(SeedSequence([seed_astro,
13])); unseeded if seed_astro is None.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-PHIDX-01

Start on a cycle at the own phase

```text
for the astrocytes m of a kind (linked or not) whose driven state is a cycle:
idx = min(floor(phase * n), n - 1), n = length of the cycle; (Gamma_A, I, C,
h)(0) = cycle[idx].
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- Label: ASTRO_IC_SCHEME

### AIC-QCA-01

Quiescent state: calcium balance

```text
dC = (Omega_C * m_inf^3 * h^3 + Omega_L) * (C_T - (1 + rho_A) * C) - O_P *
C^2/(C^2 + K_P^2) (umole/s)
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-CA, AIC-DCA

### AIC-QGAMA-01

Quiescent state: receptors

```text
dGamma_A = 0 (no glutamate drive, and Gamma_A starts at 0)
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-GAMMA, AIC-DGAMA

### AIC-QHGAT-01

Quiescent state: inactivation gate

```text
dh = (h_inf - h)/tau_h (1/s)
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-HGATE, AIC-DHGAT

### AIC-QHINF-01

Quiescent state: h_inf

```text
h_inf = Q_2/(Q_2 + C) (1)
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-HINF, AIC-DHINF

### AIC-QINT-01

Quiescent state: integration and final value

```text
integrate (dGamma_A, dI, dC, dh) from (Gamma_A, I, C, h) = (0, 0.1 umole, 0.05
umole, 0.9) over [0, t_max] = 300 s (scipy odeint, rtol 1e-8, atol 1e-10,
mxstep 5000, 2001 output times); the state at the last time is returned.
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)

### AIC-QIP3-01

Quiescent state: IP3 balance

```text
dI = O_delta/(1 + I/K_delta) * C^2/(C^2 + K_delta^2) - O_3K * C^4/(C^4 + K_D^4)
* I/(I + K_3K) - Omega_5P * I (umole/s); no O_beta * Gamma_A, gap-junction or
exogenous term
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-IP3, AIC-DIP3

### AIC-QMINF-01

Quiescent state: m_inf

```text
m_inf = I/(I + d_1) * C/(C + d_5) (1)
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-MINF, AIC-DMINF

### AIC-QQ2-01

Quiescent state: Q_2

```text
Q_2 = d_2 * (I + d_1)/(I + d_3) (umole)
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-Q2, AIC-DQ2

### AIC-QTAUH-01

Quiescent state: tau_h

```text
tau_h = 1/(O_2 * (Q_2 + C)) (s)
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)
- Mirrors: AST-TAUH, AIC-DTAUH

### AIC-QUNIT-01

Quiescent state: constants without units (doubtful)

```text
each constant divided by its unit: umole, umole/s, 1/s; the rates in 1/s
multiplied by second, O_2 by umole*second (result in 1/(umole s)); rho_A is
taken as it is.
```

- Mirrors: AIC-DUNIT

### AIC-STEAD-01

Start from the quiescent state with jitter

```text
Gamma_A(0) = that of the quiescent state (AIC-QINT); I(0), C(0), h(0) = the
quiescent value times the per-cell jitter factors jI, jC, jh of AIC-JIT (within
5 % of 1).
```

- Stated in: specs/SPEC.md Block 13 (named there as the former start)

### AIC-XAJIT-01

Initial gliotransmitter reserve with jitter

```text
x_A(0) = 1 - 0.05 u, u ~ U[0,1) per unit, from default_rng(seed_astro + 1);
unseeded if seed_astro is None; so x_A(0) in (0.95, 1].
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5

### AST-CA-01

Calcium balance

```text
dC/dt = (Omega_C * m_inf^3 * h^3 + Omega_L) * (C_T - (1 + rho_A) * C) - O_P *
C^2/(C^2 + K_P^2), in mole/second. Omega_C: maximal release rate through IP3
receptors (1/s); Omega_L: leak rate (1/s); C_T: total calcium (mole); rho_A:
ER-to-cytoplasm volume ratio (1); O_P: maximal uptake rate (mole/s); K_P:
affinity of the pump (mole).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A6
- Mirrors: AIC-DCA, AIC-QCA

### AST-EVRF-01

Astrocyte calcium event: refractory rule

```text
after an event the cell stays refractory while C > C_osc: at each step
not_refractory := not_refractory or not (C > C_osc). With AST-EVTH: one event
per upward crossing.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, "Two thresholds"; specs/SPEC.md Block 13
- Mirrors: GLT-RFR

### AST-EVTH-01

Astrocyte calcium event: threshold

```text
event when C > C_osc and the cell is not refractory. C_osc = 0.2 umole.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, "Two thresholds"; specs/SPEC.md Block 13
- Mirrors: GLT-THR

### AST-EXO-01

Exogenous IP3 flux toward a set-point

```text
delta_I_bias = I - I_bias; I_exogenous = -F/2 * (1 + tanh((|delta_I_bias| -
I_Theta)/omega_I)) * sign(delta_I_bias), added to dI/dt. I_bias: set-point
(mole); F: maximal flux (mole/s); I_Theta: threshold (mole); omega_I: width
(mole). With exo_flux=False the three strings exo_term, exo_eqs, exo_par are
empty: no term, no definitions, no variable I_bias.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A4; specs/SPEC.md Block 29, eq. 29.2
- Mirrors: AIC-DEXO, AST-GJFLX

### AST-GAMMA-01

Activated fraction of the astrocyte receptors

```text
dGamma_A/dt = O_N * (Y_bias + Y_extra*spill_over)^n * (1 - Gamma_A) - Omega_N *
(1 + zeta * C/(C + K_KC)) * Gamma_A; the sub-expression (Y_bias +
Y_extra*spill_over), in mole, is unit CPL-SPILL. Gamma_A: activated fraction
(1); O_N: binding rate (1/mole/second, valid for n = 1); n: cooperativity (1);
Omega_N: inactivation rate (1/second); zeta: maximal reduction by PKC (1); C:
calcium (mole, used as a concentration); K_KC: calcium affinity of PKC (mole).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A2
- Mirrors: AIC-DGAMA, AIC-QGAMA, AIC-DDRV

### AST-GJFLX-01

IP3 flux through one gap junction

```text
delta_I = I_post - I_pre; I_coupling = -F_post/2 * (1 + tanh((|delta_I| -
I_Theta_post)/omega_I_post)) * sign(delta_I), in mole/s. F, I_Theta, omega_I
are those of the receiving (post) astrocyte.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A5
- Mirrors: AST-EXO, AIC-DEXO

### AST-GJLNK-01

Gap-junction link table

```text
links (i, j) taken from the given list [Source, Target] (pre i, post j), or
built by astrocyte_connections when connections is True; no link when
connections is None. Each listed pair is one directed link; both directions
must be in the list.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 6

### AST-GJNUM-01

Numerical setting of the gap-junction group (doubtful)

```text
method='rk4' and float32 for the group. The model has no differential equation,
so the method integrates nothing; float32 applies to any stored variable of the
group.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9

### AST-GJSUM-01

Sum of the gap-junction fluxes onto an astrocyte

```text
I_coupling_tot of astrocyte a = sum over the links b -> a of I_coupling(b ->
a), in mole/s; it enters dI/dt (AST-IP3).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A5

### AST-HGATE-01

Inactivation gate of the IP3 receptor

```text
dh/dt = (h_inf - h)/tau_h. h: fraction of receptors not inactivated (1); tau_h
in seconds.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- Mirrors: AIC-DHGAT, AIC-QHGAT

### AST-HINF-01

Steady value of the inactivation gate

```text
h_inf = Q_2/(Q_2 + C)
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- Mirrors: AIC-DHINF, AIC-QHINF

### AST-IP3-01

IP3 balance

```text
dI/dt = O_beta * Gamma_A + O_delta/(1 + I/K_delta) * C^2/(C^2 + K_delta^2) -
O_3K * C^4/(C^4 + K_D^4) * I/(I + K_3K) - Omega_5P * I + I_coupling_tot [+
I_exogenous], in mole/second. I: IP3 (mole, used as a concentration); O_beta:
maximal rate of PLC-beta (mole/s); O_delta: maximal rate of PLC-delta (mole/s);
K_delta: calcium affinity of PLC-delta (mole), also used for its inhibition by
I; O_3K: maximal rate of the 3-kinase (mole/s); K_D, K_3K (mole): its calcium
and IP3 affinities; Omega_5P: 5-phosphatase rate (1/s); I_coupling_tot:
gap-junction flux (mole/s, AST-GJSUM); I_exogenous: AST-EXO, spliced in through
the string exo_term. The bracketed term is present only with exo_flux=True.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A3; specs/SPEC.md Block 29, eq. 29.1
- Mirrors: AIC-DIP3, AIC-QIP3

### AST-MINF-01

Steady activation of the IP3 receptor

```text
m_inf = I/(I + d_1) * C/(C + d_5). d_1: IP3 affinity (mole); d_5: activating
calcium affinity (mole).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- Mirrors: AIC-DMINF, AIC-QMINF

### AST-NUM-01

Numerical scheme of the astrocyte group

```text
Classical Runge-Kutta of order 4 (method='rk4') on (Gamma_A, I, C, h), state
variables stored as float32, with the constants of get_Astroparam(oscillations)
as namespace. The step is Brian2's defaultclock.dt (0.05 ms, set by the
drivers).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9

### AST-POS-01

Random astrocyte positions

```text
x_astro, y_astro ~ U[c_min, c_max] um, independently, by
get2D_rnd_coordinates(N_astro, c_min, c_max, seed_astro) (Python random, seeded
with seed_astro). The drivers then overwrite the positions with those of the
topology.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 2 (positions as drawn by the pipeline)

### AST-Q2-01

Effective calcium affinity of inactivation

```text
Q_2 = d_2 * (I + d_1)/(I + d_3), in mole. d_2: inactivating calcium affinity;
d_3: IP3 affinity with calcium inactivation (mole).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- Mirrors: AIC-DQ2, AIC-QQ2

### AST-TAUH-01

Time constant of the inactivation gate

```text
tau_h = 1/(O_2 * (Q_2 + C)), in seconds. O_2: inactivating calcium binding rate
(1/umole/second in the table).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- Mirrors: AIC-DTAUH, AIC-QTAUH

### CPL-ASLNK-01

Astrocyte-to-synapse link table

```text
links (release unit i, synapse j) = Connections_list, the synapse-to-astrocyte
pairs with their two columns exchanged.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 5, item 3

### CPL-ASNUM-01

Numerical setting of the astrocyte-to-synapse group (doubtful)

```text
method='rk4', float32; the model has no differential equation.
```

### CPL-GASYN-01

Gliotransmitter seen by a synapse

```text
G_A_syn of synapse s = sum over the release units linked to s of their G_A, in
mole.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A10

### CPL-MEDC-01

Median of the linked synapses, C++ version

```text
astro_median_Y_A(k, t), in mole: for each astrocyte a, with J_a the list of the
synapses linked to it and m its length: m odd: the element of rank floor(m/2)
(from 0) of the sorted Y_A of these synapses; m even: 0.5 * (that element + the
largest of the elements below it); m = 0: 0. Computed in double. Algorithm: the
lists J_a are built once, at the first call, from the link arrays; all medians
are recomputed at the first call with a new value of t (std::nth_element,
std::max_element) and cached; other calls read the cache.
```

- Stated in: specs/SPEC.md Block 10; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A1

### CPL-SALNK-01

Synapse-to-astrocyte link table given as a list

```text
links (synapse i, astrocyte j) = the given pairs; the exchanged list [Target,
Source] is returned for the way back.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 5

### CPL-SICI0-01

SIC: initial state

```text
x_sic(0) = r_sic(0) = 0 for every pair; set only when the pair list is not
empty.
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4
- Label: SIC_SCHEME

### CPL-SICLK-01

SIC: link table

```text
links (release unit a, neuron i) = the given pairs connections = [src, tgt];
none when the list is empty.
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/01_network_architecture.md section 7
- Label: SIC_SCHEME

### CPL-SICNM-01

SIC: numerical scheme

```text
method='exponential_euler' on (x_sic, r_sic), float64, step defaultclock.dt. As
Brian2 generates it: x_sic relaxes exponentially with G_A held over the step;
r_sic relaxes toward the x_sic of the start of the step.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9
- Label: SIC_SCHEME

### CPL-SICR-01

SIC: open receptors

```text
dr_sic/dt = (x_sic - r_sic)/tau_r_sic. r_sic: open fraction (1); tau_r_sic = 2
ms.
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4, eq. A11
- Label: SIC_SCHEME

### CPL-SICSM-01

SIC: sum over the partner astrocytes

```text
r_sic_tot of neuron i = sum over its SIC pairs (release unit a, neuron i) of
r_sic (1).
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4, eq. A12
- Label: SIC_SCHEME

### CPL-SICX-01

SIC: receptors with gliotransmitter bound

```text
dx_sic/dt = k_on_sic * H(G_A_pre) * (1 - x_sic) - x_sic/tau_d_sic, H(G) =
(G/EC50_sic)^n_sic / (1 + (G/EC50_sic)^n_sic). x_sic: bound fraction of the
pair's receptors (1); k_on_sic: 3.596 1/ms; tau_d_sic: 651.9 ms; EC50_sic: 3
mmole; n_sic: 1.9; G_A_pre: gliotransmitter of the presynaptic release unit
(mole).
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4, eq. A11
- Label: SIC_SCHEME

### CPL-SPILL-01

Glutamate concentration that drives the receptors

```text
Y_bias + Y_extra * spill_over (mole), the glutamate concentration raised to n
in AST-GAMMA. Y_extra: median of the linked synapses' Y_A (mole, CPL-YEXT);
spill_over = 0.75 (1), multiplies Y_extra alone; Y_bias: external input (mole),
0 on the main path.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A2, and section 6, row of the spill-over factor
- Mirrors: AIC-DDRV

### CPL-YEXT-01

Writing the pooled glutamate to the astrocyte

```text
at the start of every step (when='start', clock of the group): Y_extra <-
astro_median_Y_A(i, t), the median of Y_A over the synapses linked to astrocyte
i (CPL-MEDC); held over the step. In mole.
```

- Stated in: specs/SPEC.md Block 10; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A1

### GLT-CLINK-01

Calcium read by the release unit

```text
C of release unit a is C of astrocyte a (linked_var, index to index).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3

### GLT-DEP-01

Depletion at a release

```text
at a release: x_A <- x_A - U_A * x_A.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A9

### GLT-GA-01

Clearance of the released gliotransmitter

```text
dG_A/dt = -Omega_e * G_A. G_A: extracellular gliotransmitter (mole, used as a
concentration); Omega_e: clearance rate (5 1/s).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A8

### GLT-NUM-01

Numerical scheme of the release group

```text
method='rk4' on (x_A, G_A), float32, step defaultclock.dt; the reset string is
attached here.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9

### GLT-REL-01

Gliotransmitter released at an event

```text
at a release: G_A <- G_A + rho_e * G_T * U_A * x_A, with x_A before its
decrement. rho_e: volume ratio (6.5e-4); G_T: vesicular gliotransmitter (mole);
U_A: release probability (1).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A9

### GLT-RFR-01

Refractory rule of the release

```text
after a release the unit stays refractory while C > C_Theta: not_refractory :=
not_refractory or not (C > C_Theta). With GLT-THR: one release per upward
crossing.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3; specs/SPEC.md Block 13
- Mirrors: AST-EVRF

### GLT-THR-01

Release threshold

```text
release when C > C_Theta and the unit is not refractory. C_Theta in mole
(default 0.5 umole).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3; specs/SPEC.md Block 13
- Mirrors: AST-EVTH

### GLT-XA-01

Recovery of the releasable gliotransmitter

```text
dx_A/dt = Omega_A * (1 - x_A). x_A: available fraction (1); Omega_A: recycling
rate (0.6 1/s).
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A8

### KEEP-ABORT-01

Abandonment of a chunk after consecutive failures

```text
MAX_CONSECUTIVE_FAILURES = 5. n_consecutive_failures = 0 at the start and after
each run kept; when it is >= MAX_CONSECUTIVE_FAILURES the worker returns and
its remaining vectors are not run.
```

### KEEP-CRASH-01

Loss of a chunk when the worker itself fails

```text
Any exception that leaves _worker_entry ends the chunk: a record {ok: False,
worker_id, topo_idx, iter_indices, error, traceback} is returned instead.
```

### KEEP-DISC-01

Discard of a failed run

```text
Any exception in the try block of a run (astrocyte initial state, run, seed
check, harvest, finiteness): no npz and no json; n_consecutive_failures + 1;
one record appended to _failures.jsonl; the loop goes on with the next vector.
```

### KEEP-MIXAST-01

Refusal of a campaign folder with another astrocyte model

```text
Full mode only, and only if the name of out_dir starts with 'sweep_' and
contains '_task': for each sweep_*_task*/job_args.json of the parent folder,
other = (astro_set, astro_exo_flux), ('AM', 'on') where a key is absent, None
if its mode is not Full; other not None and different from this task's pair:
SystemExit. Files that cannot be read are skipped. Returns the number read.
```

- Stated in: specs/SPEC.md Block 29

### KEEP-NONFIN-01

Discard of runs with non-finite spike times

```text
If any value of spk_N_t or of spk_A_t is NaN or infinite: FloatingPointError
(the run is then discarded, KEEP-DISC).
```

### KEEP-OLDMAN-01

Refusal to rebuild the manifest of an older Full task

```text
job_args.json with mode 'Full' and without astro_set: SystemExit, the manifest
is left as it is.
```

- Stated in: specs/SPEC.md Block 29

### KEEP-SEED-01

Refusal of a run whose seed was not applied, and stop of the sweep

```text
After each run check_run_seed(net, seed_run). On SeedNotAppliedError the worker
returns, without the rest of its chunk, with a record seed_failure; main counts
these (n_seed_fail) and, after the report and the manifest of the topology,
stops the sweep with sys.exit(3).
```

- Stated in: specs/SPEC.md Block 11
- Label: RNG_SCHEME
- Mirrors: RNG-APPLY

### KEEP-TOPO-01

Skipping of a topology that fails to build

```text
Any exception of build_topology: message and traceback, then the next topo_idx.
```

### NET-GJBID-01

each gap junction in both directions

```text
For each kept pair {ai, aj}: (ai, aj) and (aj, ai) are appended to (src, tgt).
Output: src and tgt as int32 arrays; two empty int32 arrays if no pair is kept.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 6

### NET-GJCAP-01

distance cap on the gap junctions

```text
d = hypot(A_pos[ai, 0] - A_pos[aj, 0], A_pos[ai, 1] - A_pos[aj, 1]) [um]; the
pair is kept if and only if d <= gj_max_dist [um]; gj_max_dist = inf disables
the cap.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 6

### NET-GJDEG-01

degenerate point sets give no gap junctions

```text
If Na < 2 or Nn + Na < 3, or if Delaunay raises any exception: two empty int32
arrays are returned, without a warning.
```

### NET-GJVOR-01

gap-junction candidates: astrocyte pairs adjacent in the joint tessellation

```text
points = N_pos (global indices 0..Nn-1), then A_pos (Nn..Nn+Na-1) [um];
edge_set = the edges (low, high) of the Delaunay triangulation of points, three
per triangle, duplicates removed. Candidates: the edges with both ends
astrocytes (gi >= Nn and gj >= Nn), as local indices ai = gi - Nn, aj = gj -
Nn, in the order of the Python set (not sorted). The list decides which
astrocytes exchange IP3 through the gap junctions.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 6
- Mirrors: NET-SICVOR

### NET-SICCAP-01

distance cap on the SIC pairs

```text
d = hypot(A_pos[ast, 0] - N_pos[neu, 0], A_pos[ast, 1] - N_pos[neu, 1]) [um]; a
pair is kept if and only if d <= max_dist [um]; ValueError if max_dist < 0 or
is NaN. The drivers pass max_dist = inf, which keeps every pair.
```

- Stated in: specs/SPEC.md, Block 12 (no cap: d_max = infinity)
- Label: SIC_SCHEME

### NET-SICDEG-01

degenerate point sets raise

```text
ValueError if Delaunay raises any exception (collinear somata), or if the
triangulation reports at least one point as coplanar (coincident somata).
```

- Stated in: specs/SPEC.md, Block 12 ("A degenerate point set ... raises ValueError")
- Label: SIC_SCHEME

### NET-SICTWO-01

two cells only: one neuron and one astrocyte

```text
If Nn + Na == 2 (one neuron and one astrocyte): the pair (0, 0) if d =
hypot(*(A_pos[0] - N_pos[0])) <= max_dist [um], otherwise no pair; ValueError
if the two positions are equal.
```

- Label: SIC_SCHEME

### NET-SICVOR-01

slow-inward-current pairs: astrocyte and neuron adjacent in the joint tessellation

```text
points = N_pos (global indices 0..Nn-1), then A_pos (Nn..Nn+Na-1) [um]; edges =
the unique edges (low, high) of the Delaunay triangulation of points; pairs =
the edges with low < Nn <= high: neuron neu = low, astrocyte ast = high - Nn.
Output: (ast, neu), int32, sorted by ast, then neu; empty if Nn = 0 or Na = 0.
The list decides which astrocyte drives the extrasynaptic receptors of which
neuron.
```

- Stated in: specs/SPEC.md, Block 12; docs/project/ANN_model_dossier/01_network_architecture.md, section 7
- Label: SIC_SCHEME
- Mirrors: NET-GJVOR

### NET-STANN-01

each synapse to its nearest astrocyte

```text
For each synapse s: idx_nearest[s] = the astrocyte a with the smallest distance
between bouton_pos[s] and A_pos[a] (cKDTree, k = 1), dists[s] = that distance
[um]; the position of the synapse is that of its bouton, not of a soma; at most
one astrocyte per synapse. Two empty int32 arrays if there is no synapse or no
astrocyte.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 5, item 1

### NET-STCUT-01

cutoff on the synapse-astrocyte distance

```text
The link s -> idx_nearest[s] is kept if and only if dists[s] <= stoa_cutoff
[um]. Output: (syn_idx, astro_idx), int32, in the order of s.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 5, item 1

### NET-WBAUT-01

no autapses in the Weibull rule

```text
P[i, i] = 0: in the block of rows r0:r1 the entries (local row k, column r0 +
k) are set to 0.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 3 (for the flat rule)

### NET-WBDIST-01

pair distance for the Weibull rule

```text
dx[i, j] = px[i] - px[j], dy[i, j] = py[i] - py[j], with px, py the columns of
N_pos [um], i = row = presynaptic, j = column = postsynaptic; d = sqrt(dx * dx
+ dy * dy) [um], after the optional wrap NET-WBWRAP. Rows i are taken in blocks
r0:r1.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 3 (names the rule)

### NET-WBDRAW-01

Bernoulli draw of the Weibull rule and the edge list

```text
rng = default_rng(seed); in blocks of chunk rows, one uniform number on [0, 1)
per pair (i, j); synapse i -> j if and only if that number is < P[i, j].
Output: S_i = i (row, presynaptic), S_j = j (column, postsynaptic), int32,
ordered by i, then j; empty int32 arrays if there is no row.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 3

### NET-WBKERN-01

Weibull (stretched-exponential) connection probability

```text
P[i, j] = p0 * exp(-((d[i, j] / d0) ** beta)); p0 [1], d0 [um], beta [1], d
[um]. p0 <= 1 is not checked here.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 3

### NET-WBWRAP-01

minimum-image wrap on the flat torus

```text
If periodic: dx <- dx - c_max * round(dx / c_max) and dy <- dy - c_max *
round(dy / c_max); c_max [um] is the side of the patch, round is numpy's (half
to even). If not periodic, dx and dy are unchanged. Read only with conn_rule =
weibull.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 3 ("optionally with periodic boundaries")

### NET-XYLIB-01

uniform random positions, library version

```text
x[k], y[k] = random.uniform(c_min, c_max) [um] for k = 0..N-1, drawn
alternately x, y from Python's global random after random.seed(sed); returned
as an array of N rows (x, y). On the main path both drivers then overwrite the
positions with those of build_topology.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 2 (uniform positions; the code cited there is build_topology)
- Mirrors: TOP-APOS, TOP-NPOS

### NEU-BIAS-01

frozen per-neuron bias draw

```text
bias_unit = rand() - 0.5, rand() ~ Uniform[0,1), once per neuron at build; the
bias current is I_inj bias_unit [A] (term of NEU-VM).
```

- Stated in: docs/project/ANN_model_dossier/02_neuron_model.md section 1 (initial conditions); specs/SPEC.md Block 11
- Mirrors: RNG-BIAS, SWP-BIAS

### NEU-GA-01

adaptation conductance equation

```text
dgA/dt = [ gbarA / (1 + exp((VA - V)/DeltaA)) - gA ] / tauA. gA, gbarA [S]; VA,
DeltaA [V]; tauA [s]. Not held during refractoriness.
```

- Stated in: specs/SPEC.md section 2; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N2)

### NEU-GAINC-01

spike-triggered adaptation increment

```text
at a spike: gA <- gA + delta_gA [S]
```

- Stated in: specs/SPEC.md section 2; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N4)

### NEU-GAINI-01

initial adaptation conductance

```text
gA(0) = 0 nS for every neuron
```

- Stated in: docs/project/ANN_model_dossier/02_neuron_model.md section 1 (initial conditions)

### NEU-HOLD-01

refractory hold of V

```text
dV/dt = 0 (V is not written by the state updater) while the neuron is
refractory, that is for t - lastspike < t_ref; with NEU-RESET, V = VR during
that time. gA, the synapses and the noise draw continue.
```

- Stated in: specs/SPEC.md section 2, Block 1; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N5)

### NEU-INT-01

numerical scheme of the neuron group

```text
method exponential_euler, state in float64. For each variable y with dy/dt = A
y + B, y(t+dt) = -B/A + (y + B/A) exp(A dt), A and B frozen at the values at t.
```

- Stated in: docs/project/ANN_model_dossier/02_neuron_model.md section 5

### NEU-NOISE-01

membrane noise draw

```text
noise = sigma sqrt(2 gl_ref / Cm) randn() / sqrt(dt), randn() ~ N(0,1), one
independent draw per neuron per step, held over the step. sigma [V]; gl_ref [S]
(namespace constant); Cm [F] (per neuron); dt [s]; noise [V/s].
```

- Stated in: specs/SPEC.md section 2; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N3)

### NEU-PDEF-01

library values written to the per-neuron parameters (doubtful)

```text
p = params_NN[p] for every neuron, p in {sigma, Cm, gl, gbarA, delta_gA, tauA,
DeltaT, VT, VA, DeltaA, VR, g_ampa, g_nmda, I_inj}: homogeneous parameters.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 4; docs/project/ANN_model_dossier/02_neuron_model.md section 2

### NEU-POS-01

neuron positions

```text
x, y ~ Uniform(c_min, c_max) in um, independent per neuron, from
get2D_rnd_coordinates(N.N, c_min, c_max, seed_neu); c_min = 0, c_max = 1100
(library).
```

### NEU-REFR-01

refractory period

```text
not_refractory = [ timestep(t - lastspike) >= timestep(t_ref) ], t_ref =
params_NN['t_ref'] = 3 ms (namespace value). A refractory neuron cannot spike.
```

- Stated in: specs/SPEC.md section 2, Block 1; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N5)

### NEU-RESET-01

reset of V

```text
at a spike: V <- VR
```

- Stated in: specs/SPEC.md section 2; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N4)

### NEU-THR-01

spike detection threshold

```text
spike if V > VD (and not refractory, NEU-REFR); VD = -40 mV (namespace
constant).
```

- Stated in: specs/SPEC.md section 2; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N4)

### NEU-VINIT-01

initial membrane potential draw

```text
V(0) = El + rand() V0_span, rand() ~ Uniform[0,1), per neuron, once at build.
V, El, V0_span [V].
```

- Stated in: docs/project/ANN_model_dossier/02_neuron_model.md section 1 (initial conditions); specs/SPEC.md Block 11

### NEU-VM-01

membrane potential equation (CAdEx)

```text
dV/dt = noise + [ gl (El - V) + gl DeltaT exp((V - VT)/DeltaT) + gA (EA - V) +
I_inj bias_unit - I_syn ] / Cm. V [V]; noise [V/s]; gl, gA [S]; El, VT, DeltaT,
EA [V]; I_inj [A]; bias_unit [1]; I_syn [A]; Cm [F]. noise is not divided by Cm
here.
```

- Stated in: specs/SPEC.md section 2, Block 1; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N1)

### NEU-VSPAN-01

span of the initial potential

```text
V0_span = params_NN['VT'] - params_NN['El'] [V], from the library values (-51.0
and -58.2 mV: 7.2 mV), not from the run's VT.
```

- Stated in: docs/project/ANN_model_dossier/02_neuron_model.md section 1 (initial conditions); specs/SPEC.md Block 11

### PRI-CONNP-01

Draw of the connection probability

```text
conn_rule 'flat': conn_prob ~ Uniform[args.conn_prob_lo, args.conn_prob_hi),
one draw per topology from master_rng. Otherwise conn_prob =
CONN_PROB_LIBRARY_DEFAULT, no draw.
```

- Stated in: specs/SPEC.md Block 8; docs/project/ANN_model_dossier/01_network_architecture.md section 3

### PRI-DRAW-01

Draw of the parameter vectors

```text
theta[k] ~ Uniform[PARAM_BOUNDS_THETA[k, 0], PARAM_BOUNDS_THETA[k, 1]),
independent over k = 0..37 and over the sims_per_topo rows of a topology, from
master_rng; all axes are drawn, those outside the sweep group included.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2

### PRI-FREEZE-01

Freezing of the axes outside the sweep group

```text
active_idx = resolve_sweep_group(args.sweep_group); inactive_idx = the other
axes. For k in inactive_idx and every row: param_matrix[:, k] =
NOMINAL_PARAMS[k], theta_matrix[:, k] = natural_to_theta(NOMINAL_PARAMS)[k].
```

- Stated in: specs/SPEC.md Block 4 (campaign freeze list, a patch), Block 8; docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2

### PRI-GATEP-01

Draw of the astrocyte contact gate

```text
Full mode and stoa_gate_lo < stoa_gate_hi: stoa_gate_p_k ~
Uniform[stoa_gate_lo, stoa_gate_hi), one draw per topology from master_rng;
Full mode otherwise: stoa_gate_p_k = stoa_gate_lo, no draw; Neuronal mode: 1.0,
no draw.
```

- Stated in: specs/SPEC.md Block 8; docs/project/ANN_model_dossier/01_network_architecture.md section 5

### PRI-KERBOX-02

Overrides of the kernel box

```text
b = copy of KERNEL_BOUNDS; each of args.p0_lo, p0_hi, d0_lo, d0_hi, beta_lo,
beta_hi that is not None replaces its edge. For each row in order (p0_conn,
d0_conn, beta_conn) ValueError is raised at the first of: an edge that is not
finite (numpy.isfinite False; low edge tested before high); for row 0 (p0_conn)
an edge outside [0, 1] (low before high); a low edge above its high edge.
Otherwise b is returned. main: kernel_bounds = _apply_kernel_overrides(args),
right after the rebuild-only branch and before anything is written into the
output folder, under either connection rule.
```

### PRI-KERDRW-01

Draw of the distance-kernel parameters

```text
conn_rule 'weibull': (p0_k, d0_k, beta_k) ~ independent Uniform[b[j, 0], b[j,
1]), b = kernel_bounds, d0 in um, one draw per topology from master_rng.
Otherwise the three are NaN and nothing is drawn.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 3 (named as not used by the campaigns)

### PRI-LOGAX-01

Rule that decides which axes are log-sampled

```text
Axis k is in LOG_PARAMS iff PARAM_BOUNDS[k, 0] > 0 and PARAM_BOUNDS[k, 1] > 0
and log10(PARAM_BOUNDS[k, 1] / PARAM_BOUNDS[k, 0]) >= 1.0 (bounds in natural
units). An assertion requires PARAM_BOUNDS[k, 0] > 0 on these axes.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2; specs/SPEC.md Block 18 (rule restated)

### PRI-THBOX-01

Prior box in theta coordinates

```text
PARAM_BOUNDS_THETA[k] = (ln PARAM_BOUNDS[k, 0], ln PARAM_BOUNDS[k, 1]) for k in
LOG_PARAMS, PARAM_BOUNDS[k] otherwise. LOG_BASE = 'natural' is a label; np.log
is called whatever it says.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2 ("Inference coordinate")
- Label: LOG_BASE

### PRI-TONAT-01

Transform theta to natural units

```text
nat[k] = exp(theta[k]) for k in LOG_PARAMS, nat[k] = theta[k] otherwise
(natural units); applied to every row of theta_matrix. Assertion at import: the
two edges of PARAM_BOUNDS_THETA map to those of PARAM_BOUNDS (np.allclose).
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2 ("Inference coordinate")

### PRI-TOTHET-01

Transform natural units to theta

```text
th[k] = ln(nat[k]) for k in LOG_PARAMS, th[k] = nat[k] otherwise.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2

### REC-AXES-01

Declaration of swept, consumed, fixed and inert axes

```text
swept = the active registry axes (low, high = PARAM_BOUNDS in natural units,
log = k in LOG_PARAMS), and at the topology level conn_prob with (conn_prob_lo,
conn_prob_hi) under conn_rule 'flat', or p0_conn, d0_conn, beta_conn with the
edges of _apply_kernel_overrides(args) otherwise, and stoa_gate_p in Full mode
when stoa_gate_lo < stoa_gate_hi. fixed = the inactive axes at NOMINAL_PARAMS,
stoa_gate_p when not swept (1.0 outside Full mode), conn_periodic, and
conn_prob = CONN_PROB_LIBRARY_DEFAULT under 'weibull'. inert = the swept
astrocyte axes when mode is not Full, the axes of EXO_FLUX_PARAMS in Full mode
with astro_exo_flux 'off', the axes of the other connectivity rule, stoa_gate_p
outside Full mode, conn_periodic under 'flat'. consumed = the active axes that
are not among the inert astrocyte axes, the connectivity axes of the rule in
use, stoa_gate_p in Full mode, conn_periodic under 'weibull'. ValueError for an
unknown conn_rule and unless 0 <= stoa_gate_lo <= stoa_gate_hi <= 1.
```

- Stated in: specs/SPEC.md Blocks 4, 8, 29, 32

### REC-CONN-01

Connectivity keys written with a run

```text
conn_rule 'flat': {conn_prob}; 'weibull': {p0_conn, d0_conn, beta_conn}, as
floats; any other rule raises ValueError. CONN_AXES_BY_RULE names the same axes
per rule.
```

- Stated in: specs/SPEC.md Block 8 (tests only, smoke_test_param_recording)

### REC-GATE-01

Contact-gate key written with a run

```text
mode 'Full': {stoa_gate_p} as a float; otherwise no key.
```

- Stated in: specs/SPEC.md Block 8

### REC-KAST-01

record key: astrocyte model

```text
Full: {astro_set, astro_exo_flux} as strings; otherwise no key.
```

- Stated in: specs/SPEC.md Block 29

### REC-KASY-01

record key: receptor rule of asynchronous release

```text
{async_receptor_scheme: str(scheme)} in both modes; a scheme that is None or
empty raises ValueError.
```

- Stated in: specs/SPEC.md Block 27
- Label: ASYNC_RECEPTOR_SCHEME

### REC-KIC-01

record key: initial state of the astrocytes

```text
Full: {astro_ic: str(astro_ic_scheme)}; otherwise no key.
```

- Stated in: specs/SPEC.md Block 13
- Label: ASTRO_IC_SCHEME

### REC-KSIC-01

record key: slow inward current

```text
Full: {sic_scheme: str, n_sic_pairs: int}; otherwise no key.
```

- Stated in: specs/SPEC.md Block 12
- Label: SIC_SCHEME

### REC-MANIF-01

Content of the manifest (doubtful)

```text
manifest_version 7; n_dims, param_names, param_units, param_bounds,
param_bounds_theta, log_transform = LOG_BASE, log_params, log_param_indices of
the code that rebuilds; sweep_group, active_indices and axis_declaration from
job_args.json ('all', all indices and None if absent); the topologies with
their runs and failure records, and their numbers. Written to manifest.json.
```

- Stated in: specs/SPEC.md Block 29 (version 7)

### REC-NPZ-01

content of the npz of a run (doubtful)

```text
Content of the npz of a run. Both drivers: params (38 values, natural units),
spk_N_t, spk_N_i, spk_A_t, spk_A_i, seed_run, seed_build, seed_ic_astro,
rng_scheme = RNG_SCHEME, and the keys of astro_model_record_keys,
sic_record_keys, astro_ic_record_keys, async_receptor_record_keys.
HPC_single_run.py (iter_0000000.npz; seed_run = -1 without a reseed) also:
seed_device. HPC_main_sweep.py (iter_<iter_idx>.npz) also: theta, conn_rule,
conn_periodic, the keys of conn_record_keys and stoa_gate_record_keys,
topo_idx, noise_mode, seed_verified = True, topo_seed_base, seed_ic_neuron,
seed_ic_synapse.
```

- Stated in: specs/SPEC.md Blocks 11, 12, 13, 27, 29; docs/project/ANN_model_dossier/06_virtual_MEA_readout.md, section 1
- Label: RNG_SCHEME, SIC_SCHEME, ASTRO_IC_SCHEME, ASYNC_RECEPTOR_SCHEME

### REC-RUN-01

fields returned by a run

```text
Returned: spk_N_t, spk_N_i, spk_A_t, spk_A_i, t_compile_s, t_run_s (s),
seed_build, seed_ic_astro, seed_run_applied (-1 if seed_run is None, otherwise
seed_run), n_sic_pairs, sic_scheme = SIC_SCHEME, sic_on, astro_ic
(ASTRO_IC_SCHEME if astro_ic == 'driven', otherwise 'quiescent'),
async_receptor_scheme, and record when asked for.
```

- Stated in: specs/SPEC.md Blocks 11, 12, 13, 27
- Label: SIC_SCHEME, ASTRO_IC_SCHEME, ASYNC_RECEPTOR_SCHEME

### REC-SIDE-01

Content of the run sidecar (json) (doubtful)

```text
Content of iter_<iter_idx>.json: topo_idx, iter_idx, worker_id, conn_rule,
conn_periodic, the keys of conn_record_keys and stoa_gate_record_keys, params,
theta, param_names, seed_run, noise_mode, seed_verified, topo_seed_base, the
four network seeds, rng_scheme, the keys of astro_model_record_keys,
sic_record_keys, astro_ic_record_keys and async_receptor_record_keys, the
statistics STA-NSPK, STA-RATE, STA-RATECV, STA-ACTIVE, STA-ISICV, STA-ASTRO,
t_compile_s, t_run_s (s) and npz_relpath.
```

- Stated in: specs/SPEC.md Block 11
- Label: RNG_SCHEME, SIC_SCHEME, ASTRO_IC_SCHEME, ASYNC_RECEPTOR_SCHEME

### REC-SPK-01

events recorded: neuronal spikes and astrocyte events

```text
SpikeMonitor on N ('Spike_monitor_N') and, in Full mode, on Astro
('Spike_monitor_A'): spk_N_t, spk_A_t = event times in s as float32, spk_N_i,
spk_A_i = indices as int32; empty astrocyte arrays without SpikesA.
```

- Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md, section 1
- Mirrors: STA-SPIKES, SWP-NET

### REC-TOPO-01

content of topology.npz

```text
topology.npz holds the dict topo: N_pos, A_pos (um), S_i, S_j, S_x_syn, S_y_syn
(um), GJ_i, GJ_j, StoA_i, StoA_j (after the gate), StoA_viable_i, StoA_viable_j
(before it), SIC_i, SIC_j.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 10; specs/SPEC.md Blocks 8, 12

### REG-ASTRO-01

the two astrocyte-model options turned into library arguments

```text
Defaults ASTRO_SET_DEFAULT = 'FM', ASTRO_EXO_FLUX_DEFAULT = 'off'.
astro_model_kwargs(astro_set, astro_exo_flux) = {oscillations: astro_set,
exo_flux: (astro_exo_flux == 'on')}; astro_exo_flux other than 'off' or 'on'
raises ValueError. build_and_run: astro_kw = astro_model_kwargs(args.astro_set,
args.astro_exo_flux).
```

- Stated in: specs/SPEC.md Block 29
- Mirrors: SWP-ASTMOD

### REG-AXES-01

parameter registry: axis order and unit of each axis

```text
Axis k (k = 0..37) of the parameter vector is PARAM_NAMES[k] in the unit
PARAM_UNITS[k]: 0 Sigma mV, 1 gbarA nS, 2 EC50_ampa mmole, 3 EC50_nmda mmole, 4
tauA ms, 5 U_0_ar (dimensionless), 6 U_max 1/ms, 7 U_0_sr (dimensionless), 8
Omega_f_sr 1/s, 9 Omega_f_ar 1/s, 10 Omega_d 1/s, 11 alpha_syn (dimensionless),
12 DeltaT mV, 13 VT mV, 14 g_ampa nS, 15 g_nmda nS, 16 delta_gA nS, 17 x0
(dimensionless), 18 O_G 1/(uM s), 19 Omega_G 1/s, 20 O_beta uM/s, 21 O_3K uM/s,
22 Omega_5P 1/s, 23 I_bias uM, 24 F uM/s, 25 I_Theta uM, 26 omega_I uM, 27
C_Theta uM, 28 U_A (dimensionless), 29 G_T mM, 30 gL nS, 31 VA mV, 32 DeltaA
mV, 33 VR mV, 34 I_inj pA, 35 Cm pF, 36 O_N 1/(uM s), 37 g_sic nS.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md, section 2; specs/SPEC.md Blocks 8, 12 (axis 37), 29 (axes 23, 36)
- Mirrors: REG-REPAIR

### REG-CLI-01

parameter vector of a single run: options laid over the nominal vector

```text
p = copy of NOMINAL_PARAMS; for k = 0..29, p[k] = the k-th option of cli_values
when it is given (not None); p[k] = NOMINAL_PARAMS[k] for k = 30..37 (no option
exists). --I_bias given while astro_exo_flux is not 'on': SystemExit.
```

- Stated in: specs/SPEC.md Block 29 (the refusal of --I_bias)

### REG-GROUP-01

sweep groups: which axes are free, and their look-up

```text
HPC_single_run.py: the lists NEURON_PARAMS (9 axes: Sigma, gbarA, delta_gA,
tauA, VA, DeltaA, VR, I_inj, Cm), FROZEN_PARAMS (DeltaT, VT, gL),
SYNAPSE_PARAMS (14 axes), ASTRO_PARAMS (11 axes), EXO_FLUX_PARAMS (I_bias); an
assertion requires their indices to tile 0..len(PARAM_NAMES)-1 exactly once;
SWEEP_GROUPS['synapse'] and SWEEP_GROUPS['astro'] are the sorted indices of
SYNAPSE_PARAMS and ASTRO_PARAMS. HPC_main_sweep.py: _FROZEN = {DeltaT, VT, gL};
_NEURON_FREE = the same 9 neuron axes, written again; _SYNAPSE_FREE,
_ASTRO_FREE = the imported groups 'synapse', 'astro' without _FROZEN;
_ASTRO_TABLE_FREE = _ASTRO_FREE without I_Theta, omega_I; SWEEP_GROUPS (sorted
indices): neuron, synapse, astro, neuron_synapse = neuron + synapse, tripartite
= neuron + synapse + _ASTRO_TABLE_FREE, all = neuron + synapse + astro.
resolve_sweep_group(name) returns the group's sorted indices; an unknown name
raises ValueError. I_bias is in no group. Registered for the part that is
reached: the entries all, neuron and neuron_synapse of SWEEP_GROUPS and the
function resolve_sweep_group of HPC_single_run.py are not reached and have no
place here.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md, section 2; specs/SPEC.md Blocks 8, 29

### REG-MAST-01

registry vector to astrocyte and gliotransmission parameters

```text
If args.mode == 'Full': on Astrocyte: O_beta = params[20] * umole / second;
O_3K = params[21] * umole / second; Omega_5P = params[22] / second; F =
params[24] * umole / second; I_Theta = params[25] * umole; omega_I = params[26]
* umole; O_N = params[36] / umole / second. On Gliot_release: C_Theta =
params[27] * umole; U_A = params[28]; G_T = params[29] * mmole.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md, sections 1-2; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md, section 6
- Mirrors: SWP-ARGAST

### REG-MIB-01

registry axis 23 to the exogenous IP3 set-point

```text
Full mode only. If astro_kw['exo_flux'] (--astro_exo_flux on): Astrocyte.I_bias
= params[23] * umole. Otherwise params[23] is not passed.
```

- Stated in: specs/SPEC.md Block 29
- Mirrors: SWP-ARGEXO

### REG-MNEU-01

registry vector to neuron parameters

```text
On group Neuron: sigma = params[0] * mV; gbarA = params[1] * nS; tauA =
params[4] * ms; DeltaT = params[12] * mV; VT = params[13] * mV; delta_gA =
params[16] * nS; gl = params[30] * nS; VA = params[31] * mV; DeltaA =
params[32] * mV; VR = params[33] * mV; g_ampa = params[14] * nS; g_nmda =
params[15] * nS; I_inj = params[34] * pA; Cm = params[35] * pF.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md, sections 1-2; docs/project/ANN_model_dossier/02_neuron_model.md, section 2
- Mirrors: SWP-ARGNEU

### REG-MSIC-01

registry axis 37 to the SIC conductance

```text
If sic_on: Neuron.g_sic = params[37] * nS.
```

- Stated in: specs/SPEC.md Block 12
- Mirrors: SWP-ARGAST

### REG-MSYN-01

registry vector to synapse parameters

```text
On group Synapse: U_0_ar = params[5]; Umax = params[6] / ms; U_0_sr =
params[7]; Omega_f_sr = params[8] / second; Omega_f_ar = params[9] / second;
Omega_d = params[10] / second; alpha_syn = params[11]; EC50_ampa = params[2] *
mmole; EC50_nmda = params[3] * mmole; x0 = params[17]; O_G = params[18] / umole
/ second; Omega_G = params[19] / second.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md, sections 1-2; docs/project/ANN_model_dossier/03_synapse_model.md, section 5
- Mirrors: SWP-ARGNEU

### REG-REPAIR-01

Repair of a short registry imported from HPC_single_run

```text
PARAM_NAMES, PARAM_UNITS, NOMINAL_PARAMS = copies of those of HPC_single_run. A
name that is absent is appended with its unit and nominal: I_inj (pA, 4.0; then
also NOMINAL_PARAMS[12] = 2.0, [13] = -51.0, [30] = 1.15), Cm (pF, 17.25), O_N
(1/(uM*s), 0.003), g_sic (nS, 40.6). Assertion: the three have length 38.
```

- Stated in: specs/SPEC.md Blocks 8, 12 (stale-registry repair)
- Mirrors: REG-AXES

### RNG-APPLY-01

run seed given to the run through run_args, and checked after it

```text
The run seed travels in run_args: run_args[<holder>.run_seed] = seed_run, for
each run. HPC_single_run.py: only when the holder exists (--seed_run given);
after the run check_run_seed reads run_seed_applied from the file that the
binary wrote and raises SeedNotAppliedError when it differs from seed_run.
HPC_main_sweep.py: the holder is always installed (install_run_seed) and added
to the network, after the last initial value and before net.run().
```

- Stated in: specs/SPEC.md Block 11; docs/project/ANN_model_dossier/00_README_index.md, section 6; docs/project/ANN_model_dossier/01_network_architecture.md, section 9
- Label: RNG_SCHEME, RUN_SEED_HOLDER
- Mirrors: RNG-INST, KEEP-SEED

### RNG-BIAS-01

per-neuron bias pattern

```text
bias_unit = rand() - 0.5 for each neuron, rand() ~ Uniform[0,1): one draw per
neuron, dimensionless, made in the binary before the run and constant during
it.
```

- Stated in: docs/project/ANN_model_dossier/02_neuron_model.md, section 1; specs/SPEC.md Block 11
- Label: RNG_SCHEME
- Mirrors: SWP-BIAS, NEU-BIAS

### RNG-BINOM-01

Binomial sampler of asynchronous release (inversion of the CDF)

```text
k ~ Binomial(n, p) by inversion of the CDF with one uniform. n <= 0 or p <= 0:
0, no draw; p >= 1: n, no draw. Otherwise q = 1 - p, r = p/q, pmf = q^n, cdf =
pmf, U ~ Uniform[0,1); while U > cdf and k < n: k = k + 1, pmf = pmf * ((n - k
+ 1)/k) * r, cdf = cdf + pmf; result k. Three implementations: Python
(_binom_py, q ** n, np.random.rand), Cython and C++ (n a C int, q^n by a loop
of n products, Brian2's rand, result as double); the cpp_standalone device runs
the C++ one.
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md, section 1 (S3); specs/SPEC.md Block 26 (the draw)
- Mirrors: SWP-BINOM

### RNG-BUILD-01

build seed of the network-level draws, with network key 0

```text
net_seeds = derive_network_seeds(args.seed_device, 0), network_key = 0; Brian2
device seed = net_seeds['seed_build']. It governs the draws made in the binary
before the run (V(0), bias_unit) and, without a run seed, those made during the
run.
```

- Stated in: specs/SPEC.md Block 11
- Label: RNG_SCHEME
- Mirrors: RNG-NET

### RNG-GATE-01

generator of the contact gate

```text
Full mode, reached when stoa_gate_p < 1 and there is a viable link. rng_g =
numpy default_rng(int(seed_stoa_gate)) if seed_stoa_gate is not None, else
default_rng([seed_astro, seed_synapse, 71]).
```

- Stated in: specs/SPEC.md Block 8

### RNG-ICS-01

seeds passed to the library for the initial state

```text
Neuronal_Network gets seed_neu = net_seeds['seed_ic_neuron'] and seed_syn =
net_seeds['seed_ic_synapse']; net_seeds['seed_ic_astro'] goes to
Astrocyte_Group (seed_astro), Gliotransmission (seed_astro) and
astro_ic_phases(args.Na, .); the last three in Full mode only.
```

- Stated in: specs/SPEC.md Blocks 11, 13
- Label: RNG_SCHEME
- Mirrors: SWP-NEUR, SWP-ASTMOD, SWP-GLIO, SWP-LINKED

### RNG-INST-01

holder of the run seed and place of the reseed in main()

```text
A NeuronGroup of one element named RUN_SEED_HOLDER with run_seed : integer
(constant) and run_seed_applied : integer, both -1 at build. Order fixed in
main(): initial values, then device.apply_run_args(), then the code of
_RESEED_CPP, then the network run. RuntimeError when the device lacks a method
needed or run_args were already applied. build_and_run installs it only when
seed_run is not None.
```

- Stated in: specs/SPEC.md Block 11
- Label: RNG_SCHEME
- Mirrors: RNG-APPLY

### RNG-MASTER-01

Master seed and master generator

```text
seed_master = args.seed_master if given; otherwise, if the part of PBS_JOBID
before the first '.' is all digits (head): (head * 1000003) mod (2**31 - 1);
otherwise 4 bytes of os.urandom (little endian) mod (2**31 - 1). master_rng =
numpy default_rng(seed_master).
```

- Stated in: specs/SPEC.md Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, docs/project/ANN_model_dossier/01_network_architecture.md section 9 (parent side, in part)

### RNG-NET-01

Network-level seeds of the worker

```text
net_seeds = derive_network_seeds(cli['seed_device'], topo_seed_base), the
network key being the topology's seed root; a pack without topo_seed_base
raises KeyError. Brian2 device seed = net_seeds['seed_build'].
```

- Stated in: specs/SPEC.md Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, docs/project/ANN_model_dossier/01_network_architecture.md section 9
- Label: RNG_SCHEME
- Mirrors: RNG-BUILD

### RNG-NETS-01

network-level seeds from (seed_device, network key)

```text
SEED_MAX = 2**31 - 1. For (name, tag) in (seed_build, 1), (seed_ic_neuron, 2),
(seed_ic_synapse, 3), (seed_ic_astro, 4): word = first uint32 word of numpy
SeedSequence([seed_device, network_key, tag]); seed = 1 + word mod (SEED_MAX -
1). Negative seed_device or network_key raises ValueError.
```

- Stated in: specs/SPEC.md Block 11; docs/project/ANN_model_dossier/00_README_index.md, section 6
- Label: RNG_SCHEME

### RNG-RESEED-01

reseeding of every generator inside the binary

```text
C++ in main(): s = run_seed[0]. If s < 0: message on std::cerr and return 97.
Otherwise, for each generator i = 0..n-1 of brian::_random_generators: seed(s +
i); then run_seed_applied[0] = (int32_t) s.
```

- Stated in: specs/SPEC.md Block 11
- Label: RNG_SCHEME

### RNG-RUN-01

Draw and validation of the run seeds

```text
seed_runs = master_rng.integers(0, 2**31 - 1, size=sims_per_topo): uniform on
{0, ..., 2**31 - 2}, one per parameter vector. The worker passes each through
validate_run_seed and raises ValueError unless there are as many seeds as
vectors.
```

- Stated in: specs/SPEC.md Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, docs/project/ANN_model_dossier/01_network_architecture.md section 9
- Label: RNG_SCHEME

### RNG-TOPO-01

generators of the topology draws

```text
rng_n = numpy default_rng(seed_neuron), rng_s = default_rng(seed_synapse),
rng_a = default_rng(seed_astro). rng_n: neuron positions. rng_s: the wiring
under conn_rule 'flat', then the bouton distances, then (Full mode,
topology_mode 'distance') the synapse-to-astrocyte acceptances, in this order.
rng_a: astrocyte positions.
```

- Stated in: specs/SPEC.md Block 11 (states that these seeds stay raw)

### RNG-TOPOFF-01

Seeds of the topology builder

```text
seed_neuron_k, seed_synapse_k, seed_astro_k, seed_gate_k = (topo_seed_base +
offset) mod (2**31 - 1), offset = args.seed_neuron, args.seed_synapse,
args.seed_astro, args.seed_stoa_gate.
```

- Stated in: specs/SPEC.md Blocks 8, 11

### RNG-TROOT-01

Seed root of a topology

```text
topo_seed_base = master_rng.integers(0, 2**31 - 1): uniform on {0, ..., 2**31 -
2}, one draw per topology, after the draws of the connectivity and of the
contact gate.
```

- Stated in: specs/SPEC.md Block 11; docs/project/ANN_model_dossier/00_README_index.md section 6, docs/project/ANN_model_dossier/01_network_architecture.md section 9

### RNG-VALID-01

admissible range of the run seed

```text
seed_run must be an integer with 0 <= seed_run < SEED_MAX (2**31 - 1),
otherwise ValueError. In build_and_run a seed_run of None stays None.
```

- Stated in: specs/SPEC.md Block 11
- Label: RNG_SCHEME

### RUN-ASTIC-01

initial state of the astrocytes for this run's parameters

```text
If astro_ic == 'driven': linked[a] = True iff a is in StoA_j (after the gate);
a_par = {n: params[index of n]} for n in ASTRO_IC_PARAMS; (Gamma_A, I, C, h)(0)
= astro_driven_ics(a_par, linked, phases, **astro_kw), I and C times umole, set
through run_args on Astrocyte.
```

- Stated in: specs/SPEC.md Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md, section 5
- Label: ASTRO_IC_SCHEME
- Mirrors: SWP-ASTIC, SWP-LINKED

### RUN-ASTRO-01

astrocyte group and gap junctions: library call

```text
(Astro, GJ) = Astrocyte_Group(args.Na, 'Full', ics='steady', connections=[GJ_i,
GJ_j], oscillations, exo_flux), the last two from astro_kw.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md, section 2; specs/SPEC.md Block 29
- Mirrors: SWP-ASTMOD

### RUN-ATOS-01

coupling astrocyte to synapse: library call

```text
AtoS = Astro_to_Syn(GT, S, connections=Connections_list): the links of
Synapse_to_astro in the other direction.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md, section 1; docs/project/ANN_model_dossier/03_synapse_model.md, section 4
- Mirrors: SWP-ATOS

### RUN-DEV-01

simulator back end

```text
Brian2 device cpp_standalone, build_on_run=False, reinit(),
activate(build_on_run=False); start_scope().
```

- Stated in: docs/project/ANN_model_dossier/00_README_index.md, section 5
- Mirrors: SWP-DEVICE

### RUN-DT-01

time step

```text
defaultclock.dt = 0.05 ms.
```

- Stated in: docs/project/ANN_model_dossier/00_README_index.md, section 5; specs/SPEC.md Block 26 (states dt)
- Mirrors: SWP-DT

### RUN-GLIO-01

gliotransmitter release group: library call

```text
GT = Gliotransmission(args.Na, Astro, ics='jitter', seed_astro (RNG-ICS)): one
release unit per astrocyte.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md, sections 3 and 5
- Mirrors: SWP-GLIO

### RUN-NET-01

objects of the network

```text
Full: the network holds N, S, Astro, GJ, GT, StoA, AtoS, SIC (if it exists),
SpikesN, SpikesA. Neuronal: N, S, SpikesN; SpikesA = None, n_sic_pairs = 0. No
schedule is set here.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 1; docs/project/ANN_model_dossier/00_README_index.md, section 5
- Mirrors: SWP-NET

### RUN-NEUNT-01

neuron and synapse groups: library call

```text
(N, S) = Neuronal_Network(args.Nn, Syn_pdist=None, ics=False,
Simulated_network=args.mode, Decay_type='Double_exp',
synapse_type='facilitating', conn_prob_=args.conn_prob, connections=[S_i, S_j],
Binomial_fun, syn_positions, sic=sic): S_i presynaptic, S_j postsynaptic.
sic_on = ('r_sic_tot' in N.variables).
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 1; docs/project/ANN_model_dossier/02_neuron_model.md, docs/project/ANN_model_dossier/03_synapse_model.md for the content of the groups
- Mirrors: SWP-NEUR

### RUN-POS-01

positions of cells and boutons handed to the groups

```text
syn_positions = columns (S_x_syn, S_y_syn), in um; N.x, N.y = N_pos * um; in
Full mode Astro.x_astro, Astro.y_astro = A_pos * um.
```

- Stated in: specs/SPEC.md Block 11 (states the override)
- Mirrors: SWP-POS

### RUN-SIC-01

coupling astrocyte to neuron, slow inward current: library call

```text
If sic_on: SIC = Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j]) and
n_sic_pairs = len(SIC_i); otherwise no object and n_sic_pairs = 0.
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md, section 4
- Label: SIC_SCHEME
- Mirrors: SWP-SIC

### RUN-STOA-01

coupling synapse to astrocyte: library call

```text
(StoA, Connections_list) = Synapse_to_astro(S, Astro, connections=[StoA_i,
StoA_j]), the links after the contact gate.
```

- Stated in: docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md, section 2; specs/SPEC.md Block 10
- Mirrors: SWP-STOA

### RUN-TIME-01

duration, compilation and execution of the run

```text
simtime = args.simtime * second; net.run(simtime), device.build(run=False),
then one device.run(run_args=run_args): one run from t = 0 to simtime.
```

- Stated in: docs/project/ANN_model_dossier/00_README_index.md, section 5
- Mirrors: SWP-RUN, SWP-DEVICE

### STA-ACTIVE-01

Fraction of active neurons

```text
_frac_active = fraction of the neurons with _rates > 0.1 Hz.
```

- Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md section 2 (R1); specs/SPEC.md Block 14

### STA-ASTRO-01

Mean astrocyte event rate

```text
Na = cli['Na'] in Full mode, otherwise 0. mean_astro_rate_Hz = len(spk_A_t) /
(cli['simtime'] * max(Na, 1)), simtime in s, in Full mode with Na > 0; None
otherwise.
```

- Mirrors: STA-MFRA

### STA-GJU-01

number of distinct gap-junction pairs (doubtful)

```text
Number of distinct unordered pairs {i, j} in the lists (I, J).
```

### STA-ISICV-01

Mean variability of the inter-spike intervals

```text
For each neuron with at least 3 spikes: _d = differences of its sorted spike
times; std(_d) / mean(_d) (ddof 0) is kept if mean(_d) > 0; _mean_isi_cv = mean
of the values kept, 0.0 if there is none.
```

### STA-LINKS-01

kept links, and SIC pairs per neuron (doubtful)

```text
n_gj = len(GJ_i) (each direction counted), n_stoa = len(StoA_i), n_viable =
len(StoA_viable_i) (len(StoA_i) if absent), n_sic = len(SIC_i); SIC pairs per
neuron = n_sic / max(Nn, 1). The text summary also prints the receptor-rule
label.
```

- Stated in: specs/SPEC.md Blocks 8, 12 (counts)
- Mirrors: STA-TOPO

### STA-MFRA-01

mean event rate of the astrocytes

```text
Mean astrocyte event rate in Hz = len(spk_A_t) / (T * max(Na, 1)), T = simtime
in s.
```

- Mirrors: STA-ASTRO

### STA-MFRN-01

mean firing rate of the neurons

```text
Mean firing rate in Hz = len(spk_N_t) / (T * max(Nn, 1)), T = simtime in s.
```

- Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md, section 2 (R1, for the sweep)
- Mirrors: STA-RATE

### STA-NRATE-01

Rate of each neuron

```text
_counts[i] = number of spikes of neuron i, i = 0..Nn-1, zeros included; _rates
= _counts / _T_sim in Hz, _T_sim = simtime in s; _mu_rate = mean of _rates.
```

- Mirrors: STA-RATE

### STA-NSPK-01

Numbers of spikes and events

```text
n_neuronal_spikes = len(spk_N_t); n_astrocyte_events = len(spk_A_t).
```

### STA-PEFF-01

realised connection probability

```text
Realised connection probability = n_syn / max(Nn * (Nn - 1), 1), n_syn =
len(S_i).
```

- Mirrors: STA-TOPO

### STA-RATE-01

Mean firing rate

```text
mean_FR_Hz = len(spk_N_t) / (cli['simtime'] * max(Nn, 1)), simtime in s, Nn =
cli['Nn'], silent neurons included.
```

- Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md section 2 (R1)
- Mirrors: STA-MFRN, STA-NRATE

### STA-RATECV-01

Dispersion of the rates across neurons

```text
_across_cell_rate_cv = std(_rates) / _mu_rate, population std (ddof 0); 0.0 if
_mu_rate is not > 0.
```

### STA-SPIKES-01

Spike trains taken from a run

```text
spk_N_t, spk_A_t = event times of Spike_monitor_N, Spike_monitor_A in s as
float32; spk_N_i, spk_A_i = indices as int32; empty astrocyte arrays when
SpikesA is None (Neuronal mode).
```

- Stated in: docs/project/ANN_model_dossier/06_virtual_MEA_readout.md section 1
- Mirrors: REC-SPK

### STA-TOPO-01

Counts and realised connection density of the topology

```text
n_synapses = len(S_i); n_gj_links = len(GJ_i); n_stoa_links = len(StoA_i);
n_stoa_viable = len(StoA_viable_i) (len(StoA_i) if absent); n_sic_pairs =
len(SIC_i), Full mode only; p_eff_actual = n_synapses / max(Nn * (Nn - 1), 1).
Na_eff = args.Na in Full mode, otherwise 0.
```

- Mirrors: STA-PEFF, STA-LINKS

### STA-TRACE-01

population rate in time bins (doubtful)

```text
bins = np.arange(0, simtime_s + bin_s, bin_s); rate = counts / (bin_s *
max(n_units, 1)) in Hz, at the bin centres t_c (s).
```

### SWP-ARGAST-01

Mapping parameter vector to astrocyte, release and SIC variables

```text
If cli['mode'] == 'Full': on Astrocyte: O_beta = params[20] * umole / second;
O_3K = params[21] * umole / second; Omega_5P = params[22] / second; F =
params[24] * umole / second; I_Theta = params[25] * umole; omega_I = params[26]
* umole; O_N = params[36] / umole / second. On Gliot_release: C_Theta =
params[27] * umole; U_A = params[28]; G_T = params[29] * mmole. On Neuron:
g_sic = params[37] * nS.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2; specs/SPEC.md Block 12
- Mirrors: REG-MAST, REG-MSIC

### SWP-ARGEXO-01

Set-point of the exogenous IP3 flux

```text
Full mode only. If astro_kw['exo_flux'] (--astro_exo_flux on): Astrocyte.I_bias
= params[23] * umole.
```

- Stated in: specs/SPEC.md Block 29
- Mirrors: REG-MIB

### SWP-ARGNEU-01

Mapping parameter vector to neuron and synapse variables

```text
params (natural units) and theta as float64. On group Synapse: U_0_ar =
params[5]; Umax = params[6] / ms; U_0_sr = params[7]; Omega_f_sr = params[8] /
second; Omega_f_ar = params[9] / second; Omega_d = params[10] / second;
alpha_syn = params[11]; EC50_ampa = params[2] * mmole; EC50_nmda = params[3] *
mmole; x0 = params[17]; O_G = params[18] / umole / second; Omega_G = params[19]
/ second. On group Neuron: sigma = params[0] * mV; gbarA = params[1] * nS; tauA
= params[4] * ms; DeltaT = params[12] * mV; VT = params[13] * mV; delta_gA =
params[16] * nS; gl = params[30] * nS; VA = params[31] * mV; DeltaA =
params[32] * mV; VR = params[33] * mV; g_ampa = params[14] * nS; g_nmda =
params[15] * nS; I_inj = params[34] * pA; Cm = params[35] * pF.
```

- Stated in: docs/project/ANN_model_dossier/05_parameters_and_campaign_settings.md section 2
- Mirrors: REG-MSYN, REG-MNEU

### SWP-ASTIC-01

Initial state of the astrocytes per run

```text
_a_par = {n: params[index of n]} for n in ASTRO_IC_PARAMS; (Gamma_A, I, C,
h)(0) = astro_driven_ics(_a_par, astro_linked, astro_phases, **astro_kw), I and
C times umole, set through run_args on Astrocyte, for each run.
```

- Stated in: specs/SPEC.md Block 13
- Label: ASTRO_IC_SCHEME
- Mirrors: RUN-ASTIC

### SWP-ASTMOD-01

Choice of the astrocyte model and build of the astrocytes

```text
astro_kw = astro_model_kwargs(astro_set, astro_exo_flux), the two read from cli
with defaults ASTRO_SET_DEFAULT, ASTRO_EXO_FLUX_DEFAULT. (Astro, GJ) =
Astrocyte_Group(cli['Na'], 'Full', seed_astro=net_seeds['seed_ic_astro'],
ics='steady', connections=[GJ_i, GJ_j], **astro_kw).
```

- Stated in: specs/SPEC.md Block 29
- Mirrors: REG-ASTRO, RUN-ASTRO, RNG-ICS

### SWP-ATOS-01

Coupling astrocyte to synapse: link table

```text
AtoS = Astro_to_Syn(GT, S, connections=Connections_list): the links of
Synapse_to_astro in the other direction.
```

- Stated in: specs/SPEC.md Block 8
- Mirrors: RUN-ATOS

### SWP-BIAS-01

Per-neuron bias pattern

```text
bias_unit = rand() - 0.5 for each neuron, rand() ~ Uniform[0,1): one draw per
neuron, dimensionless, made in the binary before the run and constant during
it.
```

- Stated in: specs/SPEC.md Block 11; docs/project/ANN_model_dossier/02_neuron_model.md section 2
- Mirrors: RNG-BIAS, NEU-BIAS

### SWP-BINOM-01

Binomial sampler of the asynchronous release (three implementations)

```text
k ~ Binomial(n, p) by inversion of the CDF with one uniform. n <= 0 or p <= 0:
0, no draw; p >= 1: n, no draw. Otherwise q = 1 - p, r = p/q, pmf = q^n, cdf =
pmf, U ~ Uniform[0,1); while U > cdf and k < n: k = k + 1, pmf = pmf * ((n - k
+ 1)/k) * r, cdf = cdf + pmf; result k. Three implementations: Python
(_binom_py, q ** n, np.random.rand), Cython and C++ (n a C int, q^n by a loop
of n products, Brian2's rand, result as double); the cpp_standalone device runs
the C++ one.
```

- Stated in: specs/SPEC.md Blocks 8, 27 and section 8; docs/project/ANN_model_dossier/03_synapse_model.md section 1
- Mirrors: RNG-BINOM

### SWP-CHUNK-01

Assignment of runs to workers

```text
Worker w gets the rows chunk_idxs = {w, w + n_workers, w + 2 * n_workers, ...}
< sims_per_topo of param_matrix, theta_matrix and seed_runs; iter_indices =
chunk_idxs; a worker without rows gets no task.
```

### SWP-DEVICE-01

Brian2 standalone device, one build per worker and topology

```text
Brian2 device cpp_standalone, build_on_run=False, directory=worker_scratch,
reinit(), activate(build_on_run=False); start_scope(). After all objects are
added: net.run(simtime), device.build(run=False), once per worker and topology.
```

- Stated in: docs/project/ANN_model_dossier/00_README_index.md section 5
- Mirrors: RUN-DEV, RUN-TIME

### SWP-DT-01

Time step

```text
defaultclock.dt = 0.05 ms.
```

- Stated in: docs/project/ANN_model_dossier/00_README_index.md section 5
- Mirrors: RUN-DT

### SWP-GLIO-01

Build of the gliotransmitter release units

```text
GT = Gliotransmission(cli['Na'], Astro, ics='jitter',
seed_astro=net_seeds['seed_ic_astro']).
```

- Stated in: specs/SPEC.md Block 11
- Mirrors: RUN-GLIO, RNG-ICS

### SWP-LINKED-01

Linked astrocytes and their phases

```text
astro_linked[a] = True iff a is in StoA_j (after the gate); astro_phases =
astro_ic_phases(cli['Na'], net_seeds['seed_ic_astro']).
```

- Stated in: specs/SPEC.md Block 13
- Label: ASTRO_IC_SCHEME
- Mirrors: RUN-ASTIC, RNG-ICS

### SWP-NET-01

Objects of the network

```text
Full: the network holds N, S, Astro, GJ, GT, StoA, AtoS, SIC, and the spike
monitors SpikesN of N and SpikesA of Astro. Neuronal: N, S, SpikesN; SpikesA =
None, n_sic_pairs = 0. No schedule is set here.
```

- Mirrors: RUN-NET, REC-SPK

### SWP-NEUR-01

Call that builds neurons and synapses

```text
(N, S) = Neuronal_Network(cli['Nn'], Syn_pdist=None, ics=False,
Simulated_network=cli['mode'], Decay_type='Double_exp',
synapse_type='facilitating', conn_prob_=conn_prob,
seed_neu=net_seeds['seed_ic_neuron'], seed_syn=net_seeds['seed_ic_synapse'],
connections=[S_i, S_j], Binomial_fun, syn_positions).
```

- Stated in: specs/SPEC.md Blocks 8, 11, 26
- Label: ASYNC_RECEPTOR_SCHEME
- Mirrors: RUN-NEUNT, RNG-ICS

### SWP-NWORK-01

Number of workers and simulations per topology

```text
n_workers = args.n_workers if > 0; otherwise the first positive integer among
PBS_NCPUS, PBS_NP, OMP_NUM_THREADS; otherwise os.cpu_count() or 1.
sims_per_topo = n_workers * args.n_params_per_worker.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 9 (runs per topology)

### SWP-POP-01

Population sizes from the density

```text
(args.Nn, args.Na) = resolve_population_from_density(args.Nn, args.Na,
args.c_max, density=args.density, density_astro=args.density_astro), c_max in
um, densities in 1/mm^2.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 2
- Mirrors: TOP-CALL

### SWP-POS-01

Positions taken from the topology

```text
syn_positions = columns (S_x_syn, S_y_syn), in um; N.x, N.y = N_pos * um; in
Full mode Astro.x_astro, Astro.y_astro = A_pos * um.
```

- Stated in: specs/SPEC.md Block 11
- Mirrors: RUN-POS

### SWP-RUN-01

Simulated duration and execution of a run

```text
simtime = cli['simtime'] * second; device.run(run_args=run_args) runs the
binary once per parameter vector.
```

- Stated in: docs/project/ANN_model_dossier/00_README_index.md section 5
- Mirrors: RUN-TIME

### SWP-SIC-01

Coupling astrocyte to neuron: slow-inward-current pairs

```text
SIC = Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j]); n_sic_pairs =
len(SIC_i).
```

- Stated in: specs/SPEC.md Block 12
- Label: SIC_SCHEME
- Mirrors: RUN-SIC

### SWP-STOA-01

Coupling synapse to astrocyte: link table

```text
(StoA, Connections_list) = Synapse_to_astro(S, Astro, connections=[StoA_i,
StoA_j]), the links after the contact gate.
```

- Stated in: specs/SPEC.md Blocks 8, 10
- Mirrors: RUN-STOA

### SWP-TOPO-01

Build of one topology

```text
syn_prob_csv = _resolve_syn_pdist_csv(args). topo = build_topology with Na =
args.Na if args.mode == 'Full' else 0, this topology's conn_prob, p0_k, d0_k,
beta_k, stoa_gate_p_k and seeds seed_neuron_k, seed_synapse_k, seed_astro_k,
seed_gate_k; the other arguments are the options of the same name.
```

- Stated in: specs/SPEC.md Block 8; docs/project/ANN_model_dossier/01_network_architecture.md
- Mirrors: TOP-CALL

### SYN-AHILL-01

gated Hill function of rule A

```text
async_hill(nq, yr, n) = 0 if not (nq > 0.5); yr^n / (1 + yr^n) otherwise. nq,
yr, n [1].
```

- Stated in: specs/SPEC.md Block 26
- Label: ASYNC_RECEPTOR_SCHEME
- Mirrors: SYN-KAMPA, SYN-KNMDA

### SYN-AMPA-01

AMPA open fraction decay

```text
dr_ampa/dt = -r_ampa / tau_decay_ampa; tau_decay_ampa = 5 ms (namespace)
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S7)

### SYN-BPOS-01

bouton positions copied onto the synapses (doubtful)

```text
in the list branch, when there is at least one link and syn_positions is not
None: x_syn of synapse k = syn_positions[k,0] um, y_syn of synapse k =
syn_positions[k,1] um
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 4

### SYN-DEPL-01

depletion by synchronous release

```text
x_S <- x_S - r_Sr
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S2)

### SYN-EDGE-01

link table neuron -> neuron

```text
connections a list: Source = connections[0], Target = connections[1]; for each
k a synapse from neuron Source[k] to neuron Target[k]; none when Source is
empty.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md section 3

### SYN-FACIL-01

facilitation at a presynaptic spike

```text
usr <- usr + U_0 (1 - usr)
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S2)

### SYN-GAMMA-01

activated fraction of presynaptic receptors

```text
dGamma_S/dt = O_G G_A_syn (1 - Gamma_S) - Omega_G Gamma_S. Gamma_S [1]; O_G
[1/(mole s)]; G_A_syn [mole, read as a concentration]; Omega_G [1/s].
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 4 (S12)

### SYN-GSICD-01

library value of the SIC conductance (doubtful)

```text
g_sic = get_SICparam()['g_sic'] = 40.6 nS for every neuron, when sic is true
```

- Stated in: specs/SPEC.md Block 12
- Label: SIC_SCHEME

### SYN-IAMPA-01

AMPA current

```text
I_ampa = g_ampa (V - E_ampa) r_ampa_tot [A]; g_ampa [S]; E_ampa = 0 mV
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S10)

### SYN-INMDA-01

NMDA current with magnesium block

```text
I_nmda = g_nmda (V - E_nmda) r_nmda_tot / (1 + exp(-0.062 V/mV)/3.57) [A];
g_nmda [S]; E_nmda = 0 mV
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S11)
- Mirrors: SYN-ISIC

### SYN-INT-01

numerical scheme of the synapse group

```text
method exponential_euler, all differential equations clock-driven, state in
float32. y(t+dt) = -B/A + (y + B/A) exp(A dt), A and B frozen at t.
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 8

### SYN-ISIC-01

slow inward current on the neuron

```text
I_sic = g_sic (V - E_nmda) r_sic_tot / (1 + exp(-0.062 V/mV)/3.57) [A]; g_sic
[S] per pair; r_sic_tot [1]
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4 (A12)
- Label: SIC_SCHEME
- Mirrors: SYN-INMDA

### SYN-ISYN-01

total synaptic current without the SIC

```text
I_syn = I_ampa + I_nmda [A], inward negative
```

- Stated in: specs/SPEC.md section 2; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N6)

### SYN-ISYNF-01

total synaptic current with the SIC

```text
I_syn = I_ampa + I_nmda + I_sic [A], inward negative
```

- Stated in: specs/SPEC.md section 2 and Block 12; docs/project/ANN_model_dossier/02_neuron_model.md section 1 (N6)
- Label: SIC_SCHEME

### SYN-KAMPA-01

AMPA increment at a presynaptic spike

```text
r_ampa <- r_ampa + H (1 - r_ampa), H = (Y_S/EC50_ampa)^n_ampa / (1 +
(Y_S/EC50_ampa)^n_ampa), Y_S after SYN-YSK
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S8)
- Mirrors: SYN-AHILL, SYN-KNMDA

### SYN-KNMDA-01

NMDA reservoir increment at a presynaptic spike

```text
x_r_nmda <- x_r_nmda + H (1 - x_r_nmda), H = (Y_S/EC50_nmda)^n_nmda / (1 +
(Y_S/EC50_nmda)^n_nmda), Y_S after SYN-YSK
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S8)
- Mirrors: SYN-AHILL, SYN-KAMPA

### SYN-NAR-01

asynchronous quanta draw

```text
nar = k/dt [1/s], k ~ Binomial( floor(x_S/x0), uar dt ), one draw per synapse
per step, held over the step.
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S3); specs/SPEC.md Blocks 26, 27

### SYN-NMDAR-01

NMDA open fraction

```text
dr_nmda/dt = (x_r_nmda - r_nmda) / tau_rise_nmda; tau_rise_nmda = 2 ms
(namespace)
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S7)

### SYN-NMDAX-01

NMDA reservoir decay

```text
dx_r_nmda/dt = -x_r_nmda / tau_decay_nmda; tau_decay_nmda = 100 ms (namespace)
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S7)

### SYN-PDEF-01

library values written to the per-synapse parameters (doubtful)

```text
p = params_Syn[p] for every synapse, p in {EC50_ampa, EC50_nmda, n_ampa,
n_nmda, x0, Y_T, O_G, Omega_G}, when len(S) > 0.
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 5

### SYN-PREORD-01

order and timing of the presynaptic-spike code

```text
on_pre = [U_0; usr; r_Sr; x_S; uar] then [Y_S; Y_A] then [r_ampa; x_r_nmda], in
this order, at each spike of the presynaptic neuron, in the step of the spike
(no delay argument); on_post = None.
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S2) and section 8; specs/SPEC.md Block 26

### SYN-RAA-01

rule A on AMPA

```text
every step: r_ampa <- r_ampa + async_hill(nar dt, Y_S/EC50_ampa, n_ampa) (1 -
r_ampa)
```

- Stated in: specs/SPEC.md Block 26 (H2)
- Label: ASYNC_RECEPTOR_SCHEME

### SYN-RAN-01

rule A on the NMDA reservoir

```text
every step: x_r_nmda <- x_r_nmda + async_hill(nar dt, Y_S/EC50_nmda, n_nmda) (1
- x_r_nmda)
```

- Stated in: specs/SPEC.md Block 26 (H3)
- Label: ASYNC_RECEPTOR_SCHEME

### SYN-RAR-01

asynchronous release rate of resource

```text
r_Ar = x0 nar [1/s]
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S3)

### SYN-RASLOT-01

place of rule A within the step

```text
slot after_groups, default clock (every step): after the state update of the
synapses, before the threshold test and the presynaptic-spike code.
```

- Stated in: specs/SPEC.md Block 26
- Label: ASYNC_RECEPTOR_SCHEME

### SYN-REL-01

synchronous release

```text
r_Sr = usr x_S [1], with usr after SYN-FACIL and x_S before SYN-DEPL
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S2)

### SYN-SICON-01

rule that turns the SIC on

```text
sic = None -> (Simulated_network == "Full"); sic must be None, True or False;
sic = True with any other network raises ValueError. The result selects
SYN-ISYNF + SYN-ISIC or SYN-ISYN.
```

- Stated in: specs/SPEC.md Block 12
- Label: SIC_SCHEME

### SYN-SUMA-01

sum of AMPA open fractions on the neuron

```text
r_ampa_tot of neuron i = sum of r_ampa over the synapses whose postsynaptic
neuron is i [1]
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S9)

### SYN-SUMN-01

sum of NMDA open fractions on the neuron

```text
r_nmda_tot of neuron i = sum of r_nmda over the synapses whose postsynaptic
neuron is i [1]
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 3 (S9)

### SYN-U0A-01

release increment modulated by the astrocyte

```text
U_0 = (1 - Gamma_S) U_0_sr + alpha_syn Gamma_S [1]
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S2) and section 4

### SYN-U0N-01

release increment without astrocytes

```text
U_0 = U_0_sr (local to the spike code) [1]
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S2)

### SYN-UAR-01

decay of the asynchronous release rate

```text
duar/dt = -uar Omega_f_ar. uar, Omega_f_ar [1/s].
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S1)

### SYN-UARK-01

increment of the asynchronous rate at a spike

```text
uar <- uar + U_0_ar (Umax - uar). U_0_ar [1]; Umax [1/s].
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S2)

### SYN-USR-01

decay of the synchronous release probability

```text
dusr/dt = -Omega_f_sr usr. usr [1]; Omega_f_sr [1/s].
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S1)

### SYN-XINI-01

initial resource

```text
x_S(0) = 1 for every synapse, when len(S) > 0
```

### SYN-XS-01

available glutamate resource

```text
dx_S/dt = Omega_d (1 - x_S) - r_Ar. x_S [1]; Omega_d, r_Ar [1/s].
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 1 (S1)

### SYN-YA-01

slow spillover glutamate: clearance and asynchronous source

```text
dY_A/dt = -Omega_Aclear Y_A + rho Y_T r_Ar. Omega_Aclear [1/s] = 33.3 /s.
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 2 (S5)

### SYN-YAK-01

synchronous release into the spillover pool

```text
Y_A <- Y_A + rho Y_T r_Sr
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 2 (S5)

### SYN-YS-01

fast cleft glutamate: clearance and asynchronous source

```text
dY_S/dt = -Omega_c Y_S + rho Y_T r_Ar. Y_S, Y_T [mole in the code, read as
concentration]; Omega_c [1/s] = 500 /s; rho [1].
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 2 (S4); specs/SPEC.md Block 26 (H1)

### SYN-YSK-01

synchronous release into the fast cleft pool

```text
Y_S <- Y_S + rho Y_T r_Sr
```

- Stated in: docs/project/ANN_model_dossier/03_synapse_model.md section 2 (S4)

### TOP-APOS-01

astrocyte positions

```text
A_pos[a] = (x, y), each ~ Uniform[0, c_max) um, independent; one (Na, 2) array
drawn from rng_a.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 2
- Mirrors: NET-XYLIB

### TOP-BMID-01

bouton position for somata closer than the bias

```text
If vec_length <= displ_bias (um): bouton = 0.5 * (pre_pos + post_pos), with no
random draw. n_fallback counts these cases (and the fallbacks of TOP-BREJ) for
a message.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 4

### TOP-BPOS-01

bouton position on the line between the somata

```text
For each synapse k: vec = post_pos - pre_pos, unit_vec = vec / vec_length;
bouton (S_x_syn[k], S_y_syn[k]) = post_pos - unit_vec * distance, in um: at
`distance` from the postsynaptic soma towards the presynaptic one.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 4

### TOP-BREJ-01

bouton distance: rejection within the pre-post segment

```text
distance = _sample_distance() + displ_bias (um); drawn again while distance >
vec_length, at most MAX_TRIES = 50 draws in all; if still distance >
vec_length: distance = 0.5 * vec_length. vec_length is the distance between the
two somata.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 4

### TOP-CALL-01

mode rule on the astrocyte number and arguments of the topology (doubtful)

```text
(args.Nn, args.Na) = resolve_population_from_density(args.Nn, args.Na,
args.c_max, density, density_astro); then build_topology with Na = args.Na if
args.mode == 'Full' else 0 and every other argument the option of the same
name.
```

- Mirrors: SWP-POP, SWP-TOPO

### TOP-FLAT-01

distance-independent neuron-to-neuron wiring

```text
conn_rule 'flat': draw[i, j] ~ Uniform[0,1), one Nn x Nn matrix from rng_s;
draw[i, i] = 1; a synapse from i (pre) to j (post) exists iff draw[i, j] <
conn_prob; pairs listed row by row.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 3

### TOP-GATE-01

astrocyte contact gate

```text
stoa_gate_p outside [0, 1] raises ValueError (in both modes). StoA_viable_i,
StoA_viable_j = the links before the gate. If stoa_gate_p < 1 and there is a
link: each link is kept iff U < stoa_gate_p, U ~ Uniform[0,1) from rng_g,
independently; stoa_gate_p = 1: no draw, all kept.
```

- Stated in: specs/SPEC.md Block 8; docs/project/ANN_model_dossier/01_network_architecture.md, section 5

### TOP-GJDST-01

gap-junction pairs, distance rule

```text
Full mode, topology_mode 'distance': astrocytes a < b are coupled, in both
directions, iff their distance is <= gj_dist (um), by KDTree.query_pairs.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 6 (named as the replaced rule)

### TOP-GJVOR-01

gap-junction pairs, joint Voronoi rule: call

```text
topology_mode 'wallach': (GJ_i, GJ_j) = voronoi_astro_gj_pairs(N_pos, A_pos,
gj_max_dist=gj_max_dist), gj_max_dist in um; the rule is in
ASD_fun_BD_cpp.voronoi_astro_gj_pairs.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 6

### TOP-NEUR-01

Neuronal mode: no astrocyte object in the topology

```text
If mode == 'Neuronal': A_pos, GJ_i, GJ_j, StoA_i, StoA_j, StoA_viable_i,
StoA_viable_j, SIC_i, SIC_j are empty and the function returns before any
astrocyte draw.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 1

### TOP-NPOS-01

neuron positions

```text
N_pos[i] = (x, y), each ~ Uniform[0, c_max) um, independent; one (Nn, 2) array
drawn from rng_n.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 2
- Mirrors: NET-XYLIB

### TOP-PDIST-01

normalised distribution of bouton distances

```text
normalised = Syn_prob / sum(Syn_prob) over the rows of the table; a sum <= 0
raises ValueError. A distance (um) is drawn from the Radius_val of the rows
with normalised > 0, with these probabilities, by rng_s.choice.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 4

### TOP-PSRC-01

which bouton-distance table is used (doubtful)

```text
The table of bouton distances is the first existing file among --syn_pdist_csv,
<lib_dir>/synapse_pdist.csv (lib_dir: --lib_dir, or the folder of the script)
and <folder of the script>/synapse_pdist.csv; none: FileNotFoundError. It is
read with pandas.read_csv.
```

### TOP-SAGAU-01

synapse-to-astrocyte link, Gaussian acceptance

```text
Full mode, topology_mode 'distance': for each astrocyte aj and each bouton at
distance d <= stoa_cutoff (um), the link is accepted iff U < exp(-d^2 / (2 *
stoa_sigma^2)), U ~ Uniform[0,1) from rng_s. A synapse may have several
astrocytes.
```

### TOP-SANEA-01

synapse-to-astrocyte link, nearest astrocyte: call

```text
bouton_pos = (S_x_syn, S_y_syn). topology_mode 'wallach': (StoA_i, StoA_j) =
nearest_astro_for_synapse(bouton_pos, A_pos, stoa_cutoff=stoa_cutoff),
stoa_cutoff in um; the rule is in ASD_fun_BD_cpp.nearest_astro_for_synapse.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 5

### TOP-SIC-01

astrocyte-neuron pairs of the slow inward current: call

```text
(SIC_i, SIC_j) = sic_pairs(N_pos, A_pos, max_dist=np.inf): SIC_i astrocyte,
SIC_j neuron; no cap on the distance, no draw, not thinned by the contact gate,
in both topology modes; the rule is in ASD_fun_BD_cpp.sic_pairs.
```

- Stated in: specs/SPEC.md Block 12; docs/project/ANN_model_dossier/01_network_architecture.md, section 7
- Label: SIC_SCHEME

### TOP-SIZEA-01

number of astrocytes from the areal density or the ratio

```text
If density > 0: Na_out = max(0, round(density_astro * area_mm2)) when
density_astro is given and > 0 (astrocytes/mm^2); otherwise Na_out = max(0,
round(Nn_out * (Na / Nn))) when Nn > 0; otherwise unchanged.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 2

### TOP-SIZEN-01

number of neurons from the areal density

```text
area_mm2 = (c_max / 1000)^2, c_max in um. If density is given and > 0
(neurons/mm^2): Nn_out = max(1, round(density * area_mm2)); otherwise Nn_out =
Nn. Na_out starts as Na.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 2

### TOP-VPOLY-01

finite Voronoi polygons clipped to the arena (doubtful)

```text
Infinite Voronoi regions are closed: each open ridge is extended along its
bisector, away from the mean of the points (center), by radius (both callers
pass 4 * c_max, um); the vertices of such a region are ordered by angle about
their mean. The polygon is clipped to the rectangle [xmin, xmax] x [ymin, ymax]
(Sutherland-Hodgman, edges left, right, bottom, top); None when nothing is
left.
```

### TOP-WEIB-01

distance-dependent wiring: call of the library kernel

```text
conn_rule 'weibull': (S_i, S_j) = weibull_connections(N_pos, p0=p0_conn,
d0=d0_conn, beta=beta_conn, c_max=c_max, seed=seed_synapse,
periodic=conn_periodic), d0 in um; the kernel is in
ASD_fun_BD_cpp.weibull_connections.
```

- Stated in: docs/project/ANN_model_dossier/01_network_architecture.md, section 3

## 3. History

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
| PRI-KERBOX-02 | 2026-12-24 | be1c76e | D-060 | 33 | refuses an edge that is not finite and an edge of p0_conn outside [0, 1]; the box is built in main before anything is written into the output folder | SPEC Block 33; smoke_test_kernel_box.py |  |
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

## 4. Retired codes

| Code (last revision) | Name | Retired on | Commit | Decision | What replaced it, or why it went |
|---|---|---|---|---|---|

## 5. Residues

As frozen in `specs/register/residues.yaml`.

| File | Symbol | Residue |
|---|---|---|
| `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py` | whole file | `85f249fba5ab672c` |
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
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | whole file | `c950ce7eb5b68848` |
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
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `main` | `7de139ff13bf287f` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `natural_to_theta` | `832f81ff6d361ae4` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `rebuild_manifest` | `ab7ee1fd60253c8f` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `refuse_mixed_astro_models` | `8f41fb743d9c0298` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `resolve_sweep_group` | `6a68710c5f289db0` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `sample_kernel_vector` | `6c8358df412bc233` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `sample_theta` | `ef083b7399ffe63d` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `stoa_gate_record_keys` | `3ab7ee832c5b0986` |
| `hpc/Phenomenological_finalv1/HPC_main_sweep.py` | `theta_to_natural` | `88022ec5f8a65091` |
| `hpc/Phenomenological_finalv1/HPC_single_run.py` | whole file | `4c11a4a9be799817` |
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
