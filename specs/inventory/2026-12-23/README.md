# Inventory of equations and algorithms, 2026-12-23 (drafts)

First step of the adoption of identification codes (decision D-052). Five
independent agents (Opus) each read one part of the current pipeline at commit
88de37e and listed every equation and every implementation of an algorithm as
a unit, following `BRIEF.md`. They changed nothing in the repository.

| File | Scope | Units |
|---|---|---|
| `A_neuron_synapse.md` | `ASD_fun_BD_cpp.py` 676-1527: neuron and synapse model | 60 |
| `B_astrocyte_couplings.md` | `ASD_fun_BD_cpp.py` 560-675, 888-925, 1528-2514: astrocyte, gliotransmission, couplings, initial conditions | 89 |
| `C_network_geometry.md` | `ASD_fun_BD_cpp.py` 1-559, 2515-4396: network construction, geometry, electrode model, analysis functions | 68 |
| `D1_single_run.md` | `HPC_single_run.py`, whole file | 67 |
| `D2_main_sweep.md` | `HPC_main_sweep.py`, whole file | 64 |

348 units in all (344 distinct stems; four stems are used by both driver
files). By reach from the main path: 147 in both modes, 124 in Full mode only,
3 in Neuronal mode only, 74 not reached.

Checked by the orchestrator (`merge_and_gate.py`): each of the 1,174 code lines
quoted in the five files is found verbatim in the checkout. Not checked by the
orchestrator: that every line of each scope belongs to a unit or to a plumbing
range (each agent reports having checked it with a script of its own), and the
mathematical reading of each unit.

These files are drafts: the stems are proposals, units are not yet merged
across files, and nothing here is a register. Not yet inventoried: the
analysis tools, the launch packages, the range check, the replay tools and the
patch scripts.
