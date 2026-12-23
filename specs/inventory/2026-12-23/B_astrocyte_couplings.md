# Inventory: astrocytes, gliotransmitter release and their couplings (`hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`)

Commit: 88de37e94536937e21a0a177d99029ddd454338b. Lines read: 560-675, 888-925, 1528-2514. Lines not read: none. Outside the scope, only the call sites and the lines quoted below were read.

File of every unit: `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`. Line numbers are those of this commit. In the code `mole` stands for a concentration (mole per litre): this is the convention of the model, kept here as written.

Main path: `HPC_single_run.py` and `HPC_main_sweep.py` build these objects only inside `mode == 'Full'`; in mode Neuronal nothing of this scope runs (`Neuronal_Network` calls `get_SICparam()` at line 1423 only `if sic`, and lines 1037-1042 make `sic` true only for `Full`).

"Existing label" is the constant recorded with a run that names the construction; it is not attached to single lines in the code.

## Summary table

| Stem | Name | File:lines | Symbol | Form | Reached | Existing label |
|---|---|---|---|---|---|---|
| AST-GAMMA | Activated fraction of the astrocyte receptors | ASD_fun_BD_cpp.py:1957-1958 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string (one equation, two lines) | Full only | none |
| AST-IP3 | IP3 balance | ASD_fun_BD_cpp.py:1961-1963 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string (one equation, three lines; line 1963 also splices in `exo_term`) | Full only | none |
| AST-EXO | Exogenous IP3 flux toward a set-point | ASD_fun_BD_cpp.py:1944-1953, 1964 | `Astrocyte_Group`, `exo_term`, `exo_eqs`, `exo_par` | two lines of a Brian2 equations string, assembled by Python statements | Full only (option, default off) | none |
| AST-CA | Calcium balance | ASD_fun_BD_cpp.py:1970-1971 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string (one equation, two lines) | Full only | none |
| AST-HGATE | Inactivation gate of the IP3 receptor | ASD_fun_BD_cpp.py:1972 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string | Full only | none |
| AST-MINF | Steady activation of the IP3 receptor | ASD_fun_BD_cpp.py:1973 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string | Full only | none |
| AST-HINF | Steady value of the inactivation gate | ASD_fun_BD_cpp.py:1974 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string | Full only | none |
| AST-TAUH | Time constant of the inactivation gate | ASD_fun_BD_cpp.py:1975 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string | Full only | none |
| AST-Q2 | Effective calcium affinity of inactivation | ASD_fun_BD_cpp.py:1976 | `Astrocyte_Group`, `eqs_A` | a line of a Brian2 equations string | Full only | none |
| AST-NUM | Numerical scheme of the astrocyte group | ASD_fun_BD_cpp.py:2007, 2011, 2014-2016 | `Astrocyte_Group`, `Astro = NeuronGroup(...)` | Python statements | Full only | none |
| AST-EVTH | Astrocyte calcium event: threshold | ASD_fun_BD_cpp.py:2012 | `Astrocyte_Group`, `threshold` | a statement of a Brian2 code string (threshold) | Full only | none |
| AST-EVRF | Astrocyte calcium event: refractory rule | ASD_fun_BD_cpp.py:2013 | `Astrocyte_Group`, `refractory` | a statement of a Brian2 code string (refractory condition) | Full only | none |
| AST-GJFLX | IP3 flux through one gap junction | ASD_fun_BD_cpp.py:2075-2076 | `Astrocyte_Group`, `Gap_Eq` | a line of a Brian2 equations string (two lines) | Full only | none |
| AST-GJSUM | Sum of the gap-junction fluxes onto an astrocyte | ASD_fun_BD_cpp.py:1966, 2077 | `Astrocyte_Group`, `Gap_Eq` and `eqs_A` | a line of a Brian2 equations string (summed variable) and the declaration it writes | Full only | none |
| AST-GJNUM | Numerical setting of the gap-junction group | ASD_fun_BD_cpp.py:2080-2085 | `Astrocyte_Group`, `GJ = Synapses(...)` | Python statements | Full only | none |
| AST-GJLNK | Gap-junction link table | ASD_fun_BD_cpp.py:2096-2107 | `Astrocyte_Group`, `GJ.connect` | Python statements | Full only | none |
| AST-GJDST | Gap-junction rule by distance | ASD_fun_BD_cpp.py:1837-1839, 1854-1879 | `astrocyte_connections`, branch `distance` | Python statements | not called from the main path | none |
| AST-GJVOR | Gap-junction rule by joint Voronoi adjacency | ASD_fun_BD_cpp.py:1841-1852 | `astrocyte_connections`, branch `wallach` | Python statements | not called from the main path | none |
| AST-POS | Random astrocyte positions | ASD_fun_BD_cpp.py:2067-2069 | `Astrocyte_Group` | Python statements | Full only (then overwritten) | none |
| AST-STPOI | External stimulation: Poisson input | ASD_fun_BD_cpp.py:2121 | `Astrocyte_Group`, `Astrocytic` branch | Python statements | not called from the main path | none |
| AST-STDEC | External stimulation: glutamate decay | ASD_fun_BD_cpp.py:2127 | `Astrocyte_Group`, `Astrocytic` branch, `Glu_stim_Eq` | a line of a Brian2 equations string | not called from the main path | none |
| AST-STSUM | External stimulation: sum onto the astrocyte | ASD_fun_BD_cpp.py:2128 | `Astrocyte_Group`, `Astrocytic` branch, `Glu_stim_Eq` | a line of a Brian2 equations string (summed variable) | not called from the main path | none |
| AST-STINC | External stimulation: increment at an input event | ASD_fun_BD_cpp.py:2131-2138 | `Astrocyte_Group`, `Astrocytic` branch, `pre`, `post` | a statement of a Brian2 code string (on_pre) | not called from the main path | none |
| AST-STNUM | External stimulation: numerical scheme | ASD_fun_BD_cpp.py:2142-2143 | `Astrocyte_Group`, `Astrocytic` branch | Python statements | not called from the main path | none |
| AST-STLNK | External stimulation: choice of the stimulated cells | ASD_fun_BD_cpp.py:2110-2111, 2146-2148 | `Astrocyte_Group`, `Astrocytic` branch | Python statements | not called from the main path | none |
| GLT-XA | Recovery of the releasable gliotransmitter | ASD_fun_BD_cpp.py:2184 | `Gliotransmission`, `eqs_GT` | a line of a Brian2 equations string | Full only | none |
| GLT-GA | Clearance of the released gliotransmitter | ASD_fun_BD_cpp.py:2185 | `Gliotransmission`, `eqs_GT` | a line of a Brian2 equations string | Full only | none |
| GLT-CLINK | Calcium read by the release unit | ASD_fun_BD_cpp.py:2183, 2209 | `Gliotransmission`, `eqs_GT` and `linked_var` | a line of a Brian2 equations string (linked variable) and a Python statement | Full only | none |
| GLT-THR | Release threshold | ASD_fun_BD_cpp.py:2200 | `Gliotransmission`, `threshold` | a statement of a Brian2 code string (threshold) | Full only | none |
| GLT-RFR | Refractory rule of the release | ASD_fun_BD_cpp.py:2201 | `Gliotransmission`, `refractory` | a statement of a Brian2 code string (refractory condition) | Full only | none |
| GLT-REL | Gliotransmitter released at an event | ASD_fun_BD_cpp.py:2194 | `Gliotransmission`, `gliot_release` | a statement of a Brian2 code string (reset) | Full only | none |
| GLT-DEP | Depletion at a release | ASD_fun_BD_cpp.py:2195 | `Gliotransmission`, `gliot_release` | a statement of a Brian2 code string (reset) | Full only | none |
| GLT-NUM | Numerical scheme of the release group | ASD_fun_BD_cpp.py:2198-2199, 2202-2205 | `Gliotransmission`, `Glio_release = NeuronGroup(...)` | Python statements | Full only | none |
| CPL-SPILL | Glutamate concentration that drives the receptors | ASD_fun_BD_cpp.py:1957 | `Astrocyte_Group`, `eqs_A`, sub-expression of line 1957 | a sub-expression of a line of a Brian2 equations string | Full only | none |
| CPL-MEDC | Median of the linked synapses, C++ version | ASD_fun_BD_cpp.py:2365-2400, 2414-2418, 2429-2433 | `_ASTRO_MEDIAN_CPP`; `astro_median_function` (the names filled in and the registration) | a C++ snippet in a string, with the Python statements that bind it to the arrays | Full only | none |
| CPL-MEDN | Median of the linked synapses, NumPy version | ASD_fun_BD_cpp.py:2420-2427 | `astro_median_function`, `_median_numpy` | Python statements | not called from the main path | none |
| CPL-YEXT | Writing the pooled glutamate to the astrocyte | ASD_fun_BD_cpp.py:1981, 2348-2350 | `Synapse_to_astro`, `Astro.run_regularly` | a statement of a Brian2 code string (run_regularly), with the declaration it writes | Full only | none |
| CPL-SALNK | Synapse-to-astrocyte link table given as a list | ASD_fun_BD_cpp.py:2335-2338 | `Synapse_to_astro`, list branch | Python statements | Full only | none |
| CPL-SANEA | Synapse-to-astrocyte rule: nearest astrocyte | ASD_fun_BD_cpp.py:2301-2316 | `Synapse_to_astro`, branch `wallach` | Python statements | not called from the main path | none |
| CPL-SADST | Synapse-to-astrocyte rule: Gaussian probability of distance | ASD_fun_BD_cpp.py:2318-2327 | `Synapse_to_astro`, branch `distance` | a Brian2 connection condition and probability string | not called from the main path | none |
| CPL-GASYN | Gliotransmitter seen by a synapse | ASD_fun_BD_cpp.py:2447 | `Astro_to_Syn` | a line of a Brian2 equations string (summed variable) | Full only | none |
| CPL-ASLNK | Astrocyte-to-synapse link table | ASD_fun_BD_cpp.py:2453-2454 | `Astro_to_Syn` | Python statements | Full only | none |
| CPL-ASNUM | Numerical setting of the astrocyte-to-synapse group | ASD_fun_BD_cpp.py:2444, 2449-2451 | `Astro_to_Syn` | Python statements | Full only | none |
| CPL-SICX | SIC: receptors with gliotransmitter bound | ASD_fun_BD_cpp.py:2496 | `Astro_to_Neuron_SIC` | a line of a Brian2 equations string | Full only | `SIC_SCHEME` |
| CPL-SICR | SIC: open receptors | ASD_fun_BD_cpp.py:2497 | `Astro_to_Neuron_SIC` | a line of a Brian2 equations string | Full only | `SIC_SCHEME` |
| CPL-SICSM | SIC: sum over the partner astrocytes | ASD_fun_BD_cpp.py:2498 | `Astro_to_Neuron_SIC` | a line of a Brian2 equations string (summed variable) | Full only | `SIC_SCHEME` |
| CPL-SICLK | SIC: link table | ASD_fun_BD_cpp.py:2484-2485, 2503-2504 | `Astro_to_Neuron_SIC` | Python statements | Full only | `SIC_SCHEME` |
| CPL-SICI0 | SIC: initial state | ASD_fun_BD_cpp.py:2505-2506 | `Astro_to_Neuron_SIC` | Python statements | Full only | `SIC_SCHEME` |
| CPL-SICNM | SIC: numerical scheme | ASD_fun_BD_cpp.py:2493-2495, 2500-2502 | `Astro_to_Neuron_SIC` | Python statements | Full only | `SIC_SCHEME` |
| AIC-QUNIT | Quiescent state: constants without units | ASD_fun_BD_cpp.py:1556-1575 | `_astrocyte_steady_state`, `p_num` | Python statements | Full only (then overwritten) | none |
| AIC-QMINF | Quiescent state: m_inf | ASD_fun_BD_cpp.py:1581 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QQ2 | Quiescent state: Q_2 | ASD_fun_BD_cpp.py:1582 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QHINF | Quiescent state: h_inf | ASD_fun_BD_cpp.py:1583 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QTAUH | Quiescent state: tau_h | ASD_fun_BD_cpp.py:1584 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QGAMA | Quiescent state: receptors | ASD_fun_BD_cpp.py:1586 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QIP3 | Quiescent state: IP3 balance | ASD_fun_BD_cpp.py:1593-1597 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QCA | Quiescent state: calcium balance | ASD_fun_BD_cpp.py:1598-1600 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QHGAT | Quiescent state: inactivation gate | ASD_fun_BD_cpp.py:1601 | `_astrocyte_steady_state`, `rhs` | Python statements | Full only (then overwritten) | none |
| AIC-QINT | Quiescent state: integration and final value | ASD_fun_BD_cpp.py:1602, 1605-1607, 1609-1614 | `_astrocyte_steady_state` | Python statements | Full only (then overwritten) | none |
| AIC-STEAD | Start from the quiescent state with jitter | ASD_fun_BD_cpp.py:2047-2057 | `Astrocyte_Group`, `ics == 'steady'` | Python statements | Full only (then overwritten) | none |
| AIC-JIT | Per-cell jitter factors | ASD_fun_BD_cpp.py:1738-1739 | `astro_ic_jitter` | Python statements | Full only (then overwritten) | none |
| AIC-RAND | Legacy random start of the astrocytes | ASD_fun_BD_cpp.py:2040-2045 | `Astrocyte_Group`, `ics == 'rand'` | a statement of a Brian2 code string (string assignments) | not called from the main path | none |
| AIC-ASREF | Astrocytes start refractory | ASD_fun_BD_cpp.py:2021 | `Astrocyte_Group` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DUNIT | Driven state: constants in uM and s | ASD_fun_BD_cpp.py:1632-1645 | `_astro_constants_um` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DPAR | Driven state: which constants follow the run | ASD_fun_BD_cpp.py:1626-1627, 1677-1682 | `ASTRO_IC_PARAMS`; `astro_driven_state` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DDRV | Driven state: glutamate drive | ASD_fun_BD_cpp.py:1683, 1686 | `astro_driven_state` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DMINF | Driven state: m_inf | ASD_fun_BD_cpp.py:1690 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DQ2 | Driven state: Q_2 | ASD_fun_BD_cpp.py:1691 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DHINF | Driven state: h_inf | ASD_fun_BD_cpp.py:1692 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DTAUH | Driven state: tau_h | ASD_fun_BD_cpp.py:1693 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DEXO | Driven state: exogenous flux | ASD_fun_BD_cpp.py:1694-1698 | `astro_driven_state`, `rhs` | Python statements | Full only (flux off by default) | `ASTRO_IC_SCHEME` |
| AIC-DGAMA | Driven state: receptors | ASD_fun_BD_cpp.py:1699 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DIP3 | Driven state: IP3 balance | ASD_fun_BD_cpp.py:1700-1701 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DCA | Driven state: calcium balance | ASD_fun_BD_cpp.py:1702-1703 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DHGAT | Driven state: inactivation gate | ASD_fun_BD_cpp.py:1704 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DINT | Driven state: integration | ASD_fun_BD_cpp.py:1705, 1707-1708 | `astro_driven_state`, `rhs` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DOSC | Driven state: fixed point or oscillation | ASD_fun_BD_cpp.py:1711-1714 | `astro_driven_state` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DSTAT | Driven state: state returned without a cycle | ASD_fun_BD_cpp.py:1716-1717 | `astro_driven_state` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DTRGH | Driven state: troughs and period | ASD_fun_BD_cpp.py:1718-1723 | `astro_driven_state` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-DCYC | Driven state: sampled cycle | ASD_fun_BD_cpp.py:1724, 1727 | `astro_driven_state` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-PHASE | Phase of each astrocyte on the cycle | ASD_fun_BD_cpp.py:1747-1748 | `astro_ic_phases` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-LINK | Drive of linked and unlinked astrocytes | ASD_fun_BD_cpp.py:1623, 1775-1779 | `ASTRO_IC_Y_REF_UM`; `astro_driven_ics` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-PHIDX | Start on a cycle at the own phase | ASD_fun_BD_cpp.py:1782-1787 | `astro_driven_ics` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-FIXPT | Start at the common state | ASD_fun_BD_cpp.py:1788-1790 | `astro_driven_ics` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-GLREF | Release units start refractory | ASD_fun_BD_cpp.py:2214 | `Gliotransmission` | Python statements | Full only | `ASTRO_IC_SCHEME` |
| AIC-GA0 | Initial gliotransmitter | ASD_fun_BD_cpp.py:2208 | `Gliotransmission` | Python statements | Full only | none |
| AIC-XAJIT | Initial gliotransmitter reserve with jitter | ASD_fun_BD_cpp.py:2223-2228 | `Gliotransmission`, `ics == 'jitter'` | Python statements | Full only | none |
| AIC-XARND | Legacy random start of the release units | ASD_fun_BD_cpp.py:2229-2232 | `Gliotransmission`, `ics == 'rand'` | a statement of a Brian2 code string (string assignments) | not called from the main path | none |
| AIC-XAONE | Full initial reserve | ASD_fun_BD_cpp.py:2233-2234 | `Gliotransmission`, `else` | Python statements | not called from the main path | none |

## Units

### AST-GAMMA -- Activated fraction of the astrocyte receptors

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1957-1958
- **4. Form:** a line of a Brian2 equations string (one equation, two lines)
- **5. Code:**

```
        dGamma_A/dt = O_N * (Y_bias+Y_extra*spill_over)**n * (1 - Gamma_A) -
                      Omega_N*(1 + zeta * C/(C + K_KC)) * Gamma_A : 1 
```

- **6. Rule as implemented:** dGamma_A/dt = O_N * (Y_drive)^n * (1 - Gamma_A) - Omega_N * (1 + zeta * C/(C + K_KC)) * Gamma_A, with Y_drive = Y_bias + Y_extra * spill_over (that sub-expression is unit CPL-SPILL).

  Gamma_A: activated fraction (1); O_N: binding rate (1/mole/second, valid for n = 1); n: cooperativity (1); Omega_N: inactivation rate (1/s); zeta: maximal reduction by PKC (1); C: calcium (mole, used as a concentration); K_KC: calcium affinity of PKC (mole).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A2
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`). `O_N` is a per-astrocyte variable, set per run (registry axis 36). `Y_bias` is 0 unless the Astrocytic mode is used.
- **10. Existing label:** none
- **11. Notes:** The sub-expression `(Y_bias+Y_extra*spill_over)` on line 1957 is given to CPL-SPILL, the one place where a line is split between two units. Second copy: AIC-DGAMA with AIC-DDRV; third, reduced to zero: AIC-QGAMA.

### AST-IP3 -- IP3 balance

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1961-1963
- **4. Form:** a line of a Brian2 equations string (one equation, three lines; line 1963 also splices in `exo_term`)
- **5. Code:**

```
        dI/dt = O_beta * Gamma_A + O_delta/(1 + I/K_delta) * C**2/(C**2 + K_delta**2) -
                O_3K * C**4/(C**4 + K_D**4) * I/(I + K_3K) - Omega_5P*I +
                I_coupling_tot''' + exo_term + ''' : mole 
```

- **6. Rule as implemented:** dI/dt = O_beta * Gamma_A + O_delta/(1 + I/K_delta) * C^2/(C^2 + K_delta^2) - O_3K * C^4/(C^4 + K_D^4) * I/(I + K_3K) - Omega_5P * I + I_coupling_tot [+ I_exogenous]

  I: IP3 (mole, used as a concentration); O_beta: maximal rate of PLC-beta (mole/s); O_delta: maximal rate of PLC-delta (mole/s); K_delta: calcium affinity of PLC-delta (mole); O_3K: maximal rate of the 3-kinase (mole/s); K_D, K_3K (mole): its calcium and IP3 affinities; Omega_5P: 5-phosphatase rate (1/s); I_coupling_tot: gap-junction flux (mole/s, AST-GJSUM); I_exogenous: AST-EXO. The bracketed term is present only with exo_flux=True.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A3; `specs/SPEC.md` Block 29, eq. 29.1
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`). `O_beta`, `O_3K`, `Omega_5P` are per-astrocyte variables set per run (axes 20 to 22). `exo_flux` adds the last term.
- **10. Existing label:** none
- **11. Notes:** The IP3 inhibition of PLC-delta reads `K_delta`; the parameter `kappa_delta` ("Inhibiting IP_3 affinity of PLCdelta", line 613) is read by no equation. The table comment and the equation therefore disagree; the dossier records this. Copies: AIC-DIP3, AIC-QIP3 (both without the gap-junction term).

### AST-EXO -- Exogenous IP3 flux toward a set-point

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `exo_term`, `exo_eqs`, `exo_par`, lines 1944-1953, 1964
- **4. Form:** two lines of a Brian2 equations string, assembled by Python statements
- **5. Code:**

```
    exo_flux = _check_exo_flux(exo_flux)
    exo_term, exo_eqs, exo_par = '', '', ''
[...]
    ''' + exo_eqs + '''
```
(11 lines)

- **6. Rule as implemented:** delta_I_bias = I - I_bias; I_exogenous = -F/2 * (1 + tanh((|delta_I_bias| - I_Theta)/omega_I)) * sign(delta_I_bias), added to dI/dt.

  I_bias: set-point (mole); F: maximal flux (mole/s); I_Theta: threshold (mole); omega_I: width (mole). With exo_flux=False the three strings are empty: no term, no definitions, no variable I_bias.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A4; `specs/SPEC.md` Block 29, eq. 29.2
- **8. Reached:** Full only, and only with `--astro_exo_flux on` (default off). Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** `exo_flux`, default `ASTRO_EXO_FLUX_DEFAULT = False`; drivers: `--astro_exo_flux {off,on}`, default off.
- **10. Existing label:** none
- **11. Notes:** Grouped because the term, its two definitions and its constant exist only together. `F`, `I_Theta`, `omega_I` are the same variables that the gap junctions read. Same sigmoid as AST-GJFLX. Copy: AIC-DEXO. The splice point of `exo_term` is on line 1963 (AST-IP3) and that of `exo_par` on line 1993.

### AST-CA -- Calcium balance

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1970-1971
- **4. Form:** a line of a Brian2 equations string (one equation, two lines)
- **5. Code:**

```
        dC/dt = (Omega_C * m_inf**3 * h**3 + Omega_L) * (C_T - (1 + rho_A)*C) -
                O_P * C**2/(C**2 + K_P**2) : mole 
```

- **6. Rule as implemented:** dC/dt = (Omega_C * m_inf^3 * h^3 + Omega_L) * (C_T - (1 + rho_A) * C) - O_P * C^2/(C^2 + K_P^2)

  Omega_C: maximal release rate through IP3 receptors (1/s); Omega_L: leak rate (1/s); C_T: total calcium (mole); rho_A: ER-to-cytoplasm volume ratio (1); O_P: maximal uptake rate (mole/s); K_P: affinity of the pump (mole).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A6
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`). `K_P` differs between the sets (FM 0.05, AM 0.1 umole).
- **10. Existing label:** none
- **11. Notes:** Copies: AIC-DCA, AIC-QCA.

### AST-HGATE -- Inactivation gate of the IP3 receptor

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1972
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
        dh/dt = (h_inf - h)/tau_h : 1  
```

- **6. Rule as implemented:** dh/dt = (h_inf - h)/tau_h. h: fraction of receptors not inactivated (1); tau_h in seconds.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`).
- **10. Existing label:** none
- **11. Notes:** Copies: AIC-DHGAT, AIC-QHGAT.

### AST-MINF -- Steady activation of the IP3 receptor

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1973
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
        m_inf = I/(I + d_1) * C/(C + d_5) : 1
```

- **6. Rule as implemented:** m_inf = I/(I + d_1) * C/(C + d_5). d_1: IP3 affinity (mole); d_5: activating calcium affinity (mole).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`).
- **10. Existing label:** none
- **11. Notes:** Copies: AIC-DMINF, AIC-QMINF.

### AST-HINF -- Steady value of the inactivation gate

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1974
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
        h_inf = Q_2/(Q_2 + C) : 1
```

- **6. Rule as implemented:** h_inf = Q_2/(Q_2 + C)
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`).
- **10. Existing label:** none
- **11. Notes:** Copies: AIC-DHINF, AIC-QHINF.

### AST-TAUH -- Time constant of the inactivation gate

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1975
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
        tau_h = 1/(O_2 * (Q_2 + C)) : second
```

- **6. Rule as implemented:** tau_h = 1/(O_2 * (Q_2 + C)), in seconds. O_2: inactivating calcium binding rate (1/umole/second in the table).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`).
- **10. Existing label:** none
- **11. Notes:** Copies: AIC-DTAUH, AIC-QTAUH.

### AST-Q2 -- Effective calcium affinity of inactivation

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, lines 1976
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
        Q_2 = d_2 * (I + d_1)/(I + d_3) : mole
```

- **6. Rule as implemented:** Q_2 = d_2 * (I + d_1)/(I + d_3), in mole. d_2: inactivating calcium affinity; d_3: IP3 affinity with calcium inactivation (mole).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A7
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** Constants from `get_Astroparam(oscillations)`; set FM by default (`--astro_set`).
- **10. Existing label:** none
- **11. Notes:** Copies: AIC-DQ2, AIC-QQ2.

### AST-NUM -- Numerical scheme of the astrocyte group

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Astro = NeuronGroup(...)`, lines 2007, 2011, 2014-2016
- **4. Form:** Python statements
- **5. Code:**

```
    Params_astroGT = get_Astroparam(oscillations)
[...]
    Astro = NeuronGroup(N_astro, eqs_A,
[...]
                        method='rk4',
                        namespace=Params_astroGT,
                        name='Astrocyte', dtype=float32)
```

- **6. Rule as implemented:** Classical Runge-Kutta of order 4 (`method='rk4'`) on (Gamma_A, I, C, h), state variables stored as float32, with the constants of `get_Astroparam(oscillations)` as namespace. The step is Brian2's `defaultclock.dt` (0.05 ms, set by the drivers: `HPC_single_run.py:1072`, `HPC_main_sweep.py:985`).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** none for the method; `oscillations` selects the constants.
- **10. Existing label:** none
- **11. Notes:** `Y_extra` and `I_coupling_tot` are held constant over the four RK4 stages. Order within a step, read from `scheduling_summary` of a small runtime network (Brian2 in /home/claude/venv_b2, not cpp_standalone): slot start: median (CPL-YEXT); slot groups, order -1: the three summed variables (gap junctions, r_sic_tot, G_A_syn), so they use the state left by the previous step; slot groups, order 0, by name: Astrocyte, Gliot_release, Neuron, synapses, SIC pairs; then thresholds, then resets. The code sets only `when='start'` explicitly; the rest is Brian2's default order, which depends on the object names.

### AST-EVTH -- Astrocyte calcium event: threshold

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `threshold`, lines 2012
- **4. Form:** a statement of a Brian2 code string (threshold)
- **5. Code:**

```
                        threshold='C>C_osc',
```

- **6. Rule as implemented:** event when C > C_osc and the cell is not refractory. C_osc = 0.2 umole.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, "Two thresholds"; `specs/SPEC.md` Block 13
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** none; `C_osc` is fixed.
- **10. Existing label:** none
- **11. Notes:** It defines the recorded astrocyte events (`SpikeMonitor(Astro)`, spk_A) and acts on no state variable: no reset is given.

### AST-EVRF -- Astrocyte calcium event: refractory rule

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `refractory`, lines 2013
- **4. Form:** a statement of a Brian2 code string (refractory condition)
- **5. Code:**

```
                        refractory='C>C_osc',
```

- **6. Rule as implemented:** after an event the cell stays refractory while C > C_osc: at each step not_refractory := not_refractory or not (C > C_osc). With AST-EVTH: one event per upward crossing.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, "Two thresholds"; `specs/SPEC.md` Block 13
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** The refractory state freezes no equation (no `(unless refractory)` flag).

### AST-GJFLX -- IP3 flux through one gap junction

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Gap_Eq`, lines 2075-2076
- **4. Form:** a line of a Brian2 equations string (two lines)
- **5. Code:**

```
        delta_I = I_post - I_pre : mole
        I_coupling = -F_post/2*(1 + tanh((abs(delta_I) - I_Theta_post)/omega_I_post))*sign(delta_I) : mole/second
```

- **6. Rule as implemented:** delta_I = I_post - I_pre; I_coupling = -F_post/2 * (1 + tanh((|delta_I| - I_Theta_post)/omega_I_post)) * sign(delta_I), in mole/s.

  F, I_Theta, omega_I are those of the receiving (post) astrocyte.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** `F`, `I_Theta`, `omega_I` set per run (axes 24 to 26).
- **10. Existing label:** none
- **11. Notes:** Grouped: the difference is used only by the flux. Same sigmoid as AST-EXO, with I_pre in place of I_bias.

### AST-GJSUM -- Sum of the gap-junction fluxes onto an astrocyte

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Gap_Eq` and `eqs_A`, lines 1966, 2077
- **4. Form:** a line of a Brian2 equations string (summed variable) and the declaration it writes
- **5. Code:**

```
        I_coupling_tot : mole/second
[...]
        I_coupling_tot_post = I_coupling : mole/second (summed)
```

- **6. Rule as implemented:** I_coupling_tot,a = sum over the links b -> a of I_coupling(b -> a), in mole/s; it enters dI/dt on line 1963.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** 0 for an astrocyte without a link.
- **10. Existing label:** none
- **11. Notes:** Coupling astrocyte to astrocyte. Brian2 evaluates it before the state update, from I of the previous step.

### AST-GJNUM -- Numerical setting of the gap-junction group

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `GJ = Synapses(...)`, lines 2080-2085
- **4. Form:** Python statements
- **5. Code:**

```
    GJ = Synapses(Astro, Astro,
                  model=Gap_Eq,
                  method='rk4',
                  namespace=Params_astroGT,
                  name='Gap_junctions', dtype=float32,
                  )
```

- **6. Rule as implemented:** `method='rk4'` and float32 for the group. The model has no differential equation, so the method integrates nothing; float32 applies to any stored variable of the group.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** DOUBTFUL as a unit: probably without effect on a result.

### AST-GJLNK -- Gap-junction link table

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `GJ.connect`, lines 2096-2107
- **4. Form:** Python statements
- **5. Code:**

```
    if connections is True:
        Source, Target = astrocyte_connections(
[...]
        GJ.connect(i=Source, j=Target)
```
(12 lines)

- **6. Rule as implemented:** links (i, j) taken from the given list [Source, Target] (pre i, post j), or built by `astrocyte_connections` when `connections is True`; no link when `connections` is None. Each listed pair is one directed link; both directions must be in the list.
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 6
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`. On the main path the list branch (2105-2107) is taken, with `topo[GJ_i], topo[GJ_j]` from `HPC_single_run.build_topology`.
- **9. Conditions:** `connections`: list (main path) | True | None (default).
- **10. Existing label:** none
- **11. Notes:** The lists are not checked here for symmetry, self-links or repeated pairs.

### AST-GJDST -- Gap-junction rule by distance

- **3. Place:** `ASD_fun_BD_cpp.py`, `astrocyte_connections`, branch `distance`, lines 1837-1839, 1854-1879
- **4. Form:** Python statements
- **5. Code:**

```
    x_pos = np.array(Astrocyte_group[:].x_astro / um)
    y_pos = np.array(Astrocyte_group[:].y_astro / um)
[...]
        return np.concatenate(Source), np.concatenate(Target)
```
(29 lines)

- **6. Rule as implemented:** astrocytes a != b are linked in both directions iff their distance is at most Connection_dist (um) (`KDTree.query_radius`, which includes the boundary).
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 6 (as the former rule)
- **8. Reached:** not called from the main path. Checked: both drivers pass `connections` as a list, so `connections is True` is never taken (grep of the call sites).
- **9. Conditions:** `connections is True` and `topology_mode='distance'` (default of `Astrocyte_Group` and of this function); radius `conn_dist` = 200.
- **10. Existing label:** none
- **11. Notes:** The docstring says "less than"; `query_radius` returns points at distance <= r. A second implementation is in `HPC_single_run.build_topology` (about lines 848-858). Lines 1837-1839 (positions in um) are shared with AST-GJVOR.

### AST-GJVOR -- Gap-junction rule by joint Voronoi adjacency

- **3. Place:** `ASD_fun_BD_cpp.py`, `astrocyte_connections`, branch `wallach`, lines 1841-1852
- **4. Form:** Python statements
- **5. Code:**

```
    if topology_mode == 'wallach':
        if Neuron_group is None:
[...]
        return voronoi_astro_gj_pairs(N_pos, A_pos, gj_max_dist=gj_max_dist)
```
(12 lines)

- **6. Rule as implemented:** links = `voronoi_astro_gj_pairs(N_pos, A_pos, gj_max_dist)`: adjacency in the joint tessellation of neurons and astrocytes, capped at gj_max_dist (um). The rule itself is at line 2966, outside this scope.
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 6
- **8. Reached:** not called from the main path. Checked: both drivers pass `connections` as a list, so `connections is True` is never taken (grep of the call sites). `build_topology` calls `voronoi_astro_gj_pairs` directly (line 845).
- **9. Conditions:** `connections is True` and `topology_mode='wallach'`; cap 150 um by the function default.
- **10. Existing label:** none
- **11. Notes:** The dictionary key `gj_max_dist` of `get_Astroparam` (line 647) is not read; the argument default of 150.0 is used. Only a call: the unit of the rule belongs to the scope that holds line 2966.

### AST-POS -- Random astrocyte positions

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, lines 2067-2069
- **4. Form:** Python statements
- **5. Code:**

```
    Coordinates = get2D_rnd_coordinates(N_astro, Params_astroGT['c_min'], Params_astroGT['c_max'], seed_astro)
    Astro.x_astro = Coordinates[:, 0] * um
    Astro.y_astro = Coordinates[:, 1] * um
```

- **6. Rule as implemented:** x_a, y_a ~ U[c_min, c_max] um, independently, by `get2D_rnd_coordinates(N_astro, c_min, c_max, seed_astro)` (Python `random`, seeded with seed_astro).
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 2 (positions as drawn by the pipeline)
- **8. Reached:** Full only: executed, but the drivers overwrite the positions with `topo[A_pos]` (`HPC_single_run.py:1225`, `HPC_main_sweep.py:1120`). Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** `c_min` = 0, `c_max` = 1100 (um).
- **10. Existing label:** none
- **11. Notes:** Side effect: it reseeds the global Python generator `random`.

### AST-STPOI -- External stimulation: Poisson input

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Astrocytic` branch, lines 2121
- **4. Form:** Python statements
- **5. Code:**

```
        P = PoissonGroup(Params_astroGT['N_stim'], Params_astroGT['poisson_rate'])
```

- **6. Rule as implemented:** N_stim independent Poisson sources of rate poisson_rate (40 sources, 2 Hz).
- **7. Stated in:** not found (the dossier 04 section 2 names the mode as unused)
- **8. Reached:** not called from the main path. Checked: both drivers pass `'Full'` as `Simulated_network`; the `--mode` option admits only Full and Neuronal.
- **9. Conditions:** `Simulated_network == 'Astrocytic'`
- **10. Existing label:** none
- **11. Notes:** none

### AST-STDEC -- External stimulation: glutamate decay

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Astrocytic` branch, `Glu_stim_Eq`, lines 2127
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
                                dY_bias_in/dt = -Y_bias_in/tau_glustim : mole (clock-driven)
```

- **6. Rule as implemented:** dY_bias_in/dt = -Y_bias_in/tau_glustim. Y_bias_in in mole; tau_glustim = 25 ms.
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `'Full'` as `Simulated_network`; the `--mode` option admits only Full and Neuronal.
- **9. Conditions:** `Simulated_network == 'Astrocytic'`
- **10. Existing label:** none
- **11. Notes:** none

### AST-STSUM -- External stimulation: sum onto the astrocyte

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Astrocytic` branch, `Glu_stim_Eq`, lines 2128
- **4. Form:** a line of a Brian2 equations string (summed variable)
- **5. Code:**

```
                                Y_bias_post = Y_bias_in : mole (summed)
```

- **6. Rule as implemented:** Y_bias,a = sum over the links onto a of Y_bias_in, in mole.
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `'Full'` as `Simulated_network`; the `--mode` option admits only Full and Neuronal.
- **9. Conditions:** `Simulated_network == 'Astrocytic'`
- **10. Existing label:** none
- **11. Notes:** Coupling; it enters CPL-SPILL through `Y_bias`.

### AST-STINC -- External stimulation: increment at an input event

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Astrocytic` branch, `pre`, `post`, lines 2131-2138
- **4. Form:** a statement of a Brian2 code string (on_pre)
- **5. Code:**

```
        pre = '''
        
            Y_bias_in += Y_bias_max  
        
        
            '''
            
        post = None
```

- **6. Rule as implemented:** at each event of the source: Y_bias_in <- Y_bias_in + Y_bias_max (1 mmole). No on_post statement.
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `'Full'` as `Simulated_network`; the `--mode` option admits only Full and Neuronal.
- **9. Conditions:** `Simulated_network == 'Astrocytic'`
- **10. Existing label:** none
- **11. Notes:** none

### AST-STNUM -- External stimulation: numerical scheme

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Astrocytic` branch, lines 2142-2143
- **4. Form:** Python statements
- **5. Code:**

```
        Glu_Input = Synapses(P, Astro, model=Glu_stim_Eq,
                       on_pre=pre, on_post=post,namespace=Params_astroGT,method='exponential_euler')
```

- **6. Rule as implemented:** `method='exponential_euler'` for dY_bias_in/dt; the dtype is Brian2's default.
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `'Full'` as `Simulated_network`; the `--mode` option admits only Full and Neuronal.
- **9. Conditions:** `Simulated_network == 'Astrocytic'`
- **10. Existing label:** none
- **11. Notes:** none

### AST-STLNK -- External stimulation: choice of the stimulated cells

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `Astrocytic` branch, lines 2110-2111, 2146-2148
- **4. Form:** Python statements
- **5. Code:**

```
        import random
        random.seed(seed_astro)                                # was: random.seed(sed) — undefined
[...]
        random_astro = random.sample(range(0, Astro.N), Params_astroGT['N_stim'])
        
        Glu_Input.connect(i=np.arange(Params_astroGT['N_stim']), j=random_astro)
```

- **6. Rule as implemented:** N_stim distinct astrocytes drawn without replacement (Python `random.sample`, seeded with seed_astro); source k drives the k-th of them, one to one.
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `'Full'` as `Simulated_network`; the `--mode` option admits only Full and Neuronal.
- **9. Conditions:** `Simulated_network == 'Astrocytic'`
- **10. Existing label:** none
- **11. Notes:** The comment on line 2145 says "choose N_stim neurons"; the code draws from the astrocytes. It needs Astro.N >= 40.

### GLT-XA -- Recovery of the releasable gliotransmitter

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `eqs_GT`, lines 2184
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
        dx_A/dt = Omega_A * (1 - x_A) : 1     # Fraction of gliotransmitter resources available for release
```

- **6. Rule as implemented:** dx_A/dt = Omega_A * (1 - x_A). x_A: available fraction (1); Omega_A: recycling rate (0.6 1/s).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A8
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** none

### GLT-GA -- Clearance of the released gliotransmitter

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `eqs_GT`, lines 2185
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
        dG_A/dt = -Omega_e*G_A : mole         # Gliotransmitter concentration in the extracellular space
```

- **6. Rule as implemented:** dG_A/dt = -Omega_e * G_A. G_A: extracellular gliotransmitter (mole, used as a concentration); Omega_e: clearance rate (5 1/s).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A8
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** none

### GLT-CLINK -- Calcium read by the release unit

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `eqs_GT` and `linked_var`, lines 2183, 2209
- **4. Form:** a line of a Brian2 equations string (linked variable) and a Python statement
- **5. Code:**

```
        C : mole (linked)
[...]
    Glio_release.C = linked_var(Astro, 'C')
```

- **6. Rule as implemented:** C of release unit a is C of astrocyte a (`linked_var`, index to index).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** Coupling from calcium to release. The threshold of step n reads the C already updated in step n.

### GLT-THR -- Release threshold

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `threshold`, lines 2200
- **4. Form:** a statement of a Brian2 code string (threshold)
- **5. Code:**

```
                               threshold='C>C_Theta',
```

- **6. Rule as implemented:** release when C > C_Theta and the unit is not refractory. C_Theta in mole (default 0.5 umole).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3; `specs/SPEC.md` Block 13
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** `C_Theta` per unit, set per run (axis 27).
- **10. Existing label:** none
- **11. Notes:** none

### GLT-RFR -- Refractory rule of the release

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `refractory`, lines 2201
- **4. Form:** a statement of a Brian2 code string (refractory condition)
- **5. Code:**

```
                               refractory='C>C_Theta',
```

- **6. Rule as implemented:** after a release the unit stays refractory while C > C_Theta: not_refractory := not_refractory or not (C > C_Theta). With GLT-THR: one release per upward crossing.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3; `specs/SPEC.md` Block 13
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** x_A and G_A keep evolving while refractory (no `(unless refractory)` flag).

### GLT-REL -- Gliotransmitter released at an event

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `gliot_release`, lines 2194
- **4. Form:** a statement of a Brian2 code string (reset)
- **5. Code:**

```
        G_A += rho_e * G_T * U_A * x_A
```

- **6. Rule as implemented:** at a release: G_A <- G_A + rho_e * G_T * U_A * x_A, with x_A before its decrement. rho_e: volume ratio (6.5e-4); G_T: vesicular gliotransmitter (mole); U_A: release probability (1).
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A9
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** `U_A`, `G_T` per unit, set per run (axes 28, 29).
- **10. Existing label:** none
- **11. Notes:** The order of lines 2194 and 2195 matters: exchanging them would change the amount released.

### GLT-DEP -- Depletion at a release

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `gliot_release`, lines 2195
- **4. Form:** a statement of a Brian2 code string (reset)
- **5. Code:**

```
        x_A -= U_A * x_A
```

- **6. Rule as implemented:** at a release: x_A <- x_A - U_A * x_A.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A9
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** `U_A` per unit, set per run (axis 28).
- **10. Existing label:** none
- **11. Notes:** Executed after GLT-REL.

### GLT-NUM -- Numerical scheme of the release group

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `Glio_release = NeuronGroup(...)`, lines 2198-2199, 2202-2205
- **4. Form:** Python statements
- **5. Code:**

```
    Params_astroGT = get_Astroparam()
    Glio_release = NeuronGroup(N_astro, eqs_GT,
[...]
                               reset=gliot_release,
                               method='rk4',
                               name='Gliot_release',
                               namespace=Params_astroGT, dtype=float32)
```

- **6. Rule as implemented:** `method='rk4'` on (x_A, G_A), float32, step `defaultclock.dt`; the reset string is attached here.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** `get_Astroparam()` is called without argument: the release group always takes the default set, whatever `oscillations` the astrocytes have. The constants it reads (Omega_A, Omega_e, rho_e, C_Theta, U_A, G_T) are the same in both sets.

### CPL-SPILL -- Glutamate concentration that drives the receptors

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `eqs_A`, sub-expression of line 1957, lines 1957
- **4. Form:** a sub-expression of a line of a Brian2 equations string
- **5. Code:**

```
        dGamma_A/dt = O_N * (Y_bias+Y_extra*spill_over)**n * (1 - Gamma_A) -
```

- **6. Rule as implemented:** Y_drive = Y_bias + Y_extra * spill_over, raised to n in AST-GAMMA. Y_extra: median of the linked synapses' Y_A (mole, CPL-YEXT); spill_over = 0.75 (1); Y_bias: external input (mole), 0 on the main path.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A2, and section 6, row of the spill-over factor
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** The line belongs to AST-GAMMA; only `(Y_bias+Y_extra*spill_over)` belongs here. `spill_over` multiplies Y_extra alone. Copy: AIC-DDRV.

### CPL-MEDC -- Median of the linked synapses, C++ version

- **3. Place:** `ASD_fun_BD_cpp.py`, `_ASTRO_MEDIAN_CPP`; `astro_median_function` (the names filled in and the registration), lines 2365-2400, 2414-2418, 2429-2433
- **4. Form:** a C++ snippet in a string, with the Python statements that bind it to the arrays
- **5. Code:**

```
_ASTRO_MEDIAN_CPP = '''
#include <vector>
[...]
    return f
```
(46 lines)

- **6. Rule as implemented:** for each astrocyte a with links s in J_a (m = |J_a|): m odd: the element of rank floor(m/2) (from 0) of the sorted Y_A,s; m even: 0.5 * (that element + the largest of the elements below it); m = 0: 0. Computed in double.

  Algorithm: the lists J_a are built once, at the first call, from the link arrays; all medians are recomputed at the first call with a new value of t (`std::nth_element`, `std::max_element`) and cached; other calls read the cache.
- **7. Stated in:** `specs/SPEC.md` Block 10; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A1
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1231` and `HPC_main_sweep.py:1126` call `Synapse_to_astro(S, Astro, connections=[StoA_i, StoA_j])` inside `mode == 'Full'`. `Synapse_to_astro` calls `astro_median_function` at line 2348; the drivers use cpp_standalone, so this version runs.
- **9. Conditions:** device: the cpp implementation on cpp_standalone (main path).
- **10. Existing label:** none
- **11. Notes:** Grouped: links, cache and median form one function. The `%(pre)s`, `%(post)s`, `%(ya)s`, `%(n)d` fields are filled on line 2431 with the names from 2415-2418; `ya` decides that the pooled variable is Y_A. The cache is static and assumes one thread (SPEC Block 10). `stateless=False` on line 2430.

### CPL-MEDN -- Median of the linked synapses, NumPy version

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_median_function`, `_median_numpy`, lines 2420-2427
- **4. Form:** Python statements
- **5. Code:**

```
    def _median_numpy(k, t):
        y = np.asarray(synapse.variables['Y_A'].get_value(), dtype=np.float64)
        src = np.asarray(links.variables['_synaptic_pre'].get_value())
        tgt = np.asarray(links.variables['_synaptic_post'].get_value())
        out = np.zeros(int(n_astro))
        for a in np.unique(tgt):
            out[a] = np.median(y[src[tgt == a]])
        return out[np.asarray(k)] * mole
```

- **6. Rule as implemented:** for each astrocyte a with links: `numpy.median` of Y_A over its links (float64); 0 without a link.
- **7. Stated in:** `specs/SPEC.md` Block 10
- **8. Reached:** not called from the main path. Checked: both drivers set cpp_standalone (`device.activate(build_on_run=False)`); the NumPy version serves the runtime device, used by tests.
- **9. Conditions:** device: runtime with the numpy target.
- **10. Existing label:** none
- **11. Notes:** Second implementation of CPL-MEDC.

### CPL-YEXT -- Writing the pooled glutamate to the astrocyte

- **3. Place:** `ASD_fun_BD_cpp.py`, `Synapse_to_astro`, `Astro.run_regularly`, lines 1981, 2348-2350
- **4. Form:** a statement of a Brian2 code string (run_regularly), with the declaration it writes
- **5. Code:**

```
        Y_extra : mole
[...]
    Astro.namespace['astro_median_Y_A'] = astro_median_function(synapse, Syn_Astro, len(Astro))
    Astro.run_regularly('Y_extra = astro_median_Y_A(i, t)', when='start',
                        name='Astrocyte_Y_extra_median')
```

- **6. Rule as implemented:** at the start of every step (`when='start'`, clock of the group): Y_extra,a <- median over J_a of Y_A,s; held over the step. In mole.
- **7. Stated in:** `specs/SPEC.md` Block 10; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 2, eq. A1
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1231` and `HPC_main_sweep.py:1126` call `Synapse_to_astro(S, Astro, connections=[StoA_i, StoA_j])` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** Coupling synapse to astrocyte. It uses Y_A left by the previous step.

### CPL-SALNK -- Synapse-to-astrocyte link table given as a list

- **3. Place:** `ASD_fun_BD_cpp.py`, `Synapse_to_astro`, list branch, lines 2335-2338
- **4. Form:** Python statements
- **5. Code:**

```
    elif isinstance(connections, list):
        Source, Target = connections[0], connections[1]
        Syn_Astro.connect(i=Source, j=Target)
        Connections_list = [Target, Source]
```

- **6. Rule as implemented:** links (synapse i, astrocyte j) = the given pairs; the exchanged list [Target, Source] is returned for the way back.
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1231` and `HPC_main_sweep.py:1126` call `Synapse_to_astro(S, Astro, connections=[StoA_i, StoA_j])` inside `mode == 'Full'`. The pairs come from `HPC_single_run.build_topology`, after the contact gate.
- **9. Conditions:** `connections` is a list (main path).
- **10. Existing label:** none
- **11. Notes:** The returned exchange makes the astrocyte act on exactly the synapses that drive it (see CPL-ASLNK).

### CPL-SANEA -- Synapse-to-astrocyte rule: nearest astrocyte

- **3. Place:** `ASD_fun_BD_cpp.py`, `Synapse_to_astro`, branch `wallach`, lines 2301-2316
- **4. Form:** Python statements
- **5. Code:**

```
        if topology_mode == 'wallach':
            # Pull bouton + astrocyte positions out into numpy and run the
[...]
            Connections_list = [Target, Source]
```
(16 lines)

- **6. Rule as implemented:** links = `nearest_astro_for_synapse(bouton_pos, A_pos, stoa_cutoff)`: each bouton to its nearest astrocyte within stoa_cutoff (70 um), at most one. The rule itself is at line 3114, outside this scope.
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 5
- **8. Reached:** not called from the main path. Checked: both drivers pass `connections` as a list, so `connections is True` is never taken (grep of the call sites). `build_topology` calls `nearest_astro_for_synapse` directly (line 867).
- **9. Conditions:** `connections is True` and `topology_mode='wallach'`.
- **10. Existing label:** none
- **11. Notes:** The docstring calls `wallach` the "new default" (line 2267); the default of the argument is `distance` (line 2242). In the drivers the default of `--topology_mode` is wallach.

### CPL-SADST -- Synapse-to-astrocyte rule: Gaussian probability of distance

- **3. Place:** `ASD_fun_BD_cpp.py`, `Synapse_to_astro`, branch `distance`, lines 2318-2327
- **4. Form:** a Brian2 connection condition and probability string
- **5. Code:**

```
        elif topology_mode == 'distance':
            p_conn = ('exp(- ((sqrt((x_syn_pre - x_astro_post)**2 + '
[...]
            Connections_list = [Target, Source]
```
(10 lines)

- **6. Rule as implemented:** with d = distance (bouton, astrocyte): linked with probability exp(-d^2/(2*sigma_A^2)) if d < Conn_syn_astro_cutoff, independently for each pair; otherwise not linked. sigma_A = 200 um, cutoff 70 um (synapse namespace, lines 812-813).
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 5 describes the wallach rule only; this one: not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `connections` as a list, so `connections is True` is never taken (grep of the call sites).
- **9. Conditions:** `connections is True` and `topology_mode='distance'` (default of the function).
- **10. Existing label:** none
- **11. Notes:** A synapse can be linked to several astrocytes. A second implementation is in `HPC_single_run.build_topology` (lines 870-889), reached there with `--topology_mode distance`: NumPy draws, `query_ball_point` (<= cutoff instead of <). Lines 2325-2326 read indices back, which cpp_standalone cannot do before the run (reasoning, not tested).

### CPL-GASYN -- Gliotransmitter seen by a synapse

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Syn`, lines 2447
- **4. Form:** a line of a Brian2 equations string (summed variable)
- **5. Code:**

```
                         G_A_syn_post = G_A_pre : mole (summed)
```

- **6. Rule as implemented:** G_A_syn,s = sum over the astrocytes a linked to s of G_A,a, in mole.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 3, eq. A10
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1235` and `HPC_main_sweep.py:1130` call `Astro_to_Syn(GT, S, connections=Connections_list)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** Coupling astrocyte to synapse; G_A_syn drives dGamma_S/dt at line 1199, outside this scope. Evaluated before the state update, from G_A of the previous step.

### CPL-ASLNK -- Astrocyte-to-synapse link table

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Syn`, lines 2453-2454
- **4. Form:** Python statements
- **5. Code:**

```
    Source, Target = connections[0], connections[1]
    Astro_Syn.connect(i=Source, j=Target)
```

- **6. Rule as implemented:** links (release unit i, synapse j) = `Connections_list`, the synapse-to-astrocyte pairs with their two columns exchanged.
- **7. Stated in:** docs/project/ANN_model_dossier/01_network_architecture.md section 5, item 3
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1235` and `HPC_main_sweep.py:1130` call `Astro_to_Syn(GT, S, connections=Connections_list)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** The two directions share one table; a link removed by the contact gate is absent in both.

### CPL-ASNUM -- Numerical setting of the astrocyte-to-synapse group

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Syn`, lines 2444, 2449-2451
- **4. Form:** Python statements
- **5. Code:**

```
    Astro_Syn = Synapses(Glio_release, synapse,
[...]
                         method='rk4',                     # was: 'gsl ' (Report 3 §B.4)
                         name='ecs_astro_to_syn', dtype=float32,
                         )
```

- **6. Rule as implemented:** `method='rk4'`, float32; the model has no differential equation.
- **7. Stated in:** not found
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1235` and `HPC_main_sweep.py:1130` call `Astro_to_Syn(GT, S, connections=Connections_list)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** DOUBTFUL as a unit: probably without effect on a result.

### CPL-SICX -- SIC: receptors with gliotransmitter bound

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Neuron_SIC`, lines 2496
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
                   dx_sic/dt = k_on_sic*((G_A_pre/EC50_sic)**n_sic/(1 + (G_A_pre/EC50_sic)**n_sic))*(1 - x_sic) - x_sic/tau_d_sic : 1 (clock-driven)
```

- **6. Rule as implemented:** dx_sic/dt = k_on_sic * H(G_A) * (1 - x_sic) - x_sic/tau_d_sic, H(G) = (G/EC50_sic)^n_sic / (1 + (G/EC50_sic)^n_sic).

  x_sic: bound fraction of the pair's receptors (1); k_on_sic: 3.596 1/ms; tau_d_sic: 651.9 ms; EC50_sic: 3 mmole; n_sic: 1.9; G_A: gliotransmitter of the presynaptic release unit (mole).
- **7. Stated in:** `specs/SPEC.md` Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4, eq. A11
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1241` (when `sic_on`) and `HPC_main_sweep.py:1134` call `Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j])` inside `mode == 'Full'`.
- **9. Conditions:** Single run: absent with `build_and_run(sic=False)` (demonstrations and tests). Constants of `get_SICparam()` unless `params` is given.
- **10. Existing label:** `SIC_SCHEME`
- **11. Notes:** Coupling astrocyte to neuron. The Hill factor and the binding equation are one line of code, hence one unit. The same equation is written in the docstrings (lines 894-896, 2464) and as an independent check in `smoke_test_sic.py` (from line 116) and `docs/project/ANN_model_dossier/scripts/check_model_numbers.py` (section C).

### CPL-SICR -- SIC: open receptors

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Neuron_SIC`, lines 2497
- **4. Form:** a line of a Brian2 equations string
- **5. Code:**

```
                   dr_sic/dt = (x_sic - r_sic)/tau_r_sic : 1 (clock-driven)
```

- **6. Rule as implemented:** dr_sic/dt = (x_sic - r_sic)/tau_r_sic. r_sic: open fraction (1); tau_r_sic = 2 ms.
- **7. Stated in:** `specs/SPEC.md` Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4, eq. A11
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1241` (when `sic_on`) and `HPC_main_sweep.py:1134` call `Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j])` inside `mode == 'Full'`.
- **9. Conditions:** as CPL-SICX
- **10. Existing label:** `SIC_SCHEME`
- **11. Notes:** none

### CPL-SICSM -- SIC: sum over the partner astrocytes

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Neuron_SIC`, lines 2498
- **4. Form:** a line of a Brian2 equations string (summed variable)
- **5. Code:**

```
                   r_sic_tot_post = r_sic : 1 (summed)
```

- **6. Rule as implemented:** r_sic_tot,i = sum over the SIC pairs (a, i) of r_sic,ai (1).
- **7. Stated in:** `specs/SPEC.md` Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4, eq. A12
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1241` (when `sic_on`) and `HPC_main_sweep.py:1134` call `Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j])` inside `mode == 'Full'`.
- **9. Conditions:** as CPL-SICX
- **10. Existing label:** `SIC_SCHEME`
- **11. Notes:** It enters I_sic of the neuron at line 1326, outside this scope. Evaluated before the state update, from r_sic of the previous step. Not divided by the number of partners.

### CPL-SICLK -- SIC: link table

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Neuron_SIC`, lines 2484-2485, 2503-2504
- **4. Form:** Python statements
- **5. Code:**

```
    src = np.asarray(connections[0], dtype=np.int64).ravel()
    tgt = np.asarray(connections[1], dtype=np.int64).ravel()
[...]
    if len(src):
        SIC.connect(i=src.astype(np.int32), j=tgt.astype(np.int32))
```

- **6. Rule as implemented:** links (release unit a, neuron i) = the given pairs [SIC_i, SIC_j]; none when the list is empty.
- **7. Stated in:** `specs/SPEC.md` Block 12; docs/project/ANN_model_dossier/01_network_architecture.md section 7
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1241` (when `sic_on`) and `HPC_main_sweep.py:1134` call `Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j])` inside `mode == 'Full'`. The pairs come from `sic_pairs` (line 3053, outside this scope), called by `build_topology`.
- **9. Conditions:** none
- **10. Existing label:** `SIC_SCHEME`
- **11. Notes:** none

### CPL-SICI0 -- SIC: initial state

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Neuron_SIC`, lines 2505-2506
- **4. Form:** Python statements
- **5. Code:**

```
        SIC.x_sic = 0.0
        SIC.r_sic = 0.0
```

- **6. Rule as implemented:** x_sic(0) = r_sic(0) = 0.
- **7. Stated in:** `specs/SPEC.md` Block 12; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 4
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1241` (when `sic_on`) and `HPC_main_sweep.py:1134` call `Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j])` inside `mode == 'Full'`.
- **9. Conditions:** only when the pair list is not empty (otherwise there is no pair)
- **10. Existing label:** `SIC_SCHEME`
- **11. Notes:** none

### CPL-SICNM -- SIC: numerical scheme

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astro_to_Neuron_SIC`, lines 2493-2495, 2500-2502
- **4. Form:** Python statements
- **5. Code:**

```
    namespace = dict(get_SICparam() if params is None else params)
    SIC = Synapses(Glio_release, neurons,
                   model='''
[...]
                   method='exponential_euler',
                   namespace=namespace,
                   name='ecs_astro_to_neuron_sic', dtype=float64)
```

- **6. Rule as implemented:** `method='exponential_euler'` on (x_sic, r_sic), float64, step `defaultclock.dt`. As Brian2 generates it: x_sic relaxes exponentially with G_A held over the step; r_sic relaxes toward the x_sic of the start of the step.
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 9
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1241` (when `sic_on`) and `HPC_main_sweep.py:1134` call `Astro_to_Neuron_SIC(GT, N, connections=[SIC_i, SIC_j])` inside `mode == 'Full'`.
- **9. Conditions:** `params` (None: `get_SICparam()`), not passed by the drivers.
- **10. Existing label:** `SIC_SCHEME`
- **11. Notes:** The only group of this scope in float64. By object name it is updated after `Gliot_release` in the step, so it reads the G_A already decayed in that step but before the resets.

### AIC-QUNIT -- Quiescent state: constants without units

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `p_num`, lines 1556-1575
- **4. Form:** Python statements
- **5. Code:**

```
    p_num = {
        'O_beta':   p['O_beta']   / (umole/second),
[...]
    }
```
(20 lines)

- **6. Rule as implemented:** each constant divided by its unit: umole, umole/s, 1/s; O_2 multiplied by umole*second.
- **7. Stated in:** not found
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** none
- **10. Existing label:** none
- **11. Notes:** DOUBTFUL as a unit (unit conversion only). The comment on line 1574 is unclear about the resulting unit; numerically it is 1/(umole s).

### AIC-QMINF -- Quiescent state: m_inf

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1581
- **4. Form:** Python statements
- **5. Code:**

```
        m_inf = (I / (I + p_num['d_1'])) * (C / (C + p_num['d_5']))
```

- **6. Rule as implemented:** m_inf = I/(I + d_1) * C/(C + d_5)
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-MINF.

### AIC-QQ2 -- Quiescent state: Q_2

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1582
- **4. Form:** Python statements
- **5. Code:**

```
        Q_2   = p_num['d_2'] * (I + p_num['d_1']) / (I + p_num['d_3'])
```

- **6. Rule as implemented:** Q_2 = d_2 * (I + d_1)/(I + d_3) (umole)
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-Q2.

### AIC-QHINF -- Quiescent state: h_inf

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1583
- **4. Form:** Python statements
- **5. Code:**

```
        h_inf = Q_2 / (Q_2 + C)
```

- **6. Rule as implemented:** h_inf = Q_2/(Q_2 + C)
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-HINF.

### AIC-QTAUH -- Quiescent state: tau_h

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1584
- **4. Form:** Python statements
- **5. Code:**

```
        tau_h = 1.0 / (p_num['O_2'] * (Q_2 + C))
```

- **6. Rule as implemented:** tau_h = 1/(O_2 * (Q_2 + C)) (s)
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-TAUH.

### AIC-QGAMA -- Quiescent state: receptors

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1586
- **4. Form:** Python statements
- **5. Code:**

```
        dGamma_A = 0.0
```

- **6. Rule as implemented:** dGamma_A/dt = 0
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-GAMMA reduced to zero. It holds because the drive is zero and Gamma_A starts at 0.

### AIC-QIP3 -- Quiescent state: IP3 balance

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1593-1597
- **4. Form:** Python statements
- **5. Code:**

```
        dI = (p_num['O_delta'] / (1 + I / p_num['K_delta'])) * \
             (C**2 / (C**2 + p_num['K_delta']**2)) \
             - p_num['O_3K'] * (C**4 / (C**4 + p_num['K_D']**4)) * \
               (I / (I + p_num['K_3K'])) \
             - p_num['Omega_5P'] * I
```

- **6. Rule as implemented:** dI/dt = O_delta/(1 + I/K_delta) * C^2/(C^2 + K_delta^2) - O_3K * C^4/(C^4 + K_D^4) * I/(I + K_3K) - Omega_5P * I (umole/s)
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-IP3. Three terms are absent: O_beta * Gamma_A (zero here), the gap junctions, and the exogenous flux, which is left out whatever `exo_flux` is (comment, lines 1587-1592).

### AIC-QCA -- Quiescent state: calcium balance

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1598-1600
- **4. Form:** Python statements
- **5. Code:**

```
        dC = (p_num['Omega_C'] * m_inf**3 * h**3 + p_num['Omega_L']) * \
             (p_num['C_T'] - (1 + p_num['rho_A']) * C) \
             - p_num['O_P'] * (C**2 / (C**2 + p_num['K_P']**2))
```

- **6. Rule as implemented:** dC/dt = (Omega_C * m_inf^3 * h^3 + Omega_L) * (C_T - (1 + rho_A) * C) - O_P * C^2/(C^2 + K_P^2) (umole/s)
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-CA.

### AIC-QHGAT -- Quiescent state: inactivation gate

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, `rhs`, lines 1601
- **4. Form:** Python statements
- **5. Code:**

```
        dh = (h_inf - h) / tau_h
```

- **6. Rule as implemented:** dh/dt = (h_inf - h)/tau_h
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** uses the constants of the set given by `oscillations`, not the per-run axes.
- **10. Existing label:** none
- **11. Notes:** Copy of AST-HGATE.

### AIC-QINT -- Quiescent state: integration and final value

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astrocyte_steady_state`, lines 1602, 1605-1607, 1609-1614
- **4. Form:** Python statements
- **5. Code:**

```
        return [dGamma_A, dI, dC, dh]
    y0 = [0.0, 0.1, 0.05, 0.9]
[...]
    }
```
(10 lines)

- **6. Rule as implemented:** integrate from (Gamma_A, I, C, h) = (0, 0.1 umole, 0.05 umole, 0.9) over [0, t_max] = 300 s (scipy `odeint`, rtol 1e-8, atol 1e-10, mxstep 5000, 2001 output times); the state at the last time is returned.
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2050, calls `_astrocyte_steady_state`; both drivers pass `ics='steady'`.
- **9. Conditions:** `t_max` = 300.0 (default, never overridden).
- **10. Existing label:** none
- **11. Notes:** Convergence to a fixed point is not checked; the docstring says "fixed point". Grouped: start, solver and read-out define one numerical result.

### AIC-STEAD -- Start from the quiescent state with jitter

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `ics == 'steady'`, lines 2047-2057
- **4. Form:** Python statements
- **5. Code:**

```
    elif ics == 'steady':
        # Steady-state from integrating the isolated astrocyte equations,
[...]
        Astro.h       = ss['h'] * jh
```
(11 lines)

- **6. Rule as implemented:** Gamma_A(0) = that of the quiescent state; I(0), C(0), h(0) = the quiescent value times (1 + 5 % jitter), factors jI, jC, jh of AIC-JIT.
- **7. Stated in:** `specs/SPEC.md` Block 13 (named there as the former start)
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** `ics`: 'steady' (default, main path) | 'rand' | None (zeros).
- **10. Existing label:** none
- **11. Notes:** The docstring (lines 1908-1911) calls this start essential for short runs; on the main path it is replaced by AIC-LINK.

### AIC-JIT -- Per-cell jitter factors

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_ic_jitter`, lines 1738-1739
- **4. Form:** Python statements
- **5. Code:**

```
    rng_ic = np.random.default_rng(seed_astro)
    return tuple(1.0 + 0.05 * (2.0 * rng_ic.random(int(N_astro)) - 1.0) for _ in range(3))
```

- **6. Rule as implemented:** three arrays 1 + 0.05 * (2u - 1), u ~ U[0,1) per astrocyte, in the order I, C, h, from `numpy.random.default_rng(seed_astro)`; so factors in [0.95, 1.05).
- **7. Stated in:** `specs/SPEC.md` Block 13
- **8. Reached:** Full only: executed at build, but its values are replaced before the first step by the driven state that `run_args` writes (always in the sweep; in the single run with `astro_ic='driven'`, the default that `main()` uses). They are the start of the run only with `build_and_run(astro_ic='quiescent')`, used by smoke tests. Call chain: `Astrocyte_Group(ics='steady')`, line 2052.
- **9. Conditions:** seed: `seed_ic_astro` of the network.
- **10. Existing label:** none
- **11. Notes:** none

### AIC-RAND -- Legacy random start of the astrocytes

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, `ics == 'rand'`, lines 2040-2045
- **4. Form:** a statement of a Brian2 code string (string assignments)
- **5. Code:**

```
    if ics == 'rand':
        # Legacy random uniform ICs.
        Astro.Gamma_A = 'rand()'
        Astro.I = '3*rand()*umole'
        Astro.C = '1.5*rand()*umole'
        Astro.h = 'rand()'
```

- **6. Rule as implemented:** Gamma_A(0) ~ U[0,1); I(0) ~ 3 U[0,1) umole; C(0) ~ 1.5 U[0,1) umole; h(0) ~ U[0,1), Brian2's generator.
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `ics='steady'` (astrocytes) and `ics='jitter'` (release units).
- **9. Conditions:** `ics == 'rand'`
- **10. Existing label:** none
- **11. Notes:** none

### AIC-ASREF -- Astrocytes start refractory

- **3. Place:** `ASD_fun_BD_cpp.py`, `Astrocyte_Group`, lines 2021
- **4. Form:** Python statements
- **5. Code:**

```
    Astro.not_refractory = False
```

- **6. Rule as implemented:** not_refractory(0) = False for every astrocyte: an event needs C to be at or below C_osc first.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1217` and `HPC_main_sweep.py:1113` call `Astrocyte_Group(Na, 'Full', ics='steady', connections=[GJ_i, GJ_j], oscillations=, exo_flux=)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-DUNIT -- Driven state: constants in uM and s

- **3. Place:** `ASD_fun_BD_cpp.py`, `_astro_constants_um`, lines 1632-1645
- **4. Form:** Python statements
- **5. Code:**

```
    p = get_Astroparam(oscillations)
    c = dict(
[...]
    return {k: float(v) for k, v in c.items()}
```
(14 lines)

- **6. Rule as implemented:** each constant of `get_Astroparam(oscillations)` divided by its unit (uM, uM/s, 1/s, 1/(uM s)).
- **7. Stated in:** `specs/SPEC.md` Block 13
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** `oscillations`
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** DOUBTFUL as a unit (unit conversion only). Second table of this kind: AIC-QUNIT.

### AIC-DPAR -- Driven state: which constants follow the run

- **3. Place:** `ASD_fun_BD_cpp.py`, `ASTRO_IC_PARAMS`; `astro_driven_state`, lines 1626-1627, 1677-1682
- **4. Form:** Python statements
- **5. Code:**

```
ASTRO_IC_PARAMS = ('O_beta', 'O_3K', 'Omega_5P', 'I_bias', 'F', 'I_Theta',
                   'omega_I', 'O_N')
[...]
    c = _astro_constants_um(oscillations)
    exo_flux = _check_exo_flux(exo_flux)
    for k, v in (astro_params or {}).items():
        if k not in ASTRO_IC_PARAMS:
            raise KeyError('astro_driven_state: %r is not one of %s' % (k, ASTRO_IC_PARAMS))
        c[k] = float(v)
```

- **6. Rule as implemented:** the eight names O_beta, O_3K, Omega_5P, I_bias, F, I_Theta, omega_I, O_N take the run's values; every other constant keeps the value of the set.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** `oscillations`, `exo_flux`. With exo_flux=False, I_bias, F, I_Theta and omega_I are accepted and not used.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Line 1678 (check of the bool) is counted here for simplicity.

### AIC-DDRV -- Driven state: glutamate drive

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, lines 1683, 1686
- **4. Form:** Python statements
- **5. Code:**

```
    Y = float(Y_uM)
[...]
    drive = c['O_N'] * (Y * c['spill_over']) ** c['n']
```

- **6. Rule as implemented:** drive = O_N * (Y * spill_over)^n (1/s), Y constant in time (uM); Y_bias = 0.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of CPL-SPILL and of the binding rate in AST-GAMMA.

### AIC-DMINF -- Driven state: m_inf

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1690
- **4. Form:** Python statements
- **5. Code:**

```
        m_inf = I / (I + c['d_1']) * C / (C + c['d_5'])
```

- **6. Rule as implemented:** m_inf = I/(I + d_1) * C/(C + d_5)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-MINF.

### AIC-DQ2 -- Driven state: Q_2

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1691
- **4. Form:** Python statements
- **5. Code:**

```
        Q2 = c['d_2'] * (I + c['d_1']) / (I + c['d_3'])
```

- **6. Rule as implemented:** Q2 = d_2 * (I + d_1)/(I + d_3) (uM)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-Q2.

### AIC-DHINF -- Driven state: h_inf

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1692
- **4. Form:** Python statements
- **5. Code:**

```
        h_inf = Q2 / (Q2 + C)
```

- **6. Rule as implemented:** h_inf = Q2/(Q2 + C)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-HINF.

### AIC-DTAUH -- Driven state: tau_h

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1693
- **4. Form:** Python statements
- **5. Code:**

```
        tau_h = 1.0 / (c['O_2'] * (Q2 + C))
```

- **6. Rule as implemented:** tau_h = 1/(O_2 * (Q2 + C)) (s)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-TAUH.

### AIC-DEXO -- Driven state: exogenous flux

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1694-1698
- **4. Form:** Python statements
- **5. Code:**

```
        if exo_flux:
            dI_b = I - c['I_bias']
            I_exo = -c['F'] / 2.0 * (1.0 + np.tanh((abs(dI_b) - c['I_Theta']) / c['omega_I'])) * np.sign(dI_b)
        else:
            I_exo = 0.0
```

- **6. Rule as implemented:** if exo_flux: I_exo = -F/2 * (1 + tanh((|I - I_bias| - I_Theta)/omega_I)) * sign(I - I_bias) (uM/s); otherwise 0.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only; the flux itself only with `--astro_exo_flux on` (default off: I_exo = 0). Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** `exo_flux`, default False.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-EXO.

### AIC-DGAMA -- Driven state: receptors

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1699
- **4. Form:** Python statements
- **5. Code:**

```
        dG = drive * (1.0 - G) - c['Omega_N'] * (1.0 + c['zeta'] * C / (C + c['K_KC'])) * G
```

- **6. Rule as implemented:** dGamma_A/dt = drive * (1 - Gamma_A) - Omega_N * (1 + zeta * C/(C + K_KC)) * Gamma_A (1/s)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-GAMMA.

### AIC-DIP3 -- Driven state: IP3 balance

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1700-1701
- **4. Form:** Python statements
- **5. Code:**

```
        dI = (c['O_beta'] * G + c['O_delta'] / (1.0 + I / c['K_delta']) * C**2 / (C**2 + c['K_delta']**2)
              - c['O_3K'] * C**4 / (C**4 + c['K_D']**4) * I / (I + c['K_3K']) - c['Omega_5P'] * I + I_exo)
```

- **6. Rule as implemented:** dI/dt = O_beta * Gamma_A + O_delta/(1 + I/K_delta) * C^2/(C^2 + K_delta^2) - O_3K * C^4/(C^4 + K_D^4) * I/(I + K_3K) - Omega_5P * I + I_exo (uM/s)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-IP3. Without the gap-junction flux.

### AIC-DCA -- Driven state: calcium balance

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1702-1703
- **4. Form:** Python statements
- **5. Code:**

```
        dC = ((c['Omega_C'] * m_inf**3 * h**3 + c['Omega_L']) * (c['C_T'] - (1.0 + c['rho_A']) * C)
              - c['O_P'] * C**2 / (C**2 + c['K_P']**2))
```

- **6. Rule as implemented:** dC/dt = (Omega_C * m_inf^3 * h^3 + Omega_L) * (C_T - (1 + rho_A) * C) - O_P * C^2/(C^2 + K_P^2) (uM/s)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-CA.

### AIC-DHGAT -- Driven state: inactivation gate

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1704
- **4. Form:** Python statements
- **5. Code:**

```
        dh = (h_inf - h) / tau_h
```

- **6. Rule as implemented:** dh/dt = (h_inf - h)/tau_h (1/s)
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** constants of the set, with the per-run axes of AIC-DPAR.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Copy of AST-HGATE.

### AIC-DINT -- Driven state: integration

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, `rhs`, lines 1705, 1707-1708
- **4. Form:** Python statements
- **5. Code:**

```
        return [dG, dI, dC, dh]
[...]
    sol = solve_ivp(rhs, (0.0, float(T)), [0.0, 0.1, 0.05, 0.9], method='LSODA',
                    rtol=1e-8, atol=1e-10, max_step=0.5, dense_output=True)
```

- **6. Rule as implemented:** integrate from (0, 0.1 uM, 0.05 uM, 0.9) over [0, T] = 600 s: scipy `solve_ivp`, LSODA, rtol 1e-8, atol 1e-10, max_step 0.5 s, dense output.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** `T` = 600.0 (default; the drivers do not pass it).
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-DOSC -- Driven state: fixed point or oscillation

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, lines 1711-1714
- **4. Form:** Python statements
- **5. Code:**

```
    tt = np.linspace(float(T) - float(tail), float(T), 20001)
    Yt = sol.sol(tt)
    C = Yt[2]
    osc = bool(C.max() - C.min() > 1e-4)
```

- **6. Rule as implemented:** on 20001 equally spaced times of the last `tail` = 100 s: oscillating iff max C - min C > 1e-4 uM.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** `tail` = 100.0 (default).
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Grouped: the sampling window belongs to the criterion.

### AIC-DSTAT -- Driven state: state returned without a cycle

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, lines 1716-1717
- **4. Form:** Python statements
- **5. Code:**

```
    k = int(np.argmin(C)) if osc else len(tt) - 1
    G, I, Cv, h = (float(v) for v in Yt[:, k])
```

- **6. Rule as implemented:** not oscillating: the state at T; oscillating: the state at the sampled minimum of C over the tail (replaced by the first sample of the cycle if AIC-DCYC finds one).
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** oscillating with fewer than two troughs, or a fixed point.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-DTRGH -- Driven state: troughs and period

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, lines 1718-1723
- **4. Form:** Python statements
- **5. Code:**

```
    if osc:
        from scipy.signal import find_peaks
        tr, _ = find_peaks(-C, prominence=0.25 * float(C.max() - C.min()))
        if len(tr) >= 2:
            t0, t1 = float(tt[tr[-2]]), float(tt[tr[-1]])
            period = t1 - t0
```

- **6. Rule as implemented:** troughs = `scipy.signal.find_peaks(-C)` with prominence at least 0.25 * (max C - min C); with two or more: t0, t1 = the last two, period = t1 - t0 (s).
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** only if oscillating.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-DCYC -- Driven state: sampled cycle

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_state`, lines 1724, 1727
- **4. Form:** Python statements
- **5. Code:**

```
            cycle = np.ascontiguousarray(sol.sol(t0 + period * np.arange(int(n_cycle)) / int(n_cycle)).T)
[...]
            G, I, Cv, h = (float(v) for v in cycle[0])
```

- **6. Rule as implemented:** cycle[k] = state(t0 + period * k/n_cycle), k = 0 .. n_cycle - 1, from the dense output; the returned state is cycle[0].
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** only with two or more troughs; `n_cycle` = 1000 (default).
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-PHASE -- Phase of each astrocyte on the cycle

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_ic_phases`, lines 1747-1748
- **4. Form:** Python statements
- **5. Code:**

```
    ss = np.random.SeedSequence(None if seed_astro is None else [int(seed_astro), 13])
    return np.random.default_rng(ss).random(int(N_astro))
```

- **6. Rule as implemented:** phase_a ~ U[0,1), from `default_rng(SeedSequence([seed_astro, 13]))`; unseeded if seed_astro is None.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1345`, `HPC_main_sweep.py:1142`, inside `mode == 'Full'`.
- **9. Conditions:** one draw per network; it matters only where the driven state is a cycle.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-LINK -- Drive of linked and unlinked astrocytes

- **3. Place:** `ASD_fun_BD_cpp.py`, `ASTRO_IC_Y_REF_UM`; `astro_driven_ics`, lines 1623, 1775-1779
- **4. Form:** Python statements
- **5. Code:**

```
ASTRO_IC_Y_REF_UM = 1700.0
[...]
    states = {}
    for flag in (True, False):
        if np.any(linked == flag):
            states[flag] = astro_driven_state(astro_params, Y_ref_uM if flag else 0.0,
                                              oscillations=oscillations, exo_flux=exo_flux)
```

- **6. Rule as implemented:** an astrocyte with at least one synapse link starts from the driven state at Y = Y_ref = 1700 uM, one without from that at Y = 0.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** `Y_ref_uM` = 1700.0 (default; the drivers do not pass it).
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** Who is linked is computed by the drivers (`HPC_single_run.py:1341-1342`, `HPC_main_sweep.py:1140-1141`), outside this scope: from StoA_j after the contact gate.

### AIC-PHIDX -- Start on a cycle at the own phase

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_ics`, lines 1782-1787
- **4. Form:** Python statements
- **5. Code:**

```
        m = linked == flag
        if st['cycle'] is not None:
            cyc = st['cycle']
            idx = np.minimum((phases[m] * len(cyc)).astype(np.int64), len(cyc) - 1)
            for j, k in enumerate(('Gamma_A', 'I', 'C', 'h')):
                ics[k][m] = cyc[idx, j]
```

- **6. Rule as implemented:** index = min(floor(phase_a * n), n - 1), n = length of the cycle; (Gamma_A, I, C, h)(0) = cycle[index].
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** the driven state of that kind of astrocyte is a cycle.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-FIXPT -- Start at the common state

- **3. Place:** `ASD_fun_BD_cpp.py`, `astro_driven_ics`, lines 1788-1790
- **4. Form:** Python statements
- **5. Code:**

```
        else:
            for k in ('Gamma_A', 'I', 'C', 'h'):
                ics[k][m] = st[k]
```

- **6. Rule as implemented:** every astrocyte of that kind starts exactly at the state returned; no jitter.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1344` and `HPC_main_sweep.py:1254` call `astro_driven_ics(...)`, which calls `astro_driven_state`, inside `mode == 'Full'`.
- **9. Conditions:** no cycle was found for that kind.
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-GLREF -- Release units start refractory

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, lines 2214
- **4. Form:** Python statements
- **5. Code:**

```
    Glio_release.not_refractory = False
```

- **6. Rule as implemented:** not_refractory(0) = False: a release needs C to be at or below C_Theta first.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** none
- **10. Existing label:** `ASTRO_IC_SCHEME`
- **11. Notes:** none

### AIC-GA0 -- Initial gliotransmitter

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, lines 2208
- **4. Form:** Python statements
- **5. Code:**

```
    Glio_release.G_A = 0.0 * mole
```

- **6. Rule as implemented:** G_A(0) = 0 mole.
- **7. Stated in:** `specs/SPEC.md` Block 13; docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** replaced by AIC-XARND if `ics == 'rand'`.
- **10. Existing label:** none
- **11. Notes:** none

### AIC-XAJIT -- Initial gliotransmitter reserve with jitter

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `ics == 'jitter'`, lines 2223-2228
- **4. Form:** Python statements
- **5. Code:**

```
    if ics == 'jitter':
        rng_ic = np.random.default_rng(
            None if seed_astro is None else seed_astro + 1
        )
        # ±5% around the full reserve x_A = 1
        Glio_release.x_A = 1.0 - 0.05 * rng_ic.random(N_astro)
```

- **6. Rule as implemented:** x_A(0) = 1 - 0.05 u, u ~ U[0,1) per unit, from `default_rng(seed_astro + 1)`; so x_A(0) in (0.95, 1].
- **7. Stated in:** docs/project/ANN_model_dossier/04_astrocyte_gliotransmission_SIC.md section 5
- **8. Reached:** Full only. Call chain: `HPC_single_run.py:1228` and `HPC_main_sweep.py:1123` call `Gliotransmission(Na, Astro, ics='jitter', seed_astro=seed_ic_astro)` inside `mode == 'Full'`.
- **9. Conditions:** `ics`: 'jitter' (default, main path).
- **10. Existing label:** none
- **11. Notes:** The docstring (line 2174) and the comment (line 2227) say "+-5 %" around 1; the code only lowers it.

### AIC-XARND -- Legacy random start of the release units

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `ics == 'rand'`, lines 2229-2232
- **4. Form:** a statement of a Brian2 code string (string assignments)
- **5. Code:**

```
    elif ics == 'rand':
        # Legacy dormant branch — fixed (was: 'synapses' undefined). Report 3 §B.2.
        Glio_release.x_A = 'rand()'
        Glio_release.G_A = '1.2 * rho_e * G_T * rand()'
```

- **6. Rule as implemented:** x_A(0) ~ U[0,1); G_A(0) = 1.2 * rho_e * G_T * U[0,1).
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `ics='steady'` (astrocytes) and `ics='jitter'` (release units).
- **9. Conditions:** `ics == 'rand'`
- **10. Existing label:** none
- **11. Notes:** none

### AIC-XAONE -- Full initial reserve

- **3. Place:** `ASD_fun_BD_cpp.py`, `Gliotransmission`, `else`, lines 2233-2234
- **4. Form:** Python statements
- **5. Code:**

```
    else:
        Glio_release.x_A = 1.0
```

- **6. Rule as implemented:** x_A(0) = 1.
- **7. Stated in:** not found
- **8. Reached:** not called from the main path. Checked: both drivers pass `ics='steady'` (astrocytes) and `ics='jitter'` (release units).
- **9. Conditions:** any other `ics` (None)
- **10. Existing label:** none
- **11. Notes:** none

## Parameter tables

| Lines | Content |
|---|---|
| 590-654 | `get_Astroparam`: constants common to both sets. Read by no equation: `f_in`, `f_c`, `kappa_delta`; key `gj_max_dist` not read either |
| 656-669 | `get_Astroparam`: the two calcium sets. AM: K_P 0.1, O_delta 0.01, I_bias 0.8; FM: K_P 0.05, O_delta 0.05, I_bias 1.0; Omega_5P 0.1 in both |
| 907-917 | `get_SICparam`: six constants of the SIC; keyword arguments override them |
| 2029-2037 | `Astrocyte_Group`: per-astrocyte copies of the constants; the drivers overwrite them through `run_args` |
| 2114-2117 | `Astrocytic` branch: constants of the external stimulation |
| 2219-2221 | `Gliotransmission`: per-unit copies of C_Theta, U_A, G_T; the drivers overwrite them |

The selection between the two calcium sets (lines 656-669) is listed under Switches and has no unit, following the rule that values are not units.

## Switches

| Switch | Where | Default | What each value does | Units |
|---|---|---|---|---|
| `oscillations` (drivers: `--astro_set`) | lines 569-570, 583, 656-669; `Astrocyte_Group`, `astro_driven_state`, `astro_driven_ics` | 'FM' (library and drivers) | FM: K_P 0.05 umole, O_delta 0.05 umole/s; AM: K_P 0.1, O_delta 0.01. I_bias also differs (1.0 / 0.8), read only with the exogenous flux and overwritten per run on the main path | AST-CA, AST-IP3 and their copies AIC-Q*, AIC-D* |
| `exo_flux` (drivers: `--astro_exo_flux off/on`) | lines 571, 1944-1953, 1694-1698, 2032-2033 | False / off | True adds the flux toward I_bias to dI/dt and the variable I_bias; False removes both | AST-EXO, AST-IP3, AIC-DEXO, AIC-DIP3 |
| `ics` of `Astrocyte_Group` | 2040-2064 | 'steady' | 'steady': AIC-STEAD; 'rand': AIC-RAND; None: zeros | AIC-STEAD, AIC-JIT, AIC-Q*, AIC-RAND |
| `ics` of `Gliotransmission` | 2223-2234 | 'jitter' | 'jitter': AIC-XAJIT; 'rand': AIC-XARND; other: x_A = 1 | AIC-XAJIT, AIC-XARND, AIC-XAONE, AIC-GA0 |
| `astro_ic` of `HPC_single_run.build_and_run` (driver, outside this scope) | `HPC_single_run.py:1340` | 'driven' | 'driven': the driven state replaces the build-time start; 'quiescent': the start of AIC-STEAD stays. The sweep has no such option and always uses the driven start | AIC-D*, AIC-LINK, AIC-PHASE, AIC-PHIDX, AIC-FIXPT against AIC-STEAD, AIC-Q* |
| `sic` of `HPC_single_run.build_and_run` (driver, outside this scope) | `HPC_single_run.py:1240` | None (on in Full mode) | False: no SIC group is built | CPL-SIC* |
| `Simulated_network` of `Astrocyte_Group` | 2109-2159 | no default ('Full' on the main path) | 'Astrocytic' adds the external stimulation; any other value adds nothing | AST-ST* |
| `connections` | 2096-2107, 2300-2344 | None in `Astrocyte_Group`; required in `Synapse_to_astro` | list: given pairs; True: built from the positions; None: no gap junction | AST-GJLNK, AST-GJDST, AST-GJVOR, CPL-SALNK, CPL-SANEA, CPL-SADST |
| `topology_mode` | 1841-1885, 2301-2333 | 'distance' in the three library functions; the drivers' `--topology_mode` defaults to 'wallach' and acts in `build_topology`, not here | 'wallach' or 'distance' rule; read here only with `connections is True` | AST-GJDST, AST-GJVOR, CPL-SANEA, CPL-SADST |
| Brian2 device | 2420-2432 | cpp_standalone in the drivers | cpp_standalone: C++ median; runtime with numpy: NumPy median | CPL-MEDC, CPL-MEDN |
| `params` of `Astro_to_Neuron_SIC` | 2493 | None | None: `get_SICparam()`; otherwise the given constants | CPL-SICX, CPL-SICR |

No environment variable is read in this scope.

## Duplicates

The equations of the single astrocyte are written three times in this file:

| Equation | Live (Brian2) | Driven state | Quiescent state |
|---|---|---|---|
| receptors | AST-GAMMA | AIC-DGAMA | AIC-QGAMA (set to 0) |
| glutamate drive | CPL-SPILL | AIC-DDRV | absent |
| IP3 | AST-IP3 | AIC-DIP3 | AIC-QIP3 |
| exogenous flux | AST-EXO | AIC-DEXO | absent |
| calcium | AST-CA | AIC-DCA | AIC-QCA |
| gate h | AST-HGATE | AIC-DHGAT | AIC-QHGAT |
| m_inf | AST-MINF | AIC-DMINF | AIC-QMINF |
| h_inf | AST-HINF | AIC-DHINF | AIC-QHINF |
| tau_h | AST-TAUH | AIC-DTAUH | AIC-QTAUH |
| Q_2 | AST-Q2 | AIC-DQ2 | AIC-QQ2 |
| gap-junction flux | AST-GJFLX | absent | absent |
| constants without units | -- | AIC-DUNIT | AIC-QUNIT |

Other duplicates:

- The sigmoid of the IP3 difference: AST-GJFLX, AST-EXO, AIC-DEXO.
- The median: CPL-MEDC (C++) and CPL-MEDN (NumPy).
- The threshold-and-refractory pair "one event per upward crossing": AST-EVTH with AST-EVRF, and GLT-THR with GLT-RFR (other threshold).
- The distance rule of the gap junctions (AST-GJDST) and the Gaussian rule of the synapse links (CPL-SADST) are written again in `HPC_single_run.build_topology`, about lines 848-858 and 870-889; that is where the main path runs them, with `--topology_mode distance`.
- The SIC equations are written again in `smoke_test_sic.py` (from line 116) and in the dossier script `check_model_numbers.py` (section C), as independent checks.
- Other copies of the file, not read in full: `hpc/Phenomenological_finalv1/Giulia/ASD_fun_BD_cpp.py` and `hpc/ASD_fun_BD_cpp.py` hold the astrocyte and release equations, with `Y_extra` as a sum (`Y_extra_post = Y_A_pre`, lines 1986 and 1833) instead of the median. Older versions (`ASN_fun*.py`, `Single_Astro.py`) define the same functions.

## Not reached

Not called from `HPC_single_run.py` or `HPC_main_sweep.py`, in either mode:

- AST-GJDST: Gap-junction rule by distance
- AST-GJVOR: Gap-junction rule by joint Voronoi adjacency
- AST-STPOI: External stimulation: Poisson input
- AST-STDEC: External stimulation: glutamate decay
- AST-STSUM: External stimulation: sum onto the astrocyte
- AST-STINC: External stimulation: increment at an input event
- AST-STNUM: External stimulation: numerical scheme
- AST-STLNK: External stimulation: choice of the stimulated cells
- CPL-MEDN: Median of the linked synapses, NumPy version
- CPL-SANEA: Synapse-to-astrocyte rule: nearest astrocyte
- CPL-SADST: Synapse-to-astrocyte rule: Gaussian probability of distance
- AIC-RAND: Legacy random start of the astrocytes
- AIC-XARND: Legacy random start of the release units
- AIC-XAONE: Full initial reserve

Reached only when an option is changed: AST-EXO (and the flux in AIC-DEXO).

Executed in mode Full, with values that are then overwritten: AST-POS, AIC-QUNIT, AIC-QMINF, AIC-QQ2, AIC-QHINF, AIC-QTAUH, AIC-QGAMA, AIC-QIP3, AIC-QCA, AIC-QHGAT, AIC-QINT, AIC-STEAD, AIC-JIT.

## Plumbing ranges

Blank lines between ranges are not listed.

| Lines | What |
|---|---|
| 560-570 | comment; names and default of the calcium set (see Switches) |
| 571 | default of the exogenous flux (see Switches) |
| 574-580 | validation (refuses a non-bool) |
| 583-588 | signature, validation (`**kwargs` is accepted and ignored) |
| 670-675 | return |
| 888 | label `SIC_SCHEME` |
| 889-906 | signature, docstring |
| 918-925 | blank and the comment of the next section (async receptors, not in this scope) |
| 1528-1553 | signature, docstring |
| 1555 | comment |
| 1577-1580 | signature and unpacking of `rhs`, comment |
| 1585 | blank |
| 1587-1592 | comment |
| 1604 | comment |
| 1617-1622 | comment, label `ASTRO_IC_SCHEME` |
| 1624-1625 | comment |
| 1630-1631 | signature |
| 1648-1676 | comment, signature, docstring, import |
| 1684-1685 | validation |
| 1688-1689 | signature and unpacking of `rhs` |
| 1709-1710 | error check |
| 1715 | initialisation |
| 1725-1726 | error check |
| 1728-1731 | error check, return (C_min, C_max: diagnostics that the drivers discard) |
| 1734-1737 | signature, docstring |
| 1742-1746 | signature, docstring |
| 1751-1774 | signature, docstring, validation |
| 1780-1781 | allocation, loop |
| 1791 | return |
| 1794-1836 | signature, docstring |
| 1881-1885 | error |
| 1888-1943 | signature, docstring |
| 1955-1956 | opening of the equations string, comment |
| 1959-1960 | comment |
| 1965 | comment |
| 1967-1969 | comment |
| 1977-1980 | comment, declaration of `Y_bias` |
| 1982-2003 | declarations of positions and per-astrocyte constants |
| 2004-2006 | blank |
| 2008-2010 | comment |
| 2017-2020 | comment |
| 2022-2028 | comment |
| 2039 | comment |
| 2058-2066 | progress message, comment |
| 2070-2074 | comment, opening of a string |
| 2078 | end of a string |
| 2086-2095 | comment |
| 2109 | branch on the mode (see Switches) |
| 2112-2113 | comment |
| 2118-2120 | comment |
| 2124-2126 | opening of a string |
| 2130 | end of a string |
| 2139-2141 | blank |
| 2145 | comment |
| 2156-2159 | return |
| 2163 | comment |
| 2164-2182 | signature, docstring, comment |
| 2186-2193 | declarations of the per-unit constants, opening of a string |
| 2196 | end of a string |
| 2207 | comment |
| 2210-2213 | comment |
| 2216-2218 | comment |
| 2236 | return |
| 2239 | comment |
| 2241-2293 | signature, docstring, comment |
| 2294-2297 | creation of the link object (no model) |
| 2299-2300 | comment, branch |
| 2329-2333 | error |
| 2340-2347 | error, comment |
| 2351 | return |
| 2354-2364 | comment |
| 2403-2413 | signature, docstring |
| 2436-2443 | signature, docstring |
| 2445-2446 | opening of a string, comment |
| 2448 | end of a string |
| 2456 | return |
| 2459-2483 | signature, docstring, validation |
| 2486-2492 | validation |
| 2499 | end of a string |
| 2507-2514 | return, heading of the next section |

## Open questions

1. Should the two calcium sets (lines 656-669) and the constants of the SIC (907-917) have a code of their own? They hold values only, so here they are parameter tables; but a change of set changes the results.
2. Line 1957 is shared by AST-GAMMA and CPL-SPILL (the coupling term is part of a differential equation). To keep one unit per line, CPL-SPILL would have to be merged into AST-GAMMA.
3. The ten equations of the astrocyte have up to two copies each, and here every copy has a code. The alternative is one code per equation, attached to all its copies.
4. Doubtful units: AST-GJNUM, CPL-ASNUM, AIC-QUNIT, AIC-DUNIT.
5. The order of operations inside a step is not written in the code; it follows from Brian2's defaults and the object names. It was read from a small runtime network, not from the cpp_standalone build of the pipeline. Whether it needs a unit of its own at the level of the whole network is for whoever holds the drivers' scope.
6. `ASTRO_IC_SCHEME` is still 'driven-v1-2026-11-04', although the driven state has since then gained the options `oscillations` and `exo_flux` (Block 29). Those are recorded separately as `astro_set` and `astro_exo_flux`.
