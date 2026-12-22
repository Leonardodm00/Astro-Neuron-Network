Snapshot of 2026-12-18, of the four campaigns that ran. The prior tables of GiuliaGate and LindaColloDUP_Full were changed on 2026-12-22 for their next campaigns (I_bias fixed, O_N on [0.001, 0.1]; D-039); this table was not regenerated.

| axis | unit | GiuliaGate `cadex_hhgap_clamp_v1` (Full) | `lcdup15_rho1300_neur_n01` (Neuronal) | `lcdup15_rho1300_neur_n02` (Neuronal) | `lcdup15_rho1700_full_f01` (Full) |
|---|---|---|---|---|---|
| Sigma | mV | free [2, 10] lin | free [3, 15] lin | free [1, 15] lin | free [1, 15] lin |
| gbarA | nS | fixed 0.9 | free [0.01, 10] log | free [0.01, 10] log | free [0.01, 10] log |
| delta_gA | nS | fixed 0.135 | free [0.005, 10] log | free [0.005, 30] log | free [0.005, 30] log |
| tauA | ms | fixed 200 | free [10, 2000] log | free [3, 20000] log | free [3, 20000] log |
| VA | mV | fixed -48 | fixed -48 | fixed -48 | fixed -48 |
| DeltaA | mV | fixed 5 | fixed 5 | fixed 5 | fixed 5 |
| VR | mV | fixed -58.2 | fixed -58.2 | fixed -58.2 | fixed -58.2 |
| I_inj | pA | fixed 4 | fixed 4 | fixed 4 | fixed 4 |
| Cm | pF | fixed 17.25 | fixed 17.25 | fixed 17.25 | fixed 17.25 |
| DeltaT | mV | fixed 2 | fixed 2 | fixed 2 | fixed 2 |
| VT | mV | fixed -51 | fixed -51 | fixed -51 | fixed -51 |
| gL | nS | fixed 1.15 | fixed 1.15 | fixed 1.15 | fixed 1.15 |
| EC50_ampa | mmole | fixed 8.6 | fixed 8.6 | fixed 8.6 | fixed 8.6 |
| EC50_nmda | mmole | fixed 3 | fixed 3 | fixed 3 | fixed 3 |
| U_0_ar | 1 | fixed 0.003 | free [0.0001, 0.05] log | free [0.0001, 0.05] log | free [0.0001, 0.05] log |
| U_max | 1/ms | fixed 0.5 | free [0.1, 1] log | free [0.1, 1] log | free [0.1, 1] log |
| U_0_sr | 1 | free [0.01, 0.7] log | free [0.1, 1] log | free [0.01, 0.7] log | free [0.01, 1] log |
| Omega_f_sr | 1/s | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.1, 4.5] log |
| Omega_f_ar | 1/s | fixed 1.42857 | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.1, 4.5] log |
| Omega_d | 1/s | free [0.1, 4.5] log | free [0.1, 4.5] log | free [0.02, 4.5] log | free [0.02, 4.5] log |
| alpha_syn | 1 | free [0.1, 1] log | not read (no astrocytes) | not read (no astrocytes) | free [0.1, 1] log |
| g_ampa | nS | free [0.05, 10] log | free [0.01, 10] log | free [0.01, 10] log | free [0.01, 20] log |
| g_nmda | nS | free [0.05, 10] log | free [0.01, 10] log | free [0.01, 30] log | free [0.01, 20] log |
| x0 | 1 | free [0.05, 0.5] log | free [0.05, 0.5] log | free [0.05, 0.5] log | free [0.05, 0.5] log |
| O_G | 1/(uM*s) | free [0.1, 10] log | not read (no astrocytes) | not read (no astrocytes) | free [0.1, 10] log |
| Omega_G | 1/s | free [0.001, 0.1] log | not read (no astrocytes) | not read (no astrocytes) | free [0.001, 0.1] log |
| O_beta | uM/s | fixed 1 | not read (no astrocytes) | not read (no astrocytes) | fixed 1 |
| O_3K | uM/s | fixed 4.5 | not read (no astrocytes) | not read (no astrocytes) | fixed 4.5 |
| Omega_5P | 1/s | fixed 0.1 | not read (no astrocytes) | not read (no astrocytes) | fixed 0.1 |
| I_bias | uM | free [0.3, 1] lin | not read (no astrocytes) | not read (no astrocytes) | free [0.3, 1] lin |
| F | uM/s | free [0.1, 10] log | not read (no astrocytes) | not read (no astrocytes) | free [0.1, 10] log |
| I_Theta | uM | fixed 0.3 | not read (no astrocytes) | not read (no astrocytes) | fixed 0.3 |
| omega_I | uM | fixed 0.05 | not read (no astrocytes) | not read (no astrocytes) | fixed 0.05 |
| C_Theta | uM | fixed 0.5 | not read (no astrocytes) | not read (no astrocytes) | fixed 0.5 |
| U_A | 1 | free [0.1, 0.9] lin | not read (no astrocytes) | not read (no astrocytes) | free [0.1, 0.9] lin |
| G_T | mM | free [50, 1000] log | not read (no astrocytes) | not read (no astrocytes) | free [50, 1000] log |
| O_N | 1/(uM*s) | free [0.0001, 1] log | not read (no astrocytes) | not read (no astrocytes) | free [0.0001, 1] log |
| g_sic | nS | free [4, 400] log | not read (no astrocytes) | not read (no astrocytes) | free [4, 400] log |
| conn_prob | 1 | free [0.05, 0.4] lin | free [0.01, 0.4] lin | free [0.01, 0.4] lin | free [0.01, 0.4] lin |
| stoa_gate_p | 1 | free [0.2, 1] lin | not read (no astrocytes) | not read (no astrocytes) | free [0.2, 1] lin |
