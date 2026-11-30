"""Standalone check (not pipeline code): compare the Jahr-Stevens Mg2+ block used in
Block 12, B(V) = 1 / (1 + [Mg]_o * exp(-0.062 V/mV) / 3.57 mM), with
(a) the Mg2+ IC50(V) of recombinant NR1/2A and NR1/2D receptors (Qian et al. 2005, Table 1,
    as quoted from the full text), and
(b) the SIC amplitude change on depolarisation from -85 to -65 mV in 1 mM Mg2+
    (D'Ascenzo et al. 2007, as quoted from the full text).
"""
import numpy as np

K_MG_MM = 3.57      # mM, Jahr-Stevens constant as used in Block 12
A_PER_MV = 0.062    # 1/mV
E_NMDA_MV = 0.0     # mV, reversal used in Block 12

def block_factor(v_mv, mg_mm):
    """Fraction of NMDA conductance unblocked at voltage v_mv and [Mg2+]_o = mg_mm."""
    return 1.0 / (1.0 + mg_mm * np.exp(-A_PER_MV * v_mv) / K_MG_MM)

def ic50_js_um(v_mv):
    """[Mg2+]_o (uM) giving 50 % block under the Jahr-Stevens form: B = 1/2."""
    return 1e3 * K_MG_MM * np.exp(A_PER_MV * v_mv)

# (a) Qian et al. 2005 Table 1, IC50 in uM (NR1/2A, NR1/2D)
qian = {-15: (1780, 13500), -25: (773, 5790), -35: (388, 2220), -45: (198, 863),
        -55: (106, 425), -65: (40, 191), -75: (18.4, 104), -85: (11.8, 60),
        -95: (8.1, 34.4), -105: (4.8, 24.7), -115: (3.1, 17.2)}
print("V (mV) | IC50 JS (uM) | NR1/2A (uM) | NR1/2D (uM) | JS/2A | 2D/JS")
for v, (a, d) in sorted(qian.items()):
    js = ic50_js_um(v)
    print(f"{v:6d} | {js:12.1f} | {a:11.1f} | {d:11.1f} | {js/a:5.2f} | {d/js:5.2f}")

# (b) D'Ascenzo et al. 2007: -42.0 pA at -85 mV -> -73.7 pA at -65 mV (n = 19), 1 mM Mg2+
mg = 1.0
i_ratio_js = (block_factor(-65, mg) * (-65 - E_NMDA_MV)) / (block_factor(-85, mg) * (-85 - E_NMDA_MV))
i_ratio_obs = 73.7 / 42.0
print(f"\nB(-85 mV, 1 mM) = {block_factor(-85, mg):.4f}, B(-65 mV, 1 mM) = {block_factor(-65, mg):.4f}")
print(f"I(-65)/I(-85): Jahr-Stevens prediction {i_ratio_js:.2f}, observed {i_ratio_obs:.2f}")
# Mg2+ at which the J-S form would give the observed ratio (block weaker -> smaller ratio)
for mg_try in (1.0, 0.5, 0.2, 0.1, 0.05):
    r = (block_factor(-65, mg_try) * 65) / (block_factor(-85, mg_try) * 85)
    print(f"  J-S ratio with effective [Mg] = {mg_try:4.2f} mM: {r:.2f}")
