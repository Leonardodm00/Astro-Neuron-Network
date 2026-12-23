"""check_ec50_dose_response.py

Standalone check (not pipeline code) for the referee's point W5, synaptic part:
what the model's EC50_ampa and EC50_nmda are, and how they compare with numbers
read in full texts (sources named at each config entry).

Deterministic: no random numbers. Run:  python check_ec50_dose_response.py
Writes check_ec50_dose_response_results.json in the working directory.

Sections
  A  the model's Hill kick per quantum (code read at main 603f396)
  B  NMDA receptor: binding of two glutamate molecules during a brief transient,
     with the rate constants of Clements et al. 1992; oracle = their 97 %
  C  AMPA receptor: the half-activation dose implied by measured activation
     per quantum (Liu, Choi & Tsien 1999; Diamond & Jahr 1997)
  D  NMDA receptor: the half-activation dose implied by the one- and
     two-vesicle opening probabilities of Santucci & Raghavachari 2008
  E  an equilibrium EC50 put literally into the model's instantaneous kick
  F  the constants from their source: Pankratov & Krishtal 2003, Eq. 3 and
     legend of Fig. 6 (half-maximal doses in molecules), read 2026-12-22
  G  NMDA receptor: two releases 10 ms apart in the model against the
     response linearity measured by Mainen, Malinow & Svoboda 1999
  H  AMPA receptor: the half-activation dose implied by the Monte Carlo model
     of Raghavachari & Lisman 2004 (channels open per vesicle, summation)
  I  candidate fixed values: summation of k vesicles at one synapse against
     the release sites per synapse of neocortical layer 2/3 connections
     (Holler et al., preprint of 2019), and the NMDA read-outs of section G
"""
from dataclasses import dataclass, asdict
import json
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


@dataclass(frozen=True)
class Config:
    # --- model, hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py at 603f396 ---
    kappa_mM: float = 2.5          # Y_S jump per vesicle, rho*C_ves = 0.005*500 mM
    ec50_ampa_mM: float = 8.6      # EC50_ampa
    ec50_nmda_mM: float = 3.0      # EC50_nmda
    n_ampa: float = 1.4
    n_nmda: float = 1.9
    tau_ys_ms: float = 2.0         # 1/Omega_c, Omega_c = 500 /s
    # --- NMDA receptor binding, Clements et al. 1992 (their ref. 15) ---
    kon_per_uM_s: float = 5.0      # per site
    koff_per_s: float = 5.0        # per site
    # --- cleft transients, C(t) = C0*exp(-t/tau) ---
    clements_c0_mM: float = 1.1    # Clements et al. 1992
    clements_tau_ms: float = 1.2
    dj_c0_mM: float = 1.5          # Diamond & Jahr 1997, single exponential
    dj_tau_ms: float = 0.4
    oracle_double_bound: float = 0.97   # Clements et al. 1992, one vesicle
    # --- AMPA activation by one quantum, fraction of the saturating response ---
    f_liu: float = 0.41            # Liu, Choi & Tsien 1999: median mEPSC / max I_glu
    dj_open_at_peak: float = 0.39  # Diamond & Jahr 1997, modelled mEPSC peak
    dj_max_po: float = 0.57        # Diamond & Jahr 1997, measured max Po
    # --- NMDA opening probability per release, Santucci & Raghavachari 2008 ---
    p1_2a: float = 0.73
    p2_2a: float = 0.87
    p1_2b: float = 0.25
    p2_2b: float = 0.52
    # --- EC50 from concentration steps (not brief synaptic transients) ---
    ampa_ec50_uM: float = 482.0    # Patneau & Mayer 1990 as listed in Diamond & Jahr 1997, Table 2
    nmda_ec50_uM: tuple = (0.9, 7.7)   # Hansen et al. 2021, Table 1, GluN1/2A and GluN1/2B
    # --- Pankratov & Krishtal 2003, legend of Fig. 6 (extrasynaptic receptors
    #     at relative density 0.01, D = 0.3 um2/ms, as printed in the figure) ---
    pk_btot_mM: tuple = (0.5, 1.0, 2.5)             # transporter concentration
    pk_ec50_ampa_molecules: tuple = (10300.0, 18700.0, 25600.0)
    pk_ec50_nmda_molecules: tuple = (3580.0, 4640.0, 8030.0)
    pk_molecules_per_vesicle: float = 3000.0        # their Fig. 6 C, D
    pk_cleft_radius_nm: float = 100.0
    pk_cleft_height_nm: float = 20.0
    # --- model kinetics used in section G (ASD_fun_BD_cpp.py at 603f396) ---
    tau_decay_nmda_ms: float = 100.0
    tau_rise_nmda_ms: float = 2.0
    # --- Mainen, Malinow & Svoboda 1999: second release 10 ms after the first ---
    mainen_isi_ms: float = 10.0
    mainen_linearity: float = 0.80                  # (r11 - r1)/r1
    mainen_linearity_sem: float = 0.08
    mainen_windows_ms: tuple = (75.0, 100.0)        # read-out times for the integrated influx
    # --- Raghavachari & Lisman 2004 (vesicle of 2000 molecules, 100 receptors) ---
    rl_open_at_peak: tuple = (15.0, 20.0)
    rl_receptors: float = 100.0
    rl_max_po: float = 0.85
    rl_peaks_two_pA: tuple = (10.6, 20.8)
    rl_peaks_three_pA: tuple = (10.6, 19.8, 28.1)
    # --- Holler et al. (bioRxiv 2019.12.13.875971, the preprint of Nature 591:111):
    #     release sites per anatomical synapse, layer 2/3 pyramidal pairs ---
    holler_sites_per_synapse_mean: float = 4.3
    holler_sites_per_synapse_lower: float = 2.6
    # --- candidate fixed values compared in section I (mM, model units) ---
    # 6.4 and 3.87 are the values fixed by the author on 2026-12-23 (decision D-046)
    cand_ampa_mM: tuple = (8.6, 6.4, 3.24)
    cand_nmda_mM: tuple = (3.0, 3.87)
    # --- numerics ---
    t_end_ms: float = 30.0
    rtol: float = 1e-9
    atol: float = 1e-12


def hill(y_over_ec50, n):
    """Hill activation y^n / (1 + y^n), y = dose / half-activation dose [1]."""
    z = np.power(y_over_ec50, n)
    return z / (1.0 + z)


def max_double_bound(c0_mM, tau_ms, cfg, koff_per_s=None):
    """Peak fraction of receptors with both sites occupied.

    Scheme R <-> AR <-> A2R, two equal independent sites: rates 2*kon*C, kon*C
    forward, koff, 2*koff backward. C(t) = c0*exp(-t/tau), receptors start free.
    koff_per_s overrides cfg.koff_per_s (0 switches unbinding off, for the
    comparison with the analytic solution). Units inside: ms and mM.
    """
    kon = cfg.kon_per_uM_s * 1e3 / 1e3     # /uM/s -> /mM/ms : *1e3 (uM->mM), /1e3 (s->ms)
    koff = (cfg.koff_per_s if koff_per_s is None else koff_per_s) / 1e3   # /s -> /ms

    def rhs(t, y):
        c = c0_mM * math.exp(-t / tau_ms)
        r, ar, a2r = y
        return [-2 * kon * c * r + koff * ar,
                2 * kon * c * r - koff * ar - kon * c * ar + 2 * koff * a2r,
                kon * c * ar - 2 * koff * a2r]

    sol = solve_ivp(rhs, (0.0, cfg.t_end_ms), [1.0, 0.0, 0.0], method="LSODA",
                    rtol=cfg.rtol, atol=cfg.atol, dense_output=True)
    t = np.linspace(0.0, cfg.t_end_ms, 6001)
    return float(sol.sol(t)[2].max())


def half_dose_c0(tau_ms, cfg, koff_per_s=None):
    """Peak concentration c0 [mM] at which the peak doubly-bound fraction is 0.5."""
    return brentq(lambda c0: max_double_bound(c0, tau_ms, cfg, koff_per_s) - 0.5,
                  1e-4, 50.0, xtol=1e-10, rtol=1e-12)


def half_dose_c0_no_unbinding(tau_ms, cfg):
    """Same, analytic, for koff = 0: each site is then occupied with probability
    1 - exp(-kon * integral of C), and the integral over 0..t_end of
    c0*exp(-t/tau) is c0*tau*(1 - exp(-t_end/tau)); solve the square = 0.5."""
    kon = cfg.kon_per_uM_s             # /mM/ms numerically equal to /uM/s
    delivered = tau_ms * (1.0 - math.exp(-cfg.t_end_ms / tau_ms))
    return -math.log(1.0 - math.sqrt(0.5)) / (kon * delivered)


def q50_from_fraction(f, n):
    """Half-activation dose in vesicles if one vesicle gives Hill activation f."""
    return (f / (1.0 - f)) ** (-1.0 / n)


def q50_from_ratio(ratio_k_over_one, n, k=2.0):
    """Half-activation dose in vesicles from H(k vesicles)/H(1 vesicle)."""
    a = k ** n
    x = (a - ratio_k_over_one) / (a * (ratio_k_over_one - 1.0))   # x = (1/q50)^n
    return x ** (-1.0 / n), x / (1.0 + x)


def ec50_proportional(k_vesicles, n, kappa_mM):
    """EC50 (model mM) at which k vesicles give exactly k times one vesicle."""
    a = k_vesicles ** n
    x = (a - k_vesicles) / (a * (k_vesicles - 1.0))      # x = (1/q50)^n
    return x ** (-1.0 / n) * kappa_mM


def cum_r(amplitude, t_since_kick_ms, tau_d, tau_r):
    """Integral over 0..t of the follower r(t) of one reservoir kick.

    Reservoir x(t) = amplitude*exp(-t/tau_d); dr/dt = (x - r)/tau_r, r(0) = 0,
    so r(t) = amplitude*tau_d/(tau_d - tau_r)*(exp(-t/tau_d) - exp(-t/tau_r)).
    """
    if t_since_kick_ms <= 0.0:
        return 0.0
    t = t_since_kick_ms
    return amplitude * tau_d / (tau_d - tau_r) * (
        tau_d * (1.0 - math.exp(-t / tau_d)) - tau_r * (1.0 - math.exp(-t / tau_r)))


def paired_release(ec50_nmda_mM, cfg):
    """Model response to two one-vesicle releases cfg.mainen_isi_ms apart.

    On-pre rule of the code: Y_S += kappa; x += H(Y_S)*(1 - x); between spikes
    Y_S decays with tau_ys, the reservoir x with tau_decay_nmda, and the open
    fraction r follows x with tau_rise_nmda. Returns the second response
    relative to the first, (r11 - r1)/r1, under four read-outs.
    """
    k, isi = cfg.kappa_mM, cfg.mainen_isi_ms
    td, tr = cfg.tau_decay_nmda_ms, cfg.tau_rise_nmda_ms
    x1 = float(hill(k / ec50_nmda_mM, cfg.n_nmda))                 # first increment
    x_before = x1 * math.exp(-isi / td)
    y_after = k * (1.0 + math.exp(-isi / cfg.tau_ys_ms))
    dx2 = float(hill(y_after / ec50_nmda_mM, cfg.n_nmda)) * (1.0 - x_before)   # second increment
    out = {"x1": x1, "dx2": dx2,
           "increment": dx2 / x1,                                   # second increment / first
           "fixed_time": dx2 * math.exp(isi / td) / x1}             # (x_pair - x_single)/x_single, t > isi
    for w in cfg.mainen_windows_ms:                                 # integrated open fraction up to w
        single = cum_r(x1, w, td, tr)
        pair = single + cum_r(dx2, w - isi, td, tr)
        out["integral_%dms" % w] = pair / single - 1.0
    return out


def paired_release_numeric(ec50_nmda_mM, cfg, window_ms):
    """Same integrated read-out by direct integration of the model's ODEs."""
    k, isi = cfg.kappa_mM, cfg.mainen_isi_ms
    td, tr, ty = cfg.tau_decay_nmda_ms, cfg.tau_rise_nmda_ms, cfg.tau_ys_ms

    def rhs(t, y):                      # y = [Y_S, x, r, integral of r]
        return [-y[0] / ty, -y[1] / td, (y[1] - y[2]) / tr, y[2]]

    def kick(y):
        y = list(y)
        y[0] += k
        y[1] += float(hill(y[0] / ec50_nmda_mM, cfg.n_nmda)) * (1.0 - y[1])
        return y

    def run(pair):
        y = kick([0.0, 0.0, 0.0, 0.0])
        if pair:
            y = solve_ivp(rhs, (0.0, isi), y, method="LSODA", rtol=1e-11, atol=1e-14).y[:, -1]
            y = kick(y)
            t0 = isi
        else:
            t0 = 0.0
        return solve_ivp(rhs, (t0, window_ms), y, method="LSODA", rtol=1e-11, atol=1e-14).y[3, -1]

    return run(True) / run(False) - 1.0


def main():
    cfg = Config()
    out = {"config": asdict(cfg)}
    k = cfg.kappa_mM

    # ---- A: the model -------------------------------------------------------
    a = {"q50_ampa_vesicles": cfg.ec50_ampa_mM / k, "q50_nmda_vesicles": cfg.ec50_nmda_mM / k}
    for q in (1, 2, 3):
        a["H_ampa_%dves" % q] = float(hill(q * k / cfg.ec50_ampa_mM, cfg.n_ampa))
        a["H_nmda_%dves" % q] = float(hill(q * k / cfg.ec50_nmda_mM, cfg.n_nmda))
    a["ratio_2over1_ampa"] = a["H_ampa_2ves"] / a["H_ampa_1ves"]
    a["ratio_2over1_nmda"] = a["H_nmda_2ves"] / a["H_nmda_1ves"]
    out["A_model"] = a

    # ---- B: NMDA binding during a brief transient --------------------------
    b = {}
    b["double_bound_clements"] = max_double_bound(cfg.clements_c0_mM, cfg.clements_tau_ms, cfg)
    b["double_bound_diamond_jahr"] = max_double_bound(cfg.dj_c0_mM, cfg.dj_tau_ms, cfg)
    b["double_bound_one_model_quantum"] = max_double_bound(k, cfg.tau_ys_ms, cfg)
    kd_uM = cfg.koff_per_s / cfg.kon_per_uM_s
    b["Kd_per_site_uM"] = kd_uM
    b["equilibrium_half_double_occupancy_uM"] = kd_uM / (1.0 / math.sqrt(0.5) - 1.0)
    b["half_dose"] = {}
    for tau in (0.1, cfg.dj_tau_ms, cfg.clements_tau_ms, cfg.tau_ys_ms):
        num = half_dose_c0(tau, cfg)
        ana = half_dose_c0_no_unbinding(tau, cfg)
        num0 = half_dose_c0(tau, cfg, koff_per_s=0.0)
        b["half_dose"]["tau_%.1f_ms" % tau] = {
            "c0_half_mM_numeric": num, "c0_half_mM_no_unbinding": ana,
            "c0_half_mM_numeric_koff0": num0,
            "no_unbinding_underestimates_by": 1.0 - ana / num,
            "exposure_half_mM_ms": num * tau,
            "ratio_to_equilibrium": num * 1e3 / b["equilibrium_half_double_occupancy_uM"]}
    b["model_ec50_nmda_over_binding_half_dose_at_tau_ys"] = (
        cfg.ec50_nmda_mM / b["half_dose"]["tau_%.1f_ms" % cfg.tau_ys_ms]["c0_half_mM_numeric"])
    out["B_nmda_binding"] = b

    # ---- C: AMPA, dose implied by measured activation per quantum -----------
    c = {}
    f_dj = cfg.dj_open_at_peak / cfg.dj_max_po
    c["f_diamond_jahr"] = f_dj
    h1_model = float(hill(k / cfg.ec50_ampa_mM, cfg.n_ampa))
    c["measured_over_model_liu"] = cfg.f_liu / h1_model
    c["measured_over_model_diamond_jahr"] = f_dj / h1_model
    for name, f in (("liu1999", cfg.f_liu), ("diamond_jahr1997", f_dj)):
        for n in (1.0, cfg.n_ampa, 1.6):
            q50 = q50_from_fraction(f, n)
            c["%s_n%.1f" % (name, n)] = {"q50_vesicles": q50, "ec50_model_units_mM": q50 * k}
    out["C_ampa_implied"] = c

    # ---- D: NMDA, dose implied by one- and two-vesicle opening probability ---
    d = {}
    for name, p1, p2 in (("NR2A", cfg.p1_2a, cfg.p2_2a), ("NR2B", cfg.p1_2b, cfg.p2_2b)):
        q50, h1 = q50_from_ratio(p2 / p1, cfg.n_nmda)
        d[name] = {"ratio_2over1": p2 / p1, "q50_vesicles": q50,
                   "ec50_model_units_mM": q50 * k, "H_one_vesicle": h1}
    out["D_nmda_implied"] = d

    # ---- E: equilibrium EC50 put into the instantaneous kick ----------------
    e = {"H_ampa_one_quantum": float(hill(k / (cfg.ampa_ec50_uM / 1e3), cfg.n_ampa)),
         "H_nmda_one_quantum": [float(hill(k / (v / 1e3), cfg.n_nmda)) for v in cfg.nmda_ec50_uM],
         "H_ampa_tenth_quantum": float(hill(0.1 * k / (cfg.ampa_ec50_uM / 1e3), cfg.n_ampa)),
         "H_nmda_tenth_quantum": [float(hill(0.1 * k / (v / 1e3), cfg.n_nmda)) for v in cfg.nmda_ec50_uM]}
    out["E_equilibrium_ec50_in_kick"] = e

    # ---- F: the constants from Pankratov & Krishtal 2003 ---------------------
    f = {"rows": []}
    vol_L = math.pi * (cfg.pk_cleft_radius_nm * 1e-9) ** 2 * (cfg.pk_cleft_height_nm * 1e-9) * 1e3
    avogadro = 6.02214076e23
    f["cleft_volume_L"] = vol_L
    f["mM_per_vesicle_in_cleft"] = cfg.pk_molecules_per_vesicle / (avogadro * vol_L) * 1e3
    for btot, ea, en in zip(cfg.pk_btot_mM, cfg.pk_ec50_ampa_molecules, cfg.pk_ec50_nmda_molecules):
        qa, qn = ea / cfg.pk_molecules_per_vesicle, en / cfg.pk_molecules_per_vesicle
        f["rows"].append({"btot_mM": btot,
                          "ampa_vesicles": qa, "nmda_vesicles": qn,
                          "ampa_model_mM": qa * k, "nmda_model_mM": qn * k,
                          "ampa_cleft_mM": ea / (avogadro * vol_L) * 1e3,
                          "nmda_cleft_mM": en / (avogadro * vol_L) * 1e3,
                          "ratio_ampa_over_nmda": ea / en})
    out["F_pankratov_krishtal"] = f

    # ---- G: two releases 10 ms apart, against Mainen et al. 1999 -----------
    g = {"occupancy_bound_mainen": 1.0 / (1.0 + cfg.mainen_linearity)}
    g["model_nominal"] = paired_release(cfg.ec50_nmda_mM, cfg)
    readouts = ["increment", "fixed_time"] + ["integral_%dms" % w for w in cfg.mainen_windows_ms]
    g["sem_from_measured"] = {
        ro: (cfg.mainen_linearity - g["model_nominal"][ro]) / cfg.mainen_linearity_sem for ro in readouts}
    g["implied_ec50_nmda_mM"] = {}
    for ro in readouts:
        row = {}
        for label, target in (("minus_1sem", cfg.mainen_linearity - cfg.mainen_linearity_sem),
                              ("mean", cfg.mainen_linearity),
                              ("plus_1sem", cfg.mainen_linearity + cfg.mainen_linearity_sem)):
            hi = paired_release(200.0, cfg)[ro]
            if hi <= target:
                row[label] = None            # this read-out cannot reach the target
            else:
                row[label] = brentq(lambda e: paired_release(e, cfg)[ro] - target, 0.2, 200.0,
                                    xtol=1e-10, rtol=1e-12)
        g["implied_ec50_nmda_mM"][ro] = row
    g["numeric_vs_closed_form"] = max(
        abs(paired_release_numeric(cfg.ec50_nmda_mM, cfg, w) - g["model_nominal"]["integral_%dms" % w])
        for w in cfg.mainen_windows_ms)
    out["G_mainen_paired_release"] = g

    # ---- H: AMPA, Raghavachari & Lisman 2004 -------------------------------
    h = {"from_open_fraction": [], "from_summation": []}
    for n_open in cfg.rl_open_at_peak:
        frac = n_open / (cfg.rl_receptors * cfg.rl_max_po)
        q50 = q50_from_fraction(frac, cfg.n_ampa)
        h["from_open_fraction"].append({"open": n_open, "fraction_of_saturation": frac,
                                        "q50_vesicles": q50, "ec50_model_units_mM": q50 * k})
    for label, kk, ratio in (
            ("two of two-peak fit", 2.0, cfg.rl_peaks_two_pA[1] / cfg.rl_peaks_two_pA[0]),
            ("two of three-peak fit", 2.0, cfg.rl_peaks_three_pA[1] / cfg.rl_peaks_three_pA[0]),
            ("three of three-peak fit", 3.0, cfg.rl_peaks_three_pA[2] / cfg.rl_peaks_three_pA[0])):
        q50, h1v = q50_from_ratio(ratio, cfg.n_ampa, kk)
        h["from_summation"].append({"case": label, "ratio": ratio, "q50_vesicles": q50,
                                    "ec50_model_units_mM": q50 * k, "H_one_vesicle": h1v})
    h["model_ratio_3over1_ampa"] = a["H_ampa_3ves"] / a["H_ampa_1ves"]
    out["H_raghavachari_lisman"] = h

    # ---- I: candidate fixed values ------------------------------------------
    ks = (2.0, cfg.holler_sites_per_synapse_lower, 3.0, 4.0, cfg.holler_sites_per_synapse_mean)
    i_sec = {"ampa": [], "nmda": [], "ampa_ec50_for_proportional_summation_mM": {
        "k_%.1f" % kk: ec50_proportional(kk, cfg.n_ampa, k) for kk in ks}}
    for ec_c in cfg.cand_ampa_mM:
        h1c = float(hill(k / ec_c, cfg.n_ampa))
        i_sec["ampa"].append({"ec50_mM": ec_c, "vesicles": ec_c / k, "H_one_vesicle": h1c,
                              "ratio_k_over_1": {"k_%.1f" % kk: float(hill(kk * k / ec_c, cfg.n_ampa)) / h1c for kk in ks},
                              "share_of_proportional": {"k_%.1f" % kk: float(hill(kk * k / ec_c, cfg.n_ampa)) / h1c / kk for kk in ks}})
    for ec_c in cfg.cand_nmda_mM:
        pr_c = paired_release(ec_c, cfg)
        i_sec["nmda"].append({"ec50_mM": ec_c, "vesicles": ec_c / k,
                              "H_1_2_3_vesicles": [float(hill(q * k / ec_c, cfg.n_nmda)) for q in (1, 2, 3)],
                              "second_over_first": {ro: pr_c[ro] for ro in readouts},
                              "sem_below_measured": {ro: (cfg.mainen_linearity - pr_c[ro]) / cfg.mainen_linearity_sem
                                                     for ro in readouts}})
    out["I_candidates"] = i_sec

    # ---- checks -------------------------------------------------------------
    checks = {}
    checks["B1 oracle: doubly bound at 1.1 mM, 1.2 ms within 0.02 of 0.97"] = (
        abs(b["double_bound_clements"] - cfg.oracle_double_bound) < 0.02)
    rel = [abs(v["c0_half_mM_numeric_koff0"] / v["c0_half_mM_no_unbinding"] - 1.0)
           for v in b["half_dose"].values()]
    out["B_nmda_binding"]["integrator_vs_analytic_koff0_max_rel_err"] = max(rel)
    checks["B3 integrator vs analytic solution, unbinding off, rel. err < 1e-4"] = max(rel) < 1e-4
    back = float(hill(k / c["liu1999_n%.1f" % cfg.n_ampa]["ec50_model_units_mM"], cfg.n_ampa))
    checks["C round trip: implied EC50 returns f = 0.41"] = abs(back - cfg.f_liu) < 1e-12
    h1 = float(hill(1.0 / d["NR2A"]["q50_vesicles"], cfg.n_nmda))
    h2 = float(hill(2.0 / d["NR2A"]["q50_vesicles"], cfg.n_nmda))
    checks["D round trip: implied q50 returns the NR2A ratio"] = (
        abs(h2 / h1 - cfg.p2_2a / cfg.p1_2a) < 1e-9)
    r0 = f["rows"][0]
    checks["F the code's constants are P&K's lowest-uptake doses x 2.5 mM/3000, within 1 %"] = (
        abs(r0["ampa_model_mM"] / cfg.ec50_ampa_mM - 1.0) < 0.01
        and abs(r0["nmda_model_mM"] / cfg.ec50_nmda_mM - 1.0) < 0.01)
    checks["G closed form vs direct integration of the model ODEs, abs. diff < 1e-6"] = (
        g["numeric_vs_closed_form"] < 1e-6)
    e_fix = g["implied_ec50_nmda_mM"]["fixed_time"]["mean"]
    checks["G round trip: implied EC50_nmda returns a linearity of 0.80"] = (
        abs(paired_release(e_fix, cfg)["fixed_time"] - cfg.mainen_linearity) < 1e-9)
    checks["H round trip: implied q50 returns the three-vesicle ratio"] = abs(
        float(hill(3.0 / h["from_summation"][2]["q50_vesicles"], cfg.n_ampa))
        / float(hill(1.0 / h["from_summation"][2]["q50_vesicles"], cfg.n_ampa))
        - h["from_summation"][2]["ratio"]) < 1e-9
    e3 = i_sec["ampa_ec50_for_proportional_summation_mM"]["k_3.0"]
    checks["I round trip: at the EC50 of proportional summation, three vesicles give 3 x one"] = abs(
        float(hill(3.0 * k / e3, cfg.n_ampa)) / float(hill(k / e3, cfg.n_ampa)) - 3.0) < 1e-9
    checks = {name: bool(ok) for name, ok in checks.items()}   # NumPy booleans are not JSON
    out["checks"] = checks

    def r(x, nd=3):
        return round(x, nd)

    print("A  model: half dose  AMPA %.2f ves, NMDA %.2f ves" % (a["q50_ampa_vesicles"], a["q50_nmda_vesicles"]))
    print("A  Hill kick, 1/2/3 vesicles  AMPA %s  NMDA %s" % (
        [r(a["H_ampa_%dves" % q]) for q in (1, 2, 3)], [r(a["H_nmda_%dves" % q]) for q in (1, 2, 3)]))
    print("A  ratio two/one vesicle  AMPA %.2f  NMDA %.2f" % (a["ratio_2over1_ampa"], a["ratio_2over1_nmda"]))
    print("B  doubly bound: Clements transient %.3f | Diamond-Jahr transient %.3f | one model quantum (2.5 mM, 2 ms) %.4f" % (
        b["double_bound_clements"], b["double_bound_diamond_jahr"], b["double_bound_one_model_quantum"]))
    print("B  equilibrium: Kd per site %.2f uM, half double occupancy at %.2f uM" % (
        b["Kd_per_site_uM"], b["equilibrium_half_double_occupancy_uM"]))
    for key, v in b["half_dose"].items():
        print("B  %-11s half dose c0 = %.4f mM, exposure %.3f mM*ms, %.0f x equilibrium; koff = 0 formula lower by %.1f %%" % (
            key, v["c0_half_mM_numeric"], v["exposure_half_mM_ms"], v["ratio_to_equilibrium"],
            100.0 * v["no_unbinding_underestimates_by"]))
    print("B  integrator vs analytic solution with unbinding off: max rel. err %.1e" % b["integrator_vs_analytic_koff0_max_rel_err"])
    print("B  model EC50_nmda / binding half dose at tau 2 ms = %.1f" % b["model_ec50_nmda_over_binding_half_dose_at_tau_ys"])
    print("C  Diamond-Jahr fraction of saturation = %.3f" % c["f_diamond_jahr"])
    print("C  measured activation per quantum over the model's 1-vesicle kick: Liu %.2f, Diamond-Jahr %.2f" % (
        c["measured_over_model_liu"], c["measured_over_model_diamond_jahr"]))
    for key, v in c.items():
        if isinstance(v, dict):
            print("C  %-22s q50 = %.2f ves -> EC50 %.2f mM (model units)" % (key, v["q50_vesicles"], v["ec50_model_units_mM"]))
    for key, v in d.items():
        print("D  %s ratio %.2f -> q50 = %.2f ves -> EC50 %.2f mM (model units), H(1 ves) = %.2f" % (
            key, v["ratio_2over1"], v["q50_vesicles"], v["ec50_model_units_mM"], v["H_one_vesicle"]))
    print("E  equilibrium EC50 in the kick, one quantum: AMPA %.3f, NMDA %s" % (
        e["H_ampa_one_quantum"], [round(x, 6) for x in e["H_nmda_one_quantum"]]))
    print("E  same, a tenth of a quantum:           AMPA %.3f, NMDA %s" % (
        e["H_ampa_tenth_quantum"], [round(x, 6) for x in e["H_nmda_tenth_quantum"]]))
    print("F  cleft volume %.3e L; one vesicle of %d molecules = %.2f mM there" % (
        f["cleft_volume_L"], cfg.pk_molecules_per_vesicle, f["mM_per_vesicle_in_cleft"]))
    for row in f["rows"]:
        print("F  Btot %.1f mM: AMPA %.2f ves = %.2f mM model (%.1f mM cleft) | NMDA %.2f ves = %.2f mM model (%.2f mM cleft) | ratio %.2f" % (
            row["btot_mM"], row["ampa_vesicles"], row["ampa_model_mM"], row["ampa_cleft_mM"],
            row["nmda_vesicles"], row["nmda_model_mM"], row["nmda_cleft_mM"], row["ratio_ampa_over_nmda"]))
    m = g["model_nominal"]
    print("G  model, nominal EC50_nmda: first increment %.3f, second %.3f; occupancy bound of Mainen et al. %.3f" % (
        m["x1"], m["dx2"], g["occupancy_bound_mainen"]))
    for ro in readouts:
        imp = g["implied_ec50_nmda_mM"][ro]
        fmt = lambda v: "none" if v is None else "%.2f" % v
        print("G  read-out %-14s second/first = %.3f (measured %.2f +- %.2f: %.1f s.e.m. below); EC50_nmda for 0.72/0.80/0.88: %s / %s / %s mM" % (
            ro, m[ro], cfg.mainen_linearity, cfg.mainen_linearity_sem, g["sem_from_measured"][ro],
            fmt(imp["minus_1sem"]), fmt(imp["mean"]), fmt(imp["plus_1sem"])))
    print("G  closed form vs direct integration: max abs. diff %.1e" % g["numeric_vs_closed_form"])
    for row in h["from_open_fraction"]:
        print("H  %d of %d channels open, max Po %.2f -> %.3f of saturation -> q50 = %.2f ves -> EC50 %.2f mM (model units)" % (
            row["open"], cfg.rl_receptors, cfg.rl_max_po, row["fraction_of_saturation"],
            row["q50_vesicles"], row["ec50_model_units_mM"]))
    for row in h["from_summation"]:
        print("H  %-24s ratio %.3f -> q50 = %.2f ves -> EC50 %.2f mM (model units), H(1 ves) = %.3f" % (
            row["case"], row["ratio"], row["q50_vesicles"], row["ec50_model_units_mM"], row["H_one_vesicle"]))
    print("H  model, nominal: three/one vesicle AMPA %.2f" % h["model_ratio_3over1_ampa"])
    print("I  EC50_ampa at which k vesicles give k times one vesicle: " + ", ".join(
        "%s -> %.2f mM" % (kk, v) for kk, v in i_sec["ampa_ec50_for_proportional_summation_mM"].items()))
    for row in i_sec["ampa"]:
        print("I  EC50_ampa %.2f mM (%.2f ves): H(1) = %.3f; H(k)/H(1): %s; as a share of k: %s" % (
            row["ec50_mM"], row["vesicles"], row["H_one_vesicle"],
            ", ".join("%s %.2f" % (kk, v) for kk, v in row["ratio_k_over_1"].items()),
            ", ".join("%.2f" % v for v in row["share_of_proportional"].values())))
    for row in i_sec["nmda"]:
        print("I  EC50_nmda %.2f mM (%.2f ves): H(1,2,3) = %s; second/first after 10 ms: %s" % (
            row["ec50_mM"], row["vesicles"], ", ".join("%.3f" % v for v in row["H_1_2_3_vesicles"]),
            ", ".join("%s %.3f (%.1f s.e.m.)" % (ro, row["second_over_first"][ro], row["sem_below_measured"][ro])
                      for ro in readouts)))
    for name, ok in checks.items():
        print("CHECK %-86s %s" % (name, "PASS" if ok else "FAIL"))

    with open("check_ec50_dose_response_results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    main()
