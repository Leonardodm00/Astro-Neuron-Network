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


def q50_from_ratio(ratio_two_over_one, n):
    """Half-activation dose in vesicles from H(2 vesicles)/H(1 vesicle)."""
    a = 2.0 ** n
    x = (a - ratio_two_over_one) / (a * (ratio_two_over_one - 1.0))   # x = (1/q50)^n
    return x ** (-1.0 / n), x / (1.0 + x)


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
    for name, ok in checks.items():
        print("CHECK %-68s %s" % (name, "PASS" if ok else "FAIL"))

    with open("check_ec50_dose_response_results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    main()
