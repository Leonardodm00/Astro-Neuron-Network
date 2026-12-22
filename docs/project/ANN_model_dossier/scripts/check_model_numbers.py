#!/usr/bin/env python3
"""
check_model_numbers.py -- standalone checks behind the numbers quoted in the
ANN model dossier (docs/project/ANN_model_dossier/).

Not pipeline code. It reads the repository's own model files and recomputes,
from them or from their equations, every derived number the dossier quotes
with the tag [RUN]. Nothing here simulates the network.

Usage (from anywhere):
    python3 check_model_numbers.py --repo /path/to/Astro-Neuron-Network --out OUTDIR

Needs: numpy, scipy, pandas, brian2 (only so that the model module imports).
Writes OUTDIR/check_model_numbers.json, OUTDIR/registry_table.md and prints
every result.

Sections
  A  derived constants of the nominal point (arithmetic on the code's values)
  B  stationary SD of the passive membrane under the model's noise term
  C  the SIC calibration (one release, voltage clamp at -60 mV)
  D  first-spike synaptic quantities at the nominal point
  E  astrocyte states with the library's own functions, for the model of every
     Full-mode campaign run before 2026-12-22 (AM, exogenous IP3 flux, O_N 0.3)
     and for the default since then (FM, no flux, O_N 0.003; D-039)
  F  topology statistics with the library's own builder, three geometries
  G  the bouton-distance table (synapse_pdist.csv)
  H  the parameter registry, dumped from the code
  I  virtual-MEA radii at the defaults
"""
import argparse
import contextlib
import io
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit

# ----------------------------------------------------------------------------
# Configuration (one block; nothing below hard-codes a setting)
# ----------------------------------------------------------------------------
CFG = dict(
    seed=20261218,
    # B: passive-membrane noise check
    noise_n_traj=200, noise_T_s=20.0, noise_skip_s=1.0, noise_dt_ms=0.05,
    # C: SIC clamp
    sic_V_mV=-60.0, sic_T_s=6.0, sic_Omega_e_per_s=5.0,
    # F: topology statistics
    topo_n=50,
    topo_geometries=dict(
        GiuliaGate=dict(mode='Full', c_max=300.0, dens_n=1200.0, dens_a=1200.0, conn_prob=0.225),
        LCDUP_neuronal=dict(mode='Neuronal', c_max=350.0, dens_n=1300.0, dens_a=0.0, conn_prob=0.205),
        LCDUP_full=dict(mode='Full', c_max=350.0, dens_n=850.0, dens_a=850.0, conn_prob=0.205),
    ),
    displ_bias=15.0, stoa_cutoff=70.0, gj_max_dist=150.0,
    # I: virtual MEA defaults (mea_probe.py / mea_detection.py)
    mea=dict(r_ref=30.0, snr_ref=15.0, noise_uv=5.0, k=5.0, gamma=0.5, n_dec=2.0),
)


def mg_block(V_mV):
    """B(V) = 1 / (1 + exp(-0.062 V/mV) / 3.57), as in the model's I_nmda and I_sic."""
    return 1.0 / (1.0 + np.exp(-0.062 * V_mV) / 3.57)


def hill(y, ec50, n):
    q = (y / ec50) ** n
    return q / (1.0 + q)


# ----------------------------------------------------------------------------
def section_A(lib):
    """Derived constants from the library's nominal values."""
    from brian2 import mV, nS, pF, ms, mmole, umole, second
    pn, ps, pa, psic = lib.get_Neuronparam(), lib.get_Synparam(), lib.get_Astroparam(), lib.get_SICparam()
    out = {}
    out['tau_m_ms'] = float(pn['Cm'] / pn['gl'] / ms)
    out['VT_minus_El_mV'] = float((pn['VT'] - pn['El']) / mV)
    out['t_ref_ms'] = float(pn['t_ref'] / ms)
    out['rho_times_YT_mM'] = float(ps['rho'] * ps['Y_T'] / mmole)
    out['tau_clear_fast_ms'] = float(1.0 / ps['Omega_c'] / ms)
    out['tau_clear_slow_ms'] = float(1.0 / ps['Omega_Aclear'] / ms)
    out['G0_uM'] = float(pa['rho_e'] * pa['G_T'] * pa['U_A'] / umole)
    out['tau_glio_clear_ms'] = float(1.0 / pa['Omega_e'] / ms)
    out['tau_glio_recycle_s'] = float(1.0 / pa['Omega_A'] / second)
    out['tau_presyn_receptor_decay_s'] = float(1.0 / ps['Omega_G'] / second)
    out['Mg_block_at_-60mV'] = float(mg_block(-60.0))
    out['Mg_block_at_-58.2mV'] = float(mg_block(-58.2))
    out['Mg_block_at_-40mV'] = float(mg_block(-40.0))
    # presynaptic receptor: one release of G0 cleared at Omega_e, Gamma_S(0)=0, decay neglected
    E = float(ps['O_G'] * pa['rho_e'] * pa['G_T'] * pa['U_A'] / pa['Omega_e'])
    out['presyn_E_nominal'] = E
    out['Gamma_S_peak_after_one_release'] = float(1.0 - np.exp(-E))
    out['sic_constants'] = dict(k_on_per_ms=float(psic['k_on_sic'] * ms), tau_d_ms=float(psic['tau_d_sic'] / ms),
                                tau_r_ms=float(psic['tau_r_sic'] / ms), EC50_mM=float(psic['EC50_sic'] / mmole),
                                n=float(psic['n_sic']), g_nS=float(psic['g_sic'] / nS))
    return out


def section_B(lib, rng):
    """Passive membrane, the model's noise term, exponential-Euler step as Brian2
    applies it to a linear equation with an input held constant over dt:
        dV/dt = gl (El - V)/Cm + sigma sqrt(2 gl_ref/Cm) xi/sqrt(dt)
    Predicted stationary SD: sigma sqrt(gl_ref/gl) (= sigma at gl = gl_ref)."""
    from brian2 import mV, nS, pF, ms
    pn = lib.get_Neuronparam()
    sigma = float(pn['sigma'] / mV); gl = float(pn['gl'] / nS); glr = float(pn['gl_ref'] / nS)
    Cm = float(pn['Cm'] / pF); El = float(pn['El'] / mV)
    dt = CFG['noise_dt_ms'] * 1e-3                       # s
    tau = Cm / gl * 1e-3                                 # pF/nS = ms -> s
    amp = sigma * np.sqrt(2.0 * (glr / Cm) * 1e3)        # mV / sqrt(s)
    n_steps = int(round(CFG['noise_T_s'] / dt)); n_skip = int(round(CFG['noise_skip_s'] / dt))
    V = np.full(CFG['noise_n_traj'], El)
    decay = np.exp(-dt / tau)
    s1 = 0.0; s2 = 0.0; cnt = 0
    chunk = 20000
    done = 0
    while done < n_steps:
        m = min(chunk, n_steps - done)
        xi = rng.standard_normal((m, CFG['noise_n_traj']))
        for j in range(m):
            drive = amp * xi[j] / np.sqrt(dt)            # mV/s, constant over the step
            Vinf = El + drive * tau
            V = Vinf + (V - Vinf) * decay
            if done + j >= n_skip:
                d = V - El
                s1 += d.sum(); s2 += (d * d).sum(); cnt += d.size
        done += m
    sd = float(np.sqrt(s2 / cnt - (s1 / cnt) ** 2))
    return dict(sigma_mV=sigma, predicted_SD_mV=float(sigma * np.sqrt(glr / gl)), simulated_SD_mV=sd,
                n_traj=CFG['noise_n_traj'], T_s=CFG['noise_T_s'], dt_ms=CFG['noise_dt_ms'])


def section_C(lib):
    """SIC of one pair after one release: G_A(t) = G0 exp(-Omega_e t),
    dx/dt = k_on H(G_A)(1 - x) - x/tau_d, dr/dt = (x - r)/tau_r, V clamped."""
    from brian2 import ms, nS, mmole, umole, mV
    p = lib.get_SICparam(); pa = lib.get_Astroparam()
    k_on = float(p['k_on_sic'] * ms) * 1e3               # 1/s
    tau_d = float(p['tau_d_sic'] / ms) * 1e-3
    tau_r = float(p['tau_r_sic'] / ms) * 1e-3
    ec50 = float(p['EC50_sic'] / umole); n = float(p['n_sic']); g = float(p['g_sic'] / nS)
    G0 = float(pa['rho_e'] * pa['G_T'] * pa['U_A'] / umole)
    Om = CFG['sic_Omega_e_per_s']; V = CFG['sic_V_mV']

    def rhs(t, y):
        x, r = y
        H = hill(G0 * np.exp(-Om * t), ec50, n)
        return [k_on * H * (1.0 - x) - x / tau_d, (x - r) / tau_r]

    t = np.linspace(0.0, CFG['sic_T_s'], 600001)
    sol = solve_ivp(rhs, (0.0, CFG['sic_T_s']), [0.0, 0.0], method='LSODA', t_eval=t, rtol=1e-10, atol=1e-13)
    r = sol.y[1]
    kpk = int(np.argmax(r)); r_pk = float(r[kpk]); t_pk = float(t[kpk])
    I_pk = g * r_pk * (V - 0.0) * mg_block(V)            # nS * mV = pA
    tail = (np.arange(len(t)) >= kpk) & (r >= 0.1 * r_pk)
    popt, _ = curve_fit(lambda tt, a, tau: a * np.exp(-(tt - t_pk) / tau), t[tail], r[tail], p0=[r_pk, 0.7])
    return dict(G0_uM=G0, Omega_e_per_s=Om, V_clamp_mV=V, peak_r=r_pk, peak_I_pA=float(I_pk),
                rise_0_100_ms=1e3 * t_pk, decay_tau_ms=float(1e3 * popt[1]))


def section_D(lib):
    """First spike on a rested synapse (x_S = 1, u_sr = 0, Y_S = 0) at the nominal point."""
    from brian2 import mmole, nS, mV, ms
    ps = lib.get_Synparam(); pn = lib.get_Neuronparam()
    U0 = 0.15                                            # registry nominal U_0_sr (HPC_single_run.NOMINAL_PARAMS)
    kick = float(ps['rho'] * ps['Y_T'] / mmole) * U0     # mM
    Ha = float(hill(kick, float(ps['EC50_ampa'] / mmole), float(ps['n_ampa'])))
    Hn = float(hill(kick, float(ps['EC50_nmda'] / mmole), float(ps['n_nmda'])))
    td = float(ps['tau_decay_nmda'] / ms); tr = float(ps['tau_rise_nmda'] / ms)
    # r_nmda(t) for x_r(0+) = Hn: x_r = Hn e^{-t/td}; r = Hn td/(td - tr) (e^{-t/td} - e^{-t/tr})
    t_pk = np.log(td / tr) * td * tr / (td - tr)
    r_nmda_pk = Hn * td / (td - tr) * (np.exp(-t_pk / td) - np.exp(-t_pk / tr))
    g_a = float(pn['g_ampa'] / nS); g_n = float(pn['g_nmda'] / nS)
    out = dict(U_0_sr=U0, YS_kick_mM=kick, H_ampa=Ha, H_nmda=Hn, r_nmda_peak=float(r_nmda_pk),
               t_peak_nmda_ms=float(t_pk))
    for V in (-60.0, -58.2):
        out['I_ampa_peak_pA_at_%gmV' % V] = float(g_a * Ha * V)
        out['I_nmda_peak_pA_at_%gmV' % V] = float(g_n * r_nmda_pk * V * mg_block(V))
    return out


def section_E(lib):
    """Astrocyte states from the library's own routines, at the nominal point of the two astrocyte models
    (SPEC Block 29)."""
    return {'campaigns_AM_flux_ON_0.3': _states(lib, 0.3, 'AM', True),
            'default_FM_no_flux_ON_0.003': _states(lib, 0.003, 'FM', False)}


def _states(lib, O_N, cset, flux):
    from brian2 import umole
    kw = dict(oscillations=cset, exo_flux=flux)
    with contextlib.redirect_stdout(io.StringIO()):
        q = lib._astrocyte_steady_state(lib.get_Astroparam(cset))
        d_link = lib.astro_driven_state(dict(O_N=O_N), lib.ASTRO_IC_Y_REF_UM, **kw)
        d_unlk = lib.astro_driven_state(dict(O_N=O_N), 0.0, **kw)
    f = lambda s: dict(Gamma_A=float(s['Gamma_A']), I_uM=float(s['I']), C_uM=float(s['C']), h=float(s['h']),
                       oscillating=bool(s['oscillating']), C_min=float(s['C_min']), C_max=float(s['C_max']),
                       period_s=(None if s['period'] is None else float(s['period'])))
    return dict(quiescent=dict(Gamma_A=float(q['Gamma_A']), I_uM=float(q['I'] / umole),
                               C_uM=float(q['C'] / umole), h=float(q['h'])),
                driven_linked_Y_1700uM=f(d_link), driven_unlinked_Y_0=f(d_unlk),
                C_osc_uM=float(lib.get_Astroparam()['C_osc'] / umole),
                C_Theta_uM=float(lib.get_Astroparam()['C_Theta'] / umole))


def section_F(single, syn_csv):
    """Topology statistics with HPC_single_run.build_topology (gate 1, flat rule)."""
    out = {}
    for name, g in CFG['topo_geometries'].items():
        area = (g['c_max'] / 1000.0) ** 2
        Nn = int(round(g['dens_n'] * area)); Na = int(round(g['dens_a'] * area))
        acc = {k: [] for k in ('n_syn', 'in_deg_mean', 'no_input_frac', 'bouton_d_med', 'bouton_d_q05',
                               'bouton_d_q95', 'stoa_cover', 'syn_per_astro_mean', 'astro_unlinked_frac',
                               'gj_deg_mean', 'gj_isolated_frac', 'gj_len_med', 'sic_pairs',
                               'sic_per_neuron_mean', 'sic_neurons_none', 'sic_per_astro_mean', 'sic_d_med',
                               'sic_d_max', 'nn_dist_neuron_mean')}
        for k in range(CFG['topo_n']):
            s = CFG['seed'] + 1000 * k
            with contextlib.redirect_stdout(io.StringIO()):
                tp = single.build_topology(Nn, Na, g['c_max'], g['conn_prob'], syn_csv, CFG['displ_bias'],
                                           200.0, CFG['stoa_cutoff'], 200.0, s + 1, s + 2, s + 3,
                                           mode=g['mode'], topology_mode='wallach',
                                           gj_max_dist=CFG['gj_max_dist'])
            N_pos = tp['N_pos']; nsyn = len(tp['S_i'])
            acc['n_syn'].append(nsyn)
            indeg = np.bincount(tp['S_j'], minlength=Nn)
            acc['in_deg_mean'].append(indeg.mean()); acc['no_input_frac'].append((indeg == 0).mean())
            d = np.hypot(tp['S_x_syn'] - N_pos[tp['S_j'], 0], tp['S_y_syn'] - N_pos[tp['S_j'], 1])
            acc['bouton_d_med'].append(np.median(d)); acc['bouton_d_q05'].append(np.quantile(d, 0.05))
            acc['bouton_d_q95'].append(np.quantile(d, 0.95))
            from scipy.spatial import cKDTree
            dn, _ = cKDTree(N_pos).query(N_pos, k=2)
            acc['nn_dist_neuron_mean'].append(dn[:, 1].mean())
            if g['mode'] == 'Full':
                acc['stoa_cover'].append(len(tp['StoA_i']) / max(nsyn, 1))
                per_a = np.bincount(tp['StoA_j'], minlength=Na)
                acc['syn_per_astro_mean'].append(per_a.mean()); acc['astro_unlinked_frac'].append((per_a == 0).mean())
                gdeg = np.bincount(tp['GJ_i'], minlength=Na)
                acc['gj_deg_mean'].append(gdeg.mean()); acc['gj_isolated_frac'].append((gdeg == 0).mean())
                A = tp['A_pos']
                if len(tp['GJ_i']):
                    acc['gj_len_med'].append(np.median(np.hypot(*(A[tp['GJ_i']] - A[tp['GJ_j']]).T)))
                acc['sic_pairs'].append(len(tp['SIC_i']))
                per_n = np.bincount(tp['SIC_j'], minlength=Nn)
                acc['sic_per_neuron_mean'].append(per_n.mean()); acc['sic_neurons_none'].append((per_n == 0).sum())
                acc['sic_per_astro_mean'].append(np.bincount(tp['SIC_i'], minlength=Na).mean())
                ds = np.hypot(*(A[tp['SIC_i']] - N_pos[tp['SIC_j']]).T)
                acc['sic_d_med'].append(np.median(ds)); acc['sic_d_max'].append(ds.max())
        res = dict(Nn=Nn, Na=Na, c_max_um=g['c_max'], conn_prob=g['conn_prob'], n_topologies=CFG['topo_n'])
        for k, v in acc.items():
            if v:
                res[k] = dict(mean=float(np.mean(v)), min=float(np.min(v)), max=float(np.max(v)))
        out[name] = res
    return out


def section_G(syn_csv):
    p = syn_csv['Syn_prob'].to_numpy(float); r = syn_csv['Radius_val'].to_numpy(float)
    p = p / p.sum(); c = np.cumsum(p)
    q = lambda a: float(r[np.searchsorted(c, a)])
    return dict(n_rows=int(len(r)), support_um=[float(r[p > 0].min()), float(r[p > 0].max())],
                mode_um=float(r[np.argmax(p)]), mean_um=float((p * r).sum()),
                q05_um=q(0.05), median_um=q(0.5), q95_um=q(0.95), q99_um=q(0.99),
                mass_below_10um=float(p[r < 10].sum()), mass_at_or_above_40um=float(p[r >= 40].sum()))


def section_H(sweep, outdir):
    names, units, nom = sweep.PARAM_NAMES, sweep.PARAM_UNITS, sweep.NOMINAL_PARAMS
    B, logs = sweep.PARAM_BOUNDS, sweep.LOG_PARAMS
    grp = {}
    for gname in ('neuron', 'synapse', 'astro'):
        for i in sweep.SWEEP_GROUPS[gname]:
            grp[i] = gname
    rows = ['| idx | name | unit | nominal | box low | box high | scale | group |', '|---|---|---|---|---|---|---|---|']
    for i, n in enumerate(names):
        frozen = B[i, 0] == B[i, 1]
        rows.append('| %d | %s | %s | %g | %g | %g | %s | %s |' % (
            i, n, units[i].replace('·', '*'), nom[i], B[i, 0], B[i, 1],
            'frozen' if frozen else ('log' if i in logs else 'lin'), grp.get(i, 'frozen' if frozen else 'none')))
    with open(os.path.join(outdir, 'registry_table.md'), 'w') as fh:
        fh.write('\n'.join(rows) + '\n')
    return dict(n_dims=int(sweep.N_DIMS), n_log=len(logs),
                groups={k: len(v) for k, v in sweep.SWEEP_GROUPS.items()},
                tripartite_excludes=sorted(set(sweep.SWEEP_GROUPS['all']) - set(sweep.SWEEP_GROUPS['tripartite'])),
                nominal_outside_box=[names[i] for i in range(len(names))
                                     if not (B[i, 0] <= nom[i] <= B[i, 1])])


def section_I():
    m = CFG['mea']
    A_ref = m['snr_ref'] * m['noise_uv']
    r_det = m['r_ref'] * (A_ref / (m['k'] * m['noise_uv'])) ** (1.0 / m['n_dec'])
    r_max = m['r_ref'] * (A_ref / (m['gamma'] * m['noise_uv'])) ** (1.0 / m['n_dec'])
    return dict(A_ref_uV=A_ref, threshold_uV=m['k'] * m['noise_uv'], detection_radius_um=float(r_det),
                reach_radius_um=float(r_max), disc_30um_equal_area_square_um=float(15.0 * np.sqrt(np.pi)),
                disc_50um_equal_area_square_um=float(25.0 * np.sqrt(np.pi)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--repo', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    lib_dir = os.path.join(a.repo, 'hpc', 'Phenomenological_finalv1')
    sys.path.insert(0, lib_dir)
    os.makedirs(a.out, exist_ok=True)
    import ASD_fun_BD_cpp as lib
    import HPC_single_run as single
    import HPC_main_sweep as sweep
    syn_csv = pd.read_csv(os.path.join(lib_dir, 'synapse_pdist.csv'))
    rng = np.random.default_rng(CFG['seed'])
    res = dict(config=CFG)
    for tag, fn in (('A_derived_constants', lambda: section_A(lib)),
                    ('B_noise_SD', lambda: section_B(lib, rng)),
                    ('C_SIC_calibration', lambda: section_C(lib)),
                    ('D_first_spike', lambda: section_D(lib)),
                    ('E_astrocyte_states', lambda: section_E(lib)),
                    ('F_topology', lambda: section_F(single, syn_csv)),
                    ('G_bouton_table', lambda: section_G(syn_csv)),
                    ('H_registry', lambda: section_H(sweep, a.out)),
                    ('I_virtual_MEA', section_I)):
        res[tag] = fn()
        print('==', tag); print(json.dumps(res[tag], indent=1, default=float))
    with open(os.path.join(a.out, 'check_model_numbers.json'), 'w') as fh:
        json.dump(res, fh, indent=1, default=float)


if __name__ == '__main__':
    main()
