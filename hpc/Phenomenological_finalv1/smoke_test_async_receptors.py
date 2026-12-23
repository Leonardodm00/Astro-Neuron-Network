#!/usr/bin/env python3
"""
smoke_test_async_receptors.py -- checks of Block 26 (specs/SPEC.md): in every
step in which a synapse releases at least one asynchronous quantum, its AMPA
open fraction and its NMDA reservoir get the Hill increment of a presynaptic
spike (rule A),
    r_ampa   += H_ampa(Y_S) (1 - r_ampa),   x_r_nmda += H_nmda(Y_S) (1 - x_r_nmda),
after the state update of the step and before the presynaptic-spike code.

  A1   one step with 1, 2, 3 quanta from rest
  A2   nothing without a quantum or a spike; after one quantum, plain decay
  A3   a first spike of a rested synapse, no quantum (spike code unchanged)
  A4   a quantum and a spike in the same step; the same with the operation off
  A5   a second quantum 1 and 20 steps after a first
  A6   A1 and A4 in Full mode, no astrocyte attached
  A7   U_0_ar = 0: operation on = operation off, bit for bit
  A8   release untouched: x_S, usr, uar, Y_S, Y_A and the quanta bit-identical
       with the operation on and off (the pipeline's own binomial sampler)
  A9   r_ampa, x_r_nmda, r_nmda stay in [0, 1] (100 Hz, U_0_ar 0.05, x0 0.01, 0.5)
  A10  the gate async_hill alone (Python, and Cython against Python)
  A11  the file: markers, constant, operation, everything else as in PRE_COMMIT
       (identification comments, `# codes:` lines, left out of the comparison)
  A12  cpp_standalone = numpy on a deterministic case
  A13  the pipeline with --U_0_ar 0 = the pipeline of PRE_COMMIT, spike for spike
  A14  the pipeline at the nominal parameters, both modes
  A15  time-averaged open fractions under Poisson input (statistical)

The synapses are always built by Neuronal_Network. A1-A8, A11 and A12 run the
groups it returns, unmodified: the neurons are silent (no noise, no bias, no
synaptic conductance) and a spike is imposed by lifting V above the threshold.
A9 and A15 need Poisson input without the neurons' 3 ms refractory period, so
there the Synapses call inside Neuronal_Network receives a PoissonGroup as its
source and a passive group as its target; everything else is the library's.

Run (from this folder):
    python3 smoke_test_async_receptors.py            (all; about 7 min)
    python3 smoke_test_async_receptors.py --no-sim   (A1-A11; about 3 min)
"""
import ast
import glob
import os
import shutil
import subprocess
import sys
import tempfile
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = 'hpc/Phenomenological_finalv1'
LIB_FILE = 'ASD_fun_BD_cpp.py'
PRE_COMMIT = 'b448e3b'              # main without Block 26 (5ce9071 until main's Block 29 was merged, 2026-12-22)
OP_NAME = 'Synapse_async_receptors'
SCHEME = 'ruleA-v1-2026-12-22'
RESULTS = {'passed': 0, 'failed': 0, 'skipped': 0}

DT_MS = 0.05
TAU_AMPA_MS, TAU_NMDA_MS = 5.0, 100.0
# The registry's nominal synapse (SPEC Block 26): value, unit name
NOMINAL = dict(Omega_d=(2.0, 'Hz'), Omega_f_sr=(2.0, 'Hz'), Omega_f_ar=(1 / 0.7, 'Hz'),
               U_0_sr=(0.15, '1'), U_0_ar=(0.003, '1'), Umax=(500.0, 'Hz'),
               x0=(0.2, '1'), Y_T=(6000.0, 'mmole'), alpha_syn=(1.0, '1'),
               EC50_ampa=(8.6, 'mmole'), n_ampa=(1.4, '1'),
               EC50_nmda=(3.0, 'mmole'), n_nmda=(1.9, '1'))
# Tolerances of the SPEC: float32 state against references rounded to 6 decimals
TOL_1, TOL_20, TOL_XS = 2e-5, 5e-5, 1e-6
# A8: float32 evaluation of r + H (1 - r) does not preserve the order of two
# nearly equal r. A12: float32 rounding of the pool's exponential-Euler step
# (through 1 - x0 k / (Omega_d dt), -1999 for x0 0.2) differs between targets.
TOL_ORDER = 5e-7
TOL_TARGET = dict(r_ampa=2e-4, x_r_nmda=2e-4, x_S=2e-4, Y_S=2e-3)     # Y_S in mM


def check(cond, label):
    RESULTS['passed' if cond else 'failed'] += 1
    print('  %s %s' % ('ok  ' if cond else 'FAIL', label), flush=True)
    return cond


def skip(label):
    RESULTS['skipped'] += 1
    print('  SKIP %s' % label, flush=True)


def close(got, want, tol, label):
    """One check on a tuple of values, all within the absolute tolerance."""
    got, want = np.asarray(got, dtype=np.float64), np.asarray(want, dtype=np.float64)
    return check(got.shape == want.shape and bool(np.all(np.abs(got - want) <= tol)),
                 '%s: %s (want %s, abs. %g)' % (label, ' '.join('%.6f' % v for v in got),
                                                ' '.join('%.6f' % v for v in want), tol))


def lib():
    sys.path.insert(0, HERE)
    warnings.simplefilter('ignore', SyntaxWarning)      # '\m' in old plot labels
    # Brian2's own end-of-run check compares float32 states with 1e50
    warnings.filterwarnings('ignore', message='overflow encountered in cast')
    import ASD_fun_BD_cpp as M
    return M


def git_show(name):
    """Bytes of a pipeline file at PRE_COMMIT, or None without git."""
    try:
        r = subprocess.run(['git', '-C', HERE, 'show', '%s:%s/%s' % (PRE_COMMIT, REPO_DIR, name)],
                           capture_output=True)
    except OSError:
        return None
    return r.stdout if r.returncode == 0 else None


# ---------------------------------------------------------------------------
# samplers passed to Neuronal_Network
# ---------------------------------------------------------------------------
def scripted_sampler(quanta):
    """quanta[step, synapse] is what each synapse releases in each step (numpy
    target). A script that asks for more than the pool holds is an error."""
    from brian2 import Function, defaultclock

    def draw(n, p, _vectorisation_idx):
        k = quanta[int(defaultclock.timestep[:].item())][_vectorisation_idx]
        if np.any(k > n):
            raise ValueError('the script releases more quanta than the pool holds')
        return k
    return Function(draw, arg_units=[1, 1], return_unit=1, stateless=False, auto_vectorise=True)


def deterministic_sampler():
    """min(n, floor(2500 p)): the same quanta on every target (A12)."""
    from brian2 import Function

    def draw(n, p, _vectorisation_idx):
        return np.minimum(n, np.floor(2500.0 * p))
    f = Function(draw, arg_units=[1, 1], return_unit=1, stateless=False, auto_vectorise=True)
    f.implementations.add_implementation('cpp', '''
double Binomial_fun(int n, double p, int _vectorisation_idx) {
    const double k = floor(2500.0 * p);
    return k < n ? k : (double)n;
}
''')
    return f


def pipeline_sampler():
    """The Binomial_fun of HPC_single_run.build_and_run, executed from its
    source (it is local to that function). Its Python version is scalar, so
    the numpy target gets it applied element by element."""
    from brian2 import Function, DEFAULT_FUNCTIONS
    with open(os.path.join(HERE, 'HPC_single_run.py'), encoding='utf-8') as fh:
        tree = ast.parse(fh.read())
    body = next(n for n in tree.body
                if isinstance(n, ast.FunctionDef) and n.name == 'build_and_run').body

    def wanted(n):
        if isinstance(n, ast.FunctionDef):
            return n.name == '_binom_py'
        if isinstance(n, ast.Assign):
            return ast.unparse(n.targets[0]) == 'Binomial_fun'
        return isinstance(n, ast.Expr) and ast.unparse(n).startswith(
            'Binomial_fun.implementations.add_implementation(')
    parts = [n for n in body if wanted(n)]
    if len(parts) != 4:
        raise RuntimeError('the sampler of HPC_single_run.py: %d statements, want 4' % len(parts))
    ns = dict(np=np, Function=Function, DEFAULT_FUNCTIONS=DEFAULT_FUNCTIONS)
    exec(compile(ast.Module(body=parts, type_ignores=[]), 'HPC_single_run.py', 'exec'), ns)
    scalar, f = ns['_binom_py'], ns['Binomial_fun']

    def draw(n, p, _vectorisation_idx):
        n, p = np.broadcast_arrays(n, p)
        return np.array([scalar(a, b, None) for a, b in zip(n.ravel(), p.ravel())],
                        dtype=np.float64).reshape(n.shape)
    f.implementations.add_numpy_implementation(draw)
    return f


# ---------------------------------------------------------------------------
# networks
# ---------------------------------------------------------------------------
def set_synapse(S, **over):
    """Every per-synapse parameter the checks rely on: nominal, then over
    (plain numbers or one value per synapse, in the units of NOMINAL)."""
    import brian2
    for name, (value, unit) in NOMINAL.items():
        value = over.pop(name, value)
        setattr(S, name, value if unit == '1' else value * getattr(brian2, unit))
    if over:
        raise ValueError('unknown synapse parameter: %s' % sorted(over))


def operation(S):
    ops = [o for o in S.contained_objects if o.name == OP_NAME]
    if len(ops) != 1:
        raise RuntimeError('%d operations named %s' % (len(ops), OP_NAME))
    return ops[0]


def driven_network(M, mode, i, j, spikes, sampler, active=True, seed_val=None, **synapse):
    """The groups Neuronal_Network returns, silent neurons, spikes[step, neuron]
    imposed. Spikes of one neuron must be at least 3 ms (t_ref) apart."""
    from brian2 import TimedArray, defaultclock, mV, ms, nS, pA, seed, SpikeMonitor
    defaultclock.dt = DT_MS * ms
    if seed_val is not None:
        seed(seed_val)
    N, S = M.Neuronal_Network(spikes.shape[1], Simulated_network=mode, synapse_type='facilitating',
                              connections=[np.asarray(i), np.asarray(j)], Binomial_fun=sampler,
                              seed_neu=1)
    N.sigma, N.I_inj = 0 * mV, 0 * pA
    N.g_ampa, N.g_nmda = 0 * nS, 0 * nS
    N.V = N.namespace['El']
    N.namespace['imposed'] = TimedArray(spikes.astype(np.float64), dt=defaultclock.dt)
    N.run_regularly('V = V + 200*mV*imposed(t, i)', when='before_thresholds', name='impose_spikes')
    set_synapse(S, **synapse)
    if not active:
        operation(S).active = False
    return N, S, SpikeMonitor(N, name='imposed_check')


def run_driven(M, mode, i, j, spikes, sampler, variables, **kw):
    """Run for len(spikes) steps; variables of every synapse at the end of each
    step, arrays (synapse, step), Y in mM, the quanta per step, and x_S after
    the state update (before the spike code)."""
    from brian2 import Network, StateMonitor, ms
    N, S, sm = driven_network(M, mode, i, j, spikes, sampler, **kw)
    end = StateMonitor(S, list(variables) + ['nar'], record=True, when='end', name='rec_end')
    mid = StateMonitor(S, 'x_S', record=True, when='before_thresholds', name='rec_mid')
    net = Network(N, S, sm, end, mid)
    net.run(len(spikes) * DT_MS * ms)
    return collect(end, mid, sm, spikes, variables)


def collect(end, mid, sm, spikes, variables):
    out = {v: np.asarray(getattr(end, v)) * (1e3 if v in ('Y_S', 'Y_A') else 1.0) for v in variables}
    out['quanta'] = np.asarray(end.nar) * (DT_MS * 1e-3)
    out['x_S_mid'] = np.asarray(mid.x_S)
    got = np.zeros(spikes.shape, dtype=bool)
    got[np.rint(np.asarray(sm.t) / (DT_MS * 1e-3)).astype(int), np.asarray(sm.i)] = True
    if not np.array_equal(got, spikes.astype(bool)):
        raise RuntimeError('the neurons did not fire exactly the imposed spikes')
    return out


def poisson_network(M, mode, rates_hz, target_of, sampler, **synapse):
    """Neuronal_Network with the source and target of its Synapses call
    replaced: source k is a Poisson process at rates_hz[k], connected only to
    target target_of[k] of a passive group. Returns source, target, S and the
    neuron group (not run; the caller keeps the reference, Brian2 needs it)."""
    from brian2 import NeuronGroup, PoissonGroup, defaultclock, Hz, ms
    defaultclock.dt = DT_MS * ms
    source = PoissonGroup(len(rates_hz), rates=np.asarray(rates_hz) * Hz, name='poisson_source')
    target = NeuronGroup(int(max(target_of)) + 1, 'r_ampa_tot : 1\nr_nmda_tot : 1',
                         name='passive_target')
    original = M.Synapses
    M.Synapses = lambda pre, post, **kw: original(source, target, **kw)
    try:
        unused, S = M.Neuronal_Network(2, Simulated_network=mode, synapse_type='facilitating',
                                  connections=[np.arange(len(rates_hz)), np.asarray(target_of)],
                                  Binomial_fun=sampler)
    finally:
        M.Synapses = original
    set_synapse(S, **synapse)
    return source, target, S, unused


def spike_trains(rng, n_steps, n_neurons, rate_hz):
    """Random trains, each inter-spike interval 3.1 ms plus an exponential."""
    out = np.zeros((n_steps, n_neurons), dtype=bool)
    for k in range(n_neurons):
        t = np.cumsum(3.1 + rng.exponential(1e3 / rate_hz - 3.1, size=n_steps))
        s = (t / DT_MS).astype(int)
        out[s[s < n_steps], k] = True
    return out


# ---------------------------------------------------------------------------
# A1-A6: one network, one synapse per case, the event at step N0
# ---------------------------------------------------------------------------
N0 = 10
CASES = ('one', 'two', 'three', 'spike', 'both', 'again1', 'again20', 'none')
OUT_VARS = ('x_S', 'Y_S', 'r_ampa', 'x_r_nmda', 'r_nmda')


def run_cases(M, mode, n_steps, active=True):
    c = {name: k for k, name in enumerate(CASES)}
    quanta = np.zeros((n_steps, len(CASES)))
    for name, q in (('one', 1), ('two', 2), ('three', 3), ('both', 1), ('again1', 1), ('again20', 1)):
        quanta[N0, c[name]] = q
    quanta[N0 + 1, c['again1']] = 1
    quanta[N0 + 20, c['again20']] = 1
    n = len(CASES)
    spikes = np.zeros((n_steps, 2 * n), dtype=bool)
    spikes[N0, [c['spike'], c['both']]] = True
    d = run_driven(M, mode, np.arange(n), n + np.arange(n), spikes, scripted_sampler(quanta),
                   OUT_VARS, active=active)
    if not np.array_equal(np.rint(d['quanta']), quanta.T):
        raise RuntimeError('the released quanta are not the scripted ones')
    return d, c


def check_a1(d, c, tag):
    for name, want in (('one', (5.925621, 0.372509, 0.784702)),
                       ('two', (11.851242, 0.610387, 0.931519)),
                       ('three', (17.776863, 0.734308, 0.967094))):
        close([d[v][c[name], N0] for v in ('Y_S', 'r_ampa', 'x_r_nmda')], want, TOL_1,
              '%s, %s quant%s: Y_S [mM], r_ampa, x_r_nmda' % (tag, name, 'um' if name == 'one' else 'a'))


def check_a4(d, c, tag):
    k = c['both']
    check(abs(d['x_S_mid'][k, N0] - 0.80001) <= TOL_XS,
          '%s: x_S after the state update %.8f (want 0.80001000, abs. %g)' % (tag, d['x_S_mid'][k, N0], TOL_XS))
    close([d[v][k, N0] for v in ('Y_S', 'r_ampa', 'x_r_nmda')], (9.525666, 0.708668, 0.978431), TOL_1,
          '%s: Y_S [mM], r_ampa, x_r_nmda' % tag)


def a1_a6(M):
    print('\n[A1-A5] one synapse per case, Neuronal mode (numpy)')
    d, c = run_cases(M, 'Neuronal', N0 + 2001)
    check_a1(d, c, 'A1')
    k = c['none']
    check(all(np.all(d[v][k] == 0.0) for v in ('r_ampa', 'x_r_nmda', 'r_nmda')),
          'A2 no quantum, no spike: r_ampa, x_r_nmda, r_nmda exactly 0 for %d steps' % d['r_ampa'].shape[1])
    lags = np.array([1, 20, 200])
    for v, r0, tau in (('r_ampa', 0.372509, TAU_AMPA_MS), ('x_r_nmda', 0.784702, TAU_NMDA_MS)):
        want = r0 * np.exp(-lags * DT_MS / tau)
        close(d[v][c['one'], N0 + lags[:1]], want[:1], TOL_1, 'A2 %s 1 step after the only quantum' % v)
        close(d[v][c['one'], N0 + lags[1:]], want[1:], TOL_20, 'A2 %s 20 and 200 steps after' % v)
    close([d[v][c['spike'], N0] for v in ('Y_S', 'r_ampa', 'x_r_nmda')], (4.5, 0.287664, 0.683604), TOL_1,
          'A3 spike, no quantum: Y_S [mM], r_ampa, x_r_nmda')
    check_a4(d, c, 'A4 quantum and spike')
    off, _ = run_cases(M, 'Neuronal', N0 + 21, active=False)
    close([off[v][c['both'], N0] for v in ('r_ampa', 'x_r_nmda')], (0.535719, 0.899819), TOL_1,
          'A4 the same with the operation off: r_ampa, x_r_nmda')
    for name, lag, tol, want in (('again1', 1, TOL_1, (11.704938, 0.751462, 0.984901)),
                                 ('again20', 20, TOL_20, (9.519692, 0.677166, 0.977625))):
        close([d[v][c[name], N0 + lag] for v in ('Y_S', 'r_ampa', 'x_r_nmda')], want, tol,
              'A5 second quantum %d step(s) later: Y_S [mM], r_ampa, x_r_nmda' % lag)
    print('\n[A6] Full mode, no astrocyte attached (numpy)')
    f, c = run_cases(M, 'Full', N0 + 21)
    check_a1(f, c, 'A6/A1')
    check_a4(f, c, 'A6/A4')


# ---------------------------------------------------------------------------
# A7-A9
# ---------------------------------------------------------------------------
def a7(M):
    print('\n[A7] U_0_ar = 0: the operation changes nothing (numpy)')
    rng = np.random.default_rng(7)
    n = 12
    pre, post = np.nonzero((rng.random((n, n)) < 0.3) & ~np.eye(n, dtype=bool))
    spikes = spike_trains(rng, 10000, n, 20.0)
    variables = ('r_ampa', 'x_r_nmda', 'r_nmda', 'x_S', 'Y_S')
    on, off = [run_driven(M, 'Neuronal', pre, post, spikes, pipeline_sampler(), variables,
                          active=a, seed_val=70, U_0_ar=0.0) for a in (True, False)]
    check(all(np.array_equal(on[v], off[v]) for v in variables) and on['r_ampa'].max() > 0.2,
          '%d synapses, %d imposed spikes, 0.5 s: %s bit-identical at every step (max r_ampa %.3f)'
          % (len(pre), spikes.sum(), ', '.join(variables), on['r_ampa'].max()))


def a8(M):
    print('\n[A8] release is untouched (numpy, the sampler of HPC_single_run.py)')
    n, n_steps = 20, 40000
    spikes = np.zeros((n_steps, 2 * n), dtype=bool)
    spikes[:, :n] = spike_trains(np.random.default_rng(8), n_steps, n, 10.0)
    release = ('x_S', 'usr', 'uar', 'Y_S', 'Y_A')
    on, off = [run_driven(M, 'Neuronal', np.arange(n), n + np.arange(n), spikes, pipeline_sampler(),
                          release + ('r_ampa', 'x_r_nmda'), active=a, seed_val=80)
               for a in (True, False)]
    check(all(np.array_equal(on[v], off[v]) for v in release + ('quanta',)) and on['quanta'].sum() > 100,
          '%d synapses, 2 s, %d spikes, %d quanta: %s and the quanta bit-identical'
          % (n, spikes.sum(), round(on['quanta'].sum()), ', '.join(release)))
    for v in ('r_ampa', 'x_r_nmda'):
        diff = on[v].astype(np.float64) - off[v]
        check(diff.min() >= -TOL_ORDER and diff.max() > 0.0,
              '%s on >= off - %g at every step (min difference %.1e), larger in %.0f %% of them (max %.3f)'
              % (v, TOL_ORDER, diff.min(), 100 * np.mean(diff > 0), diff.max()))


def a9(M):
    print('\n[A9] bounds: 100 Hz Poisson input, 5 s, U_0_ar 0.05 (numpy)')
    from brian2 import Network, StateMonitor, ms, seed
    n = 20
    seed(90)
    x0 = np.repeat([0.01, 0.5], n)
    source, target, S, _keep = poisson_network(M, 'Neuronal', np.full(2 * n, 100.0),
                                               np.zeros(2 * n, dtype=int), pipeline_sampler(),
                                               U_0_ar=0.05, x0=x0)
    variables = ('r_ampa', 'x_r_nmda', 'r_nmda')
    mon = StateMonitor(S, list(variables) + ['nar'], record=True, when='end', name='rec_bounds')
    Network(source, target, S, mon).run(5000 * ms)
    for k, val in enumerate((0.01, 0.5)):
        rows = slice(k * n, (k + 1) * n)
        r = {v: np.asarray(getattr(mon, v))[rows] for v in variables}
        q = np.asarray(mon.nar)[rows] * DT_MS * 1e-3
        check(all(np.all(np.isfinite(x)) and x.min() >= 0.0 and x.max() <= 1.0 for x in r.values())
              and q.sum() > 0,
              'x0 %.2f, %d synapses, %d quanta (at most %d per step): %s'
              % (val, n, round(q.sum()), round(q.max()),
                 ', '.join('%s in [%.4f, %.6f]' % (v, x.min(), x.max()) for v, x in r.items())))


# ---------------------------------------------------------------------------
# A10, A11
# ---------------------------------------------------------------------------
def a10(M, tmp, compiler):
    print('\n[A10] the gate alone')
    f = M.async_hill_function()
    nq, yr, n = np.meshgrid([0.0, 1.0, 2.0, 7.0], np.linspace(0.0, 50.0, 501), [1.4, 1.9], indexing='ij')
    out = np.asarray(f(nq, yr, n))
    want = yr ** n / (1.0 + yr ** n)
    m = nq >= 1
    check(out.shape == nq.shape and np.all(np.abs(out[m] - want[m]) <= 1e-12 * want[m]) and np.all(out[~m] == 0.0),
          'Python: yr^n / (1 + yr^n) where nq >= 1 (rel. 1e-12), exactly 0 where nq = 0 (%d values)' % out.size)
    check(np.all(out[yr == 0.0] == 0.0) and f(1.0, 0.0, 1.4) == 0.0, 'yr = 0 gives 0, no NaN')
    row = np.asarray(f(1.0, yr[0, :, 0], 1.4))
    check(np.ndim(f(1.0, 1.0, 1.9)) == 0 and f(1.0, 1.0, 1.9) == 0.5 and np.array_equal(row, out[1, :, 0])
          and np.array_equal(np.asarray(f(np.array([0.0, 1.0]), 1.0, 1.4)), [0.0, 0.5]),
          'scalars in, scalar out; scalars broadcast against arrays')
    g = M.async_hill_function()
    from brian2 import Function
    check(isinstance(f, Function) and isinstance(g, Function) and f is not g,
          'two calls return two distinct Function objects')
    if not compiler:
        skip('the Cython version of the gate: no C++ compiler')
        return
    from brian2 import NeuronGroup, Network, prefs, ms
    prefs.codegen.target = 'cython'
    prefs.codegen.runtime.cython.cache_dir = os.path.join(tmp, 'cython_cache')
    try:
        G = NeuronGroup(nq.size, 'nq : 1\nyr : 1\nnh : 1\nout : 1', name='gate_test',
                        namespace={'async_hill': g})
        G.nq, G.yr, G.nh, G.out = nq.ravel(), yr.ravel(), n.ravel(), -1.0
        G.run_regularly('out = async_hill(nq, yr, nh)', name='gate_test_op')
        Network(G).run(DT_MS * ms)
        got = np.asarray(G.out[:]).reshape(nq.shape)
    finally:
        prefs.codegen.target = 'numpy'
    check(np.all(np.abs(got[m] - want[m]) <= 1e-12 * want[m]) and np.all(got[~m] == 0.0),
          'Cython: the same values (rel. 1e-12)')


def a11(M):
    print('\n[A11] the file')
    with open(os.path.join(HERE, LIB_FILE), 'rb') as fh:
        raw = fh.read()
    lines = raw.split(b'\n')
    tag = b'[async receptors rule A] '
    marks = [b'# >>> ' + tag + b'module block >>>',
             b'# <<< ' + tag + b'module block <<<',
             b'    # >>> ' + tag + b'operation block >>>',
             b'    # <<< ' + tag + b'operation block <<<']
    counts = [lines.count(m) for m in marks]
    if not check(counts == [1, 1, 1, 1] and raw.count(tag) == 4, 'each marker line occurs once: %s' % counts):
        return
    m0, m1, o0, o1 = [lines.index(m) for m in marks]
    check(m0 < m1 < o0 < o1 and lines[m1 + 1:m1 + 3] == [b'', b'']
          and lines[m1 + 3].startswith(b'def Neuronal_Network(')
          and lines[o0 - 2:o0] == [b' ' * 17 + b')', b''],
          'module block two empty lines above Neuronal_Network; operation block one empty line '
          'below the synapses call')
    check(M.ASYNC_RECEPTOR_SCHEME == SCHEME, 'ASYNC_RECEPTOR_SCHEME = %r' % M.ASYNC_RECEPTOR_SCHEME)
    for mode in ('Neuronal', 'Full'):
        _, S = M.Neuronal_Network(4, Simulated_network=mode, synapse_type='facilitating',
                                  Binomial_fun=deterministic_sampler())
        ops = [o for o in S.contained_objects if o.name == OP_NAME]
        check(len(ops) == 1 and ops[0].when == 'after_groups' and ops[0].clock is S.clock,
              '%s: %d operation %s, slot %s, the group\'s clock'
              % (mode, len(ops), OP_NAME, ops[0].when if ops else None))
    blocks = b'\n'.join(lines[m0:m1 + 1] + lines[o0:o1 + 1])
    check(all(b < 128 for b in blocks) and b'\t' not in blocks and b'\r' not in raw,
          'the blocks are pure ASCII without tabs; no CR in the file')
    with open(os.path.abspath(__file__), 'rb') as fh:
        own = fh.read()
    check(all(b < 128 for b in own) and b'\r' not in own, 'this test: pure ASCII, no CR')
    old = git_show(LIB_FILE)
    if old is None:
        skip('the rest of the file against %s: git show failed' % PRE_COMMIT)
        return
    # Block 27, amendment 4: identification comments (`# codes:` lines, Block 31)
    # are not part of the comparison.
    rest = b'\n'.join(ln for ln in lines[:m0] + lines[m1 + 3:o0 - 1] + lines[o1 + 1:]
                      if not ln.lstrip(b' ').startswith(b'# codes:'))
    check(rest == old, 'without the two blocks and the identification comments the file is that of %s, '
          'byte for byte (%d bytes)' % (PRE_COMMIT, len(old)))


# ---------------------------------------------------------------------------
# compiled runs, each in its own process
# ---------------------------------------------------------------------------
def run_process(cmd, cwd):
    """Everything Brian2 builds goes below cwd (TMPDIR), removed at the end."""
    os.makedirs(cwd, exist_ok=True)
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd, env=dict(os.environ, TMPDIR=cwd))
    return r.returncode, r.stdout + r.stderr


def run_worker(name, tmp):
    cwd = os.path.join(tmp, 'worker_' + name)
    out = os.path.join(cwd, 'out.npz')
    code, log = run_process([sys.executable, os.path.abspath(__file__), '--worker', name, out], cwd)
    if code != 0 or not os.path.exists(out):
        print(log[-3000:])
        return None
    return dict(np.load(out))


A12_VARS = ('r_ampa', 'x_r_nmda', 'Y_S', 'x_S')


def a12_case():
    """5 isolated synapses, 0.5 s, about 20 Hz. uar decays in 1 ms, so 2500 p
    crosses the sampler's integer steps fast: float32 rounding cannot move a
    release to the next step. x0 = 0.005: the pool never limits the quanta."""
    n, n_steps = 5, 10000
    spikes = np.zeros((n_steps, 2 * n), dtype=bool)
    spikes[:, :n] = spike_trains(np.random.default_rng(12), n_steps, n, 20.0)
    return dict(i=np.arange(n), j=n + np.arange(n), spikes=spikes, sampler=deterministic_sampler()), \
        dict(U_0_ar=0.05, Omega_f_ar=1000.0, x0=0.005)


def worker_a12(out):
    from brian2 import Network, StateMonitor, get_device, ms, set_device
    set_device('cpp_standalone', directory=os.path.join(os.path.dirname(out), 'build'))
    M = lib()
    case, synapse = a12_case()
    N, S, sm = driven_network(M, 'Full', case['i'], case['j'], case['spikes'], case['sampler'], **synapse)
    end = StateMonitor(S, list(A12_VARS) + ['nar'], record=True, when='end', name='rec_end')
    mid = StateMonitor(S, 'x_S', record=True, when='before_thresholds', name='rec_mid')
    Network(N, S, sm, end, mid).run(len(case['spikes']) * DT_MS * ms)
    if type(get_device()).__name__ != 'CPPStandaloneDevice':
        raise RuntimeError('not a cpp_standalone run')
    np.savez(out, **collect(end, mid, sm, case['spikes'], A12_VARS))


def a12(M, tmp):
    print('\n[A12] cpp_standalone = numpy, deterministic case, Full mode')
    case, synapse = a12_case()
    a = run_driven(M, 'Full', variables=A12_VARS, **case, **synapse)
    b = run_worker('a12', tmp)
    if not check(b is not None, 'compiled and run'):
        return
    qa, qb = np.rint(a['quanta']), np.rint(b['quanta'])
    check(np.array_equal(qa, qb) and qa.sum() > 0,
          'the same quanta in every step (%d quanta, %d spikes)' % (qa.sum(), case['spikes'].sum()))
    for v in A12_VARS:
        e = np.max(np.abs(a[v].astype(np.float64) - b[v]))
        check(a[v].shape == b[v].shape and e <= TOL_TARGET[v],
              '%s%s: max |C++ - numpy| = %.1e (<= %g; largest value %.3f)'
              % (v, ' [mM]' if v == 'Y_S' else '', e, TOL_TARGET[v], a[v].max()))


RUN_ARGS = ['--simtime', '2', '--density', '1200', '--density_astro', '1200', '--c_max', '150',
            '--conn_prob', '0.2', '--conn_rule', 'flat', '--topology_mode', 'wallach',
            '--seed_run', '7', '--dpi', '50']
# main() of the driver in code_dir, its figures switched off (the 3-D topology
# figure fails at random, SPEC section 8)
DRIVER = r'''
import sys
sys.path.insert(0, %(code_dir)r)
import HPC_single_run as R
for _f in ('plot_spatial_layout', 'plot_3d_layered_topology', 'plot_neuronal_raster',
           'plot_astrocyte_raster'):
    setattr(R, _f, lambda *a, **k: None)
sys.argv = ['HPC_single_run.py'] + %(argv)r
R.main()
'''
SPIKE_KEYS = ('spk_N_t', 'spk_N_i', 'spk_A_t', 'spk_A_i')


def pipeline(code_dir, mode, cwd, extra):
    """One run of the pipeline; the arrays of its npz, or None (log printed)."""
    out = os.path.join(cwd, 'out')
    argv = ['--out_dir', out, '--lib_dir', code_dir, '--mode', mode] + RUN_ARGS + extra
    code, log = run_process([sys.executable, '-c', DRIVER % dict(code_dir=code_dir, argv=argv)], cwd)
    files = glob.glob(os.path.join(out, 'iter_*.npz'))
    if code != 0 or len(files) != 1:
        print('  exit %d, %d npz\n%s' % (code, len(files), log[-3000:]))
        return None
    z = dict(np.load(files[0]))
    shutil.rmtree(cwd, ignore_errors=True)
    return z


def a13(tmp):
    print('\n[A13] the pipeline with --U_0_ar 0 = that of %s (cpp_standalone, 2 s)' % PRE_COMMIT)
    old_dir = os.path.join(tmp, 'pre')
    os.makedirs(old_dir)
    for name in ('HPC_single_run.py', LIB_FILE, 'burst_metrics.py', 'burst_plots.py', 'synapse_pdist.csv'):
        data = git_show(name)
        if data is None:
            skip('A13: git show %s:%s failed' % (PRE_COMMIT, name))
            return
        with open(os.path.join(old_dir, name), 'wb') as fh:
            fh.write(data)
    for mode in ('Full', 'Neuronal'):
        old = pipeline(old_dir, mode, os.path.join(tmp, 'a13_old_' + mode), ['--U_0_ar', '0'])
        new = pipeline(HERE, mode, os.path.join(tmp, 'a13_new_' + mode), ['--U_0_ar', '0'])
        if not check(old is not None and new is not None, '%s: both runs exit 0 with one npz' % mode):
            continue
        check(all(np.array_equal(old[k], new[k]) for k in SPIKE_KEYS) and len(new['spk_N_t']) > 0,
              '%s: spike times and indices identical (%d neuron spikes, %d astrocyte events)'
              % (mode, len(new['spk_N_t']), len(new['spk_A_t'])))


def a14(tmp):
    print('\n[A14] the pipeline at the nominal parameters (cpp_standalone, 2 s)')
    for mode in ('Full', 'Neuronal'):
        z = pipeline(HERE, mode, os.path.join(tmp, 'a14_' + mode), [])
        check(z is not None and all(np.all(np.isfinite(z[k])) for k in ('spk_N_t', 'spk_A_t')),
              '%s: exit 0, one npz, every spike time finite%s' % (mode, '' if z is None else
              ' (%d neuron spikes, %d astrocyte events)' % (len(z['spk_N_t']), len(z['spk_A_t']))))


A15_N, A15_RATES = 400, (2.66, 10.0)              # synapses per rate, Hz
A15_DROP_S, A15_T_S, A15_REC_MS = 10.0, 40.0, 0.5
A15_WANT = dict(r_ampa=(0.010399, 0.015277), r_nmda=(0.3264, 0.4615))


def worker_a15(out):
    """Both rates in one network. All synapses of a rate converge on one passive
    target, whose summed r_*_tot / A15_N is the mean over those synapses."""
    from brian2 import Network, StateMonitor, ms, second, seed, set_device
    set_device('cpp_standalone', directory=os.path.join(os.path.dirname(out), 'build'))
    M = lib()
    seed(150)
    source, target, S, _keep = poisson_network(M, 'Neuronal', np.repeat(A15_RATES, A15_N),
                                               np.repeat([0, 1], A15_N), pipeline_sampler())
    mon = StateMonitor(target, ['r_ampa_tot', 'r_nmda_tot'], record=True, dt=A15_REC_MS * ms,
                       name='rec_mean')
    Network(source, target, S, mon).run((A15_DROP_S + A15_T_S) * second)
    keep = np.asarray(mon.t) >= A15_DROP_S - 1e-9
    np.savez(out, r_ampa=np.asarray(mon.r_ampa_tot)[:, keep].mean(axis=1) / A15_N,
             r_nmda=np.asarray(mon.r_nmda_tot)[:, keep].mean(axis=1) / A15_N)


def a15(tmp):
    print('\n[A15] time-averaged open fractions (cpp_standalone, %d synapses per rate, %g s)'
          % (A15_N, A15_T_S))
    d = run_worker('a15', tmp)
    if not check(d is not None, 'compiled and run'):
        return
    for v, wants in A15_WANT.items():
        for k, want in enumerate(wants):
            rel = d[v][k] / want - 1.0
            check(abs(rel) <= 0.03, 'mean %s at %g Hz: %.6f (want %g, %+.2f %%, within 3 %%)'
                  % (v, A15_RATES[k], d[v][k], want, 100 * rel))


def main():
    if '--worker' in sys.argv:
        name, out = sys.argv[sys.argv.index('--worker') + 1:][:2]
        {'a12': worker_a12, 'a15': worker_a15}[name](out)
        return 0
    tmp = tempfile.mkdtemp(prefix='async_receptors_smoke_')
    compiler = shutil.which('g++') is not None or shutil.which('c++') is not None

    def timed(step, *args):
        t0 = time.time()
        step(*args)
        print('  (%.0f s)' % (time.time() - t0), flush=True)
    try:
        M = lib()
        from brian2 import prefs
        prefs.codegen.target = 'numpy'
        for step in (a1_a6, a7, a8, a9):
            timed(step, M)
        timed(a10, M, tmp, compiler)
        timed(a11, M)
        if '--no-sim' in sys.argv or not compiler:
            why = '--no-sim' if '--no-sim' in sys.argv else 'no C++ compiler'
            for name in ('A12', 'A13', 'A14', 'A15'):
                skip('%s (%s)' % (name, why))
        else:
            timed(a12, M, tmp)
            for step in (a13, a14, a15):
                timed(step, tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print('\nRESULT: %d passed, %d failed%s' % (RESULTS['passed'], RESULTS['failed'],
          (', %d skipped' % RESULTS['skipped']) if RESULTS['skipped'] else ''))
    return 0 if RESULTS['failed'] == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
