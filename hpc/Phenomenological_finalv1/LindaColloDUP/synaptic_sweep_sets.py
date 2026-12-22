#!/usr/bin/env python3
"""synaptic_sweep_sets.py -- the swept parameter sets of the synaptic check (SPEC Block 21, D-014, D-015).

For every row of the replayed sets file and every synaptic axis (asynchronous
release U_0_ar, U_max, Omega_f_ar, x0; depression Omega_d; facilitation
U_0_sr, Omega_f_sr), 5 levels evenly spaced in log over campaign n01's box,
the other 37 values kept. Each row keeps its base vector's seed_master (read
from the base replay's plan), so every level of a vector runs on that
vector's replay topology. Rows are split into chunks by base vector, one sets
file per chunk, each launched as its own replay campaign.

    python3 synaptic_sweep_sets.py --sets ann_parameter_sets.csv \
        --base_plan campaign_replay_lcdup15_n01_A1sets/replay_plan.json \
        --lib_dir . --out_dir synsweep_sets [--n_chunks 8]

Writes <out_dir>/synsweep_c<k>.csv and <out_dir>/synsweep_manifest.json.

A pilot (D-016): --bases w27_J --axes Omega_d --box 0.02 0.05 --n_chunks 1
sweeps one axis of one vector over another range (values outside the
campaign box are run as given: the freeze keeps them).

The neuron sweep (amendment 2, D-035, D-037; analysed by Block 28):
--design neuron sweeps Cm, VR, VA (candidates) and Sigma, gbarA, delta_gA,
tauA (references) over their own boxes, 5 levels evenly spaced on the axis's
scale (linear: Cm, VR, VA, Sigma; log: gbarA, delta_gA, tauA; exit status 2
when the library in --lib_dir disagrees), plus one row per set with the set
unchanged (<set_id>__base_l0), and a column sweep_value:

    python3 synaptic_sweep_sets.py --design neuron --sets ann_parameter_sets.csv \
        --base_plan campaign_replay_lcdup15_n01_A1sets/replay_plan.json \
        --lib_dir . --out_dir neursweep_sets [--n_chunks 8]

Writes <out_dir>/neursweep_c<k>.csv and <out_dir>/neursweep_manifest.json.

Last line: "[synsweep] wrote <n> rows (<s> sets, <v> distinct base vectors, x <a> axes x <n_levels> levels[ + base]) in <c> chunk(s)".
Pure ASCII, LF line endings.
"""
import argparse
import json
import os
import sys
from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import replay_sets as RS   # noqa: E402

# campaign n01's boxes for the 7 axes [APPLY_LCDUP.txt, n01; U_0_sr (0.1, 1.0) until 2026-11-03]
N01_BOXES = {
    'U_0_ar': (1e-4, 0.05), 'U_max': (0.1, 1.0), 'Omega_f_ar': (0.1, 4.5), 'x0': (0.05, 0.5),
    'Omega_d': (0.1, 4.5), 'U_0_sr': (0.1, 1.0), 'Omega_f_sr': (0.1, 4.5),
}
N_LEVELS = 5
BASE_AXIS = 'base'               # sweep_axis of the row that repeats the set unchanged


@dataclass(frozen=True)
class Design:
    """The axes of a sweep: boxes in the registry's natural units, scale
    'linear' or 'log' per axis, and the prefix of the files written."""
    prefix: str
    boxes: Dict[str, Tuple[float, float]]
    scales: Dict[str, str]
    with_base: bool              # base rows always written


DESIGNS = {
    'synaptic': Design('synsweep', N01_BOXES, {a: 'log' for a in N01_BOXES}, False),
    # D-035, D-037: candidates Cm [pF], VR, VA [mV]; references Sigma [mV],
    # gbarA, delta_gA [nS], tauA [ms] on campaign n02's boxes
    'neuron': Design(
        'neursweep',
        {'Cm': (9.2, 34.5), 'VR': (-68.2, -53.0), 'VA': (-73.0, -38.0), 'Sigma': (1.0, 15.0),
         'gbarA': (0.01, 10.0), 'delta_gA': (0.005, 30.0), 'tauA': (3.0, 20000.0)},
        {'Cm': 'linear', 'VR': 'linear', 'VA': 'linear', 'Sigma': 'linear',
         'gbarA': 'log', 'delta_gA': 'log', 'tauA': 'log'},
        True),
}


def box_ok(lo, hi, scale='log'):
    """A log axis needs 0 < lo < hi, a linear one lo < hi; both finite."""
    return bool(np.isfinite(lo) and np.isfinite(hi) and lo < hi and (scale == 'linear' or lo > 0))


def levels(lo, hi, n=N_LEVELS, scale='log'):
    """n values evenly spaced over [lo, hi], ends included: in log (scale
    'log') or in the value itself ('linear')."""
    if scale == 'linear':
        return np.linspace(lo, hi, n)
    return np.exp(np.linspace(np.log(lo), np.log(hi), n))


def scale_problems(design, lib):
    """The design's axes whose scale is not the library's (log = its index is
    in LOG_PARAMS), one message each; empty = they agree."""
    out = []
    for axis, scale in design.scales.items():
        if axis not in lib.param_names:
            out.append('axis %s is not in the registry of the library' % axis)
            continue
        have = 'log' if lib.param_names.index(axis) in set(lib.log_idx) else 'linear'
        if have != scale:
            out.append('axis %s is %s in the design and %s in the library' % (axis, scale, have))
    return out


def build(sets, base_plan, lib, n_chunks, boxes=None, n_levels=N_LEVELS, design='synaptic',
          with_base=False):
    """(list of chunk DataFrames, manifest dict). boxes: {axis: (lo, hi)},
    axes of the design, default all of them on its boxes. with_base adds one
    unchanged row per set; the neuron design always has it. The column
    sweep_value (x_l, empty on base rows) is written with the base rows."""
    d = DESIGNS[design]
    with_base = bool(with_base or d.with_base)
    boxes = dict(d.boxes) if boxes is None else boxes
    problems = scale_problems(d, lib)
    problems += ['axis %s: bad box [%g, %g] for a %s axis' % (a, lo, hi, d.scales[a])
                 for a, (lo, hi) in boxes.items() if not box_ok(lo, hi, d.scales[a])]
    if problems:
        raise ValueError('; '.join(problems))
    seed_of = {}
    for v in base_plan['vectors']:
        for sid in v['set_ids']:
            seed_of[str(sid)] = int(v['seed_master'])
    missing = sorted(set(sets['set_id'].astype(str)) - set(seed_of))
    if missing:
        raise ValueError('set_ids not in the base plan: %s' % missing)
    names = list(lib.param_names)
    named = RS._named_columns(list(sets.columns), names)
    levels_of = {a: levels(lo, hi, n_levels, d.scales[a]) for a, (lo, hi) in boxes.items()}

    def tag(q, sid, axis, li):
        q['set_id'] = '%s__%s_l%d' % (sid, axis, li)
        q['seed_master'] = seed_of[sid]
        q['sweep_base'] = sid
        q['sweep_axis'] = axis
        q['sweep_level'] = li

    rows = []
    for _, r in sets.iterrows():
        sid = str(r['set_id'])
        for axis in boxes:
            j = names.index(axis)
            for li, x in enumerate(levels_of[axis]):
                q = r.copy()
                q['%s%d' % (RS.PARAMS_PREFIX, j)] = float(x)
                if '%s%d' % (RS.THETA_PREFIX, j) in q.index:
                    q['%s%d' % (RS.THETA_PREFIX, j)] = float(np.log(x) if d.scales[axis] == 'log' else x)
                for col, n in named.items():
                    if n == axis:
                        q[col] = float(x)
                if 'u_%s' % axis in q.index:
                    q['u_%s' % axis] = li / max(n_levels - 1.0, 1.0)
                tag(q, sid, axis, li)
                if with_base:
                    q['sweep_value'] = float(x)
                rows.append(q)
        if with_base:
            q = r.copy()
            tag(q, sid, BASE_AXIS, 0)
            q['sweep_value'] = np.nan
            rows.append(q)
    out = pd.DataFrame(rows)
    bases = sorted(set(out['seed_master']))           # one base vector = one seed_master
    chunk_of = {b: i % n_chunks for i, b in enumerate(bases)}
    chunks = [out[out['seed_master'].map(chunk_of) == c] for c in range(n_chunks)]
    manifest = {'axes': {a: {'box': list(b), 'levels': levels_of[a].tolist()}
                         for a, b in boxes.items()},
                'n_levels': n_levels, 'n_rows': len(out), 'n_base_rows': len(sets),
                'n_base_vectors': len(bases),
                'chunks': [{'chunk': c, 'rows': int(len(k)), 'base_vectors': int(k['seed_master'].nunique())}
                           for c, k in enumerate(chunks)]}
    if design != 'synaptic':                          # the synaptic manifest stays as it was
        manifest = dict({'design': design}, **manifest)
        for a, entry in manifest['axes'].items():
            manifest['axes'][a] = dict({'index': names.index(a), 'scale': d.scales[a]}, **entry)
    return chunks, manifest


def main(argv=None):
    p = argparse.ArgumentParser(description='SPEC Block 21: the swept sets of the synaptic check '
                                            'and of the neuron sweep.')
    p.add_argument('--design', choices=sorted(DESIGNS), default='synaptic')
    p.add_argument('--sets', required=True)
    p.add_argument('--base_plan', required=True, help='replay_plan.json of the base replay')
    p.add_argument('--lib_dir', required=True)
    p.add_argument('--out_dir', required=True)
    p.add_argument('--n_chunks', type=int, default=8)
    p.add_argument('--bases', default=None, help='comma list of set_ids (default: every row)')
    p.add_argument('--axes', default=None, help='comma list of axes (default: the design\'s 7)')
    p.add_argument('--box', nargs=2, type=float, default=None, metavar=('LO', 'HI'),
                   help='range of the one axis of --axes (default: the design\'s box)')
    p.add_argument('--n_levels', type=int, default=N_LEVELS)
    p.add_argument('--with_base', action='store_true',
                   help='one more row per set, the set unchanged (always on with --design neuron)')
    a = p.parse_args(argv)
    design = DESIGNS[a.design]
    with_base = bool(a.with_base or design.with_base)
    sets = pd.read_csv(a.sets, float_precision='round_trip')
    if a.bases:
        want = [x.strip() for x in a.bases.split(',')]
        unknown = sorted(set(want) - set(sets['set_id'].astype(str)))
        if unknown:
            print('ERROR: --bases %s not in %s' % (unknown, a.sets))
            return 2
        sets = sets[sets['set_id'].astype(str).isin(want)]
    axes = [x.strip() for x in a.axes.split(',')] if a.axes else list(design.boxes)
    if any(x not in design.boxes for x in axes):
        print('ERROR: --axes must be among %s' % list(design.boxes))
        return 2
    if a.box is not None and len(axes) != 1:
        print('ERROR: --box needs exactly one axis in --axes')
        return 2
    boxes = {x: (tuple(a.box) if a.box is not None else design.boxes[x]) for x in axes}
    bad = [x for x, (lo, hi) in boxes.items() if not box_ok(lo, hi, design.scales[x])]
    if bad:
        print('ERROR: a box must satisfy lo < hi, and 0 < lo on a log axis: %s'
              % ', '.join('%s %s (%s)' % (x, boxes[x], design.scales[x]) for x in bad))
        return 2
    with open(a.base_plan) as fh:
        base_plan = json.load(fh)
    lib = RS.load_library(a.lib_dir, RS.ReplayConfig().sweep_group)
    problems = scale_problems(design, lib)
    if problems:
        print('ERROR: --lib_dir %s: %s' % (a.lib_dir, '; '.join(problems)))
        return 2
    chunks, manifest = build(sets, base_plan, lib, int(a.n_chunks), boxes, int(a.n_levels),
                             a.design, with_base)
    os.makedirs(a.out_dir, exist_ok=True)
    for c, d in enumerate(chunks):
        d.to_csv(os.path.join(a.out_dir, '%s_c%d.csv' % (design.prefix, c)), index=False, float_format='%.17g')
        print('[synsweep] chunk %d: %d rows, %d base vectors' % (c, len(d), d['seed_master'].nunique()))
    with open(os.path.join(a.out_dir, '%s_manifest.json' % design.prefix), 'w') as fh:
        json.dump(manifest, fh, indent=1)
    print('[synsweep] wrote %d rows (%d sets, %d distinct base vectors, x %d axes x %d levels%s) in %d chunk(s)'
          % (manifest['n_rows'], manifest['n_base_rows'], manifest['n_base_vectors'], len(boxes),
             int(a.n_levels), ' + base' if with_base else '', len(chunks)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
