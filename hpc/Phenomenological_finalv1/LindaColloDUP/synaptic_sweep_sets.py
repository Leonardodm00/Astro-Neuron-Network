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
Last line: "[synsweep] wrote <n> rows (<s> sets, <v> distinct base vectors, x 7 axes x 5 levels) in <c> chunk(s)".
Pure ASCII, LF line endings.
"""
import argparse
import json
import os
import sys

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


def levels(lo, hi, n=N_LEVELS):
    """n values evenly spaced in log over [lo, hi], ends included."""
    return np.exp(np.linspace(np.log(lo), np.log(hi), n))


def build(sets, base_plan, lib, n_chunks, boxes=None, n_levels=N_LEVELS):
    """(list of chunk DataFrames, manifest dict). boxes: {axis: (lo, hi)},
    default N01_BOXES."""
    boxes = dict(N01_BOXES) if boxes is None else boxes
    seed_of = {}
    for v in base_plan['vectors']:
        for sid in v['set_ids']:
            seed_of[str(sid)] = int(v['seed_master'])
    missing = sorted(set(sets['set_id'].astype(str)) - set(seed_of))
    if missing:
        raise ValueError('set_ids not in the base plan: %s' % missing)
    names = list(lib.param_names)
    named = RS._named_columns(list(sets.columns), names)
    rows = []
    for _, r in sets.iterrows():
        sid = str(r['set_id'])
        for axis, (lo, hi) in boxes.items():
            j = names.index(axis)
            if j not in set(lib.log_idx):
                raise ValueError('axis %s is not a log axis of the library' % axis)
            for li, x in enumerate(levels(lo, hi, n_levels)):
                q = r.copy()
                q['set_id'] = '%s__%s_l%d' % (sid, axis, li)
                q['%s%d' % (RS.PARAMS_PREFIX, j)] = float(x)
                if '%s%d' % (RS.THETA_PREFIX, j) in q.index:
                    q['%s%d' % (RS.THETA_PREFIX, j)] = float(np.log(x))
                for col, n in named.items():
                    if n == axis:
                        q[col] = float(x)
                if 'u_%s' % axis in q.index:
                    q['u_%s' % axis] = li / max(n_levels - 1.0, 1.0)
                q['seed_master'] = seed_of[sid]
                q['sweep_base'] = sid
                q['sweep_axis'] = axis
                q['sweep_level'] = li
                rows.append(q)
    out = pd.DataFrame(rows)
    bases = sorted(set(out['seed_master']))           # one base vector = one seed_master
    chunk_of = {b: i % n_chunks for i, b in enumerate(bases)}
    chunks = [out[out['seed_master'].map(chunk_of) == c] for c in range(n_chunks)]
    manifest = {'axes': {a: {'box': list(b), 'levels': levels(b[0], b[1], n_levels).tolist()}
                         for a, b in boxes.items()},
                'n_levels': n_levels, 'n_rows': len(out), 'n_base_rows': len(sets),
                'n_base_vectors': len(bases),
                'chunks': [{'chunk': c, 'rows': int(len(d)), 'base_vectors': int(d['seed_master'].nunique())}
                           for c, d in enumerate(chunks)]}
    return chunks, manifest


def main(argv=None):
    p = argparse.ArgumentParser(description='SPEC Block 21: the swept sets of the synaptic check.')
    p.add_argument('--sets', required=True)
    p.add_argument('--base_plan', required=True, help='replay_plan.json of the base replay')
    p.add_argument('--lib_dir', required=True)
    p.add_argument('--out_dir', required=True)
    p.add_argument('--n_chunks', type=int, default=8)
    p.add_argument('--bases', default=None, help='comma list of set_ids (default: every row)')
    p.add_argument('--axes', default=None, help='comma list of axes (default: the 7)')
    p.add_argument('--box', nargs=2, type=float, default=None, metavar=('LO', 'HI'),
                   help='range of the one axis of --axes (default: n01\'s box)')
    p.add_argument('--n_levels', type=int, default=N_LEVELS)
    a = p.parse_args(argv)
    sets = pd.read_csv(a.sets, float_precision='round_trip')
    if a.bases:
        want = [x.strip() for x in a.bases.split(',')]
        unknown = sorted(set(want) - set(sets['set_id'].astype(str)))
        if unknown:
            print('ERROR: --bases %s not in %s' % (unknown, a.sets))
            return 2
        sets = sets[sets['set_id'].astype(str).isin(want)]
    axes = [x.strip() for x in a.axes.split(',')] if a.axes else list(N01_BOXES)
    if any(x not in N01_BOXES for x in axes):
        print('ERROR: --axes must be among %s' % list(N01_BOXES))
        return 2
    if a.box is not None and len(axes) != 1:
        print('ERROR: --box needs exactly one axis in --axes')
        return 2
    boxes = {x: (tuple(a.box) if a.box is not None else N01_BOXES[x]) for x in axes}
    if any(not 0 < lo < hi for lo, hi in boxes.values()):
        print('ERROR: a box must satisfy 0 < lo < hi: %s' % boxes)
        return 2
    with open(a.base_plan) as fh:
        base_plan = json.load(fh)
    lib = RS.load_library(a.lib_dir, RS.ReplayConfig().sweep_group)
    chunks, manifest = build(sets, base_plan, lib, int(a.n_chunks), boxes, int(a.n_levels))
    os.makedirs(a.out_dir, exist_ok=True)
    for c, d in enumerate(chunks):
        d.to_csv(os.path.join(a.out_dir, 'synsweep_c%d.csv' % c), index=False, float_format='%.17g')
        print('[synsweep] chunk %d: %d rows, %d base vectors' % (c, len(d), d['seed_master'].nunique()))
    with open(os.path.join(a.out_dir, 'synsweep_manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=1)
    print('[synsweep] wrote %d rows (%d sets, %d distinct base vectors, x %d axes x %d levels) in %d chunk(s)'
          % (manifest['n_rows'], manifest['n_base_rows'], manifest['n_base_vectors'], len(boxes),
             int(a.n_levels), len(chunks)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
