"""Where a data set's recordings and SBI's tables about them are (SPEC Block
24): one JSON file per data set in datasets/. Reading and validation only.
Pure ASCII, LF line endings.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, fields
from typing import Tuple


@dataclass(frozen=True)
class DataSet:
    name: str
    label: str                       # for titles
    class_names: Tuple[str, ...]     # the name of cls 0, 1, ...
    raw_root: str                    # folder of the raw recordings
    cohort_manifest: str             # SBI's cohort_manifest.json: the well order
    recordings_map: str              # csv: extracted_path -> raw_path_new
    recordings_map_root: str         # first part of its extracted_path
    patches_csv: str                 # wt_bank.py: the electrodes of each region
    windows_csv: str                 # wt_bank.py: the windows of each region
    bank_shard: str                  # wt_bank.py: the bank of the normalised pooling
    hier_windows_csv: str            # look_hier.py: the windows that have a set
    t_win_s: float = 180.0           # s, length of a window
    n_electrodes: int = 9            # electrodes of a region


def load_dataset(path: str) -> DataSet:
    """The data set of a JSON file; keys starting with '_' are comments. A
    missing, unknown or wrongly typed key is a ValueError."""
    with open(path) as fh:
        d = {k: v for k, v in json.load(fh).items() if not k.startswith('_')}
    known = {f.name for f in fields(DataSet)}
    unknown = sorted(set(d) - known)
    missing = sorted(known - set(d) - {'t_win_s', 'n_electrodes'})
    if unknown or missing:
        raise ValueError('%s: missing keys %s, unknown keys %s' % (path, missing, unknown))
    if not isinstance(d['class_names'], list) or not d['class_names']:
        raise ValueError('%s: class_names must be a non-empty list' % path)
    d['class_names'] = tuple(str(c) for c in d['class_names'])
    for k in known - {'class_names', 't_win_s', 'n_electrodes'}:
        if not isinstance(d[k], str) or not d[k]:
            raise ValueError('%s: %s must be a non-empty text' % (path, k))
    d['t_win_s'] = float(d.get('t_win_s', 180.0))
    d['n_electrodes'] = int(d.get('n_electrodes', 9))
    if not d['t_win_s'] > 0.0 or d['n_electrodes'] < 1:
        raise ValueError('%s: t_win_s must be > 0 and n_electrodes >= 1' % path)
    return DataSet(**d)
