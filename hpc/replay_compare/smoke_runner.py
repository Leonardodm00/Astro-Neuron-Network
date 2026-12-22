"""The runner of this folder's newer smoke tests: every test_* of a module,
one PASS / FAIL / ERROR / SKIP line each, the details of the failures, then
"-- <p> pass, <f> fail, <e> error, <t> todo, <s> skip". Exit status 1 when a
check failed, errored or is TODO. Pure ASCII, LF line endings.
"""
from __future__ import annotations

import importlib.metadata
import os
import platform
import time
import traceback
import unittest


def run(namespace: dict, packages=('numpy', 'scipy', 'pandas', 'matplotlib')) -> int:
    """Run the test_* functions of `namespace` (a module's globals()), in order."""
    print('== %s' % os.path.basename(namespace['__file__']))
    print(' | '.join(['python %s' % platform.python_version()]
                     + ['%s %s' % (p, importlib.metadata.version(p)) for p in packages]))
    results = []
    for name, func in [(k, v) for k, v in list(namespace.items()) if k.startswith('test_') and callable(v)]:
        t0 = time.perf_counter()
        try:
            detail = func() or ''
            status = 'PASS'
        except unittest.SkipTest as exc:
            status, detail = 'SKIP', str(exc)
        except NotImplementedError as exc:
            status, detail = 'TODO', str(exc)
        except AssertionError:
            status, detail = 'FAIL', traceback.format_exc()
        except Exception:                      # reported, never hidden
            status, detail = 'ERROR', traceback.format_exc()
        results.append((name, status, time.perf_counter() - t0, str(detail)))
    width = max(len(r[0]) for r in results)
    for name, status, sec, detail in results:
        note = detail.strip().splitlines()[-1] if detail.strip() else ''
        print(('%-5s  %-*s  %7.2f s  %s' % (status, width, name, sec, note)).rstrip())
    for name, status, _sec, detail in results:
        if status in ('FAIL', 'ERROR'):
            print('\n---- %s: %s\n%s' % (status, name, detail.strip()))
    n = {s: sum(r[1] == s for r in results) for s in ('PASS', 'FAIL', 'ERROR', 'TODO', 'SKIP')}
    print('\n-- ' + ', '.join('%d %s' % (v, k.lower()) for k, v in n.items()))
    return 1 if n['FAIL'] + n['ERROR'] + n['TODO'] else 0
