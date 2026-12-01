"""Compute sc~(L,k) for every line of inputs_links.txt, write certificates,
run the separate checker, and write results.json.

For every input we also record two robustness values (no certificates):
  value_typeY : the same computation with a type-Y edge assignment,
  value_flip  : the type-X computation on the Viro-flipped diagram (plane
                reflected and all crossings switched; same oriented link).
"""
import sys
import os
import json
import time
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from exlink.diagram import Diagram, parse_input_line            # noqa: E402
from exlink.sc import compute_sc                                 # noqa: E402
from exlink.verify import verify                                 # noqa: E402
from exlink.certio import write_cert                             # noqa: E402


def viro_flip(D):
    """Reflect the plane and switch every crossing (rotation by pi about an
    axis in the plane): same oriented link, mirrored planar picture."""
    out = []
    for x, (a, b, c, d) in enumerate(D.pd):
        if D.sign[x] > 0:          # over strand d -> b becomes the under strand
            out.append((d, c, b, a))
        else:                      # over strand b -> d
            out.append((b, a, d, c))
    return out


def main():
    lines = [l for l in open(os.path.join(HERE, 'inputs_links.txt')) if l.strip()]
    only = set(sys.argv[1:])
    results = []
    for line in lines:
        name, pd, comps, base = parse_input_line(line)
        if only and name not in only:
            continue
        D = Diagram(pd, comps, base)
        t0 = time.time()
        r = compute_sc(D, base, 'X')
        t_compute = time.time() - t0
        errs = verify(r['Ce'], r['Co'], r['tau'], r['cert'])
        path = os.path.join(HERE, 'certs', name + '.json')
        write_cert(path, name, D, base, r, r['eps'], 'X')
        t1 = time.time()
        chk = subprocess.run([sys.executable, os.path.join(HERE, 'check_link_cert.py'), path],
                             capture_output=True, text=True)
        t_check = time.time() - t1
        verdict = 'ACCEPTED' if chk.returncode == 0 and 'ACCEPTED' in chk.stdout else 'REJECTED'
        # robustness values
        rY = compute_sc(D, base, 'Y', cert=False)
        Df = Diagram(viro_flip(D), comps, base)
        assert Df.sign == D.sign
        rF = compute_sc(Df, base, 'X', cert=False)
        info = r['info']
        res = {
            'name': name,
            'value': r['value'],
            'qstar': r['qstar'],
            'ii_holds_at_qstar': info['ii_at_qstar'],
            'certificate': os.path.relpath(path, HERE),
            'checker_verdict': verdict,
            'checker_output': chk.stdout.strip() + chk.stderr.strip(),
            'self_check_errors': errs,
            'run_time_s': round(t_compute, 3),
            'check_time_s': round(t_check, 3),
            'crossings': D.n, 'components': len(D.components),
            'base_component': D.base_comp,
            'value_typeY': rY['value'],
            'value_flip': rF['value'],
            'face_counts': info['face_counts'],
            'certificate_size_bytes': os.path.getsize(path),
        }
        results.append(res)
        print(name, res['value'], verdict, errs, '%.1fs' % t_compute, 'Y:', rY['value'],
              'flip:', rF['value'], flush=True)
    out = os.path.join(HERE, 'results.json')
    if only and os.path.exists(out):
        old = {x['name']: x for x in json.load(open(out))['results']}
        for x in results:
            old[x['name']] = x
        results = [old[k] for k in sorted(old)]
    json.dump({'invariant': 'sc~(L,k), Definition A (reduced, complete refinement)',
               'results': results}, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
