"""Validate sc_cert.py + check_cert.py on small knots with known pairs (thm9_small_pairs.csv), s = 0 only.
For each knot: KnotJob_dump.jar -scr (pass 1 = s~c of the knot itself = first entry of the pair), sc_cert.py on the
pass-1 dump, check_cert.py on the certificate; the certified value must equal KnotJob's first entry.  For every
certificate a tampered copy (one entry of z, or one bit of lam, changed) must be rejected.
Usage: validate_cert.py N_PER_CLASS [SEED]"""
import csv, json, os, random, subprocess, sys
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from cc_scan import consecutive_pd

HERE = os.path.dirname(os.path.abspath(__file__))
PY = os.path.expanduser('~/spc4-lab/venv/bin/python')
JAVA = '/opt/homebrew/opt/openjdk@25/bin/java'
JAR = os.path.expanduser('~/spc4-lab/tools/fastfinish/KnotJob_dump.jar')
WORK = os.path.expanduser('~/spc4-lab/runs/cert_validation')


def run(name, pd):
    w = os.path.join(WORK, name); os.makedirs(w, exist_ok=True)
    open(os.path.join(w, 'k.txt'), 'w').write(f"{name} = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
    p = subprocess.run([JAVA, '-Dkj.dump=d', '-Xmx1g', '-jar', JAR, 'k.txt', '-scr', '-nf'], cwd=w, capture_output=True,
                       text=True, timeout=600)
    kj = [l for l in p.stdout.splitlines() if 'Complete reduced' in l]
    s = subprocess.run([PY, 'sc_cert.py', os.path.join(w, 'd_1.txt'), os.path.join(w, 'cert.json')], cwd=HERE,
                       capture_output=True, text=True)
    res = [l for l in s.stdout.splitlines() if l.startswith('RESULT')]
    if not os.path.exists(os.path.join(w, 'cert.json')):
        return kj, res, None, None
    c = subprocess.run([PY, 'check_cert.py', os.path.join(w, 'd_1.txt'), os.path.join(w, 'cert.json')], cwd=HERE,
                       capture_output=True, text=True).stdout
    C = json.load(open(os.path.join(w, 'cert.json')))
    if C['outcome'] == '-2':
        i = next((t for t, x in enumerate(C['lam']) if x == 1), 0); C['lam'][i] = 1 - C['lam'][i]
    else:
        i = next(t for t, x in enumerate(C['z']) if x != '0'); C['z'][i] = str(int(C['z'][i]) + 1)
    json.dump(C, open(os.path.join(w, 'tampered.json'), 'w'))
    t = subprocess.run([PY, 'check_cert.py', os.path.join(w, 'd_1.txt'), os.path.join(w, 'tampered.json')], cwd=HERE,
                       capture_output=True, text=True).stdout
    return kj, res, 'CERTIFICATE VALID' in c, 'CERTIFICATE VALID' not in t


def main():
    n = int(sys.argv[1]); rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    rows = [r for r in csv.DictReader(open(os.path.expanduser('~/spc4-lab/tools/scan/thm9_small_pairs.csv')))
            if r['s_Q'] == '0' and r['sc_K'] != '' and int(r['crossings']) <= 13]
    groups = {('-2', '0'): [], ('0', '2'): [], ('0', '0'): []}
    for r in rows:
        k = (r['sc_K'], r['minus_sc_mK'])
        if k in groups: groups[k].append(r)
    bad = 0
    for k, lst in groups.items():
        for r in rng.sample(lst, min(n, len(lst))):
            pd, _ = consecutive_pd(snappy.Link(r['knot']))
            kj, res, valid, rejects = run(r['knot'], pd)
            want = r['sc_K']
            got = res[0].split('s~c = ')[1].split()[0] if res and 's~c = ' in res[0] else res
            good = got == want and valid and rejects
            bad += not good
            print(f"{r['knot']:12s} pair ({k[0]},{k[1]}) KnotJob {kj[0].split(':')[1].strip() if kj else '?'} | cert {got} "
                  f"| check {'valid' if valid else valid} | tampered rejected {rejects} | {'OK' if good else 'MISMATCH'}",
                  flush=True)
    print('ALL OK' if bad == 0 else f'{bad} PROBLEMS')


if __name__ == '__main__':
    main()
