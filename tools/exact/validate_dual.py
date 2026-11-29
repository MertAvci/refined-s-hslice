"""Validate dual_dump.py: certify s~c of the mirror from the dual of a knot's dump, where the answer is known.
Cases: P2 and P4 (both sides already certified from their own dumps: friend 0, mirror of friend -2), and the 36 small
knots of validate_cert.py (runs/cert_validation/*/d_1.txt), where s~c(mirror) = -minus_sc_mK from the pairs table.
For each: dual_dump.py, sc_cert.py on the dual, check_cert.py on the certificate.
Usage: validate_dual.py"""
import csv, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PY = os.path.expanduser('~/spc4-lab/venv/bin/python')
RUNS = os.path.expanduser('~/spc4-lab/runs')
WORK = f'{RUNS}/dual_validation'


def one(name, dump, want):
    w = os.path.join(WORK, name); os.makedirs(w, exist_ok=True)
    d, c = os.path.join(w, 'dual_d1.txt'), os.path.join(w, 'cert.json')
    subprocess.run([PY, 'dual_dump.py', dump, d], cwd=HERE, check=True)
    s = subprocess.run([PY, 'sc_cert.py', d, c], cwd=HERE, capture_output=True, text=True)
    res = [l for l in s.stdout.splitlines() if l.startswith('RESULT')]
    got = res[0].split('s~c = ')[1].split()[0] if res and 's~c = ' in res[0] else '?'
    valid = os.path.exists(c) and 'CERTIFICATE VALID' in subprocess.run(
        [PY, 'check_cert.py', d, c], cwd=HERE, capture_output=True, text=True).stdout
    ok = got == want and valid
    print(f'{name:22s} want {want:>3s} | dual gives {got:>3s} | check {"valid" if valid else "INVALID"} | '
          f'{"OK" if ok else "MISMATCH"}', flush=True)
    return ok


def main():
    pairs = {r['knot']: r for r in csv.DictReader(open(os.path.expanduser('~/spc4-lab/tools/scan/thm9_small_pairs.csv')))}
    cases = [('P2 friend (dual of P2m)', f'{RUNS}/pilot/P2m_dump/d_1.txt', '0'),
             ('P2 mirror (dual of P2)', f'{RUNS}/pilot/P2_dump/d_1.txt', '-2'),
             ('P4 friend (dual of P4m)', f'{RUNS}/pilot/P4m_dump/d_1.txt', '0'),
             ('P4 mirror (dual of P4)', f'{RUNS}/pilot/P4_dump/d_1.txt', '-2')]
    for k in sorted(os.listdir(f'{RUNS}/cert_validation')):
        d = f'{RUNS}/cert_validation/{k}/d_1.txt'
        if os.path.exists(d) and k in pairs:
            cases.append((f'm{k}', d, str(-int(pairs[k]['minus_sc_mK']))))
    bad = sum(not one(*c) for c in cases)
    print(f'{len(cases)} cases:', 'ALL OK' if bad == 0 else f'{bad} PROBLEMS')


if __name__ == '__main__':
    main()
