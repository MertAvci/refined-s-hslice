"""Validate tools/rbg/rbg.py on Dunfield-Gong's 30 published super-special RBG links (28 Nov 2026).
Rows are parsed from their TeX tables (sources_v3/dg25/tables/friends_1.tex, friends_3.tex), so nothing is retyped.
For each: build (K_B, K_G); the smaller diagram is taken as DG's knot K, the other as the friend K'. Where K has a
SnapPy census name, check it is that knot and in which chirality. Then KnotJob gives s over F_3 for K' and K, to
compare with DG's note (s_F3(K') = +-2). Output tools/rbg/dg_pairs.csv, diagrams in runs/rbg_dg/.
Usage: validate_dg.py [BUILD_PROCS=4] [KNOTJOB_WORKERS=2]"""
import csv, os, re, subprocess, sys, time
import multiprocessing as mp

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
TAB = os.path.expanduser('~/spc4-lab/proofs/reviews/sources_v3/dg25/tables')
RUN = os.path.expanduser('~/spc4-lab/runs/rbg_dg')
OUT = f'{HERE}/dg_pairs.csv'
JAVA = '/opt/homebrew/opt/openjdk@23/bin/java'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
ROW = re.compile(r'^\s*\$([^$]+)\$\s*&\s*([A-Za-z]+)\s*&\s*\$(-?\d+)\$\s*&\s*(.*?)\\\\')


def rows():
    out = []
    for fn in ('friends_1.tex', 'friends_3.tex'):
        for line in open(f'{TAB}/{fn}'):
            if line.lstrip().startswith('%'):
                continue
            m = ROW.match(line)
            if m:
                name = re.sub(r'[_{}]', '', m.group(1))
                note = m.group(4).strip()
                f3 = re.search(r's_\{\\F_3\}\s*=\s*(-?\d+)', note)
                out.append(dict(table=fn[:-4], knot=name, dt=m.group(2), r=int(m.group(3)),
                                note=re.sub(r'\s+', ' ', note), dg_sF3_friend=int(f3.group(1)) if f3 else None))
    return out


def build(row):
    import snappy
    from rbg import pair, orientation_dets
    t0 = time.time()
    try:
        KB, KG, ch = pair(row['dt'], row['r'])
    except Exception as e:
        return dict(row, error=f'{type(e).__name__}: {e}'[:120])
    (kl, K), (fl, Kp) = sorted([('K_B', KB), ('K_G', KG)], key=lambda x: len(x[1].crossings))
    name_check = ''
    if row['knot'].startswith('K'):
        dets = orientation_dets(K.exterior(), snappy.Link(row['knot']).exterior())
        name_check = {frozenset({1}): 'same', frozenset({-1}): 'mirror', frozenset({1, -1}): 'amphichiral'}.get(
            frozenset(dets), 'NOT ISOMETRIC')
    safe = re.sub(r'[^A-Za-z0-9]', '_', row['knot']) + '_' + row['dt'][:6]
    paths = {}
    for lab, X in (('K', K), ('Kp', Kp)):
        p = f'{RUN}/{safe}_{lab}.txt'
        open(p, 'w').write(f'{safe}_{lab} = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(c) for c in X.PD_code()) + ']\n')
        paths[lab] = p
    return dict(row, K_is=kl, K_crossings=len(K.crossings), Kp_crossings=len(Kp.crossings),
                name_check=name_check, R=ch['R'], zero_ok=ch['zero_surgeries_match'],
                meridian_ok=ch['B']['meridian_ok'] and ch['G']['meridian_ok'],
                orient=f"B{ch['B']['orientation']}{'m' if ch['B']['mirrored'] else ''} G{ch['G']['orientation']}{'m' if ch['G']['mirrored'] else ''}",
                K_path=paths['K'], Kp_path=paths['Kp'], build_s=round(time.time() - t0))


def s3(path, tmo=900):
    try:
        p = subprocess.run([JAVA, '-Xmx4g', '-jar', KJ, os.path.basename(path), '-s3', '-nf'],
                           cwd=os.path.dirname(path), capture_output=True, text=True, timeout=tmo)
        m = re.search(r'S-Invariant mod 3\s*:\s*(-?\d+)', p.stdout + p.stderr)
        return int(m.group(1)) if m else 'NOPARSE'
    except subprocess.TimeoutExpired:
        return 'TIMEOUT'


def kj(row):
    if 'error' in row:
        return row
    t0 = time.time()
    row = dict(row, our_sF3_friend=s3(row['Kp_path']), our_sF3_K=s3(row['K_path']))
    row['kj_s'] = round(time.time() - t0)
    return row


def main():
    bp = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    kw = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    os.makedirs(RUN, exist_ok=True)
    R = rows(); print(len(R), 'rows parsed', flush=True)
    with mp.Pool(bp) as p:
        built = p.map(build, R)
    for b in built:
        print('built', b['knot'], b.get('error') or (b['K_crossings'], b['Kp_crossings'], b['name_check'],
                                                     b['zero_ok'], b['orient']), flush=True)
    with mp.Pool(kw) as p:
        done = list(p.imap(kj, built))
    F = ['table', 'knot', 'r', 'note', 'dg_sF3_friend', 'our_sF3_friend', 'our_sF3_K', 'K_is', 'K_crossings',
         'Kp_crossings', 'name_check', 'R', 'zero_ok', 'meridian_ok', 'orient', 'K_path', 'Kp_path', 'build_s', 'kj_s',
         'error', 'dt']
    with open(OUT, 'w', newline='') as f:
        w = csv.DictWriter(f, F, extrasaction='ignore'); w.writeheader(); w.writerows(done)
    for d in done:
        print(d['knot'], 'r', d['r'], '| DG s_F3(K\')', d['dg_sF3_friend'], '| ours', d.get('our_sF3_friend'),
              '| s_F3(K)', d.get('our_sF3_K'), '|', d.get('error', ''), flush=True)


if __name__ == '__main__':
    main()
