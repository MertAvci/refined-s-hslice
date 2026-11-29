"""Falsification test of the every-n statement on the 149 knots (28 Nov 2026). For a knot on the CP2 side
(s~c(K) = -2), Conjecture A for every n forbids unknotting it by changing positive crossings only (that would make it
H-slice in #^n CP^2); on the CP2bar side, negative crossings only. Census diagram from snappy, subsets of one sign up
to size 4, unknot test = knot Floer genus 0. The other sign is recorded as data. Output thm9_every_n_unknotting.csv."""
import csv, sys, time
import multiprocessing as mp
import snappy
from one_sign_unknotting import search

def one(r):
    t0 = time.time(); L = snappy.Link(r['knot']); bad = +1 if r['side'] == 'CP2' else -1
    nb, tb, hb = search(L, bad, 4); na, ta, ha = search(L, -bad, 4)
    return dict(knot=r['knot'], side=r['side'], crossings=len(L.crossings), forbidden_sign=bad,
                forbidden_subsets=tb, forbidden_unknot=str(hb[0]) if hb else '', allowed_subsets=ta,
                allowed_unknot_size=len(ha[0]) if ha else '', seconds=round(time.time() - t0))

if __name__ == '__main__':
    rows = list(csv.DictReader(open('thm9_every_n.csv')))
    with mp.Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as p:
        res = p.map(one, rows)
    with open('thm9_every_n_unknotting.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, list(res[0])); w.writeheader(); w.writerows(res)
    bad = [r for r in res if r['forbidden_unknot']]
    print(len(res), 'knots; forbidden one-sign unknottings found:', len(bad), [r['knot'] for r in bad][:10])
    print('allowed side unknotted within 4 changes:', sum(1 for r in res if r['allowed_unknot_size'] != ''),
          ' sizes:', sorted({r['allowed_unknot_size'] for r in res if r['allowed_unknot_size'] != ''}))
