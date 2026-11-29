"""'Every n' table (28 Nov 2026): knots up to 15 crossings with s = 0 that Conjecture A (every n) shows are not H-slice
in #^n CP^2 (side CP2) or #^n CP^2-bar (side CP2bar) for ANY n, while for large n none of the classical obstructions we
compute does: s (MMSW), tau, the Levine-Tristram signatures. Input: thm9_new_obstructions.csv (all 7,148 s = 0 refined
knots, standard signature convention: RHT has sigma = -2).
Windows (our reading): H-slice in #^n CP^2 needs -2n <= sigma_w <= 0 and tau >= 0; for #^n CP^2-bar the mirror.
The 0 side and tau are n-independent; the -2n side disappears for large n. n0 = the smallest n from which on only
Conjecture A obstructs. Output thm9_every_n.csv."""
import csv, collections
rows = list(csv.DictReader(open('thm9_new_obstructions.csv')))
out, cnt = [], collections.Counter()
for r in rows:
    sig = int(r['sigma']); lt = [int(x) for x in r['lt_values'].split()] or [sig]; tau = int(r['tau'])
    vals = lt + [sig]
    for side in r['side'].split('+') if '+' in r['side'] else [r['side']]:
        if side == 'CP2':
            block = max(vals) > 0 or tau < 0; n0 = max(1, -(min(vals)) // 2 + (-(min(vals)) % 2))
        else:
            block = min(vals) < 0 or tau > 0; n0 = max(1, max(vals) // 2 + (max(vals) % 2))
        cnt[(side, 'blocked for all n' if block else 'only Conjecture A for n >= n0')] += 1
        if not block:
            out.append(dict(knot=r['knot'], crossings=r['crossings'], side=side, sigma=sig, lt_min=min(vals),
                            lt_max=max(vals), tau=tau, n0=n0, thm9_only_n1=r['thm9_only'], flags=r['flags']))
with open('thm9_every_n.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
print('sides seen:', collections.Counter(r['side'] for r in rows))
for k, v in sorted(cnt.items()): print(k, v)
print('every-n-only knots:', len(out), ' of which the n = 1 table (149) has:', sum(o['thm9_only_n1'] == 'True' for o in out))
print('n0 distribution:', sorted(collections.Counter(o['n0'] for o in out).items()))
print('flags among them:', collections.Counter(o['flags'] for o in out).most_common(4))
print('by crossings:', sorted(collections.Counter(int(o['crossings']) for o in out).items()))
print('smallest:', [(o['knot'], o['side'], o['sigma'], o['tau'], o['n0']) for o in sorted(out, key=lambda o: int(o['crossings']))[:8]])
