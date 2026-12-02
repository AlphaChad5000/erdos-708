"""Exact (M) check of every window found by the searches.

For each window (offsets) in the given jsonl logs:
  * deficit of (M) over ALL up-sets: exact minimum cut on the classes (0 means (M) holds);
  * rho_low (full-allowance ratio, lower bound) and its worst up-set;
  * the integer x (CRT) and, for L <= DIRECT_L, a direct maximum matching sources -> window
    elements on the individual integers x+1..x+L (Kuhn's algorithm), as an independent check.

  python verify_windows.py OUTFILE DIRECT_L log1.jsonl [log2.jsonl ...]
"""
import json
import sys
import time

import mlib


def main():
    out = sys.argv[1]
    direct_L = int(sys.argv[2])
    files = [f for f in sys.argv[3:] if f.endswith(".jsonl")]
    cache = {}
    n = 0
    worst = None
    with open(out, 'a') as fo:
        for fn in files:
            for line in open(fn):
                r = json.loads(line)
                p, L, offs = r['p'], r['L'], r['offsets']
                if (p, L) not in cache:
                    sd = mlib.SourceData(p, L)
                    lat = mlib.Lattice(sd)
                    cache[(p, L)] = (sd, lat, mlib.owner_counts(lat) if L <= 30000 else None)
                sd, lat, aown = cache[(p, L)]
                t0 = time.time()
                w = mlib.Window(p, L, offs)
                posl, maxpos = mlib.host_structure(lat, w.V)
                single, groups = mlib.build_groups(lat, maxpos, L)
                deficit, _ = mlib.closure_min(lat, single, groups, mlib.Fraction(1))
                if L <= 30000:
                    lam, best = mlib.full_allowance_ratio(lat, single, groups, aown)
                else:          # very large L: only the exact deficit of (M)
                    lam, best = mlib.Fraction(-1), None
                rec = dict(src=fn, p=p, L=L, t=r.get('t'), deficit=str(deficit), rho_low=float(lam))
                if best is not None:
                    U, c, Alow = best
                    rec['U'] = dict(c, A_low=Alow, gens=[int(lat.d[k]) for k in mlib.minimal_elements(lat, U)][:30])
                # biased towards up-sets with S >= A_low (non-vacuous)
                nv = []
                for mu in ((1, 4, 16) if L <= 10000 else ()):
                    lm, bb = mlib.biased_ratio(lat, single, groups, aown, mu)
                    if bb is not None:
                        U2, c2, Al2 = bb
                        nv.append(dict(mu=mu, rho_low=(c2['S'] + Al2 - c2['H']) / Al2, S=c2['S'], H=c2['H'], A_low=Al2,
                                       gens=[int(lat.d[k]) for k in mlib.minimal_elements(lat, U2)][:12]))
                rec['nonvacuous'] = nv
                good = [d for d in nv if d['S'] >= d['A_low']]
                rec['rho_low_nv'] = max([d['rho_low'] for d in good]) if good else None
                if L <= direct_L:
                    x = mlib.construct_x(p, L, offs)
                    ns, mt = mlib.direct_max_matching(p, L, x)
                    rec['direct'] = dict(sources=ns, matched=mt, x_digits=len(str(x)))
                    if ns != mt:
                        rec['x'] = str(x)
                rec['secs'] = round(time.time() - t0, 2)
                fo.write(json.dumps(rec) + '\n')
                fo.flush()
                n += 1
                flag = '' if deficit == 0 and ('direct' not in rec or rec['direct']['sources'] == rec['direct']['matched']) else '  !!!'
                print('%s p=%d L=%d t=%s deficit=%s rho_low=%.4f rho_low(S>=A_low)=%s %s%s' % (fn.split('/')[-1], p, L, r.get('t'), deficit, float(lam),
                      ('%.4f' % rec['rho_low_nv']) if rec['rho_low_nv'] is not None else '-',
                      ('direct %d/%d' % (rec['direct']['matched'], rec['direct']['sources'])) if 'direct' in rec else '', flag), flush=True)
    print('checked', n)


if __name__ == '__main__':
    main()
