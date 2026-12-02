"""cminus.py -- the crudest certificate for (HS):  D = A + sum_m c(m) eps_m >= A - sum_m c(m)^-,
c(m) = sum_{d | rad(m), d < m/X} mu(d)  (m p-smooth, m > X),  eps_m in {0,1},  A = #{p-smooth u in (X, L]}.
So (HS) holds for (p, L, X) whenever  Cminus(X) := sum_m c(m)^-  <=  A(X, L).   Prints Cminus and the least L/X needed.
Usage: python cminus.py p X1,X2,..."""
import sys, bisect, numpy as np
p = int(sys.argv[1]); Xs = [int(float(a)) for a in sys.argv[2].split(",")]
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]
PRIM = int(np.prod(PR))
def smooth(lim):
    xs = [1]
    for r in PR:
        new = []
        for x in xs:
            y = x
            while y <= lim: new.append(y); y *= r
        xs = new
    return sorted(xs)
sqf = [(1, 1)]
for r in PR: sqf += [(d * r, -s) for d, s in sqf]
for X in Xs:
    sm = smooth(X * PRIM)
    lo = bisect.bisect_right(sm, X)
    cm = 0; cp = 0; nz = 0
    for m in sm[lo:]:
        c = 0
        for d, s in sqf:
            if m % d == 0 and d * X < m: c += s
        if c < 0: cm -= c
        elif c > 0: cp += c
        if c: nz += 1
    # least L with Psi(L) - Psi(X) >= cm
    need = lo + cm
    Lneed = sm[need - 1] if need <= len(sm) else None
    print("p=%d X=%d: smooth m in (X, X*primorial]: %d, with c != 0: %d;  sum c^- = %d, sum c^+ = %d;  A >= sum c^- needs L/X >= %s"
          % (p, X, len(sm) - lo, nz, cm, cp, ("%.3g" % (Lneed / X)) if Lneed else "> primorial"), flush=True)
