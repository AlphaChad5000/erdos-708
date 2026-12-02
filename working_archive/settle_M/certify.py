"""Certify one (p, L, t): recompute with two different prime splits and report H, S, A, E separately.
Usage: python certify.py p L t k1a k1b
  S = #{u <= L : u not p-smooth, m_p(u) > X}           = sum_{primes r >= p} (Psi(L//r) - Psi(X))^+
  A = #{smooth u in (X, L]}                              = Psi(L) - Psi(X)
  G(y) = #{u <= y : m_p(u) > X}                          = (Psi(y)-Psi(X))^+ + sum_r (Psi(y//r) - Psi(X))^+
  H = #{b in J : m_p(b) > X} = G(a) + G(a') + 1   (the +1 is N itself)
  Hall's condition for the up-set {m_p > X} fails  <=>  H < S.
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sympy import primerange
from centred_psi import PsiCounter

p, L, t = int(sys.argv[1]), int(float(sys.argv[2])), int(sys.argv[3])
splits = [int(v) for v in sys.argv[4:6]]
a = (L - 1) // 2; a2 = L - 1 - a; X = L // t
assert t < p * p
rs = list(primerange(p, t + 2))
results = []
for k1 in splits:
    t0 = time.time()
    c = PsiCounter(p, L, k1=k1)
    PX = c.psi(X)
    def G(y):
        return max(c.psi(y) - PX, 0) + sum(max(c.psi(y // r) - PX, 0) for r in rs)
    S = sum(max(c.psi(L // r) - PX, 0) for r in rs)
    A = c.psi(L) - PX
    H = G(a) + G(a2) + 1
    E = S + A - H
    row = {"p": p, "L": str(L), "t": t, "X": X, "k1": k1, "S1_primes_upto": c.primes[k1 - 1],
           "H": H, "S": S, "A": A, "E": E, "E_over_A": E / A, "H_minus_S": H - S, "secs": round(time.time() - t0, 1)}
    print(json.dumps(row), flush=True)
    results.append((H, S, A))
    del c
print("SPLITS AGREE" if len(set(results)) == 1 else "SPLITS DISAGREE", flush=True)
H, S, A = results[0]
print(("HALL VIOLATED: hosts H < sources S, so Statement (M) fails for this window" if H < S
       else "Hall holds here (H >= S)"), flush=True)
