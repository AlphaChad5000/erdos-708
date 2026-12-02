"""Brute-force checks of individual arithmetic sub-claims of the draft.

Each check is a statement about how many multiples of a few numbers a window
must contain; all are verified over complete periods.
"""
from itertools import combinations
from r5lib import lcm, prime_factors


def min_max_count(mods, run_len):
    """min and max, over all runs of run_len consecutive integers, of the number of
    integers divisible by at least one element of mods."""
    P = 1
    for m in mods:
        P = lcm(P, m)
    ind = [1 if any(n % m == 0 for m in mods) else 0 for n in range(P + run_len)]
    pre = [0]
    for v in ind:
        pre.append(pre[-1] + v)
    vals = [pre[s + run_len] - pre[s] for s in range(P)]
    return min(vals), max(vals)


print("== Step 3: |A(d) u A(d')| >= 18 whenever d < d', 13 d' <= M (all x) ==")
worst = 10 ** 9
ncase = 0
for d in range(1, 41):
    for d2 in range(d + 1, 2 * d + 2):
        for M in range(13 * d2, 18 * d + 1):          # for M >= 18d, |A(d)| >= 18 already
            L = lcm(d, d2)
            # count over all windows: multiples of d or d2 in (x, x+M]
            best = 10 ** 9
            for x in range(L):
                c = ((x + M) // d - x // d) + ((x + M) // d2 - x // d2) - ((x + M) // L - x // L)
                if c < best:
                    best = c
            worst = min(worst, best)
            ncase += 1
            if best < 18:
                print("  STEP 3 FAILS", d, d2, M, best)
print("  cases (d,d',M):", ncase, " minimum of |A(d) u A(d')|:", worst)

print("== Case B: a prime p | delta, p != 13 forces p - 1 extra elements ==")
for p in (2, 3, 5, 7, 11, 17):
    # scaled by delta/p: multiples of p (= delta) or 13 (= 13 delta / p), runs of >= 13p integers
    lo = min(min_max_count([p, 13], n)[0] - (n // p if True else 0) for n in range(13 * p, 18 * p))
    mn = min(min_max_count([p, 13], n)[0] for n in range(13 * p, 18 * p))
    print(f"  p={p}: min over runs of 13p..18p-1 integers of #(p|m or 13|m) = {mn}"
          f"   (need <= 17 to survive; draft says impossible for p >= 7)")

print("== Case B (i): 5 | delta; scaled by delta/5: multiples of 5 (delta) or 7 (7delta/5) ==")
mn = min(min_max_count([5, 7], n)[0] for n in range(65, 90))
print("  min over runs of 65..89 integers of #(5|m or 7|m):", mn, "(contradiction needs >= 18)")
mn2 = min(min_max_count([5, 7, 13], n)[0] for n in range(65, 90))
print("  same with 13 added:", mn2)

print("== Case B (ii): 3 | delta; scaled by u = delta/3: multiples of 3, 7, 11, 13 ==")
for n in range(39, 54):
    print("  run length", n, "min #:", min_max_count([3, 7, 11, 13], n)[0])
print("  without the 13u facet (only 3,7,11):", min(min_max_count([3, 7, 11], n)[0] for n in range(39, 54)))

print("== Case B (iii): delta = 2^a; scaled by delta/2: multiples of 2, 3, 5 ==")
for n in range(26, 36):
    print("  run length", n, "min #:", min_max_count([2, 3, 5], n)[0])
print("  only 2 and 3:", min(min_max_count([2, 3], n)[0] for n in range(26, 36)))

print("== (ii) index patterns: 5 consecutive t with exactly 3 non-multiples of 3 ==")
pats = set()
for t0 in range(0, 3):
    non = [i for i in range(5) if (t0 + i) % 3 != 0]
    if len(non) == 3:
        pats.add((t0 % 3, tuple(non)))
print("  patterns (t0 mod 3, offsets of non-multiples):", sorted(pats))
print("  draft claims only t0 = 0 mod 3 with offsets (1,2,4)")
diffs = set()
for _, non in pats:
    diffs |= {abs(a - b) for a, b in combinations(non, 2)}
print("  pairwise index differences over all patterns:", sorted(diffs))
for n, name in ((6, "7u"),):
    c = [sum(1 for i in range(6) if (t0 + i) % 3) for t0 in range(3)]
    print("  6 consecutive t: non-multiples of 3 =", c)
for n in (3, 4):
    res = set()
    for t0 in range(3):
        non = [i for i in range(n) if (t0 + i) % 3 != 0]
        if len(non) == 2:
            res.add(non[1] - non[0])
    print(f"  {n} consecutive t with exactly 2 non-multiples: index gap in", sorted(res))

print("== (ii) final arithmetic ==")
A = [7 * j for j in (1, 2, 3)]; B = [11 * l for l in (1, 2)]; C = [13 * i for i in (1, 2)]
sol = [(a, b, c) for a in A for b in B for c in C if a + b == c or a + c == b or b + c == a]
print("  triples (|a-c|,|b-c|,|a-b|)/u with one the sum of the other two:", sol)

print("== (ii) counts of multiples of 7u, 11u, 13u when 13 delta <= M < 14 delta ==")
ok = True
for u in range(1, 60):
    d = 3 * u
    for M in range(13 * d, 14 * d):
        for q, allowed in ((7, (5, 6)), (11, (3, 4)), (13, (3, 4))):
            c = {(x + M) // (q * u) - x // (q * u) for x in range(q * u)}
            if not c <= set(allowed):
                ok = False
                print("  count claim fails", u, M, q, c)
print("  counts 5-6 / 3-4 / 3-4 confirmed for u < 60:", ok)

print("== Case A count of powers of 2 in (2M/(eps+2), M] ==")
for eps, claim in ((1, 1), (2, 1), (3, 2), (4, 2)):
    mx = 0
    for M in range(4, 200000):
        c = 0
        v = 4
        while v <= M:
            if v * (eps + 2) > 2 * M:
                c += 1
            v *= 2
        mx = max(mx, c)
    print(f"  eps={eps}: max count = {mx} (draft: {claim})")

print("== Case A (*) : 13 | delta, 13 !| d: A(d) with >= 2 multiples of delta has >= 12 non-multiples between ==")
# trivial, but check the smallest spacing of t with delta | t d
ok = True
for j in range(1, 8):
    delta = 13 * j
    for d in range(2, 300):
        if d % 13 == 0:
            continue
        ts = [t for t in range(1, 400) if (t * d) % delta == 0]
        if ts and min(b - a for a, b in zip(ts, ts[1:])) < 13:
            ok = False
print("  spacing of multiples of delta among multiples of d is >= 13:", ok)

print("== proxy principle bookkeeping: P+(q delta) = q and q delta / q = delta ==")
ok = True
for a in range(0, 8):
    for b in range(0, 6):
        for c in range(0, 4):
            delta = 2 ** a * 3 ** b * 5 ** c
            if delta < 2:
                continue
            for q in (7, 11):
                ok &= prime_factors(q * delta)[-1] == q
            if b == 0 and c == 0:
                for q in (3, 5):
                    ok &= prime_factors(q * delta)[-1] == q
print("  ok:", ok)
