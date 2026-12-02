"""facet_hall.py -- the dense case, as a matching question.
Graph: a in [2, M]  ~  b in the window  iff  (a / largest prime factor of a) divides b.
If a set A is matched into the window, g(A, x) <= 2|A| (Lemma M).  For the full set [2, M] the matching can fall
short in special windows.  Question here: how LARGE must a set be before it can fall short?  For each unmatched a,
the set of all a' reachable by alternating paths is the smallest set containing a that violates Hall's condition
through a; its size is printed.  If every violating set has more than M/2 elements, sets with n <= M/2 are safe.
Windows: 'centre c' = N + [-c, M-1-c] with N divisible by everything (b = N + d is divisible by v iff v | d).
Usage: python facet_hall.py M"""
import sys, collections
M = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
lp = list(range(M + 1))
for q in range(2, M + 1):
    if lp[q] == q:
        for m in range(q, M + 1, q): lp[m] = q          # ends as the largest prime factor
facet = [0, 0] + [a // lp[a] for a in range(2, M + 1)]
def run(c):
    ds = list(range(-c, M - c))                           # offsets d; host index = d + c
    mult = collections.defaultdict(list)                  # v -> host indices divisible by v
    for v in set(facet[2:]):
        if v == 1: continue
        first = -((c) // v) * v
        d = first
        while d < M - c:
            if d >= -c: mult[v].append(d + c)
            d += v
    allhosts = list(range(M))
    def nbrs(a):
        v = facet[a]
        return allhosts if v == 1 else mult[v]
    # Hopcroft-Karp would be faster; simple augmenting DFS (Kuhn) with greedy start is enough here
    matchH = [-1] * M; matchA = {}
    order = sorted(range(2, M + 1), key=lambda a: len(nbrs(a)))
    for a in order:                                       # greedy
        for h in nbrs(a):
            if matchH[h] < 0: matchH[h] = a; matchA[a] = h; break
    sys.setrecursionlimit(1000000)
    def augment(a0):
        seen = set(); stack = [(a0, iter(nbrs(a0)))]; path = {}
        while stack:
            a, it = stack[-1]
            for h in it:
                if h in seen: continue
                seen.add(h); path[h] = a
                if matchH[h] < 0:
                    while True:                           # flip along the path
                        a2 = path[h]; prev = matchA.get(a2, -1)
                        matchH[h] = a2; matchA[a2] = h
                        if a2 == a0: return True
                        h = prev
                else:
                    stack.append((matchH[h], iter(nbrs(matchH[h])))); break
            else:
                stack.pop()
        return False
    un = [a for a in order if a not in matchA and not augment(a)]
    sizes = []
    for a0 in un:                                         # alternating-reachable set from a0
        seenA = {a0}; seenH = set(); q = [a0]
        while q:
            a = q.pop()
            for h in nbrs(a):
                if h not in seenH:
                    seenH.add(h); a2 = matchH[h]
                    if a2 >= 0 and a2 not in seenA: seenA.add(a2); q.append(a2)
        sizes.append((len(seenA), len(seenH)))
    return len(un), sizes
for c in (0, 1, M // 2, M // 3, M - 1):
    d, sizes = run(c)
    msg = "; smallest violating set: %d elements against %d hosts (%.2f of M)" % (min(sizes)[0], min(sizes)[1], min(sizes)[0] / M) if sizes else ""
    print("M=%d centre offset %d: %d of %d elements unmatched%s" % (M, c, d, M - 1, msg), flush=True)
