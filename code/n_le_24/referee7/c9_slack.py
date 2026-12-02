# Side experiment: how tight is the theorem?  For a window, maximum of |X| - |N(X)| over
# connected closed sets X with |N(X)| <= 23 (the theorem says this is <= 0; a violator would give >= 1).
import sys, math, random, time
from engine import window_graph

def max_surplus(nb, limit=23, cap=40000):
    seen = set()
    stack = [m for m in set(nb) if m.bit_count() <= limit]
    best = -10 ** 9
    bestH = None
    while stack:
        H = stack.pop()
        if H in seen:
            continue
        seen.add(H)
        if len(seen) > cap:
            return best, bestH, False
        cnt = 0
        for m in nb:
            if m & ~H == 0:
                cnt += 1
            elif m & H:
                H2 = H | m
                if H2.bit_count() <= limit and H2 not in seen:
                    stack.append(H2)
        if cnt - H.bit_count() > best:
            best = cnt - H.bit_count()
            bestH = H
    return best, bestH, True

def main(budget, seed):
    rnd = random.Random(seed)
    t0 = time.time()
    hist = {}
    examples = {}
    incon = 0
    tot = 0
    while time.time() - t0 < budget:
        r = rnd.random()
        if r < 0.4:
            M = rnd.randint(4, 60)
        elif r < 0.8:
            M = rnd.randint(60, 200)
        else:
            delta = rnd.choice([7, 11, 13, 14, 22, 26, 2, 3, 4, 6, 8])
            N = rnd.randint(13, 22)
            M = rnd.randint(N * delta, (N + 1) * delta - 1)
        x = rnd.choice([rnd.randint(0, 10 ** 9), rnd.randint(0, 100), -rnd.randint(1, M)])
        ks, nb = window_graph(M, x)
        if not ks:
            continue
        best, H, ok = max_surplus(nb)
        tot += 1
        if not ok:
            incon += 1
            continue
        hist[best] = hist.get(best, 0) + 1
        if best not in examples:
            X = [k for k, m in zip(ks, nb) if m & ~H == 0]
            examples[best] = (M, x, X, H.bit_count())
    print("max over connected closed X with |N(X)|<=23 of |X|-|N(X)|: histogram over %d windows (%d capped):" % (tot, incon), dict(sorted(hist.items())))
    for b in sorted(examples, reverse=True)[:3]:
        print("   surplus", b, "example (M, x, X, |N(X)|):", examples[b])

if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]))
