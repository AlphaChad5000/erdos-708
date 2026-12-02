# Referee check 4: the combinatorial part of Theorem R' (Steps 2' and 3').
# Step 1 (LP) is replaced by an exact cover B_S of S: a minimum cover (DP), a greedy cover,
# or an adversarially padded cover (extra window elements that are multiples of the m_i).
# Statement tested: if p >= |B_S| + |T_{<=p}| for every a in T (p = P+(a)), then Steps 2',3'
# cannot get stuck, whatever choices are made, and give B with prod A | prod B, |B| <= |B_S| + 2t.
# Also: instances where the hypothesis fails, and sharpness (hypothesis missed by exactly 1).
import random, time, sys
from math import prod

def factor(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def val(n, p):
    v = 0
    while n % p == 0:
        n //= p; v += 1
    return v

def min_cover(S, I):
    """exact minimum B_S subset of I with prod S | prod B_S (DP over capped supply vectors)."""
    R = {}
    for a in S:
        for p, e in factor(a).items(): R[p] = R.get(p, 0) + e
    ps = sorted(R); need = tuple(R[p] for p in ps)
    states = {tuple(0 for _ in ps): ()}
    for b in I:
        vb = tuple(val(b, p) for p in ps)
        if not any(vb): continue
        new = {}
        for st, ch in states.items():
            s2 = tuple(min(u + v, n_) for u, v, n_ in zip(st, vb, need))
            if s2 != st:
                c2 = ch + (b,)
                old = states.get(s2)
                o2 = new.get(s2)
                if (old is None or len(c2) < len(old)) and (o2 is None or len(c2) < len(o2)):
                    new[s2] = c2
        states.update(new)
    return list(states[need])

def greedy_cover(S, I, rng, prefer=()):
    R = {}
    for a in S:
        for p, e in factor(a).items(): R[p] = R.get(p, 0) + e
    B = []; left = dict(R); cand = list(I); rng.shuffle(cand)
    while any(v > 0 for v in left.values()):
        best = None; bs = -1
        for b in cand:
            if b in B: continue
            g = sum(min(val(b, p), left[p]) for p in left if left[p] > 0)
            if g <= 0: continue
            sc = g * 100 + 50 * sum(1 for m in prefer if m > 1 and b % m == 0) + rng.random()
            if sc > bs: bs = sc; best = b
        B.append(best)
        for p in left: left[p] = max(0, left[p] - val(best, p))
    return B

stats = dict(inst=0, hyp_true=0, hyp_false=0, runs_hyp_true=0, runs_hyp_false=0,
             stuck_hyp_true=0, stuck_hyp_false=0, fail_div_hyp_true=0, fail_size_hyp_true=0,
             ok_hyp_false=0, units_short=0, sharp_minus1_inst=0, sharp_minus1_stuck=0,
             paper2_true=0, max_B_minus_bound=None, tie_inst=0, prime_in_T=0, S_empty=0,
             exhaustive_inst=0, exhaustive_leaves=0)
examples = []

def run(A, x, Y, B_S, rng, gmode, umode):
    """one run of Steps 2',3'. returns ('stuck', i) or ('done', B, ok_div, ok_size)."""
    M = max(A); I = range(x + 1, x + M + 1)
    BS = set(B_S)
    T = [a for a in A if max(factor(a)) >= Y]
    S = [a for a in A if max(factor(a)) < Y]
    keyed = [(max(factor(a)), rng.random(), a) for a in T]
    keyed.sort()
    order = [a for _, _, a in keyed]
    gamma = {}; used = set()
    for i, a in enumerate(order):
        p = max(factor(a)); m = a // p
        if m == 1: continue
        cands = [b for b in range(((x // m) + 1) * m, x + M + 1, m) if b not in BS and b not in used]
        assert len(range(((x // m) + 1) * m, x + M + 1, m)) >= p          # at least p multiples of m_i in I
        if not cands: return ('stuck', i)
        if gmode == 'random': g = rng.choice(cands)
        elif gmode == 'first': g = cands[0]
        elif gmode == 'last': g = cands[-1]
        else:  # adversarial: take the candidate that is a multiple of most later m_j
            later = [b_ // max(factor(b_)) for b_ in order[i + 1:]]
            g = max(cands, key=lambda b: (sum(1 for mm in later if mm > 1 and b % mm == 0), rng.random()))
        gamma[a] = g; used.add(g)
    assert not (used & BS) and len(used) == len(gamma)
    B = set(BS) | used
    # Step 3'
    bigp = sorted({max(factor(a)) for a in T})
    for q in bigp:
        Tq = [a for a in T if max(factor(a)) == q]
        units = [(b, i) for b in range(((x // q) + 1) * q, x + M + 1, q) for i in range(1, val(b, q) + 1)]
        reserved = set()
        for a in T:
            m = a // max(factor(a))
            if m > 1:
                for i in range(1, val(m, q) + 1):
                    assert val(gamma[a], q) >= i
                    reserved.add((gamma[a], i))
        assert len(reserved) == sum(val(a // max(factor(a)), q) for a in T)
        free = [u for u in units if u not in reserved]
        if len(free) < len(Tq):
            stats['units_short'] += 1
            return ('stuck', -1)
        if umode == 'random': ch = rng.sample(free, len(Tq))
        elif umode == 'spread':   # try to maximise the number of new elements
            free.sort(key=lambda u: (u[0] in B, u[1], rng.random()))
            ch = []; seen = set()
            for u in free:
                if u[0] not in seen and len(ch) < len(Tq): ch.append(u); seen.add(u[0])
            for u in free:
                if len(ch) < len(Tq) and u not in ch: ch.append(u)
        else:
            ch = free[:len(Tq)]
        Uq = {b for b, _ in ch}
        assert len(Uq) <= len(Tq)
        B |= Uq
    ok_div = (prod(B) % prod(A) == 0) if B else (prod(A) == 1)
    ok_size = len(B) <= len(BS) + 2 * len(T)
    assert all(x + 1 <= b <= x + M for b in B)
    return ('done', B, ok_div, ok_size)

def exhaustive_step2(A, x, Y, B_S):
    """explore EVERY sequence of gamma choices (fixed order); return (leaves, stuck_found)."""
    M = max(A); BS = set(B_S)
    T = sorted([a for a in A if max(factor(a)) >= Y], key=lambda a: (max(factor(a)), a))
    ms = [a // max(factor(a)) for a in T]
    leaves = 0; stuck = False
    def rec(i, used):
        nonlocal leaves, stuck
        if leaves > 20000: return
        if i == len(T): leaves += 1; return
        m = ms[i]
        if m == 1: rec(i + 1, used); return
        cands = [b for b in range(((x // m) + 1) * m, x + M + 1, m) if b not in BS and b not in used]
        if not cands: stuck = True; leaves += 1; return
        for g in cands:
            used.add(g); rec(i + 1, used); used.discard(g)
    rec(0, set())
    return leaves, stuck

def hypothesis(A, Y, nBS, slack=0):
    T = [a for a in A if max(factor(a)) >= Y]
    for a in T:
        p = max(factor(a))
        if p < nBS + sum(1 for b in T if max(factor(b)) <= p) - slack: return False
    return True

def one_instance(rng):
    mode = rng.randint(0, 5)
    Mmax = rng.choice([12, 20, 30, 45, 60, 90])
    n = rng.randint(1, 8)
    if mode <= 1:
        A = rng.sample(range(2, Mmax + 1), min(n, Mmax - 1))
    elif mode == 2:   # many elements sharing one large prime (ties), small cofactors
        p = rng.choice([5, 7, 11, 13]); k = Mmax // p
        A = [p * j for j in rng.sample(range(1, k + 1), min(n, k))] + rng.sample(range(2, 9), rng.randint(0, 2))
    elif mode == 3:   # primes and prime multiples
        A = [a for a in rng.sample(range(2, Mmax + 1), min(2 * n, Mmax - 1)) if max(factor(a)) >= 5][:n] or [5]
    elif mode == 4:   # powers of large primes and products of two large primes
        base = [25, 35, 49, 55, 77, 121, 65, 91, 143, 169, 85, 119, 50, 75, 98, 125]
        A = [a for a in rng.sample(base, min(n, len(base)))] + rng.sample(range(2, 13), rng.randint(0, 2))
    else:
        A = rng.sample(range(2, 31), min(n, 29)) + [rng.choice([62, 74, 82, 86, 93, 94])]
    A = sorted(set(A))
    if not A: A = [rng.randint(2, Mmax)]
    xmode = rng.randint(0, 3)
    M = max(A)
    if xmode == 0: x = 0
    elif xmode == 1: x = rng.randint(0, 3 * M)
    elif xmode == 2: x = rng.randint(10 ** 4, 10 ** 7)
    else:
        c = prod(rng.sample([2, 3, 4, 5, 7, 8, 9, 11, 13], 3)); x = max(0, c * rng.randint(1, 30) - rng.randint(0, M))
    Y = rng.choice([3, 3, 4, 5, 6, 7, 8, 11, 12, 14, 18, 24, 30, 50])
    return A, x, Y

def main():
    rng = random.Random(2026)
    t0 = time.time(); limit = float(sys.argv[1]) if len(sys.argv) > 1 else 240.0
    while time.time() - t0 < limit:
        A, x, Y = one_instance(rng)
        M = max(A); I = range(x + 1, x + M + 1)
        S = [a for a in A if max(factor(a)) < Y]; T = [a for a in A if max(factor(a)) >= Y]
        if not T: continue
        ms = [a // max(factor(a)) for a in T]
        covers = []
        if S:
            mc = min_cover(S, I)
            assert prod(mc) % prod(S) == 0
            covers.append(('min', mc))
            covers.append(('greedy', greedy_cover(S, I, rng, prefer=ms)))
            # padded covers: add multiples of the m_i (still a valid cover of S), to push the hypothesis to its edge
            pad = list(mc)
            extra = [b for b in I if b not in pad and any(m > 1 and b % m == 0 for m in ms)]
            rng.shuffle(extra)
            k = rng.randint(0, min(len(extra), 6))
            covers.append(('padded', pad + extra[:k]))
        else:
            covers.append(('empty', []))
            stats['S_empty'] += 1
            # also test padded B_S when S is empty (B_S need not be empty for the combinatorial statement)
            extra = [b for b in I if any(m > 1 and b % m == 0 for m in ms)]
            rng.shuffle(extra)
            covers.append(('padded', extra[:rng.randint(0, min(len(extra), 4))]))
        stats['inst'] += 1
        ps = [max(factor(a)) for a in T]
        if len(set(ps)) < len(ps): stats['tie_inst'] += 1
        if any(m == 1 for m in ms): stats['prime_in_T'] += 1
        for name, BS in covers:
            if S: assert prod(BS) % prod(S) == 0
            hyp = hypothesis(A, Y, len(BS))
            hyp_m1 = (not hyp) and hypothesis(A, Y, len(BS), slack=1)
            stats['hyp_true' if hyp else 'hyp_false'] += 1
            if hyp_m1: stats['sharp_minus1_inst'] += 1
            any_stuck = False
            for gmode in ('random', 'first', 'last', 'adv', 'random', 'adv'):
                for umode in ('random', 'spread', 'compact'):
                    r = run(A, x, Y, BS, rng, gmode, umode)
                    if hyp:
                        stats['runs_hyp_true'] += 1
                        if r[0] == 'stuck':
                            stats['stuck_hyp_true'] += 1; print("STUCK WITH HYPOTHESIS", A, x, Y, name, BS, r)
                        else:
                            if not r[2]: stats['fail_div_hyp_true'] += 1; print("DIVISIBILITY FAILS", A, x, Y, name, BS, sorted(r[1]))
                            if not r[3]: stats['fail_size_hyp_true'] += 1; print("SIZE FAILS", A, x, Y, name, BS, sorted(r[1]))
                            d = len(r[1]) - (len(BS) + 2 * len(T))
                            if stats['max_B_minus_bound'] is None or d > stats['max_B_minus_bound']: stats['max_B_minus_bound'] = d
                    else:
                        stats['runs_hyp_false'] += 1
                        if r[0] == 'stuck':
                            stats['stuck_hyp_false'] += 1; any_stuck = True
                            if len(examples) < 6: examples.append((A, x, Y, name, sorted(BS), gmode, r))
                        else:
                            assert r[2] and r[3]     # if it does not get stuck the output is still valid
                            stats['ok_hyp_false'] += 1
            if hyp_m1 and any_stuck: stats['sharp_minus1_stuck'] += 1
            # exhaustive over all gamma choice sequences on small instances
            if hyp and M <= 45 and len(T) <= 4 and stats['exhaustive_inst'] < 4000:
                leaves, stuck = exhaustive_step2(A, x, Y, BS)
                stats['exhaustive_inst'] += 1; stats['exhaustive_leaves'] += leaves
                if stuck: print("EXHAUSTIVE: STUCK WITH HYPOTHESIS", A, x, Y, name, BS)
    print("elapsed %.1fs" % (time.time() - t0))
    for k, v in stats.items(): print("%-22s %s" % (k, v))
    print("examples with hypothesis false and Step 2'/3' stuck:")
    for e in examples: print("  ", e)

if __name__ == "__main__":
    main()
