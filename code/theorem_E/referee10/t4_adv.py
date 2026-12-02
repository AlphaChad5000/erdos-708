# Test 4: direct adversarial test of the Omega-version
#   (H_2[P])  sum_{k<=M} (Omega_P(k)-2)^+  <=  sum_{b in I} (Omega_P(b)-1)^+
# independent of the proof.  A window is described by the residues of x modulo prime powers of P;
# local search (coordinate descent over the residue of x mod p, p in P) minimises the right side;
# x is then reconstructed by the Chinese remainder theorem and the right side recomputed from x.
import sys, time, random, math
import numpy as np
from ref_common import primes_upto, bigomega_arr, omega_arr
from t2_LU import Inst

sys.setrecursionlimit(10000)


def top_level(p, M):
    j = 1
    while p ** j - p < M:
        j += 1
    return j  # smallest j with p^j - p >= M  (then no multiple of p^j in the window for the max lift)


class Adv:
    def __init__(self, P, M, rng):
        self.P = sorted(P)
        self.M = M
        self.rng = rng
        Om = bigomega_arr(self.P, M, np.int32)
        om = omega_arr(self.P, M, np.int32)
        self.LHS = int(np.maximum(Om[1:] - 2, 0).sum())          # Omega version, initial segment
        self.lhs_om = int(np.maximum(om[1:] - 2, 0).sum())       # omega version
        self.z2 = int(np.count_nonzero(om[1:] >= 2))
        self.S0 = int(np.count_nonzero(Om[1:] == 0))
        self.S2 = int(np.count_nonzero(Om[1:] >= 2))
        # higher-level cost per first-level offset o: sum_{j>=2} N(p^j) with max lifts o_j = p^j - p + o
        self.hi = {}
        self.o1 = {}
        self.cnt = np.zeros(M, dtype=np.int16)   # omega_P of window positions 0..M-1 (b = x+1+pos)

    def hi_cost(self, p):
        """array h[o] (o = residue offset 0..p-1) = sum_{j>=2} N(p^j) under max lifts; None if identically 0"""
        if p * p - p >= self.M:
            return None
        h = self.hi.get(p)
        if h is None:
            M = self.M
            o = np.arange(p, dtype=np.int64)
            h = np.zeros(p, dtype=np.int64)
            j = 2
            while p ** j - p < M:
                d = p ** j
                oj = d - p + o
                h += np.where(oj < M, (M - 1 - oj) // d + 1, 0)
                j += 1
            self.hi[p] = h
        return h

    def place(self, p, o):
        self.o1[p] = int(o)
        self.cnt[int(o)::p] += 1

    def remove(self, p):
        self.cnt[self.o1[p]::p] -= 1

    def best_offset(self, p, sample_thr=4000, nsamp=48):
        """best residue for p given the others (p not placed): exact for p<=sample_thr, sampled above"""
        M = self.M
        if p > M:
            return self.rng.randrange(M, p)      # no multiple of p in the window
        ind = self.cnt >= 1
        h = self.hi_cost(p)
        if p <= sample_thr:
            k = -(-M // p)
            pad = np.zeros(k * p, dtype=np.int32)
            pad[:M] = ind
            cost = pad.reshape(k, p).sum(axis=0).astype(np.int64)
            if h is not None:
                cost = cost + h
            m = cost.min()
            cands = np.nonzero(cost == m)[0]
            return int(cands[self.rng.randrange(len(cands))])
        best, bo = None, None
        offs = [self.rng.randrange(p) for _ in range(nsamp)]
        if p in self.o1:
            offs.insert(0, self.o1[p])
        for o in offs:
            c = int(np.count_nonzero(ind[o::p])) + (int(h[o]) if h is not None else 0)
            if best is None or c < best:
                best, bo = c, o
                if c == 0:
                    break
        return bo

    def R(self):
        """sum over the window of (Omega_P - 1)^+  for the current residues (max lifts)"""
        r = int(np.maximum(self.cnt.astype(np.int64) - 1, 0).sum())
        for p in self.P:
            h = self.hi_cost(p)
            if h is not None:
                r += int(h[self.o1[p]])
        return r

    def R_om(self):
        return int(np.maximum(self.cnt.astype(np.int64) - 1, 0).sum())

    def init(self, how):
        self.cnt[:] = 0
        self.o1 = {}
        M = self.M
        if how == 'random':
            for p in self.P:
                self.place(p, self.rng.randrange(p))
        elif how == 'centre':
            c = self.rng.randrange(M)
            for p in self.P:
                self.place(p, c % p)
        elif how == 'centre_mid':
            c = M // 2 + self.rng.randrange(-3, 4)
            for p in self.P:
                self.place(p, c % p)
        elif how == 'initial':      # x = 0 mod every prime power: the window looks like [1, M]
            for p in self.P:
                self.place(p, p - 1)
        elif how in ('greedy_up', 'greedy_down', 'greedy_rand'):
            order = list(self.P)
            if how == 'greedy_down':
                order.reverse()
            if how == 'greedy_rand':
                self.rng.shuffle(order)
            for p in order:
                self.place(p, self.best_offset(p))

    def sweep(self):
        order = list(self.P)
        self.rng.shuffle(order)
        for p in order:
            self.remove(p)
            self.place(p, self.best_offset(p))

    def reconstruct_x(self):
        """CRT: x with x+1+pos = 0 mod p^j  iff pos = o_j mod p^j, for all levels j <= top level"""
        x, mod = 0, 1
        for p in self.P:
            J = top_level(p, self.M)
            d = p ** J
            oJ = d - p + self.o1[p]
            r = (-1 - oJ) % d
            t = ((r - x) * pow(mod % d, -1, d)) % d
            x += mod * t
            mod *= d
        return x

    def R_from_x(self, x):
        """recompute, directly from the integer x: sum_{b in I}(Omega_P(b)-1)^+, sum (omega_P(b)-1)^+,
        number of P-free b, and E = sum_{p,j} (N(p^j) - floor(M/p^j))"""
        M = self.M
        c = np.zeros(M, dtype=np.int32)
        cw = np.zeros(M, dtype=np.int32)
        E = 0
        for p in self.P:
            d = p
            while True:
                first = (-(x + 1)) % d       # pos with x+1+pos = 0 mod d
                if first >= M:
                    break                     # then d > M: no multiple of d or of higher powers in I
                c[first::d] += 1
                if d == p:
                    cw[first::d] += 1
                E += ((M - 1 - first) // d + 1) - M // d
                d *= p
        return (int(np.maximum(c - 1, 0).sum()), int(np.maximum(cw - 1, 0).sum()),
                int(np.count_nonzero(c == 0)), E, cw)


def trial_Omega(b, P):
    t = 0
    for p in P:
        while b % p == 0:
            b //= p
            t += 1
    return t


def attack(P, M, rng, restarts, sweeps, tag, agg, verify_trial=False, inits=None):
    A = Adv(P, M, rng)
    best = None
    I2 = Inst(P, M, ALLPR)
    lam = I2.Lam(M, I2.n)
    boundD = I2.z2 - lam          # Theorem D: omega-difference >= z2 - Lambda
    min_om = None
    inits = inits or ['greedy_up', 'greedy_down', 'greedy_rand', 'centre', 'random']
    for rs in range(restarts):
        how = inits[rs % len(inits)]
        A.init(how)
        cur = A.R()
        for s in range(sweeps):
            A.sweep()
            new = A.R()
            if new > cur:
                print('descent went up?', tag, M, cur, new, flush=True)
            if new >= cur:
                break
            cur = new
        Rv = A.R()
        x = A.reconstruct_x()
        R2, Rw, S_I, E, cw = A.R_from_x(x)
        if R2 != Rv or not np.array_equal(cw, A.cnt):
            print('INTERNAL MISMATCH R vs R_from_x', tag, M, Rv, R2, flush=True)
            agg['internal'] += 1
        Rv = R2
        # Lemma 9.1 identity on this window:  R - LHS = E + S(I) - S0 + S2
        if Rv - A.LHS != E + S_I - A.S0 + A.S2:
            agg['id91'] += 1
            print('Lemma 9.1 identity FAILS?', tag, M, Rv - A.LHS, E, S_I, A.S0, A.S2, flush=True)
        # Lemma 9.2: Omega-difference >= omega-difference
        om_diff = Rw - A.lhs_om
        if Rv - A.LHS < om_diff:
            agg['l92'] += 1
            print('Lemma 9.2 FAILS?', tag, M, Rv - A.LHS, om_diff, flush=True)
        min_om = om_diff if min_om is None else min(min_om, om_diff)
        if om_diff < boundD:
            agg['viol_D'] += 1
            print('VIOLATION of Theorem D bound', tag, 'M', M, om_diff, boundD, 'x', x, flush=True)
        if om_diff < 0:
            agg['viol_om'] += 1
            print('VIOLATION omega-version', tag, 'M', M, om_diff, 'x', x, flush=True)
        if verify_trial and M <= 3000:
            Rt = sum(max(trial_Omega(x + 1 + i, A.P) - 1, 0) for i in range(M))
            if Rt != Rv:
                print('TRIAL DIVISION MISMATCH', tag, M, Rt, Rv, flush=True)
                agg['internal'] += 1
            agg['trial_checked'] += 1
        agg['windows'] += 1
        d = Rv - A.LHS
        if d < 0:
            agg['viol'] += 1
            print('VIOLATION of H_2', tag, 'M', M, 'R', Rv, 'LHS', A.LHS, 'x', x, flush=True)
        if best is None or d < best[0]:
            best = (d, Rv, A.LHS, how, om_diff, x.bit_length())
    agg['inst'] += 1
    s1 = sum(1 / p for p in P)
    ratio = best[1] / best[2] if best[2] > 0 else float('inf')
    if best[2] > 0 and ratio < agg['minratio'][0]:
        agg['minratio'] = (ratio, tag, M, best)
    if best[2] >= 100 and ratio < agg['minratio100'][0]:
        agg['minratio100'] = (ratio, tag, M, best)
    if boundD > 0 and min_om / boundD < agg['min_om_over_boundD'][0]:
        agg['min_om_over_boundD'] = (min_om / boundD, tag, M, min_om, boundD)
    if best[0] < agg['mindiff'][0]:
        agg['mindiff'] = (best[0], tag, M, best)
    print(f'  {tag:22s} |P|={len(P):6d} sum1/p={s1:.3f} M={M:8d} LHS={best[2]:9d} minR={best[1]:9d} '
          f'diff={best[0]:9d} ratio={ratio:8.4f} min_omdiff={min_om} z2-Lam={boundD} z2={A.z2} init={best[3]} xbits={best[5]}', flush=True)
    return best


if __name__ == '__main__':
    mode = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    TLIM = float(sys.argv[3]) if len(sys.argv) > 3 else 420
    rng = random.Random(seed)
    T0 = time.time()
    pr = primes_upto(300000)
    ALLPR = primes_upto(1200000)
    agg = dict(inst=0, windows=0, viol=0, viol_om=0, viol_D=0, internal=0, id91=0, l92=0, trial_checked=0,
               minratio=(float('inf'),), minratio100=(float('inf'),), mindiff=(10 ** 18,), min_om_over_boundD=(float('inf'),))

    def band(a, b):
        return [p for p in pr if a < p <= b]

    if mode == 'bands':
        jobs = []
        for (a, b) in [(7, 900), (7, 2000), (7, 5000), (10, 1500), (13, 3000), (7, 300), (7, 100), (20, 4000),
                       (30, 10000), (7, 20000), (11, 800), (5, 400)]:
            P = band(a, b)
            for M in [b, 2 * b + 1, 5 * b, 10007, 30011, 100003, 300007, 1000003]:
                if M >= b and M <= min(b ** 3, 1100000):
                    jobs.append((P, M, f'band({a},{b}]'))
        jobs.sort(key=lambda t: t[1] * len(t[0]))
        for P, M, tag in jobs:
            if time.time() - T0 > TLIM:
                print('time limit, skipping', tag, M)
                continue
            cost = M * len(P)
            restarts = 10 if cost < 2e7 else 4 if cost < 2e8 else 2
            attack(P, M, rng, restarts, 6, tag, agg, verify_trial=(M <= 3000))
    elif mode == 'wide':
        # sum 1/p up to about 1.6: band (7, 230000] with sampling for big primes; M >= b
        for (a, b, Ms) in [(7, 60000, [60000, 150001, 400003]), (7, 230000, [230000, 500009]),
                           (11, 100000, [100003, 300007]), (7, 30000, [30011, 100003, 300007, 1000003])]:
            P = band(a, b)
            for M in Ms:
                if time.time() - T0 > TLIM:
                    print('time limit, skipping', a, b, M)
                    continue
                attack(P, M, rng, 2, 4, f'band({a},{b}]', agg)
    elif mode == 'cdesc':
        # descent to convergence started from centred / initial-segment-like windows
        ALLPR = primes_upto(2000000)
        jobs = []
        for (a, b) in [(7, 900), (7, 2000), (7, 5000), (10, 1500), (13, 3000), (7, 300), (5, 400), (11, 800), (1, 300),
                       (2, 500), (7, 20000)]:
            for M in [b, 3 * b + 1, 10007, 30011, 100003, 300007, 1000003]:
                if M >= b:
                    jobs.append((band(a, b), M, f'band({a},{b}]'))
        jobs.sort(key=lambda t: t[1] * len(t[0]))
        if len(sys.argv) > 4:
            jobs = jobs[int(sys.argv[4])::2]
        for P, M, tag in jobs:
            if time.time() - T0 > TLIM:
                print('time limit, skipping', tag, M)
                continue
            attack(P, M, rng, 3, 14, tag, agg, inits=['centre_mid', 'initial', 'centre'])
    elif mode == 'huge':
        ALLPR = primes_upto(2000000)
        for (a, b, Ms) in [(7, 900, [3000017, 10000019]), (7, 300, [3000017, 10000019]), (10, 1500, [3000017])]:
            P = band(a, b)
            for M in Ms:
                if time.time() - T0 > TLIM:
                    print('time limit, skipping', a, b, M)
                    continue
                attack(P, M, rng, 2, 2, f'band({a},{b}]', agg)
    elif mode == 'smallrand':
        # many small/medium random instances, thorough search, trial-division verification of x
        while time.time() - T0 < TLIM:
            typ = rng.random()
            if typ < .35:
                a = rng.choice([1, 2, 3, 5, 7, 10, 13, 20])
                b = rng.randint(a + 5, 400)
                P = band(a, b)
            elif typ < .7:
                k = rng.randint(2, 25)
                P = sorted(rng.sample(pr[:80], k))
            else:
                P = [p for p in pr[:120] if rng.random() < rng.choice([.2, .5, .8])]
            if len(P) < 2:
                continue
            M = rng.choice([rng.randint(2, 200), rng.randint(200, 3000), rng.randint(3000, 30000)])
            A = attack(P, M, rng, 6, 6, f'rnd{len(P)}:{P[0]}..{P[-1]}', agg, verify_trial=True)
    print(mode, seed, agg, 'time', round(time.time() - T0, 1), flush=True)
