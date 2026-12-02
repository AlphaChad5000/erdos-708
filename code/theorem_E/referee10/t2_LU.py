# Test 2+3: Lambda by its recursion, U by direct enumeration of the sets D, z2 by sieve;
# explicit construction of the injection of Lemma 9.13.
import sys, time, random, bisect
import numpy as np
from ref_common import primes_upto, Lam_def, U_def, zc_def

sys.setrecursionlimit(10000)


class Inst:
    def __init__(self, P, M, allprimes):
        self.P = P = sorted(P)
        self.M = M
        self.n = n = len(P)
        lpf = np.full(M + 1, n, dtype=np.int32)   # index in P of least P-prime dividing u, n if none
        w = np.zeros(M + 1, dtype=np.int16)       # omega_P
        for i in range(n - 1, -1, -1):
            p = P[i]
            if p <= M:
                lpf[p::p] = i
                w[p::p] += 1
        self.lpf, self.w = lpf, w
        G = max(M // 6, 1)
        gpf = np.ones(G + 1, dtype=np.int32)      # largest prime factor (any prime), gpf[1]=1
        for p in allprimes:
            if p > G:
                break
            gpf[p::p] = p
        self.gpf = gpf
        self.z0memo = {}
        self.lmemo = {}
        self.z2 = int(np.count_nonzero(w[1:] >= 2))

    def z0(self, L, i):
        """z0(L; P[:i]) = #{u<=L : no prime of P[:i] divides u}"""
        key = (L, i)
        v = self.z0memo.get(key)
        if v is None:
            v = int(np.count_nonzero(self.lpf[1:L + 1] >= i))
            self.z0memo[key] = v
        return v

    def Lam(self, L, i):
        """Lambda(L; P[:i]) by the recursion of the Definition."""
        P = self.P
        # primes > L//2 of P[:i] can be in no pair with product <= L
        i = min(i, bisect.bisect_right(P, L // 2))
        key = (L, i)
        v = self.lmemo.get(key)
        if v is not None:
            return v
        tot = 0
        for a in range(0, i - 1):
            q = P[a]
            if q * P[a + 1] > L:
                break
            for b in range(a + 1, i):
                d = q * P[b]
                if d > L:
                    break
                L2 = L // d
                tot += min(self.z0(L2, a), a + self.Lam(L2, a))
        self.lmemo[key] = tot
        return tot

    def U_and_injection(self, do_inj=True):
        """U(M;P) by direct enumeration of D; builds the injection (D,i)->prod(D)*v_i and checks it.
        returns (U, numD, bad_V, bad_img, dup)"""
        P, M, n, w, gpf = self.P, self.M, self.n, self.w, self.gpf
        seen = np.zeros(M + 1, dtype=bool)
        res = dict(U=0, numD=0, bad_V=0, bad_img=0, dup=0, maxsize=0, images=0, minVslack=10 ** 9)
        ok_u = (w[:len(gpf)] <= 1)   # at most one prime of P divides u   (u <= M//6)

        def rec(start, ridx, size, prod):
            for j in range(start, n):
                np_ = prod * P[j]
                if np_ > M:
                    break
                r2 = ridx if size > 0 else j
                if (size + 1) % 2 == 0:
                    LD = M // np_
                    mD = min(r2, self.z0(LD, r2))
                    res['U'] += mD
                    res['numD'] += 1
                    res['maxsize'] = max(res['maxsize'], size + 1)
                    if do_inj:
                        r = P[r2]
                        V = np.nonzero((gpf[1:LD + 1] < r) & ok_u[1:LD + 1])[0] + 1
                        res['minVslack'] = min(res['minVslack'], len(V) - mD)
                        if len(V) < mD:
                            res['bad_V'] += 1
                            print('BAD |V(D)|<m_D', self.P[:10], M, np_, LD, r, len(V), mD, flush=True)
                        ks = np_ * V[:mD]
                        if len(ks):
                            if ks.max() > M or np.any(w[ks] < 2):
                                res['bad_img'] += 1
                                print('BAD image', M, np_, ks[:5], flush=True)
                            if np.any(seen[ks]):
                                res['dup'] += 1
                                print('DUPLICATE image', M, np_, ks[seen[ks]][:5], flush=True)
                            seen[ks] = True
                            res['images'] += len(ks)
                rec(j + 1, r2, size + 1, np_)

        rec(0, -1, 0, 1)
        return res


def run(P, M, allprimes, tag, agg, do_inj=True):
    I = Inst(P, M, allprimes)
    lam = I.Lam(M, I.n)
    r = I.U_and_injection(do_inj)
    U, z2 = r['U'], I.z2
    agg['inst'] += 1
    agg['numD'] += r['numD']
    agg['images'] += r['images']
    bad = not (0 <= lam <= U <= z2) or r['bad_V'] or r['bad_img'] or r['dup'] or (do_inj and r['images'] != U)
    if bad:
        agg['bad'] += 1
        print('VIOLATION', tag, 'M', M, 'nP', len(P), 'lam', lam, 'U', U, 'z2', z2, r, flush=True)
    if z2 > 0:
        if U / z2 > agg['maxU'][0]:
            agg['maxU'] = (U / z2, tag, M, len(P), lam, U, z2)
        if lam / z2 > agg['maxL'][0]:
            agg['maxL'] = (lam / z2, tag, M, len(P), lam, U, z2)
        if z2 >= 1000 and U / z2 > agg['maxU_big'][0]:
            agg['maxU_big'] = (U / z2, tag, M, len(P), lam, U, z2)
        if z2 >= 1000 and lam / z2 > agg['maxL_big'][0]:
            agg['maxL_big'] = (lam / z2, tag, M, len(P), lam, U, z2)
    agg['maxsize'] = max(agg['maxsize'], r['maxsize'])
    agg['min_z2_minus_U'] = min(agg['min_z2_minus_U'], z2 - U)
    return lam, U, z2, r


def newagg():
    return dict(inst=0, numD=0, images=0, bad=0, maxU=(0,), maxL=(0,), maxU_big=(0,), maxL_big=(0,), maxsize=0,
                min_z2_minus_U=10 ** 9)


if __name__ == '__main__':
    mode = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    TLIM = float(sys.argv[3]) if len(sys.argv) > 3 else 420
    random.seed(seed)
    T0 = time.time()
    allpr = primes_upto(2_100_000)
    agg = newagg()

    if mode == 'cross':
        # cross-check the fast code against the slow definitional code on small instances
        n = 0
        while time.time() - T0 < TLIM and n < 4000:
            k = random.randint(1, 9)
            P = sorted(random.sample(allpr[:25], k))
            M = random.randint(1, 3000)
            lam, U, z2, r = run(P, M, allpr, ('rnd', tuple(P)), agg)
            l2 = Lam_def(M, tuple(P))
            U2, _ = U_def(M, tuple(P))
            z = zc_def(M, tuple(P))
            if (lam, U, z2) != (l2, U2, z[2]):
                print('MISMATCH fast vs def', P, M, (lam, U, z2), (l2, U2, z[2]), flush=True)
                agg['bad'] += 1
            n += 1
    elif mode == 'allM':
        # every M in a range for several structured families
        fams = {
            'all': allpr, 'odd': allpr[1:], 'ge5': allpr[2:], 'ge7': allpr[3:], 'ge11': allpr[4:],
            '1mod4': [p for p in allpr[:3000] if p % 4 == 1], '3mod4': [p for p in allpr[:3000] if p % 4 == 3],
            'band7_900': [p for p in allpr if 7 < p <= 900], 'band10_100': [p for p in allpr if 10 < p <= 100],
            'band3_50': [p for p in allpr if 3 < p <= 50], '2+band': [2] + [p for p in allpr if 20 < p <= 300],
            '3+band': [3] + [p for p in allpr if 10 < p <= 200], 'twins': [p for p in allpr[:2000] if (p + 2) in set(allpr[:2100])],
        }
        names = sorted(fams)
        Mlist = list(range(1, 1501)) + list(range(1500, 20001, 37))
        for nm in names:
            for M in Mlist:
                if time.time() - T0 > TLIM:
                    break
                P = [p for p in fams[nm] if p <= M]
                run(P, M, allpr, nm, agg)
    elif mode == 'large':
        # many primes, M up to 1e6
        fams = [('all', lambda M: [p for p in allpr if p <= M]),
                ('odd', lambda M: [p for p in allpr if 2 < p <= M]),
                ('ge7', lambda M: [p for p in allpr if 7 <= p <= M]),
                ('band(7,900]', lambda M: [p for p in allpr if 7 < p <= 900]),
                ('band(7,5000]', lambda M: [p for p in allpr if 7 < p <= 5000]),
                ('band(M^.25,M^.5]', lambda M: [p for p in allpr if M ** .25 < p <= M ** .5]),
                ('band(M^.2,M^.4]', lambda M: [p for p in allpr if M ** .2 < p <= M ** .4]),
                ('band(M^.1,M^.34]', lambda M: [p for p in allpr if M ** .1 < p <= M ** .34]),
                ('le sqrtM', lambda M: [p for p in allpr if p <= M ** .5]),
                ('le M^(1/3)', lambda M: [p for p in allpr if p <= M ** (1 / 3)]),
                ('rand.5', lambda M: [p for p in allpr if p <= M and random.random() < .5]),
                ('rand.2', lambda M: [p for p in allpr if p <= M and random.random() < .2]),
                ('rand.8', lambda M: [p for p in allpr if p <= M and random.random() < .8]),
                ('rand.5 ge5', lambda M: [p for p in allpr if 5 <= p <= M and random.random() < .5]),
                ]
        Ms = [100000, 99999, 65536, 30030, 200000, 123457, 510510, 1000000, 300000, 46189, 720720]
        for M in Ms:
            for nm, f in fams:
                if time.time() - T0 > TLIM:
                    break
                P = f(M)
                t = time.time()
                lam, U, z2, r = run(P, M, allpr, nm, agg)
                print(f'  {nm:18s} M={M:8d} |P|={len(P):6d} Lam={lam:8d} U={U:8d} z2={z2:8d} '
                      f'Lam/z2={lam / max(z2, 1):.4f} U/z2={U / max(z2, 1):.4f} numD={r["numD"]} maxD={r["maxsize"]} '
                      f'minVslack={r["minVslack"]} t={time.time() - t:.1f}', flush=True)
    elif mode == 'random':
        # random sets, random M up to 2e5; includes sets with primes above M
        while time.time() - T0 < TLIM:
            M = random.choice([random.randint(1, 500), random.randint(500, 20000), random.randint(20000, 200000)])
            typ = random.random()
            if typ < .3:
                dens = random.random()
                P = [p for p in allpr if p <= 2 * M + 10 and random.random() < dens]
            elif typ < .6:
                a = random.randint(1, max(2, int(M ** .5)))
                b = random.randint(a + 1, max(a + 2, int(M ** random.uniform(.3, 1.0)) + a))
                P = [p for p in allpr if a < p <= b]
            elif typ < .8:
                k = random.randint(2, 40)
                P = sorted(random.sample(allpr[:random.randint(k, 400)], k))
            else:
                # small primes dense + sparse tail
                c = random.randint(1, 6)
                P = allpr[:c] + [p for p in allpr[c:] if p <= M and random.random() < .1]
                if random.random() < .5:
                    P = P[1:]
            if not P:
                continue
            run(P, M, allpr, ('rnd', len(P), P[:6]), agg)
    elif mode == 'climb':
        # hill-climb on the set P (primes <= B) to maximise U/z2 and Lambda/z2 at fixed M
        best_over = (0,)
        while time.time() - T0 < TLIM:
            M = random.choice([60, 105, 210, 385, 500, 1001, 2310, 5000, 10000, 30030])
            pool = [p for p in allpr if p <= M // 2]
            cur = set(random.sample(pool, random.randint(2, min(len(pool), 30))))
            target = random.choice(['U', 'L'])

            def score(S):
                if len(S) < 2:
                    return -1
                lam, U, z2, r = run(sorted(S), M, allpr, ('climb', M, tuple(sorted(S))[:12]), agg)
                if z2 < 5:
                    return -1
                return (U if target == 'U' else lam) / z2

            sc = score(cur)
            stall = 0
            while stall < 150 and time.time() - T0 < TLIM:
                p = random.choice(pool)
                new = set(cur)
                if p in new:
                    new.remove(p)
                else:
                    new.add(p)
                s2 = score(new)
                if s2 > sc:
                    cur, sc, stall = new, s2, 0
                else:
                    stall += 1
            if sc > best_over[0]:
                best_over = (sc, target, M, sorted(cur))
                print('climb best', best_over, flush=True)
    print(mode, seed, agg, 'time', round(time.time() - T0, 1), flush=True)
