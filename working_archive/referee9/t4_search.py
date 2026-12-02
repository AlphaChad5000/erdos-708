# Task 2.4 / 2.2 (adversarial windows): heuristic search for windows minimising
#   F(I) = sum_{b in I} (omega_P(b)-1)^+      (equivalently Delta(I;P) = F - T(M)),
# by coordinate descent over the residues x mod p, p in P.  The window found is turned into an
# actual integer x by CRT and re-evaluated from scratch.
import sys, time, random
import numpy as np
from multiprocessing import Pool
from lib9 import primes_upto, omega_arr, terms, cond_a, cond_b, delta_def


def best_residue(cov, p, M, rnd):
    n = -(-M // p) * p
    pad = np.zeros(n, dtype=np.int32)
    pad[:M] = (cov >= 1)
    gain = pad.reshape(-1, p).sum(axis=0)
    m = gain.min()
    c = np.nonzero(gain == m)[0]
    return int(c[rnd.randrange(len(c))])


def crt(res):
    x = 0; mod = 1
    for p, r in res.items():
        # x = r mod p
        t = ((r - x) * pow(mod, -1, p)) % p
        x += mod * t; mod *= p
    return x, mod


def search(args):
    name, P, M, restarts, sweeps, seed = args
    rnd = random.Random(seed)
    P = sorted(p for p in P if p <= M)
    w0 = omega_arr(P, M)
    T = int(np.maximum(w0[1:].astype(np.int64) - 2, 0).sum())
    Fid = int(np.maximum(w0[1:].astype(np.int64) - 1, 0).sum())      # window [1,M] itself
    z0 = int((w0[1:] == 0).sum()); z2 = int((w0[1:] >= 2).sum())
    best = None
    for rs in range(restarts):
        cov = np.zeros(M, dtype=np.int16)
        res = {}
        order = P[:] if rs % 2 == 0 else P[::-1]
        for p in order:
            a = best_residue(cov, p, M, rnd)
            res[p] = a; cov[a::p] += 1
        F = int(np.maximum(cov - 1, 0).sum())
        stall = 0
        for sw in range(sweeps):
            rnd.shuffle(order)
            for p in order:
                cov[res[p]::p] -= 1
                a = best_residue(cov, p, M, rnd)
                res[p] = a; cov[a::p] += 1
            F2 = int(np.maximum(cov - 1, 0).sum())
            if F2 < F:
                F = F2; stall = 0
            else:
                stall += 1
                if stall >= 3:
                    break
        if best is None or F < best[0]:
            best = (F, dict(res))
    F, res = best
    # position j (0-based) holds b = x+1+j ; multiples of p at j = a mod p  =>  x = -1-a mod p
    x, mod = crt({p: (-1 - a) % p for p, a in res.items()})
    if x == 0:
        x = mod
    # re-evaluate from scratch from the integer x
    cov = np.zeros(M, dtype=np.int16)
    for p in P:
        cov[(-(x + 1)) % p::p] += 1
    F_chk = int(np.maximum(cov - 1, 0).sum())
    Zwin = int((cov == 0).sum())
    E1 = sum(len(range((-(x + 1)) % p, M, p)) - M // p for p in P)
    direct = None
    if M * len(P) <= 400000:
        direct = delta_def(x, M, P)
    Bs = Bo = None
    if M <= 400000:
        tr = terms(P, M)
        Bs = int(tr['Bstd'][M]); Bo = int(tr['Bopt'][M])
    return dict(name=name, M=M, n=len(P), T=T, F=F, F_chk=F_chk, delta=F_chk - T, Fid=Fid, z0=z0, z2=z2, Z=Zwin, E1=E1,
                direct=direct, Bs=Bs, Bo=Bo, a=cond_a(P), b=cond_b(P), xbits=x.bit_length())


def main():
    allp = primes_upto(20000)
    band = lambda a, b: [p for p in allp if a <= p <= b]
    targets = []
    def add(name, P, Ms, restarts=4, sweeps=25):
        for M in Ms:
            targets.append((name, P, M, restarts, sweeps, len(targets) + 1))
    # inside Theorem C (a), at its boundary
    add('primes<=23 (a-boundary)', band(2, 23), [210, 1000, 2310, 5000, 30030])
    add('primes 3..107 (a-boundary)', band(3, 107), [200, 1155, 3003, 10000, 30000])
    add('primes 5..337 (a-boundary)', band(5, 337), [1001, 5005, 20000, 85085])
    add('primes 7..853 (a-boundary)', band(7, 853), [2431, 17017, 60000], restarts=2)
    # inside Theorem C (b), at its boundary
    add('primes 11..3251 (b-boundary)', band(11, 3251), [5000, 31031, 100000, 300000], restarts=2, sweeps=12)
    add('primes 7..983 (b-boundary)', band(7, 983), [5005, 30000, 100000], restarts=2, sweeps=12)
    # outside Theorem C
    add('primes<=29', band(2, 29), [210, 2310, 30030])
    add('primes<=47', band(2, 47), [2310, 30030])
    add('primes 3..127', band(3, 127), [1155, 15015, 50000])
    add('primes 3..277', band(3, 277), [1155, 15015, 50000])
    add('primes 5..409', band(5, 409), [5005, 85085], restarts=2)
    add('primes 5..2741', band(5, 2741), [5005, 85085], restarts=2, sweeps=12)
    add('primes 7..2161', band(7, 2161), [17017, 100000], restarts=2, sweeps=12)
    add('primes 11..3911', band(11, 3911), [31031, 100000, 300000], restarts=2, sweeps=12)
    add('primes 11..7159', band(11, 7159), [31031, 100000, 300000], restarts=2, sweeps=10)
    add('primes 13..8681', band(13, 8681), [46189, 200000], restarts=2, sweeps=10)
    # random sets
    rnd = random.Random(99)
    for it in range(18):
        tgt = rnd.uniform(0.9, 1.6)
        st = rnd.choice([0, 1, 2, 3, 4])
        P = []; lam = 0.0
        for p in allp[st:]:
            if rnd.random() < 0.8:
                if lam + 1.0 / p > tgt:
                    break
                P.append(p); lam += 1.0 / p
        add('random#%d start=%d lam=%.3f n=%d' % (it, allp[st], lam, len(P)), P, [rnd.choice([3000, 10000, 40000])], restarts=2, sweeps=12)
    targets.sort(key=lambda t: -t[2] * len(t[1]))
    t0 = time.time()
    worst = None
    with Pool(6) as pool:
        for o in pool.imap_unordered(search, targets, chunksize=1):
            flag = ''
            if o['delta'] < 0:
                flag += ' *** DELTA NEGATIVE ***'
            if o['Bs'] is not None and o['Bs'] > o['delta']:
                flag += ' *** BOUND(std) > DELTA ***'
            if o['Bo'] is not None and o['Bo'] > o['delta']:
                flag += ' *** BOUND(best) > DELTA ***'
            if o['direct'] is not None and o['direct'] != o['delta']:
                flag += ' *** direct recomputation mismatch ***'
            if o['F'] != o['F_chk'] or o['delta'] != o['Z'] + o['E1'] + o['z2'] - o['z0']:
                flag += ' *** internal mismatch ***'
            ratio = o['delta'] / max(o['F_chk'], 1)
            print('%-34s M=%-6d |P<=M|=%-4d (a)=%-5s (b)=%-5s T=%-6d minF=%-7d Delta=%-7d Delta/F=%.3f  [F of [1,M]=%d] z0=%d z2=%d Z=%d E1=%d  Bstd=%s Bopt=%s direct=%s%s'
                  % (o['name'], o['M'], o['n'], o['a'], o['b'], o['T'], o['F_chk'], o['delta'], ratio, o['Fid'], o['z0'], o['z2'], o['Z'], o['E1'],
                     o['Bs'], o['Bo'], o['direct'], flag), flush=True)
            if o['T'] > 0 and (worst is None or ratio < worst[0]):
                worst = (ratio, o['name'], o['M'], o['delta'], o['F_chk'], o['T'])
    print('smallest Delta/F among targets with T>0:', worst)
    print('time %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
