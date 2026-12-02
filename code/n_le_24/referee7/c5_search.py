# Direct search for counterexamples to Theorem S'' in its strong form:
#   no window (M,x) and X subset [2,M] with |N(X)| <= 23 and |X| > |N(X)|.
# Exact per window (maximum matching on K = {k : |N(k)|<=23}; if K unsaturated, exact
# search for a violator with |N(X)| <= 23).
import sys
import math
import random
import time
from multiprocessing import Pool
from engine import check_window


def smooth_list(P, lim):
    out = []
    for n in range(1, lim + 1):
        m = n
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
            if p > P:
                break
            while m % p == 0:
                m //= p
        if m == 1:
            out.append(n)
    return out


def run(wins, deadline):
    cnt = 0
    unsat = 0
    incon = 0
    viol = []
    unsat_ex = []
    maxK = 0
    for M, x in wins:
        if time.time() > deadline:
            break
        st, info = check_window(M, x)
        cnt += 1
        if st == 'ok':
            if info > maxK:
                maxK = info
        elif st == 'unsat_ok':
            unsat += 1
            if len(unsat_ex) < 3:
                unsat_ex.append((M, x))
        elif st == 'incon':
            incon += 1
            if len(unsat_ex) < 3:
                unsat_ex.append((M, x, 'incon'))
        else:
            viol.append((M, x, info))
    return cnt, unsat, incon, viol, unsat_ex, maxK


def gen(task):
    kind = task[0]
    if kind == 'exh':
        _, M, x0, x1 = task
        for x in range(x0, x1):
            yield M, x
    elif kind == 'zero':
        # windows containing a number divisible by every modulus: x+1 = T - a, i.e. x = -a-1 mod T
        _, M0, M1 = task
        for M in range(M0, M1):
            for a in range(0, M):
                yield M, -a - 1
    elif kind == 'near0':
        _, M0, M1 = task
        for M in range(M0, M1):
            for x in range(0, 40):
                yield M, x
            for a in range(1, 40):
                yield M, a          # window just after a multiple of everything (x = a mod T)
    elif kind == 'rat':
        # windows around T*u/v
        _, M0, M1, seed = task
        rnd = random.Random(seed)
        while True:
            M = rnd.randint(M0, M1)
            T = math.lcm(*range(1, M + 1))
            v = rnd.choice([2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 19, 22, 23, 26])
            u = rnd.randint(1, v - 1)
            a = rnd.randint(0, M)
            yield M, (T * u) // v - a
    elif kind == 'align':
        # window containing a common multiple of a few random moduli in (M/24, M/2]
        _, M0, M1, seed = task
        rnd = random.Random(seed)
        while True:
            M = rnd.randint(M0, M1)
            lo = M // 24 + 1
            hi = max(lo, M // 2)
            T = 1
            for _i in range(rnd.randint(2, 6)):
                T = math.lcm(T, rnd.randint(lo, hi))
            t = rnd.randint(1, 10 ** rnd.randint(0, 6))
            a = rnd.randint(0, M - 1)
            x = T * t - a - 1
            if x < 0:
                continue
            yield M, x
    elif kind == 'rand':
        _, M0, M1, seed = task
        rnd = random.Random(seed)
        while True:
            yield rnd.randint(M0, M1), rnd.randint(0, 10 ** 18)
    elif kind == 'f':
        # generic delta-family: delta, Nlo..Nhi (number of multiples of delta), special j1 residues
        _, deltas, Nlo, Nhi, jres, jmod, seed = task
        rnd = random.Random(seed)
        while True:
            delta = rnd.choice(deltas)
            N = rnd.randint(Nlo, Nhi)
            # M in [N*delta, (N+1)*delta) and exactly N multiples of delta in the window (when possible)
            r = rnd.random()
            if r < 0.15:
                M = N * delta
            elif r < 0.3:
                M = (N + 1) * delta - 1
            else:
                M = rnd.randint(N * delta, (N + 1) * delta - 1)
            # first multiple j1*delta, x+1 = j1*delta - s, exactly N multiples iff s >= M - N*delta
            lo = M - N * delta
            r = rnd.random()
            if r < 0.15:
                s = lo
            elif r < 0.3:
                s = delta - 1
            else:
                s = rnd.randint(lo, delta - 1)
            if jres and rnd.random() < 0.7:
                j1 = rnd.choice(jres) + jmod * rnd.randint(0, 10 ** rnd.randint(0, 9))
            else:
                j1 = rnd.randint(1, 10 ** rnd.randint(1, 12))
            x = j1 * delta - s - 1
            if x < 0:
                continue
            yield M, x


def work(args):
    task, budget = args
    deadline = time.time() + budget
    res = run(gen(task), deadline)
    return task, res


if __name__ == "__main__":
    mode = sys.argv[1]
    nproc = int(sys.argv[2])
    budget = float(sys.argv[3])
    tasks = []
    if mode == 'exh':
        Mlo = int(sys.argv[4]); Mhi = int(sys.argv[5])
        for M in range(Mlo, Mhi + 1):
            per = math.lcm(*range(1, M // 2 + 1))
            step = 20000
            for x0 in range(0, per, step):
                tasks.append((('exh', M, x0, min(per, x0 + step)), 10 ** 9))
    elif mode == 'exhpart':
        # one M, x in the part-th of nparts slices of a full period
        M = int(sys.argv[4]); part = int(sys.argv[5]); nparts = int(sys.argv[6])
        per = math.lcm(*range(1, M // 2 + 1))
        a = per * part // nparts
        b = per * (part + 1) // nparts
        step = 50000
        for x0 in range(a, b, step):
            tasks.append((('exh', M, x0, min(b, x0 + step)), 10 ** 9))
        print("exhpart M=%d period=%d slice [%d,%d)" % (M, per, a, b), flush=True)
    elif mode == 'struct':
        for M0 in range(2, 900, 20):
            tasks.append((('zero', M0, M0 + 20), 10 ** 9))
        for M0 in range(2, 1500, 50):
            tasks.append((('near0', M0, M0 + 50), 10 ** 9))
    elif mode == 'rand':
        seed0 = int(sys.argv[4])
        s7 = smooth_list(7, 2000)
        s11 = smooth_list(11, 2000)
        fam = []
        # (i) Step 6 r=7: delta = 7u', exactly 13 multiples, J = 24..36 mod 30
        d1 = [7 * u for u in s7 if 7 * u <= 220]
        fam.append(('f', d1, 13, 13, [24], 30))
        # (ii) Step 6 r=11: delta = 11u, J = 114..126 or 84..96 mod 210
        d2 = [11 * u for u in s11 if 11 * u <= 180]
        fam.append(('f', d2, 13, 13, [114, 84], 210))
        # (iii) Step 4: delta = r*D (or r^2 D), N = 13 (eps = 10 possible) and general N
        d3 = [13 * D for D in s11 if 13 * D <= 170] + [169, 338]
        fam.append(('f', d3, 13, 13, [], 1))
        fam.append(('f', d3 + [17 * D for D in s11 if D <= 8] + [19 * D for D in s11 if D <= 8], 13, 22, [], 1))
        # (iv) Step 5: delta 11-smooth, 17..22 multiples
        d4 = [d for d in s11 if 2 <= d <= 96]
        fam.append(('f', d4, 17, 22, [], 1))
        d4b = [2, 4, 8, 16, 32, 64, 3, 6, 12, 24, 48, 9, 18, 36, 27, 54]
        fam.append(('f', d4b, 17, 22, [], 1))
        # 13-smooth delta with N = 13..16 (S = {13}, generic)
        fam.append(('f', [d for d in s11 if 2 <= d <= 150], 13, 16, [], 1))
        gen_tasks = [('rand', 24, 400), ('rand', 400, 1500), ('rat', 24, 300), ('rat', 300, 700)]
        if len(sys.argv) > 5 and sys.argv[5] == 'align':
            gen_tasks = [('align', 24, 120), ('align', 120, 400), ('align', 400, 1200), ('rat', 38, 200)]
        i = 0
        # replicate so that every family gets a slice of the budget
        for rep in range(3):
            for f in fam:
                tasks.append(((f + (seed0 + i,)), budget / 3 * nproc / (len(fam) + len(gen_tasks))))
                i += 1
            for g in gen_tasks:
                tasks.append(((g + (seed0 + i,)), budget / 3 * nproc / (len(fam) + len(gen_tasks))))
                i += 1
    t0 = time.time()
    tot = 0
    tot_unsat = 0
    tot_incon = 0
    viols = []
    per_kind = {}
    with Pool(nproc) as pool:
        for task, (cnt, unsat, incon, viol, unsat_ex, maxK) in pool.imap_unordered(work, tasks):
            tot += cnt
            tot_unsat += unsat
            tot_incon += incon
            viols.extend(viol)
            key = (task[0],) + ((task[1],) if task[0] == 'exh' else ()) + ((tuple(task[1][:3]), task[2], task[3]) if task[0] == 'f' else ()) + ((task[1], task[2]) if task[0] in ('rand', 'rat', 'align') else ())
            a = per_kind.setdefault(key, [0, 0, 0, 0, 0, []])
            a[0] += cnt; a[1] += unsat; a[2] += incon; a[3] += len(viol); a[4] = max(a[4], maxK)
            if unsat_ex and len(a[5]) < 3:
                a[5].extend(unsat_ex[:1])
            if viol:
                print("VIOLATOR", viol[:3], flush=True)
    print("mode", mode, "elapsed %.1f s" % (time.time() - t0))
    for key in sorted(per_kind, key=str):
        a = per_kind[key]
        print(key, "windows", a[0], "K-unsaturated", a[1], "inconclusive", a[2], "violators", a[3], "max|K|", a[4], "unsat examples", a[5])
    print("TOTAL windows", tot, "K-unsaturated", tot_unsat, "inconclusive", tot_incon, "violators", len(viols))
    if viols:
        print("VIOLATORS:", viols[:20])
