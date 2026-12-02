# Referee 15, test 3b: the same checks as t3_propT.py (Proposition T, cases A and B) and as Part 2 of
# t4_propF.py (pairs (p,3), (p,2) claimed; pair (p,1) and (*) for Omega<=4 conditional on (H4)),
# for small M only, printing the tightest ratios per M so that partial output is usable.
# (The long runs t3_propT.py / t4_propF.py print these figures only at the very end.)
import sys, time
from multiprocessing import Pool
import t3_propT as T3
import t4_propF as T4


def job(args):
    kind, M = args
    if kind == "T":
        s = T3.run_M((M, 31000 + M))
        return ("T", M, s["n"], s["viol"], s["ident_fail"], s["A_fail"], s["B_fail"], s["minA"], s["minB"], s["min_ratio"])
    s = T4.run_M((M, 41000 + M))
    return ("F", M, s["n"], s["viol_terms"], s["fail"], s["tight"], s["viol_star"], s["min_ratio"])


def main():
    t0 = time.time()
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    Ms_T = list(range(8, 49))
    Ms_F = list(range(16, 49, 2))
    if len(sys.argv) > 2 and sys.argv[2] == "mid":      # Proposition F part only, medium M
        Ms_T = []
        Ms_F = [50, 54, 56, 60, 64, 72, 80, 90, 96, 100, 105, 120, 128, 144, 150, 180, 200, 210, 256, 300]
    jobs = [("T", M) for M in Ms_T] + [("F", M) for M in Ms_F]
    jobs.sort(key=lambda j: j[1])
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(job, jobs, chunksize=1):
            if r[0] == "T":
                print("T M=%d n=%d viol=%d ident_fail=%d A_fail=%d B_fail=%d minA=%s minB=%s min_rhs/lhs=%s"
                      % (r[1], r[2], r[3], r[4], r[5], r[6], r[7][:2] if r[7] else None, r[8][:2] if r[8] else None,
                         r[9][:3] if r[9] else None), flush=True)
            else:
                tight = {j: (t[:5] if t else None) for j, t in r[5].items()}
                print("F M=%d n=%d term_viol=%d fail=%s tight=%s star4_viol=%d min_rhs/lhs=%s"
                      % (r[1], r[2], r[3], r[4], tight, r[6], r[7][:3] if r[7] else None), flush=True)
    print("time %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
