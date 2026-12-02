"""Runs referee6/vec_search.py unchanged, except that each worker drops its cached divisor tables
before starting a new window length.  (The tables take about M^3/64 bytes per length M and the
referee's cache keeps six of them per process, which exhausted memory for M near 3000.)

usage (from this folder or any other): python run_vec_search.py Mlo Mhi per_family seed [nproc] [Mstep]
"""
import os, sys

R6 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee6")
sys.path.insert(0, R6)
import vec            # noqa: E402
import vec_search     # noqa: E402

_orig_work = vec_search.work


def work(args):
    vec._SETUP.clear()
    return _orig_work(args)


vec_search.work = work

if __name__ == "__main__":
    vec_search.main()
