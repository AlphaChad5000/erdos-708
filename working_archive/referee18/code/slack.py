"""How tight is (R_S)?  For each set of Theorem H' report min over l < P of Zmin_S(l) - N(l), and the
smallest l (and count of l < P) where it is 0.  Also the first few c with G_c = x_c."""
import numpy as np
from common import primes_below, prod
from rs_check import gap_method, direct_method

out = open("../logs/slack.log", "w")
for p in (13, 17):
    order = sorted(primes_below(p), reverse=True)
    for i in range(1, len(order)):
        S = frozenset(order[:i])
        P = prod(S)
        ok, fail, Zmin = direct_method(S, p)
        from common import free_indicator, not_p_smooth_indicator
        fl = free_indicator(S, P)
        nps = not_p_smooth_indicator(p, P)
        N = np.cumsum(fl & nps)
        slack = Zmin[1:] - N[1:P]
        zeros = np.nonzero(slack == 0)[0] + 1
        line = (f"p={p} S={sorted(S)} P={P}: min slack={slack.min()} ; #l<P with slack 0: {len(zeros)};"
                f" first such l: {zeros[:12].tolist()} ; largest such l: {zeros[-3:].tolist() if len(zeros) else []}")
        print(line)
        out.write(line + "\n")
