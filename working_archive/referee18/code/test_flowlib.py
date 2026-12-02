"""Validate flowlib.feasible against scipy's maximum_flow on random transportation instances,
including many infeasible ones (so the solver is shown to detect failures)."""
import random
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
from flowlib import feasible


def scipy_maxflow(dem, sup, adj):
    K, U = len(dem), len(sup)
    n = K + U + 2
    s, t = K + U, K + U + 1
    rows, cols, caps = [], [], []
    big = sum(dem) + 1
    for k in range(K):
        rows.append(s); cols.append(k); caps.append(dem[k])
        for u in adj[k]:
            rows.append(k); cols.append(K + u); caps.append(big)
    for u in range(U):
        rows.append(K + u); cols.append(t); caps.append(sup[u])
    G = csr_matrix((np.array(caps, dtype=np.int32), (rows, cols)), shape=(n, n))
    return maximum_flow(G, s, t).flow_value


random.seed(1)
nf = 0
nt = 0
for trial in range(20000):
    K = random.randint(1, 8)
    U = random.randint(1, 10)
    dem = [random.randint(0, 6) for _ in range(K)]
    sup = [random.randint(0, 6) for _ in range(U)]
    adj = [sorted(random.sample(range(U), random.randint(0, U))) for _ in range(K)]
    order = list(range(K)); random.shuffle(order)
    a = feasible(dem, sup, adj, order=order)
    b = scipy_maxflow(dem, sup, adj) == sum(dem)
    assert a == b, (dem, sup, adj)
    nt += 1
    nf += (not a)
print(f"flowlib vs scipy: {nt} random instances agree; {nf} of them infeasible")
