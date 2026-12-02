"""Small exact transportation / bipartite-flow solver (written by the referee).

Classes k = 0..K-1 with demand dem[k]; types t = 0..U-1 with supply sup[t];
class k may use type t iff adj[k][t].  Decide whether all demand can be met.
Greedy warm start, then exact augmenting paths (Ford-Fulkerson on the residual graph);
the answer is exact (max-flow = total demand or not)."""
from collections import deque


def feasible(dem, sup, adj, order=None, type_pref=None, want_deficit=False):
    K = len(dem)
    U = len(sup)
    rd = list(dem)
    rs = list(sup)
    flow = [dict() for _ in range(K)]      # flow[k][t]
    users = [dict() for _ in range(U)]     # users[t][k] = flow[k][t]
    if order is None:
        order = range(K)
    # greedy warm start
    for k in order:
        if rd[k] == 0:
            continue
        ts = adj[k] if type_pref is None else type_pref[k]
        for t in ts:
            if rs[t] == 0:
                continue
            x = min(rd[k], rs[t])
            rd[k] -= x
            rs[t] -= x
            flow[k][t] = flow[k].get(t, 0) + x
            users[t][k] = users[t].get(k, 0) + x
            if rd[k] == 0:
                break
    greedy_ok = sum(rd) == 0
    # exact augmentation
    while True:
        starts = [k for k in range(K) if rd[k] > 0]
        if not starts:
            return (True, greedy_ok, 0) if want_deficit else True
        # BFS over classes (via types)
        par_type = {}   # type t -> class k it was reached from
        par_cls = {}    # class k -> type t it was reached from (reverse edge), None for start
        dq = deque()
        for k in starts:
            par_cls[k] = None
            dq.append(k)
        found = None
        while dq and found is None:
            k = dq.popleft()
            for t in adj[k]:
                if t in par_type:
                    continue
                par_type[t] = k
                if rs[t] > 0:
                    found = t
                    break
                for k2, f in users[t].items():
                    if f > 0 and k2 not in par_cls:
                        par_cls[k2] = t
                        dq.append(k2)
        if found is None:
            deficit = sum(rd)
            return (False, greedy_ok, deficit) if want_deficit else False
        # trace path, compute bottleneck
        path = []  # list of (k, t) forward edges; reverse edges implied
        t = found
        bott = rs[t]
        while True:
            k = par_type[t]
            path.append((k, t))
            t_prev = par_cls[k]
            if t_prev is None:
                bott = min(bott, rd[k])
                break
            bott = min(bott, flow[k][t_prev])
            t = t_prev
        # apply
        for (k, t) in path:
            flow[k][t] = flow[k].get(t, 0) + bott
            users[t][k] = users[t].get(k, 0) + bott
        for (k, t) in path:
            tp = par_cls[k]
            if tp is not None:
                flow[k][tp] -= bott
                users[tp][k] -= bott
        k0 = path[-1][0]
        rd[k0] -= bott
        rs[found] -= bott
