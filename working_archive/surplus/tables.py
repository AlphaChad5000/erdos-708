import numpy as np, bisect
def tnums(T, lim):
    xs = [1]
    for r in T:
        new = []
        for x in xs:
            y = x
            while y <= lim:
                new.append(y); y *= r
        xs = new
    return sorted(xs)
class F:
    """F(l) = A_T(l) - d_S(l mod N); F(0)=0."""
    def __init__(self, S, T, lim=10**13):
        self.d = np.load("d_19_%s.npy" % "_".join(map(str, S)))
        self.N = len(self.d); self.t = tnums(T, lim); self.ta = np.array(self.t, dtype=np.int64)
    def A(self, l): return bisect.bisect_right(self.t, l)
    def __call__(self, l):
        if l <= 0: return 0
        return self.A(l) - int(self.d[l % self.N])
    def vec(self, l):
        l = np.asarray(l, dtype=np.int64)
        return np.where(l > 0, np.searchsorted(self.ta, l, side="right") - self.d[l % self.N], 0)
S0 = [5,7,11,13,17]
q = F(S0, [2,3]); r = F([3]+S0, [2]); c = F([2]+S0, [3])
if __name__ == "__main__":
    for name, f in (("q  S=5..17, T={2,3}", q), ("r  S=3,5..17, T={2}", r), ("c  S=2,5..17, T={3}", c)):
        v = f.vec(np.arange(1, 3*f.N))
        neg = np.nonzero(v < 0)[0] + 1
        print(name, ": min", v.min(), " #neg", len(neg), " range", (neg.min(), neg.max()) if len(neg) else None,
              " counts by value", {int(k): int((v == k).sum()) for k in np.unique(v[v < 0])})
        print("   first 40 values l=1..40:", v[:40].tolist())
        for lo, hi in ((19, 60), (60, 172), (173, 779), (780, 3000), (3000, 30000)):
            w = v[lo-1:hi]
            print("   l in [%d,%d]: min %d  mean %.2f  #zero %d" % (lo, hi, w.min(), w.mean(), int((w == 0).sum())))
