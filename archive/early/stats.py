import math
from math import lgamma

def logC(n,k):
    return lgamma(n+1) - lgamma(k+1) - lgamma(n-k+1)

def pmf(r0, c0, n, logodds=0.0):
    lo = max(0, r0 + c0 - n); hi = min(r0, c0)
    vals = list(range(lo, hi + 1))
    logs = [logC(c0, a) + logC(n - c0, r0 - a) + logodds * a for a in vals]
    mx = max(logs)
    w = [math.exp(v - mx) for v in logs]
    t = sum(w)
    return {a: w[i] / t for i, a in enumerate(vals)}

def fisher_two_sided(a, r0, c0, n):
    d = pmf(r0, c0, n, 0.0)
    pa = d[a]
    return sum(v for v in d.values() if v <= pa + 1e-12)

def or_ci(a, b, c, d, corr=0.5):
    o = (a + corr) * (d + corr) / ((b + corr) * (c + corr))
    se = math.sqrt(1/(a+corr) + 1/(b+corr) + 1/(c+corr) + 1/(d+corr))
    z = 1.959993977
    return o, math.exp(math.log(o) - z*se), math.exp(math.log(o) + z*se)

def rejection_region(r0, c0, n, alpha):
    null = pmf(r0, c0, n, 0.0)
    order = sorted(null.keys(), key=lambda k: (null[k], -abs(k - r0*c0/n)))
    mass = 0.0; region = set()
    for k in order:
        if mass + null[k] > alpha and mass > 0:
            break
        region.add(k); mass += null[k]
    return region, mass

def power_fisher(r0, c0, n, alpha, true_or, region=None):
    reg = region if region is not None else rejection_region(r0, c0, n, alpha)[0]
    alt = pmf(r0, c0, n, math.log(true_or))
    return sum(alt.get(k, 0.0) for k in reg)

def crossing_or(r0, c0, n, alpha, target, direction):
    reg = rejection_region(r0, c0, n, alpha)[0]
    lo, hi = (1.0, 60.0) if direction > 0 else (1e-4, 1.0)
    f = lambda x: power_fisher(r0, c0, n, alpha, x, reg)
    if direction > 0:
        a, b = lo, hi
        if f(b) < target: return None
        while b - a > 1e-4:
            mid = (a + b) / 2
            if f(mid) >= target: b = mid
            else: a = mid
        return b
    else:
        a, b = lo, hi
        if f(a) < target: return None
        while b - a > 1e-4:
            mid = (a + b) / 2
            if f(mid) >= target: a = mid
            else: b = mid
        return a

def bh(pairs):
    items = sorted(pairs, key=lambda x: -x[1])
    m = len(items); out = {}; cur = 1.0
    for i, (k, p) in enumerate(items, 1):
        r = m - i + 1
        v = min(cur, p * m / r)
        out[k] = v; cur = v
    return out
