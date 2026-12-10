import sys, pickle, itertools
sys.path.insert(0, '.')
exec(open('hybrid2.py').read().split("if __name__ == '__main__':")[0])
import numpy as np
from math import exp, log, lgamma, log2
KC = pickle.load(open('kcache.pkl', 'rb'))
TIERS = ((16, 10.0), (32, 12.0), (64, 14.4)); QM = 60; nm = 3
LEAD = {}
pre = {}
for U, lam in TIERS:
    pm = np.array([exp(-lam + q * log(lam) - lgamma(q + 1)) for q in range(1, QM + 1)])
    LEAD[U] = -log2(sum(pm[q-1] * lead_cov(q, U, nmax=nm) for q in range(1, QM + 1)))
    for m in (2029, 4093):
        v1s, k14s = [], []
        for q in range(1, QM + 1):
            p0 = 1 / U
            v = np.array([comb(q, n) * p0**n * (1 - p0)**(q - n) if n <= q else 0.0 for n in range(nm + 1)])
            v = bgs_step(v, 0, q, U, nm, nOwners(U, 1), 0.0 if 16 * U <= 512 else 1 / nOwners(U, 1))
            v = bgs_step(v, 1, q, U, nm, m, 1 / m)
            R = round_obj(14); k14 = R.kernel(nm, alt_probs(R.L, q, 1, True)).sum(axis=1)
            v1s.append(v); k14s.append(k14)
        pre[(U, m)] = (pm, v1s, k14s)
print('leader', {U: round(b, 2) for U, b in LEAD.items()}, flush=True)
def bits(seq, m):
    """seq: list of (type, count)."""
    out = {}
    for U, lam in TIERS:
        pm, v1s, k14s = pre[(U, m)]
        tot = 0.0
        for qi in range(QM):
            v = v1s[qi]
            for t, n in seq:
                K = KC[t][(m, qi + 1)]
                for _ in range(n): v = v @ K
            tot += pm[qi] * float(v @ k14s[qi])
        out[U] = -log2(tot)
    return out
LEAD_VERIFY_MID, LEAD_BUILD_MID, PER_VALUE_ALLOW = 408, 633_000, 4121 / 5024 * 128.13 / 8
types = list(KC.keys())
results = []
for m in (2029, 4093):
    for A, B in itertools.combinations_with_replacement(types, 2):
        for a in range(0, 13):
            for b in range(0, 13):
                if A == B and b: continue
                D = a * A[1] + b * B[1]
                if not (28 <= D <= 35) or (a == 0 and b == 0): continue
                build = a * A[1] * m * (A[0] + 1) + b * B[1] * m * (B[0] + 1)
                verify = a * (A[1] * (A[0] + 1) + A[2]) + b * (B[1] * (B[0] + 1) + B[2])
                vlim = LEAD_VERIFY_MID - PER_VALUE_ALLOW * (36 - D)
                if verify > vlim or build > LEAD_BUILD_MID + 259: continue
                results.append((D, m, A, a, B, b, build, verify, round(vlim)))
print(len(results), 'candidates', flush=True)
best = []
for r in sorted(results):
    D, m, A, a, B, b, build, verify, vlim = r
    bt = bits([(A, a), (B, b)], m)
    gap = min(bt[U] - LEAD[U] for U in bt)
    best.append((round(gap, 2), r, {U: round(x, 2) for U, x in bt.items()}))
best.sort(key=lambda x: (x[1][0], -x[0]))
import collections
byD = collections.defaultdict(list)
for x in best: byD[x[1][0]].append(x)
for D in sorted(byD):
    top = sorted(byD[D], key=lambda x: -x[0])[:3]
    for x in top: print(D, x, flush=True)
