"""Hybrid few-time part: leader's rounds 0 and 1, then ring layers (Bram's count) in place of
rounds 2..13, then the leader's last round 14 (two edges and the guard)."""
import sys, os
sys.path.insert(0, '.'); sys.path.insert(0, '../..')
os.environ.setdefault('SPHINCS_PARAMETERS', os.path.abspath('../../../SPHINCS-Parameters'))
from math import comb, log2, exp, lgamma, log
import numpy as np
from lead_model import round_obj, alt_probs, nOwners, coverage as lead_cov
from ring_exact import RingExact

def joins(v, q, pj, nmax):
    """v[n] after stays; add off-route signatures joining with prob pj each."""
    out = np.zeros(nmax + 1)
    for s in range(nmax + 1):
        if v[s] == 0: continue
        k = q - s
        for j in range(nmax - s + 1):
            if j > k: break
            out[s + j] += v[s] * comb(k, j) * pj**j * (1 - pj)**(k - j)
    return out

def bgs_step(v, r, q, U, nmax, owners_next, pj):
    R = round_obj(r)
    K = R.kernel(nmax, alt_probs(R.L, q, owners_next, r == 14))
    if r == 14:
        return float(v @ K.sum(axis=1))
    stay = v @ K
    return joins(stay, q, pj, nmax)

def hybrid_cov(q, U, X, m, ngroups, nmax=3):
    """X: RingExact(c, g, E) with X.nmax == nmax."""
    p0 = 1 / U
    v = np.array([comb(q, n) * p0**n * (1 - p0)**(q - n) if n <= q else 0.0 for n in range(nmax + 1)])
    v = bgs_step(v, 0, q, U, nmax, nOwners(U, 1), 0.0 if 16 * U <= 512 else 1 / nOwners(U, 1))
    v = bgs_step(v, 1, q, U, nmax, m, 1 / m)          # round-1 leaves are ring top nodes
    K, kb = X.kernels(q, m)
    for _ in range(ngroups):
        v = v @ K
    # ring bottom nodes are the roots of round-14 owners: same owner = same bottom node; no extra joins
    return bgs_step(v, 14, q, U, nmax, 1, 0.0)

def mix(f, lam, qmax=60):
    tot = 0.0
    for q in range(1, qmax + 1):
        tot += exp(-lam + q * log(lam) - lgamma(q + 1)) * f(q)
    return -log2(tot)


def hybrid_curves(q, U, X, m, ngs, nmax):
    p0 = 1 / U
    v = np.array([comb(q, n) * p0**n * (1 - p0)**(q - n) if n <= q else 0.0 for n in range(nmax + 1)])
    v = bgs_step(v, 0, q, U, nmax, nOwners(U, 1), 0.0 if 16 * U <= 512 else 1 / nOwners(U, 1))
    v = bgs_step(v, 1, q, U, nmax, m, 1 / m)
    R = round_obj(14); K14 = R.kernel(nmax, alt_probs(R.L, q, 1, True)).sum(axis=1)
    K, kb = X.kernels(q, m)
    out = {}
    for ng in range(1, max(ngs) + 1):
        v = v @ K
        if ng in ngs: out[ng] = float(v @ K14)
    return out

if __name__ == '__main__':
    U = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    lam = {16: 10.0, 32: 12.0, 64: 14.4}[U]
    nm = 3; QM = 60
    pm = [exp(-lam + q * log(lam) - lgamma(q + 1)) for q in range(1, QM + 1)]
    base = -log2(sum(pm[q - 1] * lead_cov(q, U, nmax=nm) for q in range(1, QM + 1)))
    print(f'leader few-time part (47 values): {base:.2f} bits before grinding at U={U}, load {lam}', flush=True)
    CS = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [4, 5, 6, 7, 8]
    shapes = [(c, g, E) for c in CS for g in (3, 4, 5) for E in range(max(2, c*g//2 - 3), min(c*g, c*g//2 + 4) + 1)]
    for (c, g, E) in shapes:
        try: X = RingExact(1019, c, g, E, nmax=nm, shared=True)
        except Exception: continue
        for m in (509, 1019, 2029):
            ngs = set(range(max(1, 24 // g), 39 // g + 1))
            acc = {ng: 0.0 for ng in ngs}
            for q in range(1, QM + 1):
                cv = hybrid_curves(q, U, X, m, ngs, nm)
                for ng in ngs: acc[ng] += pm[q - 1] * cv[ng]
            row = sorted((ng * g, -log2(a)) for ng, a in acc.items())
            print(f'c={c} g={g} E={E} m={m} |L|={X.N}: ' + ' '.join(f'{d}L:{b:.1f}' for d, b in row), flush=True)
