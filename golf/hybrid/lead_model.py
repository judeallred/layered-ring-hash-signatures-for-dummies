"""Layer-by-layer coverage count of the leader's few-time part (S2795/Shape.lean, Cover.lean `covered`).
Exact about words, leaves within an owner, and the guard/leafSent rule; approximate about where
off-route signatures sit (uniform per round, 1/owners), like Bram's ring count.
State: n = signatures in the target's owner at the start of a round."""
import itertools
from math import comb, log2, exp, lgamma, log
import numpy as np

ROUNDS = 15
def roundL(r): return 4 if r < 2 else (3 if r < 14 else 2)
def caps(r):
    return [4, 6, 8, 8] if r == 0 else [6, 7, 7, 4] if r == 1 else [8, 8, 6] if r < 14 else [9, 14, 19]
def roundE(r): return 9 if r < 14 else 20
def words(cp, E):
    out = []
    for w in itertools.product(*[range(c + 1) for c in cp]):
        if sum(w) == E: out.append(w)
    return out
def nOwners(U, r): return U if r == 0 else (min(16 * U, 512) if r == 1 else 512)

class Round:
    """Per-sig outcome distribution in one owner tree, for every target word."""
    def __init__(self, L, cp, E, last=False):
        self.L, self.W, self.last = L, words(cp, E), last
        self.cap1 = cp[1] if last else None
        npos = L + (1 if last else 0)            # levels (+ guard)
        self.npos = npos
        W = np.array(self.W)
        # per target word t: distribution over (covered subset mask, stays) for ONE on-route sig
        self.per = []
        for t in self.W:
            dist = {}
            for cpl in range(L + 1):                       # common prefix length with the target's leaf
                pc = 2.0**-L if cpl == L else 2.0**-(cpl + 1)
                stays = 1 if cpl == L else 0
                for h in self.W:
                    mask = 0
                    for d in range(L):
                        if d < cpl and h[d] >= t[d]: mask |= 1 << d
                        if d == cpl: mask |= 1 << d          # diverges here: sibling node itself
                    if last:
                        if cpl == L and h[L] >= t[L]: mask |= 1 << L     # guard
                        if t[L] == 0 and cpl >= 1 and h[1] == self.cap1: mask |= 1 << L   # leafSent
                    key = (mask, stays)
                    dist[key] = dist.get(key, 0.0) + pc / len(self.W)
            self.per.append(dist)
    def kernel(self, nmax, alt):
        """K[n][n_stay] = Pr[round covered and n_stay on-route sigs stay | n on route], averaged over
        target words. alt[d]: probability level d is covered by known children (independent)."""
        full = (1 << self.npos) - 1
        K = np.zeros((nmax + 1, nmax + 1))
        for dist in self.per:
            cur = {(0, 0): 1.0}                    # (union mask, stays) after combining sigs
            for n in range(nmax + 1):
                # probability that the union plus alt covers everything
                for (m, s), p in cur.items():
                    miss = full & ~m
                    pa = 1.0
                    for d in range(self.npos):
                        if miss >> d & 1: pa *= alt[d]
                    K[n][s] += p * pa / len(self.per)
                nxt = {}
                for (m, s), p in cur.items():
                    for (m2, s2), p2 in dist.items():
                        k = (m | m2, s + s2)
                        nxt[k] = nxt.get(k, 0.0) + p * p2
                cur = nxt
        return K

ROUND_OBJ = {}
def round_obj(r):
    key = (roundL(r), tuple(caps(r)), roundE(r), r == 14)
    if key not in ROUND_OBJ: ROUND_OBJ[key] = Round(*key)
    return ROUND_OBJ[key]

def alt_probs(L, q, owners_next, last):
    """Level d's sibling covers 2^(L-d-1) leaves; all of their child owners opened by some sig."""
    if last: return [0.0] * (L + 1)
    x = 1 - (1 - 1 / owners_next)**q
    return [x**(2**(L - d - 1)) for d in range(L)]

def coverage(q, U, nmax=4, rounds=None, mid=None, nojoin_first=False):
    """C(q). rounds: list of round indices to use (default all 15). mid: optional hook returning a
    list of (kind, obj) to replace rounds 2..13."""
    p0 = 1 / U
    v = np.array([comb(q, n) * p0**n * (1 - p0)**(q - n) if n <= q else 0.0 for n in range(nmax + 1)])
    seq = rounds if rounds is not None else list(range(15))
    for i, r in enumerate(seq):
        R = round_obj(r)
        nxt_owners = nOwners(U, r + 1) if r < 14 else 1
        K = R.kernel(nmax, alt_probs(R.L, q, nxt_owners, r == 14))
        if r == 14 or i == len(seq) - 1:
            return float(v @ K.sum(axis=1)) if r == 14 else float(v @ K.sum(axis=1))
        # joins: off-route sigs land in the target's next owner with prob 1/owners (none into round 1 when 16U <= 512)
        pj = 0.0 if ((r == 0 and 16 * U <= 512) or (nojoin_first and i == 0)) else 1 / nxt_owners
        vn = np.zeros(nmax + 1)
        for n in range(nmax + 1):
            for s in range(n + 1):
                w = v[n] * K[n][s]
                if w == 0: continue
                k = q - n
                for j in range(0, nmax - s + 1):
                    if j > k: break
                    vn[s + j] += w * comb(k, j) * pj**j * (1 - pj)**(k - j)
        v = vn
    return float(v.sum())

def first_use_bits(U):
    return log2(U) + sum(roundL(r) + log2(len(round_obj(r).W)) for r in range(15))

if __name__ == '__main__':
    import sys
    for r in (0, 1, 2, 14): print(r, len(round_obj(r).W))
    print('first use bits U=16', first_use_bits(16))
    for U, lam in ((16, 10.0), (32, 12.0), (64, 14.4)):
        qs = list(range(1, 61))
        col = np.array([coverage(q, U) for q in qs])
        pm = np.array([exp(-lam + q * log(lam) - lgamma(q + 1)) for q in qs])
        print(f'U={U} lam={lam}: q=1 {-log2(col[0]):.2f} q=4 {-log2(col[3]):.2f} q=10 {-log2(col[9]):.2f} q=20 {-log2(col[19]):.2f}  mixed {-log2((pm*col).sum()):.2f}', flush=True)
