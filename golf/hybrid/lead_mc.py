"""Brute-force check of lead_model on a truncated instance: rounds SEQ with N0 first owners,
following Cover.lean's `covered` (true coverage, with the recursive `known`)."""
import sys, random
sys.path.insert(0, '.')
import numpy as np
from lead_model import roundL, caps, roundE, round_obj, coverage
SEQ = [12, 13, 14]
def child(r, o, x): return (o * 2**roundL(r) + x) % 512
def owners_path(u, leaves):
    o = [u]
    for i, r in enumerate(SEQ[:-1]): o.append(child(r, o[-1], leaves[i]))
    return o
def agr(L, j, a, b): return a >> (L - j) == b >> (L - j) if L >= j else a == b
def run(q, N0, trials, rng):
    W = {r: round_obj(r).W for r in SEQ}
    hits = 0; tot = 0
    for _ in range(trials):
        sigs = []
        for _ in range(q):
            u = rng.randrange(N0); lv = [rng.randrange(2**roundL(r)) for r in SEQ]
            wd = [W[r][rng.randrange(len(W[r]))] for r in SEQ]
            sigs.append((owners_path(u, lv), lv, wd))
        opened = [set(s[0][i] for s in sigs) for i in range(len(SEQ))]
        from functools import lru_cache
        @lru_cache(None)
        def known(i, o):
            if o in opened[i]: return True
            if i == len(SEQ) - 1: return False
            r = SEQ[i]
            return all(known(i + 1, child(r, o, x)) for x in range(2**roundL(r)))
        for _ in range(20):
            u = rng.randrange(N0); lv = [rng.randrange(2**roundL(r)) for r in SEQ]
            wd = [W[r][rng.randrange(len(W[r]))] for r in SEQ]
            ow = owners_path(u, lv)
            ok = True
            for i, r in enumerate(SEQ):
                L = roundL(r); same = [s for s in sigs if s[0][i] == ow[i]]
                if i < len(SEQ) - 1:
                    for d in range(L):
                        m = any(agr(L, d, lv[i], s[1][i]) and (not agr(L, d + 1, lv[i], s[1][i]) or wd[i][d] <= s[2][i][d]) for s in same)
                        if not m:
                            xs = [x for x in range(2**L) if agr(L, d, lv[i], x) and not agr(L, d + 1, lv[i], x)]
                            m = all(known(i + 1, child(r, ow[i], x)) for x in xs)
                        if not m: ok = False; break
                else:
                    for d in range(3):
                        m = False
                        for s in same:
                            if d < 2:
                                if agr(2, d, lv[i], s[1][i]) and (not agr(2, d + 1, lv[i], s[1][i]) or wd[i][d] <= s[2][i][d]): m = True
                            else:
                                if lv[i] == s[1][i] and wd[i][2] <= s[2][i][2]: m = True
                                if wd[i][2] == 0 and agr(2, 1, lv[i], s[1][i]) and s[2][i][1] == caps(r)[1]: m = True
                            if m: break
                        if not m: ok = False; break
                if not ok: break
            hits += ok; tot += 1
    return hits / tot, tot
if __name__ == '__main__':
    rng = random.Random(5)
    N0 = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    for q in (64, 128):
        est, n = run(q, N0, 25000, rng)
        model = coverage(q, N0, nmax=6, rounds=SEQ, nojoin_first=True)
        print(f'q={q} N0={N0}: brute {est:.3e} ({int(est*n)} hits / {n})  model {model:.3e}', flush=True)
