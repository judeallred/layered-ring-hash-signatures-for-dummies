"""Brute-force check of the hybrid model on a reduced instance:
BGS round A (NA owners, 2^LA leaves, chained siblings with a fixed-sum word) -> ring of width m,
D = ng*g layers, halving offsets, one chain per node -> last BGS round (owner = ring bottom node,
L=2 + guard, leader's coveredLast rule with leafSent)."""
import sys, os, random, itertools
os.environ.setdefault('SPHINCS_PARAMETERS', os.path.abspath('../../../SPHINCS-Parameters'))
sys.path.insert(0, '.'); sys.path.insert(0, '../..')
from math import comb, log2
import numpy as np
from lead_model import Round
from ring_exact import RingExact

NA, LA, CAPA, EA = 4, 2, [3, 3], 3
m, c, g, E, ng = 29, 2, 3, 3, 2
CAPZ, EZ = [2, 2, 3], 3
D = ng * g
X = [pow((m + 1) // 2, i, m) for i in range(D)]
def words(cp, e): return [w for w in itertools.product(*[range(x + 1) for x in cp]) if sum(w) == e]
WA, WZ = words(CAPA, EA), words(CAPZ, EZ)
cnt = [[0] * (E + 1) for _ in range(g + 1)]; cnt[0][0] = 1
for r in range(1, g + 1):
    for s in range(E + 1): cnt[r][s] = sum(cnt[r - 1][s - e] for e in range(min(c, s) + 1))
RW = [w for w in itertools.product(range(c + 1), repeat=g) if sum(w) == E]

def agr(L, j, a, b): return (a >> (L - j)) == (b >> (L - j)) if j <= L else a == b
def sample(rng):
    oa = rng.randrange(NA); la = rng.randrange(2**LA); wa = rng.choice(WA)
    j = (oa * 2**LA + la) % m
    route = [j]; bits = []
    for i in range(D):
        b = rng.getrandbits(1); bits.append(b); j = (j + b * X[i]) % m; route.append(j)
    depths = [e for _ in range(ng) for e in rng.choice(RW)]
    lz = rng.randrange(4); wz = rng.choice(WZ)
    return dict(oa=oa, la=la, wa=wa, route=route, bits=bits, depths=depths, lz=lz, wz=wz)

def history_state(sigs):
    """Known chain points per ring node: rev[i][j] = deepest revealed depth (-1 none); raw[i][j]."""
    on = [set() for _ in range(D + 1)]
    rev = [[-1] * m for _ in range(D + 1)]
    for s in sigs:
        for i, j in enumerate(s['route']): on[i].add(j)
        for i in range(D):
            j = s['route'][i]; sib = (j + (1 - s['bits'][i]) * X[i]) % m
            rev[i + 1][sib] = max(rev[i + 1][sib], s['depths'][i])
    raw = [[False] * m for _ in range(D + 1)]
    for j in range(m): raw[D][j] = j in on[D]            # bottom = last-round owner root: opened
    for i in range(D - 1, -1, -1):
        for j in range(m):
            a, b = (i + 1, j), (i + 1, (j + X[i]) % m)
            ck = lambda n: raw[n[0]][n[1]] or rev[n[0]][n[1]] >= 0
            raw[i][j] = (j in on[i]) or (ck(a) and ck(b))
    return raw, rev

def covered(t, sigs, raw, rev):
    # round A
    same = [s for s in sigs if s['oa'] == t['oa']]
    for d in range(LA):
        ok = any(agr(LA, d, t['la'], s['la']) and (not agr(LA, d + 1, t['la'], s['la']) or t['wa'][d] <= s['wa'][d]) for s in same)
        if not ok:
            xs = [x for x in range(2**LA) if agr(LA, d, t['la'], x) and not agr(LA, d + 1, t['la'], x)]
            ok = all(raw[0][(t['oa'] * 2**LA + x) % m] for x in xs)
        if not ok: return False
    # ring
    for i in range(D):
        j = t['route'][i]; sib = (j + (1 - t['bits'][i]) * X[i]) % m
        if not (raw[i + 1][sib] or rev[i + 1][sib] >= t['depths'][i]): return False
    # last round, owner = bottom node
    z = t['route'][D]; same = [s for s in sigs if s['route'][D] == z]
    for d in range(3):
        ok = False
        for s in same:
            if d < 2:
                ok = agr(2, d, t['lz'], s['lz']) and (not agr(2, d + 1, t['lz'], s['lz']) or t['wz'][d] <= s['wz'][d])
            else:
                ok = (t['lz'] == s['lz'] and t['wz'][2] <= s['wz'][2]) or (t['wz'][2] == 0 and agr(2, 1, t['lz'], s['lz']) and s['wz'][1] == CAPZ[1])
            if ok: break
        if not ok: return False
    return True

def brute(q, hist, tpers, rng):
    hits = 0
    for _ in range(hist):
        sigs = [sample(rng) for _ in range(q)]
        raw, rev = history_state(sigs)
        for _ in range(tpers): hits += covered(sample(rng), sigs, raw, rev)
    return hits / (hist * tpers), hits

def model(q, nmax=4):
    RA, RZ = Round(LA, CAPA, EA), Round(2, CAPZ, EZ, last=True)
    p0 = 1 / NA
    v = np.array([comb(q, n) * p0**n * (1 - p0)**(q - n) if n <= q else 0.0 for n in range(nmax + 1)])
    xm = 1 - (1 - 1 / m)**q
    KA = RA.kernel(nmax, [xm**(2**(LA - d - 1)) for d in range(LA)])
    st = v @ KA
    pj = 1 / m; vn = np.zeros(nmax + 1)
    for s in range(nmax + 1):
        for j in range(nmax - s + 1):
            if j <= q - s: vn[s + j] += st[s] * comb(q - s, j) * pj**j * (1 - pj)**(q - s - j)
    Xr = RingExact(m, c, g, E, nmax=nmax, shared=True)
    K, kb = Xr.kernels(q, m)
    for _ in range(ng): vn = vn @ K
    KZ = RZ.kernel(nmax, [0.0] * 3).sum(axis=1)
    return float(vn @ KZ)

if __name__ == '__main__':
    rng = random.Random(11)
    for q in [int(x) for x in sys.argv[1].split(',')]:
        b, h = brute(q, int(sys.argv[2]), 50, rng)
        print(f'q={q}: brute {b:.3e} ({h} hits)  model {model(q):.3e}', flush=True)
