import sys
sys.path.insert(0, '.')
exec(open('hybrid2.py').read().split("if __name__ == '__main__':")[0])
c, g, E, m = map(int, sys.argv[1:5])
X = RingExact(1019, c, g, E, nmax=3, shared=True)
for U, lam in ((16, 10.0), (32, 12.0), (64, 14.4)):
    pm = [exp(-lam + q * log(lam) - lgamma(q + 1)) for q in range(1, 61)]
    base = -log2(sum(pm[q-1] * lead_cov(q, U, nmax=3) for q in range(1, 61)))
    ngs = {30 // g, 33 // g, 36 // g}
    acc = {ng: 0.0 for ng in ngs}
    for q in range(1, 61):
        cv = hybrid_curves(q, U, X, m, ngs, 3)
        for ng in ngs: acc[ng] += pm[q-1] * cv[ng]
    print(f'c={c} g={g} E={E} m={m} U={U} lam={lam}: leader {base:.2f} | ' + ' '.join(f'{ng*g}L:{-log2(a):.2f}' for ng, a in sorted(acc.items())), flush=True)
