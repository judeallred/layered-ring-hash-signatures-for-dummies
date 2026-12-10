"""Precompute per-q ring block kernels K[n_in][n_out] (nmax=3) for block types and widths."""
import sys, os, pickle
os.environ.setdefault('SPHINCS_PARAMETERS', os.path.abspath('../../../SPHINCS-Parameters'))
sys.path.insert(0, '.'); sys.path.insert(0, '../..')
from multiprocessing import Pool
from ring_exact import RingExact
QM = 60
def job(args):
    c, g, E = args
    try: X = RingExact(1019, c, g, E, nmax=3, shared=True)
    except Exception as e: return None
    out = {}
    for m in (2029, 4093):
        for q in range(1, QM + 1):
            K, kb = X.kernels(q, m)
            out[(m, q)] = K
    return (c, g, E, X.N), out
if __name__ == '__main__':
    types = []
    for c in (6, 7, 8, 9, 10):
        for g in (3, 4):
            mid = c * g // 2
            for E in sorted({mid - 4, mid - 3, mid - 2, mid - 1, mid}):
                if g == 4 and c >= 9: continue
                types.append((c, g, E))
    print(len(types), 'types', flush=True)
    res = {}
    with Pool(4) as p:
        for r in p.imap_unordered(job, types):
            if r: res[r[0]] = r[1]; print(r[0], flush=True)
            pickle.dump(res, open('kcache.pkl', 'wb'))
