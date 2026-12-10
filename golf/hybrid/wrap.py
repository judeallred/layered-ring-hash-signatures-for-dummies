"""Ring at depth: layer-by-layer count vs sampling with the exact counter, for depths that wrap
the halving offsets several times around a small ring."""
import sys, os, time
os.environ.setdefault('SPHINCS_PARAMETERS', os.path.abspath('../../../SPHINCS-Parameters'))
sys.path.insert(0, '../..')
from math import log2
from ring_exact import RingExact
import ring_mc
m = int(sys.argv[1]); c, g, E = map(int, sys.argv[2:5]); depths = [int(x) for x in sys.argv[5].split(',')]
qs = [int(x) for x in sys.argv[6].split(',')]; n = int(sys.argv[7])
X = RingExact(m, c, g, E, nmax=3, shared=True)
for D in depths:
    ng = (D + 1) // g
    for q in qs:
        t = time.time()
        mc = ring_mc.estimate((m, D, c, g, E, None, True), q, n, seed=q + D, procs=4)
        cnt = -log2(X.coverage(q, {ng}, m)[ng])
        print(f'm={m} D={D} (wraps {D/log2(m):.1f}x) c={c} g={g} E={E} q={q}: sampled {mc[0]:.2f} (halves {mc[1][0]:.2f}/{mc[1][1]:.2f}, top1% share {mc[2]:.2f})  count {cnt:.2f}  ({time.time()-t:.0f}s)', flush=True)
