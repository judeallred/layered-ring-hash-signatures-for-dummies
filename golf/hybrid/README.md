# Hybrid: the leader's few-time signature with a ring in its middle rounds

Work by Jude Allred with Claude, 9 and 10 December 2026, on top of Bram's `bramcohen/shrincs-golf`
branch. Everything here is a model and arithmetic on the leader's constants. No part of it is proved
in Lean yet.

## The idea

The leader's few-time signature (FTS) has 15 BGS-style rounds and 47 values. Rounds 0, 1 and 14 are
kept as they are. The 12 middle rounds (36 values; their verify cost is the `12*34` in
`Match/NumSheet.lean`) are replaced by a ring of width 2029 with mixed fixed-sum blocks:

| Layers (values) | Blocks (c, g, E) | Verify | Build | Model bits by tier (16/32/64 owners) |
| --- | --- | --- | --- | --- |
| leader, 36 | 12 BGS rounds | 408 | about 633k | 109.27 / 109.18 / 108.13 |
| 34 | (7,4,11) x7 + (9,3,10) x2 | 381 (limit 382) | 576,236 | 111.01 / 111.51 / 110.98 |
| 35 | (7,4,11) x8 + (9,3,11) x1 | 385 (limit 395) | 580,294 | 113.35 / 113.81 / 113.24 |
| 33 | (8,3,9) x3 + (7,4,11) x6 | 366 (limit 369) | 553,917 | 108.39 / 108.93 / 108.45 |

The verify limit falls by about 13.1 compressions for every value removed (`5024 N <= 4121 S`).
The bits come from one model for both the leader and the hybrid (`lead_model.py`, `hybrid2.py`,
`combine.py`). The model was checked by brute force against Cover.lean's `covered` on 2- and 3-round
instances (`lead_mc.py`, within 2%) and end to end on small hybrids (`hyb_bf.py`). On small hybrids it
overstates the attacker's success by 1.5 to 3 times, which is the safe direction.

## The linear term

Bram's `../ROADMAP.md` shows that ring coverage is heavy-tailed, so the ring can't use the leader's
second-moment split. It has to pay `B = c + a * E[cov]`. `leader_sec.py` is a direct port of
`Match/NumSec.lean` for S = 2,761 (the tables in `tables.json` come from `S2795/Targets.lean`):

- `a = 1/138,600` (T_MSG), `c = 0.9143` units of 2^-127 (radix 140), and the leader's certified
  mean coverage is 2^-110.72.
- The leader's closing sum is `Btot = 0.99904`. That breaks down as `c` 0.914, quadratic 0.042,
  `a*path` 0.039 and `a*muHi` 0.004. On the linear route the leader would need 1.487.

`hybrid_bytes.py` scales the leader's certified coverage for each tier by the hybrid's model gain
over the leader. It adds `a * E[cov]`, keeps `a*path`, `fire` and `half` to be conservative, and
lowers `c` by raising the radix `A` (and the guard `H1`) until the sum fits the leader's 0.99904.
The 168 values at radix `A` then pay `log2(A'/140)` bits each.

| Layers | E[cov] | a E[cov] | Radix A, guard H1 | Size |
| --- | --- | --- | --- | --- |
| 34 | 2^-112.62 | 0.154 | 159, 210 | **about 2,733** (-28 B) |
| 35 | 2^-114.95 | 0.031 | 138, 150 | about 2,745 (-16 B) |
| 33 | 2^-110.0 | 0.94 | none fit | no |

Sensitivity (`hybrid_bytes.log`), if a certified ring bound comes out g bits weaker than the model:

- 34 layers: 2,733 / 2,735 / 2,739 / 2,746 at g = 0 / 0.5 / 1 / 1.5. It fails at g = 2.
  From g = 0.5 on, H1 also exceeds the current byte-sized guard (H1 < 256).
- 35 layers: 2,745 at g = 0 to 0.5, 2,746 at g = 1 to 1.5, 2,748 at g = 2 and 2,753 at g = 3.

So the hybrid leads by about 16 to 28 bytes on paper. The 35-layer variant keeps a lead even if the
certified bound loses 3 bits. Bram's tree-top bound lost about 1 bit against its count.

## What is not settled

1. The leader moved to 2,760 on 9 December. That entry changes `A` to 138, `T_MSG` to 116,350, the
   middle words ("weighted middle words, 255 ranks") and the leaf counts, so these numbers need to
   be redone against it.
2. The build figure of about 633k for the leader's middle rounds is our estimate from its structure.
   The leader has only 259 sign calls to spare. Verify 408 is exact.
3. The model tracks at most 3 signatures per position (nmax = 3). Bram notes that two-tracked counts
   are optimistic for tree-top rings.
4. A Lean-checkable first-moment bound for the hybrid's ring part does not exist yet. Neither do the
   scheme, codec, machine-code and budget changes listed in `../ROADMAP.md`.

## Running

Run from this folder. The scripts import Bram's modules (`ring_exact`, `ring_mc`, ...) from the repo
root and expect `SPHINCS-Parameters` at b84af7a next to the repo (or set `SPHINCS_PARAMETERS`).
`kcache.py` builds the block kernels (`kcache.pkl`, not committed: it is large and slow to build),
then `combine.py` searches mixed blocks. `leader_sec.py` and then `hybrid_bytes.py` give the
byte table.
