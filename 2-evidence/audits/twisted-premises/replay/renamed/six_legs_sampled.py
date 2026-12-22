"""Six-leg cohomology at w = 11 (one-loop ambiguity sector): own computation."""
import sys, time, json, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
C.SampledBlock.progress = False
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 2147483647
e5.set_prime(prime); P = e5.P
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 99)
t0 = time.time(); res = {'prime': P}
S = {a: (C.Block(a, 6-a, 11 + a//2, rng=rng) if a == 0 else C.SampledBlock(a, 6-a, 11 + a//2, rng=rng, n0=(160 if a in (2,4) else 40), batch=300, seed=600+a, stall=1500)) for a in (0,2,4,6)}
print('t', round(time.time()-t0,1), flush=True)
G = {a: C.Block(a, 5-a, 10 + a//2, rng=rng) for a in (0,2,4)}   # exhaustive (85 / 3,343 / 45,122 generators)
print('t', round(time.time()-t0,1), flush=True)
res['six_leg_dims'] = {a: S[a].dim for a in S}
res['gauge_dims'] = {a: G[a].dim for a in G}
ROWS = {0: 30, 2: 110, 4: 100, 6: 30}
# per-block delta_V ranks and delta_V coboundaries
blk = {}
for a in (0,2,4,6):
    mcS = C.MultiCochain([S[a]])
    DV = C.d_matrix(mcS, 7, [a], rng, ROWS[a], which='V')
    rV = C.nmod_rank(DV)
    cob = 0
    if a in G and G[a].dim:
        DG = C.d_matrix(C.MultiCochain([G[a]]), 6, [a], rng, S[a].dim + 20, which='V')
        cob = C.nmod_rank(DG)
    blk[a] = {'cochains': S[a].dim, 'rank_deltaV': rV, 'deltaV_cocycles': S[a].dim - rV, 'deltaV_coboundaries': cob,
              'H_deltaV': S[a].dim - rV - cob}
    print(a, blk[a], round(time.time()-t0,1), flush=True)
res['blocks'] = blk
# stacked full delta
mcS = C.MultiCochain([S[a] for a in (0,2,4,6)])
D = C.d_matrix(mcS, 7, [0,2,4,6], rng, None or 0, which='all') if False else None
rows = []
for a in (0,2,4,6):
    pts = e5.random_points(rng, e5.canon_types(a, 7-a), ROWS[a] + 20)
    rows.append(C.d_eval_multi(mcS, pts, 'all').T)
D = np.concatenate(rows, axis=0)
res['stacked_cochains'] = mcS.K
res['stacked_rank'] = C.nmod_rank(D)
res['stacked_cocycles'] = mcS.K - res['stacked_rank']
mcG = C.MultiCochain([G[a] for a in (0,2,4)])
rowsG = []
for a in (0,2,4,6):
    pts = e5.random_points(rng, e5.canon_types(a, 6-a), (S[a].dim + 20))
    rowsG.append(C.d_eval_multi(mcG, pts, 'all').T)
DG = np.concatenate(rowsG, axis=0)
res['stacked_coboundaries'] = C.nmod_rank(DG)
res['H'] = res['stacked_cocycles'] - res['stacked_coboundaries']
print(json.dumps(res), flush=True)
# extension test of the three CS-type delta_V classes of block 0:
# cocycles Z0 of delta_V on block 0; test delta_F(Z0) against image of delta_V on block 2 (six-leg, 2 forms)
mc0 = C.MultiCochain([S[0]])
DV0 = C.d_matrix(mc0, 7, [0], rng, 40, which='V')
Z0 = C.nullspace(DV0)                       # (3, 9)
pts2 = e5.random_points(rng, e5.canon_types(2, 5), 140)
DF0 = C.d_eval_multi(mc0, pts2, 'F')        # (9, N)  delta_F from block 0 lands on 2 forms
img0 = (Z0 @ DF0) % P if False else np.array([[int(sum(int(Z0[r,k])*int(DF0[k,i]) for k in range(Z0.shape[1])) % P) for i in range(DF0.shape[1])] for r in range(Z0.shape[0])], dtype=np.int64)
DV2 = C.d_eval_multi(C.MultiCochain([S[2]]), pts2, 'V')   # (83, N)
r_img = C.nmod_rank(DV2); r_aug = C.nmod_rank(np.vstack([DV2, img0]))
res['CS_classes'] = Z0.shape[0]; res['rank_deltaV_block2_at_pts'] = r_img; res['rank_with_deltaF_of_CS'] = r_aug
res['seconds'] = round(time.time()-t0,1)
print(json.dumps(res, indent=1))
