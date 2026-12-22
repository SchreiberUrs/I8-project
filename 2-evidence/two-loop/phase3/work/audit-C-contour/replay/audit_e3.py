"""Independent leading-coordinate check of the pinned E3 S-side, over F_1048573.

Use spin-orbit frames on the blowup. At s=0 the fifteen fixed epsilon rows
see only the sixteen base columns. This leaves six fibre columns and one
cofactor-weighted base column for E3. All strict E3 operator rows on these
group generators, and the normalized loop volume, can be evaluated at s=1.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["P20"] = os.environ["C6_PRIME"] = "1048573"
os.environ["A6"] = "0,1,2,3,4,5"

from itertools import combinations, permutations
from pathlib import Path
import json
import numpy as np
from flint import nmod_mat
from C0002_kernels import G
from C0004_bghost import P, bil, inv, lowered
from C0005_bcheck import XPoint
from C0005_sfcalc import R_tensors
from C0009_e1 import E1, VERT_CHAIN
from C0010_surplus import Surplus, PROP
from C0011_sorders import contourize, detB

here = Path(__file__).resolve().parent
eye = np.eye(32, dtype=np.int64)

def det(matrix):
    return int(nmod_mat(np.asarray(matrix).tolist(), P).det())

def frames():
    create = [(G[i]-G[i+5])//2 for i in range(5)]
    annih = [(G[i]+G[i+5])//2 for i in range(5)]
    base = [eye] + [a @ G[10] for a in annih] + [a @ b for a,b in combinations(annih, 2)]
    fibre = [create[j] @ annih[i] for i in (3,4) for j in (0,1,2)]
    assert all(not X[:,31].any() for X in fibre)
    limit = np.stack([X[:,31] for X in base] + [X[:,24] for X in fibre] + [eye[24]])
    assert nmod_mat(limit.tolist(),P).rank() == 23
    return base, fibre

def quotient(fixed):
    # Coefficients of vectors in the quotient by fixed columns, paired with
    # the oriented full determinant. The basis of the dual evaluates to the
    # identity on the coordinate units indexed by free.
    F = np.stack(fixed)
    R, rank = nmod_mat(F.tolist(),P).rref()
    pivots = [next(j for j in range(32) if int(R[i,j])) for i in range(rank)]
    free = [j for j in range(32) if j not in pivots]
    if rank != len(fixed):
        return None, 0
    W = eye[free].copy()
    for i,j in enumerate(pivots):
        W[:,j] = [-int(R[i,k]) % P for k in free]
    assert not (W @ F.T % P).any()
    return W, det(np.vstack([eye[free], F]))

def parity(values):
    return sum(x>y for x,y in combinations(values,2)) % 2

def wedge(columns, dimension):
    # Coefficients of the exterior product for every r permutation in the batch.
    rows = {(): np.ones(len(columns[0]),dtype=np.int64)}
    for degree, col in enumerate(columns,1):
        updated = {}
        for indices in combinations(range(dimension),degree):
            value = sum((-1)**(degree-i-1) * rows[indices[:i]+indices[i+1:]] * col[:,j]
                        for i,j in enumerate(indices))
            updated[indices] = value % P
        rows = updated
    return rows

def probe(st, t, slots, external, u):
    m = len(slots)
    assert m == 4+len(external)
    st.rbasis = list(slots) + [eye[0]]*(23-m)
    ids = list(range(m))
    od = st.opdata(t, ids)
    lam = st.lam(t)
    pt = XPoint(lam,st.lb,slots[:4],st.k_low[0])
    L = lowered(bil(lam,lam,2),(0,1))
    Vnum,_,_ = R_tensors(pt.Mu,[],lam)
    V = np.stack([(Vnum(bil(st.lb,r,2))*pt.ie%P)*pt.ie%P for r in slots])
    c = {}
    wr, scalar = {}, {}
    for j in range(5):
        if j in external:
            c[j] = np.stack([-(L.T @ (v @ u[j] % P)) % P for v in V])
        else:
            c[j] = ((L.T @ (pt.Mu @ st.p_low[j] % P)) % P * pt.ie % P)[None,:]
        kvec = (pt.Mu @ st.k_low[j]) % P
        scalar[j] = (c[j] @ kvec % P)*pt.ie % P
        wr[j] = np.stack([-(c[j] @ v) % P for v in V], axis=1)
    U = [(x[0]+t*x[1])%P for x in st.Upar]
    perm = np.asarray(list(permutations(range(m))),dtype=np.int64)
    alt = np.asarray([(-1)**parity(row) for row in perm],dtype=np.int64)
    b_choices = [(None,(j,)) for j in range(5)] + [(b,r) for b in range(5) for r in combinations(range(5),2)]
    cache = {}
    totals = [0,0]
    for bpair, rzero in b_choices:
        # Same chain ordering as C's E1 check. Count the Koszul signs before
        # moving the fixed b0 columns into the suffix of the determinant.
        fixed_b = [od["b0v"][b] for b in PROP if b!=bpair]
        if bpair not in cache:
            W, volume = quotient(fixed_b+U)
            if volume:
                reduced = {j:(wr[j] @ W.T)%P for j in range(5)}
                two = np.stack([((W @ od["A1"][a])%P @ W.T)%P for a in ids])
            else:
                reduced, two = {}, None
            cache[bpair] = W,volume,reduced,two
        W,volume,reduced,two = cache[bpair]
        if not volume: continue
        odd = sign_exp = rindex = 0
        dpos, fpos, kinds, variable = [], [], [], []
        coef = np.ones(len(perm),dtype=np.int64)
        for pos,(b,j) in enumerate(zip(PROP,VERT_CHAIN)):
            if b==bpair:
                sign_exp += odd
                pair_slot = perm[:,rindex]
                rindex += 1
                dpos.extend([4*pos,4*pos])
            else:
                kinds.append("fixed")
                dpos.append(4*pos)
                odd += 1
            ext = 0
            if j in external:
                sign_exp += odd
                ext = perm[:,rindex]
                rindex += 1
            field_parity = int(j!=st.lamv) ^ int(j in external)
            if field_parity: fpos.append(4*pos+2)
            odd += field_parity
            if j in rzero:
                coef = coef * scalar[j][ext] % P
            else:
                sign_exp += odd
                slot = perm[:,rindex]
                rindex += 1
                variable.append(reduced[j][ext,slot])
                kinds.append("var")
                dpos.append(4*pos+3)
                odd += 1
        assert rindex==m
        sign_exp += sum(d<f for d in dpos for f in fpos)
        sign_exp += sum(x=="fixed" and y=="var" for x,y in combinations(kinds,2))
        # An overall closing-row convention does not change any order.
        w = wedge(variable,len(W))
        if bpair is None:
            minors = next(iter(w.values()))
        else:
            minors = np.zeros(len(perm),dtype=np.int64)
            for ind,values in w.items():
                i,j = [x for x in range(len(W)) if x not in ind]
                sign = (-1)**parity(ind+(i,j))
                minors += sign * values * (two[pair_slot,i,j]-two[pair_slot,j,i])
            minors %= P
        total = int(((alt * coef % P) * minors % P).sum()) % P
        index = int(bpair is not None)
        totals[index] = (totals[index]+(-1)**(sign_exp%2)*volume*total)%P
    return totals

def main():
    assert not (here.parent/"STOP").exists()
    t=5
    base, fibre = frames()
    rng = np.random.default_rng(4321)
    u = {j:rng.integers(0,P,32,dtype=np.int64) for j in range(5)}
    st = Surplus(Aprime=(0,1,2,3,4))
    # C's unpinned E1 at an ordinary point checks both the quotient determinant
    # and the signs independently of the six-fibre cofactor calculation.
    contourize(st,1,5)
    ordinary = st.rbasis[:5]
    check = probe(st,t,ordinary,(1,),u)
    st.Ap=list(range(5)); st.B=list(range(5,23))
    reference,_ = E1.omega(st,t,ufix=u[1],jxs=(1,))
    assert sum(check)%P == reference, (check,reference)
    eps=np.random.default_rng(99).integers(0,P,(15,32),dtype=np.int64)
    E=eps @ np.stack([X[:,31] for X in base]).T % P
    coeff=np.asarray([(-1)**j*det(np.delete(E,j,axis=1))%P for j in range(16)])
    assert not (E @ coeff % P).any() and coeff.any()
    Y=sum(int(c)*X for c,X in zip(coeff,base))%P
    results={}
    for s in (1,2):
        if (here.parent/"STOP").exists(): return
        contourize(st,s,7)
        orbit=[X@st.lb%P for X in fibre+[Y]]
        raw=probe(st,t,orbit,(1,2,3),u)
        norm=inv(detB(st,t))
        results[s]=[int(v*norm%P) for v in raw]
        print("s",s,"E3 orbit components",results[s],flush=True)
    assert results[1]==results[2]
    leading=sum(results[1])%P
    out=dict(prime=P,t=t,vertices=[1,2,3],kinematics_seed=4711,eps_seed=99,external_probe_seed=4321,
             E1_shared_kernel_control=[sum(check)%P,reference],rank_limit=23,epsilon_rank=15,
             E3_classes_normalized=results,coordinate_constant=leading,
             coordinate_order=(0 if leading else "positive or zero tensor"),
             scope="rank-one S-side, chosen orbit chart, before physical theta factor")
    (here/"audit-e3.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(out))

if __name__=="__main__":
    main()

