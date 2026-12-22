"""Ambient-spinor first jets of the cubic primitive's FW rho variation.

Use Z=sum c_i Z_i, so z=-Z/1296. Return 2 Q_W Z and its ordinary
spinor derivative; the factor2 clears Q_W rho=1/2 W_abcd Gamma^cd s
when summing increasing cd. No cone-only simplification precedes differentiation.
"""
from pathlib import Path
from itertools import combinations,permutations
from fractions import Fraction as Fr
from math import lcm
import numpy as np,json,time
import secondary_exact as e
import exact_contraction as x
root=Path(__file__).parent
terms_path=next(p for p in [root/'cubic19.json',root.parent/'cubic19.json',root.parent/'outputs/i8-certified-descent/cubic19.json'] if p.exists())
terms=json.loads(terms_path.read_text(encoding='utf-8'))['terms']
weyldata=json.loads((root/'full_weyl_input.json').read_text(encoding='utf-8'))
rhodata=json.loads((root/'full_cubic_input.json').read_text(encoding='utf-8'))['rho_substitution']
cg={};grow={};bil={};dbil={}

def gamma(r):
    if r not in cg:
        arr=np.zeros((11,)*r+(32,32),dtype=np.int64)
        for inds in combinations(range(11),r):
            value=e.CC@e.gm(inds)
            for seq in permutations(inds):arr[seq]=e.sign(seq)*value
        cg[r]=arr;grow[r]=np.einsum('i,...ij->...j',e.s,arr)
    return cg[r]

def bilinear(r):
    if r not in bil:
        arr=np.zeros((11,)*r,dtype=np.int64);der=np.zeros((11,)*r+(32,),dtype=np.int64)
        for inds in combinations(range(11),r):
            g=e.CC@e.gm(inds);row=e.s@(g+g.T);v=int(e.s@g@e.s)
            for seq in permutations(inds):
                sg=e.sign(seq);arr[seq]=sg*v;der[seq]=sg*row
        bil[r]=arr;dbil[r]=der
    return bil[r]

def bilinear_value(r):
    """Value only: high-rank first derivatives consume unnecessary memory."""
    if r in bil:return bil[r]
    arr=np.zeros((11,)*r,dtype=np.int64)
    for inds in combinations(range(11),r):
        v=int(e.s@e.CC@e.gm(inds)@e.s)
        if v:
            for seq in permutations(inds):arr[seq]=e.sign(seq)*v
    return arr

def gamma_row(r):
    """Construct sbar Gamma directly, without the full 32 by 32 tensor."""
    if r not in grow:
        arr=np.zeros((11,)*r+(32,),dtype=np.int64)
        for inds in combinations(range(11),r):
            row=e.s@e.CC@e.gm(inds)
            for seq in permutations(inds):arr[seq]=e.sign(seq)*row
        grow[r]=arr
    return grow[r]

def flux(ff):
    out=np.zeros((11,)*4,dtype=np.int64)
    for ij,v in zip(e.fours,ff):
        if v:
            for seq in permutations(ij):out[seq]=e.sign(seq)*int(v)
    return out

def weyl(seed):
    free=np.random.default_rng(seed).integers(-1,2,size=1144)
    vals=[sum(Fr(v)*int(free[int(k)]) for k,v in weyldata['Weyl_substitution'][str(j)].items()) for j in range(1540)]
    den=lcm(*(v.denominator for v in vals));assert den==1
    out=np.zeros((11,)*4,dtype=np.int64)
    for (p,q),v in zip(weyldata['Riemann_pair_coordinates'],vals):
        a,b=e.pairs[p];c,d=e.pairs[q];v=int(v)
        for aa,bb,s in [(a,b,1),(b,a,-1)]:
            for cc,dd,t in [(c,d,1),(d,c,-1)]:
                out[aa,bb,cc,dd]=s*t*v;out[cc,dd,aa,bb]=s*t*v
    assert not np.any(np.einsum('abad,a->bd',out,e.eta))
    assert not np.any(out-out.transpose(0,2,1,3)+out.transpose(0,2,3,1))
    return out

def fermion(seed):
    free=np.random.default_rng(seed).integers(-1,2,size=1408)
    vals=np.array([sum(int(v)*int(free[int(k)]) for k,v in row.items()) for row in rhodata],dtype=np.int64)
    assert not np.any(e.T@vals)
    return rho_array(vals)

def rho_array(vals):
    out=np.zeros((11,11,32),dtype=np.int64)
    for (a,b),v in zip(e.pairs,vals.reshape(55,32)):out[a,b]=v;out[b,a]=-v
    return out

def Wmat(W):
    G=np.array([int(e.eta[c]*e.eta[d])*e.gm((c,d)) for c,d in e.pairs])
    ww=np.array([W[:,:,c,d] for c,d in e.pairs])
    D=np.einsum('pab,pij->abij',ww,G,optimize=True)
    assert not np.any(np.einsum('b,bij,abjk->aik',e.eta,np.array(e.G),D,optimize=True))
    return D

def mixed(r,rho):
    gamma(r)
    d=np.einsum('...ij,abj->...abi',cg[r],rho,optimize=True)
    return np.einsum('...i,i->...',d,e.s),d

def target(ff,W,rho):
    """Return integer 2 Q_W Z and its first ambient-spinor derivative."""
    F=flux(ff);D=Wmat(W);Ds=np.einsum('abij,j->abi',D,e.s)
    A={};dA={};M={};dM={}
    for r in (0,1,2):
        gamma(r)
        first=np.einsum('...ij,abj->...abi',cg[r],Ds,optimize=True)
        last=np.einsum('...j,abji->...abi',grow[r],D,optimize=True)
        A[r]=np.einsum('...i,i->...',first,e.s);dA[r]=first+last
        M[r],dM[r]=mixed(r,rho)
    assert not np.any(A[1])
    U=bilinear(2);B={r:bilinear(r) for r in [2,5]}
    val=np.zeros(11,dtype=np.int64);der=np.zeros((11,32),dtype=np.int64)
    for item in terms:
        p,r,t=item['ranks'];labs=[''.join(chr(ord(ch)+1) for ch in lab) for lab in item['blocks']]
        b,f,g,h,j,k=labs;c=int(item['c'])
        labels=['ab',b,f,g+h,j+k]
        for sg,ar,dr in [
          (1,[U,B[p],F,A[r],M[t]],[dbil[2],dbil[p],None,dA[r],dM[t]]),
          (-1,[U,B[p],F,M[r],A[t]],[dbil[2],dbil[p],None,dM[r],dA[t]])]:
            val+=sg*c*x.metric_contract(labels,ar,e.eta)
            for pos in [0,1,3,4]:
                ll=labels.copy();aa=ar.copy();ll[pos]+='D';aa[pos]=dr[pos]
                der+=sg*c*x.metric_contract(ll,aa,e.eta,output='aD')
    assert not np.any(val)
    return val,der.T

def value_at_spinor(s,ff,W,rho):
    """Independent value evaluator, valid off the pure-spinor cone."""
    F=flux(ff);D=Wmat(W);Ds=np.einsum('abij,j->abi',D,s)
    A={};M={};B={}
    for r in (0,1,2):
        gamma(r);row=np.einsum('i,...ij->...j',s,cg[r])
        A[r]=np.einsum('...j,abj->...ab',row,Ds,optimize=True)
        M[r]=np.einsum('...j,abj->...ab',row,rho,optimize=True)
    for r in (2,5):
        ar=np.zeros((11,)*r,dtype=np.int64)
        for inds in combinations(range(11),r):
            v=int(s@e.CC@e.gm(inds)@s)
            if v:
                for seq in permutations(inds):ar[seq]=e.sign(seq)*v
        B[r]=ar
    val=np.zeros(11,dtype=np.int64)
    for item in terms:
        p,r,t=item['ranks'];labs=[''.join(chr(ord(ch)+1) for ch in lab) for lab in item['blocks']]
        b,f,g,h,j,k=labs;c=int(item['c']);labels=['ab',b,f,g+h,j+k]
        val+=c*x.metric_contract(labels,[B[2],B[p],F,A[r],M[t]],e.eta)
        val-=c*x.metric_contract(labels,[B[2],B[p],F,M[r],A[t]],e.eta)
    return val

if __name__=='__main__':
    start=time.time();ff=np.random.default_rng(1).integers(-1,2,size=330)
    W=weyl(2);rho=fermion(3);v,d=target(ff,W,rho)
    from k25_chart_reconstruction import L,P2,den
    k=P2.astype(object)@d.reshape(-1)/Fr(den)
    assert np.array_equal(L@k,d.reshape(-1))
    print('NORMAL TARGET nonzero',np.count_nonzero(d),'range',int(d.min()),int(d.max()),
          'rank54 lift yes','seconds',time.time()-start,'bound',x.maximum_bound,flush=True)
    np.savez_compressed(root/'cubic_descent_first_target.npz',flux=ff,W=W,rho=rho,derivative=d,
                        k_chart=np.array([str(v) for v in k]))
