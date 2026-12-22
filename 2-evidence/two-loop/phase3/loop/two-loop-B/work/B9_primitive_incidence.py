"""Exact generic rank by lower minors and geometric upper annihilators. One conserved flag over F3.
Include shear primitive two-forms of independent nine-wave daughters, retaining the C label.
"""
from B8_nine_plane_d9 import W
from B9_pair_odd import *
import numpy as np
from itertools import permutations
from B9_pair_symbols import TRIP
from math import prod
def parity(a):
    return (-1)**sum(x>y for x,y in combinations(a,2))
EPS=[(p,parity(p)) for p in permutations(range(4))]
def evvol(h,a,b,c):return sum(s*h[p]*a[q]*b[r]*c[t] for (p,q,r,t),s in EPS)%3
U=np.eye(4,dtype=np.int64)
def representatives(h):
    out={}
    for i,j in combinations(range(len(h)),2):
        z=np.zeros((len(h),4),np.int64);z[i]=h[j];z[j]=h[i];out[i,j]=z
    return out
def forms(h,A):
    n=len(A);om=np.zeros((4,n,n),np.int64);K=np.zeros((n,n,n),np.int64)
    a=np.asarray(A,dtype=np.int64)
    for (p,q,r,t),sg in EPS:
        om[q]+=sg*(a[:,:,r]*h[None,:,p])@a[:,:,t].T
        K+=sg*np.einsum('im,jm,km,m->ijk',a[:,:,q],a[:,:,r],a[:,:,t],h[:,p],optimize=True)
    return om%3,K%3
def bits(v):
    ans=[]
    for a in (1,2):ans.append(int.from_bytes(np.packbits(v==a,bitorder='little').tobytes(),'little'))
    return tuple(ans)
def summands(co,rows):
    p=m=0
    for t,(u,v) in zip(co,rows):
        if not t:continue
        if t==2:u,v=v,u
        z=~(p|m);zz=~(u|v)
        p,m=(p&zz)|(u&z)|(m&v),(m&zz)|(v&z)|(p&u)
    return p,m
def main():
    h=generic(83);cb,edges=frames(h);h=np.asarray(h,dtype=np.int64)%3
    rep=representatives(h);piv={};keys=[]
    for e,x in edges.items():
        if pivadd(piv,x):keys.append(e)
    assert len(keys)==20
    O,K=forms(h,[rep[e] for e in keys])
    a,b,c=np.array(TRIP).T
    cons=np.zeros((4,20,len(a)),dtype=np.int64);col=np.arange(len(a))
    for o in range(4):
        cons[o,c,col]=O[o,a,b];cons[o,b,col]=-O[o,a,c];cons[o,a,col]=O[o,b,c]
    rows=np.vstack((cons.reshape(80,-1),K[a,b,c]))%3
    indep={}
    for row in rows:addrow(indep,bits(row))
    assert len(indep)==81
    # tau_B(lambda) wedge omega_l, for the version with no child shear condition.
    Ts={}
    pairs4=list(combinations(range(4),2))
    for x,y in pairs4:
        for o in range(4):
            entries=[]
            for lam in cb:
                t=np.array([(lam[i]-lam[j])*(h[i,x]*h[j,y]-h[i,y]*h[j,x]) for i,j in keys],dtype=np.int64)%3
                entries.append((t[a]*O[o,b,c]-t[b]*O[o,a,c]+t[c]*O[o,a,b])%3)
            addrow(Ts,bits(np.concatenate(entries)))
    assert len(Ts)==24
    # Switch to the selected mass-edge coordinate basis so the 81 testers above can be applied without a transpose.
    from flint import nmod_mat
    M=nmod_mat([edges[e] for e in keys],3)
    Mi=M.inv()
    coeff={e:[int(y) for y in (nmod_mat([x],3)*Mi).entries()] for e,x in edges.items()}
    rowbits=[bits(v) for v in rows]
    def dotbits(x,y):
        p,m=x;a,b=y
        return ((p&a).bit_count()+(m&b).bit_count()-(p&b).bit_count()-(m&a).bit_count())%3
    total={};hist=[];start=monotonic()
    for (i,j),mass in coeff.items():
        C=null([[(v[i]-v[j])%3 for v in cb]],5)
        J=[k for k in range(10) if k not in (i,j)]
        pull=[coeff[a,b] for a,b in combinations(J,2)]+[plus(coeff[min(i,a),max(i,a)],coeff[min(j,a),max(j,a)]) for a in J]
        pv={};assert pivadd(pv,mass);A=[]
        for x in pull:
            if pivadd(pv,x):A.append(x)
        assert len(A)==17
        A0=np.array(A)
        q=A0@O@A0.T%3
        aa,bb=np.array(list(combinations(range(17),2))).T
        prim=null(q[:,aa,bb].tolist(),136);assert len(prim)==132
        tr=[ext(mass,v,w) for v,w in combinations(A,2)]
        fill=[summands(v,tr) for v in prim]
        assert all(not dotbits(x,y) for x in rowbits for y in fill)
        for la in C:
            for v in fill:addrow(total,extrow(la,v))
        hist.append([i,j,len(total)])
        print(i,j,len(total),round(monotonic()-start,1),flush=True)
    target=5*(1140-81);print('target',target,'actual',len(total),flush=True)
    f=Path(__file__).with_name('B9-primitive-incidence.json')
    f.write_text(json.dumps(dict(modulus=3,h=generic(83),shear_and_cubic=81,unrestricted_annihilators=24,
        primitive_pair_rank=len(total),primitive_pair_upper=target,history=hist,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),Path(__file__).with_name('B9_pair_odd.py'),Path(__file__).with_name('B9_pair_symbols.py'))}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
