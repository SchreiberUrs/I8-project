"""Genuine seven-span eight-wave 4|4 residue with the full 256-state internal Spin(9) transport."""
from itertools import combinations,product
from fractions import Fraction as Q
from math import prod
import json,random
import numpy as np
import seven_arbitrary_pair as A
import spin7_trace_fibre as B
P=A.P;T=A.T;N=A.S.N
def parity(xs):return (-1)**sum(a>b for i,a in enumerate(xs) for b in xs[i+1:])
def algebra(a,b,axis=(1,2)):
    I=np.eye(8,dtype=np.int64);O=0*I
    ge=np.block([[O,I],[O,O]]);gf=ge.T
    gm=[ge,gf]+[np.block([[g,O],[O,-g]]) for g in B.T[1:]]
    F=np.eye(16,dtype=np.int64);X=a*ge@gm[1+axis[0]];Y=b*gf@gm[1+axis[1]]
    s=(F+Y)@(F+X);vi=(F-X)@(F-Y)
    def coords(g):
        v=[int(np.trace(g@gf))//8,int(np.trace(g@ge))//8]+[-int(np.trace(g@h))//16 for h in gm[2:]]
        assert np.array_equal(sum(x*h for x,h in zip(v,gm)),g)
        return np.array(v,dtype=object)
    ep,fp=[coords(s@g@vi) for g in (ge,gf)]
    creators=np.zeros((8,256,256),dtype=np.int64)
    for i in range(8):
        for m in range(256):
            if not m>>i&1:creators[i,m|(1<<i),m]=(-1)**((m%(1<<i)).bit_count())
    annih=creators.transpose(0,2,1)
    def lift(mat,ops):
        z=np.eye(256,dtype=np.int64)
        for i,j in combinations(range(8),2):
            if mat[i,j]:z+=int(mat[i,j])*(ops[i]@(ops[j]@z))
        return z
    u=lift(Y[8:,:8],annih)@lift(X[:8,8:],creators)
    ui=lift(-X[:8,8:],creators)@lift(-Y[8:,:8],annih)
    assert np.array_equal(u@ui,np.eye(256,dtype=int))
    ops=np.concatenate((creators,annih))
    for j,q in enumerate(ops):assert np.array_equal(u@q,sum(int(k)*h for k,h in zip(s[:,j],ops) if k)@u)
    sew=np.zeros((256,256),dtype=int);odd=0*sew
    for m in range(256):
        st=[i for i in range(8) if m>>i&1]+[i for i in range(8) if not m>>i&1]
        k=(255-m).bit_count()
        (odd if k%2 else sew)[m,255-m]=parity(st)*(-1)**(k//2)
    # At -P both transported Weyl spinors are i times their +P values. Sew R(i eta).
    # Verify its graded adjoint relation for all sixteen reference little charges.
    charge=np.concatenate((annih,creators));grade=np.diag([(-1)**m.bit_count() for m in range(256)])
    for j,q in enumerate(charge):
        assert np.array_equal(q.T@sew,grade@odd@q) and np.array_equal(q.T@odd,-grade@sew@q)
        assert np.array_equal(ui.T@q,sum(int(k)*h for k,h in zip(s[:,j],charge) if k)@ui.T)
    return ep,fp,sew@ui.T,odd@ui.T
def canon(seed):
    l,t=T.m.frame(5,seed)
    def unit(v):
        z=np.array(v,dtype=object);w=A.companion(z[-1])
        X=P.reverse(np.column_stack((z[-1],w)));zz=(X@z.T).T
        assert list(zz[-1])==[1,0] and N.det(X)==1
        return zz
    return unit(l),unit(t)
def momenta(f,ep,fp,right):
    E=np.eye(11,dtype=object);x,y=E[:2]
    if right:
        a,b=-x,-x-y+E[6]  # E[6] is the third transverse octonionic direction
    else:a,b=x,y
    c,d=(np.concatenate(([0,0],z)) for z in (ep,-fp))
    l,t=f
    return np.array([s[0]*(r[0]*a+r[1]*c)+s[1]*(r[0]*d+r[1]*b) for s,r in zip(l,t)],dtype=object)
def sq(x):return x[0]*x[1]+x[2]*x[3]-sum(v*v for v in x[4:])
def current(frame,external):
    l,t=frame;r=T.c4.residual_vector(list(map(tuple,l)),list(map(tuple,t)))
    out=[{} for o in range(3)];p3=T.m.af.data(l,t)[2]
    for o in range(3):
        scale=(0,Q(-1,3),-p3/9)[o]
        poly={0:T.m.f5(l,t,o),255:-T.m.f5(t,l,o),**{m:scale*v for m,v in B.phi.items()}}
        for m,c in poly.items():
            if not c:continue
            k=0;seq=[];coef=c
            for j in range(8):
                ids=[i for i,u in enumerate(external) if u>>j&1]
                needed=2+((m>>j)&1)-len(ids)
                if needed not in (0,1):coef=0;break
                if needed:ids.append(4);k|=1<<j
                H=np.vstack((l.T,r)) if m>>j&1 else l.T
                coef*=N.det(H[:,ids]);seq.extend(8*i+j for i in ids)
            if coef:out[o][k]=out[o].get(k,0)+coef*parity(seq)
    return out
def evaluate(l,r,sew):
    return [[sum(x*y*int(sew[i,j]) for i,x in left.items() for j,y in right.items()) for right in r] for left in l]
def run():
    a,b=2,3;ep,fp,sew,imag=algebra(a,b);L,R=canon(132),canon(133)
    p=momenta(L,np.eye(9,dtype=object)[0],np.eye(9,dtype=object)[1],False)
    t=momenta(R,ep,fp,True);legs=np.vstack((p[:4],t[:4]))
    assert not np.any(legs.sum(0)) and all(not sq(z) for z in legs) and not any(p[-1]+t[-1])
    gram=np.array([[sq(x+y)-sq(x)-sq(y) for x in legs[:7]] for y in legs[:7]],dtype=object)
    assert len(P.rref(gram)[1])==7
    cuts=[t for n in (2,3,4) for t in combinations(range(8),n) if n<4 or t[0]==0]
    zero=[cut for cut in cuts if not sq(legs[list(cut)].sum(0))]
    assert zero==[(0,1,2,3)]
    # Normalize the common-state contraction against theta^8 vs the vacuum in the reference 4-plane.
    # In the calibrated Cayley orientation the top/vacuum relative graviton phase is Pf(T_1)=-1.
    direct=B.pwr(B.forms[0],4)[255]//24
    assert direct==-1 and sew[255,255]==direct*fp[0]**2 and fp[0]
    ext=[255,0,0,0];left=current(L,ext);right=current(R,ext)
    for J,frm in ((left,L),(right,R)):
        for o,col in enumerate(J):
            assert col=={255:T.m.br(frm[0][0],frm[0][-1])**8*T.m.f5(*frm,o)}
    v=evaluate(left,right,sew);norm=Q(-1,2);mixed=norm*(v[1][2]+v[2][1]);assert mixed
    tests=[]
    # Non-graviton exterior reads with an internal four-form sector activated.
    for occ in ([255,51,12,0],[255,15,0,0],[255,85,34,0],[255,3,4,0],[255,0,0,0]):
        for occ2 in ([255,60,0,0],[255,85,2,0],[255,0,0,0]):
            x=current(L,occ);y=current(R,occ2);f=evaluate(x,y,sew);z=evaluate(x,y,imag)
            val=norm*(f[1][2]+f[2][1]);im=norm*(z[1][2]+z[2][1])
            if val or im:tests.append(dict(left=occ,right=occ2,real=str(val),imag=str(im),supports=[[len(k) for k in j] for j in (x,y)]))
    rec=dict(cut=zero[0],screen_shears=[a,b],gram_rank=7,cut_count=len(cuts),internal_kernel_nonzero=int(np.count_nonzero(sew)+np.count_nonzero(imag)),
             helicity_overlap=int(sew[255,255]),seeds=[132,133],five_by_five_normalization=str(norm),terms=[str(norm*v[1][2]),str(norm*v[2][1])],
             mixed=str(mixed),tests=tests,left_frame=p.tolist(),right_frame=t.tolist())
    (P.root/'eight-four-four-sewing.json').write_text(json.dumps(rec,default=str))
    print('full spin overlaps',rec['internal_kernel_nonzero'],'mixed nonzero tests',len(tests),'helicity factor',sew[255,255],flush=True)
if __name__=='__main__':run()
