"""Exact rank lower bounds for polynomial plane counterterm boundaries on the full released fixture table.
One prime only selects pivots and proves nonzero integral minors. The recipe for every column is retained.
"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from B9_weighted_contact import files,hard_slots,cofactor,canonical,sample,G,form,iota,sp,scale,add,det,U,inner,Q,W,json,sha256
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from random import Random
from time import monotonic
from functools import cache
import numpy as np
P=65537
def md(x):
    x=Q(x);return x.numerator%P*pow(x.denominator,-1,P)%P
def mat(a):return np.asarray(a,dtype=np.int64)
def mm(a,b):return (a@b)%P
def weights(h,b):
    N=canonical(cofactor([list(x) for x in h],[list(x) for x in b]));D=md(1/Q(inner(N,N)))
    gs=[]
    for a in range(11):
        g=np.zeros((32,32),np.int64)
        for j in range(32):
            for k,c in G['gamma'](a,{j:1}).items():g[k,j]=md(c)
        gs.append(g)
    def slash(v):
        return sum((md(x)*g for x,g in zip(v,gs)),np.zeros_like(gs[0]))%P
    C=mat([[md(G['bil']({i:1},{j:1})) for j in range(32)] for i in range(32)])
    hard,_=hard_slots(h)
    pp=[tuple(t)+tuple(x) for t,x in zip(h,b)]
    gp=[slash(x) for x in pp];m=mat([[inner(x,y)%P for y in pp] for x in pp])
    def ferm(i,j):
        if i<8:
            s=(0,({},form(h[i],U[j])))
            for k,eps in hard:
                if i==k:s=G['charge'](sp(h[i]),{eps:1},s)
            assert s[0];raw=s[1]
        else:
            x=add(U[j],scale(-Q(h[i][j],h[i][4]),U[4]));nu=iota(h[i],{31:1})
            raw={(5+a,t):d*c for a,d in enumerate(x) for t,c in nu.items() if c*d}
        psi=np.zeros((11,32),np.int64)
        for key,val in raw.items():psi[key]=md(val)
        a=next(k for k,x in enumerate(h[i]) if x)
        n=scale(Q(1,h[i][a]),U[a]);nr=mat([md(z) for z in n]);bb=mat([md(x) for x in b[i]])
        nl=mat([md(x) for x in N[:5]]);nn=mat([md(x) for x in N[5:]])
        co=np.r_[(nn+nr*((bb@nl)%P)-bb*((nr@nl)%P))%P,nl,0]
        S=(np.eye(32,dtype=np.int64)+pow(2,-1,P)*mm(slash((0,)*5+tuple(b[i])),slash((0,)*5+n)))%P
        y=mm(S,mm(co,psi));e=mm(S,psi[10])
        phi=((C[0,:]@(D*mm(slash(N),y)%P+mm(gs[10],e)))%P)*pow(2,-1,P)%P
        return y,e,phi
    L={}
    for i in (0,2,8,9):
        a=[ferm(i,j) for j in range(4)]
        L[i]=tuple(mat(y) for y in zip(*a))
    @cache
    def flux(i,j):
        return sum((md(v)*np.asarray([[G['blade_basis'](mask,m).get(n,0) for m in range(32)] for n in range(32)],dtype=np.int64)
           for mask,v in G['formwed_vec'](sp(pp[i]),form(h[i],U[j])).items()),np.zeros((32,32),np.int64))%P
    @cache
    def spin(f,i,j,k):
        t=[]
        for c in range(4):
            x=mm(C,mm(gp[f],mm(flux(k,c),gp[f])))
            assert not ((x+x.T)%P).any()
            t.append((D*mm(L[i][0],mm(x,L[j][0].T))+mm(L[i][1],mm(x,L[j][1].T)))%P)
        return np.stack(t)
    @cache
    def field(i,m,j):
        return mat([det(tuple(h[i]),a,N[:5],tuple(h[m]),tuple(h[j]))%P for a in U[:4]])
    return m,D,L,spin,field
def matchings(labels):
    if not labels:yield ();return
    for j in range(1,len(labels)):
        for r in matchings(labels[1:j]+labels[j+1:]):yield ((labels[0],labels[j]),)+r
PAIRS=list(combinations(range(6),2));EDGES=list(combinations(range(4),2));MASS=list(combinations_with_replacement(range(6),2))
MIL=mat([[PAIRS.index(pair) for pair in z] for z in matchings(tuple(range(6)))])
def setup():
    ch,fixtures,ww=files();h,_,b=sample(ch,0)
    m,D,L,spin,field=weights(h,b);F=len(fixtures)
    pol=[np.repeat(mat([x[2][i] for x in fixtures]),4,axis=0) for i in range(8)]+[np.tile(np.eye(4,dtype=np.int64),(F,1))]*2
    hall=[];factors=[];mass_rows=[];info=[]
    @cache
    def di(u,m,v):
        return mm(pol[u],field(u,m,v))
    for o in (0,1):
        odds=(0,2,8+o);forms=[i for i in range(10) if i not in odds]
        for sign,f in enumerate(odds):
            i,j=(i for i in odds if i!=f);phi=mm(pol[f],L[f][2])
            for k in forms:
                vf=[a for a in forms if a!=k];sv=spin(f,i,j,k)
                mid=0
                for c in range(4):
                    each=np.sum(mm(pol[i],sv[c])*pol[j],axis=1)%P
                    mid+=pol[k][:,c]*each
                mid=((-1)**(o+sign)*pow(8,-1,P)*phi%P)*(mid%P)%P
                for a,c in ((i,j),(j,i)):
                    # The alternating spinor bilinear gives positive sign upon the Grassmann swap.
                    ext=(f,k,a,c);fa=[]
                    for u,v in PAIRS:
                        u,v=vf[u],vf[v]
                        fa.append([[di(u,r,v) for r in ext],[di(v,r,u) for r in ext]])
                    hall.append(fa);factors.append(mid)
                    es=[m[ext[u],ext[v]] for u,v in EDGES]
                    mass_rows.append([(es[u]*es[v])%P for u,v in MASS])
                    info.append((o,f,k,a,c))
    return mat(hall).astype(np.int32),mat(factors),mat(mass_rows),F,D,ww,info

def columns(pre,alpha):
    hall,fac,ms,n,di,ww,info=pre
    # hall columns are small field residues. alpha uses small signed integer entries.
    v=np.einsum('upabs,b->upas',hall,mat(alpha),dtype=np.int64,optimize=False)%P
    u=(-di*(v[:,:,0,:]*v[:,:,1,:]%P))%P
    sums=np.zeros((len(info),4*n),np.int64)
    for a,b,c in MIL:
        sums+=(u[:,a,:]*u[:,b,:]%P)*u[:,c,:]%P
    t=((sums%P)*fac%P).reshape(len(info),n,4).sum(axis=2)%P
    return mm(t.T,ms)
def insert(red,col):
    v=col.copy()
    for j,q in red.items():
        if v[j]:v=(v-v[j]*q)%P
    p=np.flatnonzero(v)
    if not len(p):return -1
    i=int(p[0]);red[i]=v*pow(int(v[i]),-1,P)%P;return i
def run(seed=381,max_batches=80):
    t=monotonic();prep=setup();F=prep[3];ww=prep[5]
    w=mat([x%P for x in ww]);rng=Random(seed);red={};keepers=[];cols=[];piv=[];history=[]
    for r in range(max_batches):
        a=[1,0,0,0] if r==0 else [rng.randrange(-5,6) for _ in range(4)]
        Y=columns(prep,a)
        if r==0:
            assert int(mm(w,Y[:,0]))==json.loads((W/'B9-weighted-contact.json').read_bytes())['residue']
        for j in range(Y.shape[1]):
            ix=insert(red,Y[:,j])
            if ix>=0:
                keepers.append([a,list(MASS[j])]);cols.append(Y[:,j]);piv.append(ix)
        history.append(len(red));print(r,len(red),round(monotonic()-t,1),flush=True)
        if len(red)==F:break
    from flint import nmod_mat
    X=nmod_mat(mat(cols)[:,piv].T.tolist(),P);delta=int(X.det());assert delta
    return dict(p=P,cases=F,rank=len(red),determinant=delta,independent_rows=piv,independent_recipes=keepers,
        masses=EDGES,progress=history,reference_weighted_value=54029)
def main():
    pkt=run()
    f=W/'B9-contact-span.json'
    pkt['source_hashes']={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9_weighted_contact.py',W/'B9-weighted-fixed.json')}
    f.write_text(json.dumps(pkt,separators=(',',':'))+'\n')
    print('rank',pkt['rank'],'det',pkt['determinant'],sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
