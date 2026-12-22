"""Resolve the first charged attachment by its angular pole, and test the complete 2,400-column nine-strength family."""
from clebsch_nine_form_rank import *
from functools import reduce
from math import gcd,lcm
from clebsch_upper_projection import pivots
BAS=((1,-2,0,0),(0,1,-1,0),(0,3,0,-2))
JSEL=(0,1,2,3,5,6)
def params(d,i,p):
    h=[k for k,c in fields(d,i)];rho=d['charged_recoil']['covector']
    den=[sum(a*b for a,b in zip(rho,v)) for v in h]
    H=[[sum(a*b for a,b in zip(r,v))/z for r in BAS] for v,z in zip(h,den)]
    x=np.array([[modq(a,p) for a in r] for r in H],np.int64)
    return H,x
def coefficient_rows(d,i,p):
    g,_=d['support'][i];m,n=map(tuple,d['margins'][g]);mi,*v=shuffles(m,n);U=(0,1,4,5,6)
    packs=[prepare(d,i,p,charge=b) for b in BAS]
    e=packs[0][0];O=[w[1] for w in packs]
    # Columns are factorized across two pairs of distinguishable strength slots.
    left=np.array([e[v[2],v[u],v[3]]*e[v[3],v[w],v[2]]%p for u,w in product(U,repeat=2)])
    right=np.array([e[v[5],v[a],v[6]]*e[v[6],v[b],v[5]]%p for a,b in product(range(4),repeat=2)])
    kept=np.any(left,axis=0)&np.any(right,axis=0)
    M=np.zeros((9,3,6,25,16),np.int64)
    for m0 in range(9):
        kv=kept & (mi==m0);L=left[:,kv];R=right[:,kv].T.astype(np.float64);vv=[w[kv] for w in v]
        assert R.shape[0]*(p-1)**2<2**53
        if not R.shape[0]:continue
        for jind,j in enumerate(JSEL):
            for l,tens in enumerate(O):
                t=tens[m0,vv[0],vv[1],vv[4],vv[j]];live=t!=0
                M[m0,l,jind]=(((L[:,live]*t[live])%p).astype(np.float64)@R[live]).astype(np.int64)%p
    return (M.reshape(9,3,-1)*(-pow(4,-1,p)))%p
def ar(d,i,p,check=False):
    C=coefficient_rows(d,i,p)
    # rho*=21 B0 +15 B1 -19 B2
    coef=np.array([21,15,-19],np.int64)
    assert np.array_equal(coef@np.array(BAS),d['charged_recoil']['covector'])
    baseline=coef@C.sum(axis=0)%p
    # Normalize each polar hyperplane by its value on rho*. Identical normalized rational covectors must share their angular moment.
    H,red=params(d,i,p);groups={}
    for j,h in enumerate(H):groups.setdefault(tuple(h),[]).append(j)
    D=[]
    for ids in groups.values():
        head=red[ids[0]];assert head@coef%p==1
        T=C[ids].sum(axis=0)%p;a=next(j for j,x in enumerate(head) if x)
        for j in range(3):
            if j!=a:D.append((head[a]*T[j]-head[j]*T[a])%p)
    if check:
        expect=matrix_row(d,i,p,prepare(d,i,p,check=True))
        assert np.array_equal(baseline,expect)
    return baseline,D
def main(p=1009,cap=214,save=False):
    infile=hc.HERE/'clebsch-regular-detector.json';assert sha256(infile.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e'
    d=json.loads(infile.read_bytes());Z=[];rows=[];dims=[];st=monotonic()
    for i in range(cap):
        base,D=ar(d,i,p,check=i in (0,17,35));Z.append(base);rows.extend(D)
        dims.append([rank(np.array(D),p),rank(np.array([base]+D),p)])
        if (i+1)%32==0:print('completed',i+1,'angular columns',len(rows),'seconds',round(monotonic()-st,1),flush=True)
    A=np.array(rows,dtype=np.uint16 if p<=65536 else np.uint32)
    print('local ranks',Counter(map(tuple,dims)),'shape',A.shape,flush=True)
    if save:
        out=hc.HERE/('clebsch-nine-angular-'+str(p)+'.npz')
        np.savez_compressed(out,angular=A,baseline=np.array(Z,dtype=A.dtype),dimensions=np.array(dims,dtype=np.uint8))
    return A,np.array(Z)
if __name__=='__main__':
    import sys
    main(*map(int,[a for a in sys.argv[1:] if not a.startswith('--')]),save='--save' in sys.argv)
