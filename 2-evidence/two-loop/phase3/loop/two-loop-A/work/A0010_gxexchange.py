"""Initialized septimal 2|5 polar read from the rational six-wave
exchange, with the marked leg taken innermost in each term. The full
source additionally needs the GX contact and a common-contour correction."""
from A0010_totalcontact import *
from A0010_volumes import exterior
from A0010_ordered import Ordered,quotient
from A0010_flags import coefficient
from A0010_resume import robust
from A0010_modstate import pa,pb,off
from itertools import combinations
tri=list(combinations(range(6),3))
@cache
def vol_index():
    i4={x:i for i,x in enumerate(combinations(range(12),4))}
    i2={x:i for i,x in enumerate(combinations(range(12),2))}
    cs=[tuple(k for h in ab for k in (2*h,2*h+1)) for ab in tri]
    ans=[]
    for I in combinations(range(6),2):
        J=[i for i in range(6) if i not in I]
        ans.append((np.array([i4[tuple(s[i] for i in J)] for s in cs]),
                    np.array([i2[tuple(s[i] for i in I)] for s in cs]),(-1)**(sum(I)-1)))
    return ans
def triplets(L,R):
    l=F.pack(L);r=F.pack(R);lp=exterior(l[:,None])[:,0];rp=exterior(r[:,np.array(AB),:])
    z=0
    for i,j,sg in vol_index():z=z+sg*F.mul(lp[:,i,None],rp[:,:,j].transpose(0,2,1))
    return z%P
def currents(L,R,j,i,row,s):
    z=triplets(L,R);v=(F.mul(z[:,:,pa],z[:,:,pb])*(1+off))%P
    names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]
    H=[];_,_,mc=operators()
    for name in names:
        words,pp,K=rows(name,2);X=minors(j,i,row,s,words)
        W0=pull_degree(X,pp,K);U=const_gemm(W0,mc.T)[:,mats]
        H.append(F.mul(F.mm(v,U),v).sum(axis=-1)%P)
    return H
def pole_terms(L):
    mass2={(a,b):F.const(mass(L[:,2*a:2*a+2],L[:,2*b:2*b+2])) for a,b in combinations(range(6),2)}
    for h,T0 in enumerate(tri[:10]):
        T1=tuple(i for i in range(6) if i not in T0);idx=tri.index(T1)
        u,v=[[mass2[i,j] for i,j in combinations(q,2)] for q in (T0,T1)];m=sum(u);assert m==sum(v)
        w=0
        for a in (u,v):w+=2*a[0]*a[1]*a[2]-m*sum(a[i]*a[j] for i,j in combinations(range(3),2))
        yield h,idx,m,-w/2
def pick(j,i,th,fi,direct):
    import A0010_ordered as O
    with Ordered():
        L,R,row,pre,s=frame(j,i,4,th,XI,FLAGS[fi],direct)
        qq=currents(L,R,j,i,row,s);atoms=list(pole_terms(L));vals=[];profiles=[]
        for a,q in enumerate(qq):
            k=(1 if j!=3 and a==0 else 2,*O.box[1:])
            parts=[]
            for h,u,m,w in atoms:
                numerator=((q[:,h]+q[:,u])%P)
                n=F.mul(numerator,(w*pre/840).v);v,d=quotient(n,m.v,k);parts.append((v,d))
            vals.append(sum(v for v,d in parts)%P);profiles.append(parts)
        return vals,profiles,F.N
def run(fi,jobs):
    controls();Wdir=Path(__file__).parent
    inputs=['A0010_gxexchange.py','A0010_ordered.py','A0010_volumes.py','A0010_modcut.py','A0010_modjet.py',
        'A0010_modstate.py','A0010_allpull.py','A0010_3210_transpose.py','A0010-3210-sectors.json','A0010_native.py','A0010_jetring.ll']
    digest=sha256(b''.join((Wdir/f).read_bytes() for f in inputs)).hexdigest()
    fp=Wdir/f'A0010-3210-GX-exchange-{fi}.json'
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(prime=P,source=digest,flag=FLAGS[fi],values={},summary={})
    assert z['source']==digest
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(z,separators=(',',':')));robust(tmp,fp)
    for j in jobs:
        if str(j) in z['summary']:continue
        r=(4 if j==3 else j-3)%2;hits=[];k=4 if j==3 else j-3
        for th in ([1,2,3,4,5,6,7] if r else range(8)):
            direct=shortlist(j,th,fi)
            if direct is None:continue
            vals=[]
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    t=perf_counter();v,p,N=pick(j,i,th,fi,direct)
                    z['values'][key]=dict(values=v,parts=p,analytic_size=N,direction=direct,elapsed=round(perf_counter()-t,2));save()
                    print(key,v,N,z['values'][key]['elapsed'],flush=True)
                vals.append(z['values'][key]['values'])
            scaled=(np.array(vals).sum(axis=0)%P*pow(th if r else 1,-1,P))%P
            hits.append((th*th,scaled.tolist()))
            if len(hits)==3-r:break
        assert len(hits)==3-r;xs,ys=zip(*hits)
        z['summary'][str(j)]=coefficient(xs,ys,(k-r)//2);save()
        print('projected',j,z['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,5,4])

