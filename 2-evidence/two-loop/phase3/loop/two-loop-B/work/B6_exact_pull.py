"""Exact rational 5D pair-root evaluation of every homogeneous sextic change."""
from B6_extended import DOC,K,XI,FLAGS,ap,af,controls
from B6_exact_six import evaluate as state
import B6_exact_ops as X
import B6_ratjet as J
from A0010_modstate import V
import A0010_modcut as cut
from itertools import combinations,combinations_with_replacement
from functools import cache
from fractions import Fraction
from pathlib import Path
from hashlib import sha256
from time import process_time
from flint import fmpq
import numpy as np,json,sys
W=Path(__file__).parent
@cache
def probe(r,name,b):
    j=int(name[-1]);den=DOC[r]['denominators'][name]
    data=[(tuple(sorted(((int(k)>>(8*f))&255 for f in range(4)),key=lambda x:((x>>(2*j))&3)!=2)),v) for k,v in DOC[r]['channels'][name][b].items()]
    if not data:return None
    words=sorted({x for seq,v in data for x in seq});ix={x:i for i,x in enumerate(words)}
    ds=[(tuple(ix[x] for x in seq),v) for seq,v in data]
    left=sorted({s[:2] for s,v in ds});right=sorted({s[2:] for s,v in ds})
    ll={s:i for i,s in enumerate(left)};rr={s:i for i,s in enumerate(right)}
    m=np.zeros((len(left),len(right)),dtype=object)
    for s,v in ds:m[ll[s[:2]],rr[s[2:]]]+=v
    return tuple(words),[np.array(left).T,np.array(right).T],m,den
def wordminors(j,i,row,s,words,b):
    hc=np.array([row(k,int(k==2)) for k in range(3)],dtype=object)
    red,p=J.reduce(hc,5)
    if len(p)!=3:raise ValueError('hard contraction deficient')
    fac=J.det3(hc[:,p])*(-1)**sum(v-k for k,v in enumerate(p));keep=[k for k in range(9) if k not in p]
    table={};vs=[];tuples=[];weights=[]
    for word in words:
        active=[]
        for k in range(3,7):
            m=(word>>(2*(k-3)))&3
            for a in (0,1):
                if not m>>a&1:continue
                key=(k,a,k in (j,i) and m==3)
                if key not in table:
                    rr=row(*key);table[key]=len(vs);vs.append((rr-rr[p]@red)[keep])
                active.append(table[key])
        assert len(active)==2+b;tuples.append(active)
        w=(word>>(2*(i-3)))&3 if i>=3 else -1
        weights.append(s if w in (0,3) else J.const(1))
    v,dl=X.pack(np.array(vs,dtype=object));ids=np.array(tuples,dtype=int)
    finals=[(0,1,*[2+x for x in ix]) for ix in combinations(range(4),b)]
    prev={():J.unit[:,None]}
    for n in range(1,3+b):
        curr={};ww=v[:,ids[:,n-1]]
        for S in sorted({x for t in finals for x in combinations(t,n)}):
            val=0
            for h,ind in enumerate(S):
                term=X.mul(prev[S[:h]+S[h+1:]],ww[:,:,ind]);val=val+term if (n-1-h)%2==0 else val-term
            curr[S]=val
        prev=curr
    out=np.stack([prev[S] for S in finals],axis=-1)
    if b==3:out=(out[:,:,::-1]*np.array([1,-1,1,-1]))@V.J.K.JR
    wt,dw=X.pack(np.array(weights,dtype=object))
    return X.mul(out,wt[:,:,None]),dl**(b+2)*dw,fac
def pull(mn,pp,K):
    nn=mn.shape[-1];pa,pb=np.array(list(combinations_with_replacement(range(nn),2))).T;dim=len(pa);z=[]
    for u,v in pp:
        x,y=mn[:,u],mn[:,v];z.append(X.mul(x[:,:,pa],y[:,:,pb])+X.mul(x[:,:,pb],y[:,:,pa]))
    ll,rr=z
    out=X.prodconst(rr.transpose(0,2,1),K.T).transpose(0,2,1)
    return X.mm(ll.transpose(0,2,1),out).reshape(J.N,-1)
def evaluate(j,i,theta,flag,direct):
    prev=cut.F;cut.F=J
    try:L,R,row,pre,s=cut.frame(j,i,4,theta,XI,FLAGS[flag],direct)
    finally:cut.F=prev
    H,den=state(L,R);res=[]
    for r in (0,1):
        rr=[]
        for spin,n in ((3,'psi'),(4,'lowgrav' if j==3 else 'grav')):
            name=n+str(j-3);v=[fmpq(0) for col in range(len(den[0]))]
            for b in range(5):
                setup=probe(r,name,b)
                if not setup:continue
                words,pp,C,d=setup
                mn,dw,f=wordminors(j,i,row,s,words,b);g=min(b,4-b)
                if not np.any(mn) or not np.any(H[g]):continue
                pu=pull(mn,pp,C);a=X.mul(H[g],pu[:,None,:]).sum(axis=-1)
                idx=J.coords.index((spin-2,*J.shape_[1:]))
                pref=J.const(pre)*J.const(f)**4
                y=sum((a[q]*pref.v[t] for q,t in J.dots[idx]),np.zeros(len(den[0]),dtype=object))
                for c,cf in enumerate(y):v[c]+=fmpq(cf)/(4*d*dw**4*int(den[g][c]))
            rr.append(v)
        res.append(rr)
    return res
def run(flag,jobs):
    ip=['B6_exact_pull.py','B6_exact_six.py','B6_exact_ops.py','B6_ratjet.py','B6-3321-coherent.json','A0010_modcut.py']
    h=sha256(b''.join((W/p).read_bytes() for p in ip)).hexdigest();p=W/f'B6-3321-rational-flag{flag}.json'
    doc=json.loads(p.read_bytes()) if p.exists() else dict(inputs=h,values={},summary={})
    assert doc['inputs']==h
    for j in jobs:
        xs=[];ys=[]
        for theta in (0,1,2,3,4,5,6,7,-1,-2,-3):
            direct=af.shortlist(j,theta,flag)
            if direct is None:continue
            vv=[]
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}/{theta}/{i}'
                if key not in doc['values']:
                    t=process_time();v=evaluate(j,i,theta,flag,direct)
                    doc['values'][key]=dict(v=[[[str(x) for x in col] for col in row] for row in v],dir=direct,cpu=round(process_time()-t,2))
                    p.write_text(json.dumps(doc,separators=(',',':'))+'\n');print(key,doc['values'][key]['cpu'],flush=True)
                vv.append(np.array([[[fmpq(x) for x in col] for col in row] for row in doc['values'][key]['v']],dtype=object))
            xs.append(theta);ys.append(sum(vv))
            if len(xs)==5:break
        assert len(xs)==5
        def coefficient(k):
            out=np.zeros_like(ys[0])
            for x,v in zip(xs,ys):
                a=[1];d=1
                for y in xs:
                    if y==x:continue
                    a=[q-y*w for q,w in zip([0]+a,a+[0])];d*=x-y
                out=out+v*fmpq(a[k],d)
            return out
        assert not np.any(coefficient(4)[:,0]);val=coefficient(4-K[j-3])
        doc['summary'][str(j)]=[[[str(x) for x in col] for col in row] for row in val]
        p.write_text(json.dumps(doc,separators=(',',':'))+'\n');print('projected',j,doc['summary'][str(j)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),list(map(int,sys.argv[2:])) or [3,6,4,5])


