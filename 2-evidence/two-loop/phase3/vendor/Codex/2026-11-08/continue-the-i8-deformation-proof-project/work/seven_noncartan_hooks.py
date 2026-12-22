"""Exact SO(5) recoupling for incomplete seven-wave collinear primary-hook ranks."""
from functools import cache
from fractions import Fraction as Q
import sys,json,numpy as np
import seven_rank_one_batch as B
import seven_physical_coupling as K
A=B.A;C=A.C;M=A.M;P=A.P;E=A.E

@cache
def irr(sig):
    a,b=sig;out={}
    for x in range(-a,a+1):
        for y in range(-a,a+1):
            v=0;mu=(2*x+3,2*y+1);hi=(2*a+3,2*b+1)
            for perm in ((0,1),(1,0)):
                for s in (-1,1):
                    for t in (-1,1):
                        dx=(s*hi[perm[0]]-mu[0])//2;dy=(t*hi[perm[1]]-mu[1])//2
                        if dx<0 or dx+dy<0:continue
                        z=sum(max(0,1+min(dx-j,dx+dy-2*j)) for j in range(min(dx,(dx+dy)//2)+1))
                        v+=(1 if perm==(0,1) else -1)*s*t*z
            if v:out[x,y]=v
    assert all(z>0 for z in out.values()) and sum(out.values())==C.dim(sig)
    return out

@cache
def specs(q,w):
    R,D={4:((3,2,1,0),15),7:((2,2,0,0),13)}[q]
    eff=dict(C.effective(R));res=[]
    for lam in C.parts(D-4):
        rep=eff.get(tuple(x-lam[-1] for x in lam))
        if not rep:continue
        for s,sm in C.decompose(rep).items():
            for pi,pm in C.orbital(lam).items():
                d=(s[0]+pi[0]-w[0],sum(s)+sum(pi)-sum(w))
                if min(d)<0 or not max(d):continue
                count=C.tensor_char(pi,irr(s)).get(w)
                if count:res.append((sum(d),max(d),C.B.dimension(lam),lam,pi,s,pm,sm,count))
    return sorted(res)

def run(q,w):
    bp=A.bp(q+2,9 if q==4 else 15);E.BP=bp
    rt=A.root/'seven-physical-noncartan-batch';rt.mkdir(exist_ok=True)
    pat=f'q{q}-{w[0]}-{w[1]}.json';old=A.root/'seven-hook-batch'/pat
    dest=rt/pat
    ch=json.loads((A.root/'seven-rank-one-characters.json').read_text())
    goal=next(r['multiplicity'] for r in ch[str(q+2)]['branches'] if tuple(r['highest'])==w)
    if dest.exists():db=json.loads(dest.read_text())
    else:
        prev=json.loads(old.read_text()) if old.exists() else dict(columns=[],rank=0)
        db=dict(q=q,rho=w,target=goal,columns=prev['columns'],rank=prev['rank'],cartan_columns=prev['rank'],tested=0)
    if db['rank']==goal:return
    i=0
    for _,_,_,lam,pi,sig,pm,sm,n in specs(q,w):
        if i+sm*pm*n<=db['tested']:i+=sm*pm*n;continue
        for sj,s in enumerate(A.highest(lam,sig,q,6 if q==4 else 12)):
            for pj,pol in enumerate(P.highest(lam,pi,pm)):
                couplings,info=K.highest_pairs(pol,s,pi,sig,w,n)
                for cj,terms in enumerate(couplings):
                    i+=1
                    if i<=db['tested']:continue
                    block=K.paired_terms(terms)
                    v,dv=E.evalblock(block,B.Y);v,dv,den=E.qtop(v,dv,B.Y,normalize='scale')
                    out=E.quotient(E.hook(dv));col=B.sketch(out,4*goal+16,den)
                    if i==1:assert all(not E.Q(v,B.Y,a) and not E.quotient(E.Q(out,B.Y,a)) for a in range(4))
                    marked,rows,d=B.pivs(np.array([*[r['sketch'] for r in db['columns']],col],dtype=np.int64).T)
                    if len(marked)>db['rank']:
                        db['columns'].append(dict(lam=lam,pi=pi,sigma=sig,spin=sj,poly=pj,coupling=cj,sketch=col))
                        db.update(rank=len(marked),rows=rows,minor=d)
                    db['tested']=i;dest.write_text(json.dumps(db,separators=(',',':')))
                    print(q,w,i,db['rank'],'of',goal,flush=True)
                    if db['rank']==goal:return
    db['exhausted']=True;dest.write_text(json.dumps(db,separators=(',',':')))

if __name__=='__main__':
    for label in (sys.argv[1:] or ['4,8,1','4,8,0','7,6,0','7,0,0','4,0,0','4,7,0','7,1,0']):
        q,a,b=map(int,label.split(','));run(q,(a,b))

