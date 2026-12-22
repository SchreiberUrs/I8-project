"""Crossed kernel of restriction from a generic four-plane to an ordinary three-plane."""
from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path
from subprocess import run
from time import perf_counter
import json
from A0013_angular_transfer import controls
from A0020_fourdim import zc,parts
from A0020_gale_terms import bott,standardize
from A0020_gale_chars import mask
from A0019_primitive_price import load
ROOT=Path(__file__).resolve().parent
@cache
def exterior(c,d):
    q=[1]+[0]*d
    for k in c:
        for j in range(d,k-1,-1):q[j]-=(-1)**k*q[j-k]
    for j in range(1,d+1):q[j]-=q[j-1]
    return q[d]
def terms(n,m,mu):
    out=[]
    for i in range(n-4):
        for j in range(i//2+1):
            v=(i-j,j);g=bott(n,mu,4-m+2,16-m-2,v,v)
            if g is not None:
                k,s=standardize(g);out.append((i,k,s))
    return out
def chars(keys):
    existing={(n,m,tuple(sh)):t for n,m,sh,t in load('A0020-gale-characters')['shapes']}
    extra=sorted(keys-set(existing))
    if extra:
        inp=''.join(f'{n} {m} {mask(n,sh)}\n' for n,m,sh in extra)
        p=run([str(ROOT/'A0020Crossing.exe'),'gale'],cwd=ROOT.parent,input=inp,text=True,capture_output=True,check=True)
        ds={}
        for ln in p.stdout.splitlines():
            n,m,cy,sh,v=ln.split();ds.setdefault((int(n),int(m),int(sh)),{})[cy]=int(v)
        for n,m,sh in extra:existing[n,m,sh]=ds[n,m,mask(n,sh)]
    return existing,len(extra)
def main():
    st=perf_counter();controls();old=load('A0021-lowrank');sector=old['rows'];keys=set()
    cases={}
    for n,m,mu,L,I,S,orr,sing in sector:
        if n<5:continue
        z=terms(n,m,tuple(mu));cases[n,m,tuple(mu)]=z;keys.update(k for i,k,s in z)
    atlas,new=chars(keys)
    @cache
    def cross(k,s,i):
        n=k[0];total=0
        for cy,t in atlas[k].items():
            c=tuple(map(int,cy));total+=factorial(n)//zc(c)*t*(-1)**(s*(n-len(c)))*exterior(c,4+i)
        assert total>=0 and total%factorial(n)==0
        return total//factorial(n)
    rows=[];tot=Counter();above={};drop=Counter()
    for n,m,mu,L,I,S,orr,sing in sector:
        nd=sum(cross(k,s,i) for i,k,s in cases.get((n,m,tuple(mu)),()))
        D=min(L,nd);z=min(orr,D*I+(L-D)*S)
        rows.append([n,m,mu,L,I,S,nd,D,orr,z]);tot[n]+=z;drop[n]+=orr-z
    for n,q in old['by_arity'].items():
        n=int(n);above[n]=min(q['original'],tot[n]+q['positive_jets'])
    bound=1+sum(above.values())
    print(json.dumps(dict(added_uniform_character_shapes=new,all_shapes=len(keys),crossed_diagonal_terms=sum(map(len,cases.values())),
        sectors=len(rows),rows=rows,zero_jet_kernel_by_arity=tot,positive_rank_fallback=above,
        rank_above_three_bound=bound,original=old['total'],rows_available_at_three=old['total']-bound,
        checks_extreme=[exterior((1,)*9,i) for i in range(9)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

