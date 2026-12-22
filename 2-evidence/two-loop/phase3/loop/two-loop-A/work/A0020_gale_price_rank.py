"""Exact upper dimensions of the horizontal four-dimensional normal jets."""
from collections import Counter
from functools import cache
from fractions import Fraction
from math import factorial
from pathlib import Path
from time import perf_counter
import json,sys
import physical_gravitino_cut
from flint import fmpz_mat
from A0020_fourdim import parts,zc,read
from A0020_gale_terms import all_cases,decomposition,safe
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def load(s):return json.loads((ROOT/(s+'.json')).read_bytes())
@cache
def hs(c):
    z=[0]*30;z[0]=1
    for k in c:
        for a in range(k,len(z)):z[a]+=z[a-k]
    for a in range(len(z)-1,0,-1):z[a]-=z[a-1]
    return z
@cache
def skew(sh,al,c):
    if not sh:return 1
    if not c:return int(sh==al)
    al=al+(0,)*(len(sh)-len(al));h=hs(c)
    return int(fmpz_mat([[h[x-a-i+j] if x-a-i+j>=0 else 0 for j,a in enumerate(al)] for i,x in enumerate(sh)]).det())
def main():
    st=perf_counter();controls();keys,table=read()
    chars={(n,m,tuple(sh)):{tuple(map(int,c)):v for c,v in t.items()} for n,m,sh,t in load('A0020-gale-characters')['shapes']}
    spin={(tuple(mu),tuple(nu)):(u,v,w) for mu,nu,u,v,w in load('A0020-angular-factors' if 'angular' in sys.argv else 'A0020-spin-factors')['rows']}
    @cache
    def horizontal(n,mm,sh,sg,theta,alpha,g):
        tot=0;fac=factorial(n)
        for c,val in chars[n,mm,sh].items():
            tot+=fac//zc(c)*val*skew(theta,alpha,c)*(-1)**(sg*(n-len(c)))*(hs(c)[g] if g else 1)
        assert not tot%fac and tot>=0
        return tot//fac
    by={n:[0]*13 for n in range(4,10)};hyp={n:[0]*13 for n in by};body={n:[0]*13 for n in by}
    connected={n:[0]*13 for n in by};rows=[]
    for n,j,m,mu,nu in all_cases():
        tr=table[n,j,m,mu];fac=factorial(n)
        allrank=sum(fac//zc(c)*v*(-1)**(m*(n-len(c)))*skew(nu,(),c) for c,v in tr.items())
        assert not allrank%fac
        allrank//=fac
        narrow=Fraction(0)
        for a in parts(4):
            for b in parts(n-4):
                c=tuple(sorted(a+b));v=tr.get(c,0)
                narrow+=Fraction(v*(-1)**(m*(n-len(c)))*skew(nu,(),b),zc(a)*zc(b))
        assert narrow.denominator==1 and min(allrank,narrow)>=0
        old=min(allrank,int(narrow));val=alt=old
        if j:
            z=decomposition(n,j,m,mu,nu)
            alt=min(old,sum(c*horizontal(n,mm,sh,sg,th,al,0) for mm,sh,sg,th,al,c in z))
            if safe(n,nu):val=alt
            else:
                g=nu[0]-(nu[1] if len(nu)>1 else 0)-1
                q=(nu[0]-g,)+nu[1:]
                assert safe(n,q)
                z=decomposition(n,j,m,mu,q)
                val=min(old,sum(c*horizontal(n,mm,sh,sg,th,al,g) for mm,sh,sg,th,al,c in z))
        a,b,s=spin[mu,nu]
        by[n][j]+=val*s;hyp[n][j]+=alt*s;body[n][j]+=old*s;connected[n][j]+=val*a
        if val*s or alt*s or old*s:rows.append([n,j,m,list(mu),list(nu),old,val,alt,a,b,s])
    print(json.dumps(dict(by_grade={n:sum(v) for n,v in by.items()},by_jet=by,connected=connected,
        diagnostic_unsaturated_nine=hyp,unrestricted_comparison=body,rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
