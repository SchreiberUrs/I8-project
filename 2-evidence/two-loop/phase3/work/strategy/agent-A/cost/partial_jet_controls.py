"""Independent integer Laurent character and a rational massless rank-slice fixture."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import comb
from time import process_time
import json
from price_root_profiles import A,ULTRA
import sys
sys.path[:0]=[str(A),str(ULTRA)]
import physical_gravitino_cut
from flint import fmpq_mat
from price_root_profiles import COST,check_stop,read

def mul(a,b):
    y=Counter()
    for (i,j),v in a.items():
        for (k,l),c in b.items():y[i+k,j+l]+=v*c
    return {s:t for s,t in y.items() if t}
def jt(s,seq):
    n=len(s);dp={0:{(0,0):1}}
    for i in range(n):
        out={}
        for m,x in dp.items():
            for j in range(n):
                k=s[i]-i+j
                if m>>j&1 or not 0<=k<len(seq):continue
                c=(-1)**((m>>(j+1)).bit_count());t=m|1<<j
                if t not in out:out[t]=Counter()
                for z,a in mul(x,seq[k]).items():out[t][z]+=c*a
        dp=out
    return dp[(1<<n)-1]
def invariant_checks(raw):
    one={(0,0):1};e=[one]+[{} for _ in range(8)]
    for a in list(product((1,-1),repeat=2))*2:
        for i in range(8,0,-1):
            t=Counter(e[i]);t.update(mul(e[i-1],{a:1}));e[i]=t
    h=[one]+[{} for _ in range(11)]
    for a in [(2,0),(-2,0),(0,2),(0,-2),(0,0)]:
        for i in range(1,len(h)):
            t=Counter(h[i]);t.update(mul(h[i-1],{a:1}));h[i]=t
    den=one
    for a,b in [(-2,0),(0,-2),(-2,-2),(-2,2)]:den=mul(den,{(0,0):1,(a,b):-1})
    n=0;records={}
    for r in raw['rows']:
        s=tuple(r['shape'])
        if s not in [(4,3,3,3,3),(4,4,3,3,2),(5,3,3,3,2)]:continue
        f=jt(s,e);c=mul(f,den)
        for nu,L,v,lv in r['terms']:
            b=jt(tuple(nu),h);z=sum(y*c.get((-i,-j),0) for (i,j),y in b.items())
            assert z==v;n+=1
            records[str((s,tuple(nu)))]=z
    return n,records

def massless_chart():
    from flint import fmpq
    weights=[(-1)**i*comb(8,i) for i in range(9)]
    dot=lambda x,y:sum(w*a*b for w,a,b in zip(weights,x,y))
    p=[F(i) for i in range(9)];v=[x**7 for x in p]
    # A null vector e perpendicular to 1 but paired with p. This makes the
    # required correction to the tangent motion linear in the transverse norm.
    k=dot(v,v)/(2*dot(p,v));e=[a-k*b for a,b in zip(v,p)]
    assert dot(e,e)==dot(e,[1]*9)==0 and dot(e,p)==40320
    rows=[]
    for d in (0,1,2,3):
        Z=[[x**(3+j) if j<d else F(0) for j in range(5)] for x in p]
        a=-sum(w*sum(y*y for y in z) for w,z in zip(weights,Z))/(2*dot(e,p))
        for t in (F(0),F(1),F(2,3)):
            ps=[]
            for w,x,ep,z in zip(weights,p,e,Z):
                q=x+t*t*a*ep;zm=[t*y for y in z]
                ps.append([F(w),-w*(q*q+sum(y*y for y in zm))/2,w*q,*[w*y for y in zm]])
            assert not any(map(sum,zip(*ps)))
            assert all(2*r[0]*r[1]+sum(y*y for y in r[2:])==0 for r in ps)
            rank=fmpq_mat([[fmpq(y.numerator,y.denominator) for y in row] for row in ps]).rank()
            assert rank==3+(d if t else 0)
            rows.append([d,str(t),rank])
    return rows

def main():
    cpu=process_time();raw=read(COST/'partial-jet-capacity.json')
    n,c=invariant_checks(raw);r=massless_chart()
    check_stop();(COST/'partial-jet-controls.json').write_text(json.dumps(dict(integer_characters=c,
           rational_kinematic_ranks=r,cpu_s=process_time()-cpu),indent=2)+'\n','ascii')
    print('independent Laurent multiplicities',n,'rational rank checks',len(r),flush=True)
if __name__=='__main__':main()
