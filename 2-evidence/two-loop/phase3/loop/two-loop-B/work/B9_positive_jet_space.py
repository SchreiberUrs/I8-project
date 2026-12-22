"""Exact scalar and exterior characters of the positive four-plane first-normal polynomial modules."""
from B9_trace_char import W,np,sha256,json,sign
from itertools import combinations,product,permutations
from collections import Counter
from functools import cache
from pathlib import Path
from math import comb
import sys
@cache
def words(d):
    if d<0:return ()
    return tuple((a,b,c,d-a-b-c) for a in range(d+1) for b in range(d-a+1) for c in range(d-a-b+1))
@cache
def ext(j):
    return tuple(tuple(int(i in s) for i in range(4)) for s in combinations(range(4),j))
@cache
def slot(d,j):
    # Shift a horizontal exterior degree j by det^j, making all indices nonnegative.
    out=Counter()
    for r in range(min(d,j)+1):
        for x in words(d-r):
            for e in ext(j-r):out[tuple(x[i]-e[i]+j for i in range(4))]+=(-1)**r
    assert min(out.values(),default=0)>=0
    return tuple((x,n) for x,n in out.items() if n)
def count(m,k,q,positive=True,highest=None):
    highest=tuple(highest or [q]*4)
    maxd=sum(highest)+k
    cap=maxd-2*(m-1)+1+k//2 if positive else maxd
    shape=tuple(highest[i]+k+4-i for i in range(4))
    V=np.zeros((m+1,k+1,2)+shape,dtype=np.int64)
    V[(0,)*7]=1
    # Monotone integer arithmetic. Overflow cannot recover before this per-generator guard.
    for a,j in product(range(2),range(k+1)):
        for d in range(cap+1):
            if positive and 2*(d+a)+j<4:continue
            for w,mult in slot(d,j):
                if any(x>=u for x,u in zip(w,shape)):continue
                src=tuple(slice(0,u-x) for u,x in zip(shape,w));dst=tuple(slice(x,u) for u,x in zip(shape,w))
                if a==j==0:
                    assert mult==1
                    for n in range(1,m+1):
                        V[(n,slice(None),slice(None))+dst]+=V[(n-1,slice(None),slice(None))+src]
                elif a or j*2>k:
                    for jj in range(k,j-1,-1):
                        for aa in range(1,a-1,-1):
                            y=V[(slice(1,None),jj,aa)+dst];v=V[(slice(0,m),jj-j,aa-a)+src]
                            y+=mult*v
                else:
                    assert j%2==1 or k>=4
                    for b in range(mult):
                        for jj in range(k,j-1,-1):
                            V[(slice(1,None),jj,slice(None))+dst]+=V[(slice(0,m),jj-j,slice(None))+src]
            if np.any(V<0) or int(V.max())>2**59:raise OverflowError((m,k,q,d,j,a))
    V=V[m];ans={}
    for height in (0,1):
        lines=[]
        for r in range(k+1):
            # r omitted common exterior rows; the exterior algebra quotient has an odd Koszul resolution.
            E=[]
            for e in range(5):
                vals=[]
                for a in range(height+1):
                    val=0
                    for p in permutations(range(4)):
                        sg=sign(p);lam=tuple(highest[i]+k+p[i]-i for i in range(4))
                        for hh in ext(e):
                            for th in words(r):
                                z=tuple(lam[i]-hh[i]-r+th[i] for i in range(4))
                                if min(z)>=0:val+=sg*int(V[(k-r,height-a)+z])
                    vals.append(val)
                E.append(vals)
            lines.append(E)
        after_h=[sum((-1)**(i+a)*u for i,row in enumerate(d) for a,u in enumerate(row)) for d in lines]
        ans[height]=dict(terms=lines,without_odd_sum=after_h[0],odd_koszul_terms=after_h,virtual=sum((-1)**r*v for r,v in enumerate(after_h)))
    return ans
def main():
    cases=[(7,2,3),(9,2,5),(10,3,5)];ans=[]
    for m,k,q in cases:
        out=count(m,k,q);ans.append(dict(m=m,exterior=k,character=q,counts=out))
        print('positive',m,k,q,[(i,z['without_odd_sum'],z['odd_koszul_terms'],z['virtual']) for i,z in out.items()],flush=True)
    if '--raw' in sys.argv:
        for m,k,q in cases[:2]:
            raw=count(m,k,q,False)
            print('raw control',m,raw[1]['virtual'],flush=True)
            assert raw[1]['virtual']=={7:155,9:25801}[m]
    f=W/'B9-positive-jet-space.json';f.write_text(json.dumps(dict(cases=ans,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),W/'B9_trace_char.py')}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
