"""Exact flavour multiplicities on every incoming/terminal seven-point hook."""
from functools import cache
from math import prod, factorial
from collections import Counter
from pathlib import Path
import json
from five_ward_extension import sym_char,ext_std

@cache
def partitions(n,hi=None,parts=None):
    if n==0:return ((),)
    if parts==0:return ()
    hi=min(hi if hi is not None else n,n)
    return tuple((u,)+a for u in range(hi,0,-1) for a in partitions(n-u,u,None if parts is None else parts-1))
def denominator(t):
    return prod(i**a*factorial(a) for i,a in Counter(t).items())
def multiplicities(k,p,lam):
    n=3*k+6
    terms=[(tuple(reversed(t)),factorial(n)//denominator(t)*ext_std(t,p)*sym_char(lam,tuple(reversed(t)))) for t in partitions(n)]
    out={}
    for nu in partitions(n,parts=4):
        val=sum(x*sym_char(nu,t) for t,x in terms)
        assert val%factorial(n)==0 and val>=0
        if val:out[nu]=val//factorial(n)
    return out
def main():
    out=[];dims=lambda t:prod((t+(0,)*4)[i]-(t+(0,)*4)[j]+j-i for i in range(4) for j in range(i+1,4))//12
    for k in range(6):
        a=multiplicities(k,2*k,(k+3,k+2,k+1));b=multiplicities(k,2*k+1,(k+2,)*3)
        rs=[];low=0
        for nu in sorted(b,reverse=True):
            forced=max(0,b[nu]-a.get(nu,0));low+=forced*dims(nu)
            rs.append(dict(nu=nu,source=a.get(nu,0),target=b[nu],forced=forced))
        out.append(dict(k=k,rows=rs,forced_dimension=low))
        print(k,'target',sum(dims(n)*v for n,v in b.items()),'forced',low,'length<=3 forced',[(v['nu'],v['forced']) for v in rs if len(v['nu'])<4 and v['forced']],flush=True)
    (Path(__file__).parent/'seven-endpoint-hooks.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':main()
