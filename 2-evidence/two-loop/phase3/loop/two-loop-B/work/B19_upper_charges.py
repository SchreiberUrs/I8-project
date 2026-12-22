"""Exact elementary divisors of the two charged inputs through the five principal coefficients."""
from collections import Counter
import argparse
from B19_upper_jet import site,common,P,ONE,ZERO,T,poly,read,publish

SIZE=9
def trim(p):return poly(p).truncate(SIZE)
def val(p):
    p=trim(p)
    return next((i for i in range(SIZE) if p[i]),SIZE)
def inv(p):
    assert p[0];v=[]
    for i in range(SIZE):
        v.append((int(i==0)-sum(p[j]*v[i-j] for j in range(1,i+1)))/p[0])
    return P(v)
def pairs(states,tag):
    az=common()[2];allz={}
    for j,(_,F,H,n,b,m) in enumerate(states):
        factors=[{('C',k):x for k,x in F[i].items()} for i in (8,9)]
        factors[m-8].update({('H',11*i+k):x for (i,k),x in H.items() if i<=k})
        w=poly(az[j]['trace_over_lift_volume'])
        for a,u in factors[0].items():
            for b,v in factors[1].items():
                if tag!='all' and a[0]+b[0]!=tag:continue
                k=a,b;allz[k]=trim(allz.get(k,ZERO)+w*u*v)
    return {k:v for k,v in allz.items() if v}
def smith(t):
    original=dict(t);terms=[]
    while t:
        a,b=min(t,key=lambda k:(val(t[k]),k));e=val(t[a,b])
        if e>=SIZE:break
        col={i:q for (i,j),q in t.items() if j==b}
        row={j:q for (i,j),q in t.items() if i==a}
        factor=inv(t[a,b]//(T**e))
        right={j:trim((q//(T**e))*factor) for j,q in row.items()}
        for i,p in col.items():
            for j,q in right.items():
                k=(i,j);z=trim(t.get(k,ZERO)-p*q)
                if z:t[k]=z
                elif k in t:del t[k]
        assert not any(i==a or j==b for i,j in t)
        terms.append((e,col,right))
    reconstruct={}
    for e,col,row in terms:
        for i,p in col.items():
            for j,q in row.items():
                k=i,j;reconstruct[k]=trim(reconstruct.get(k,ZERO)+p*q)
    assert {k:v for k,v in reconstruct.items() if v}==original
    return [e for e,_,_ in terms]
def compute():
    states=[site(0,j) for j in range(8)]
    out={}
    for tag in ['all','CC','CH','HC']:
        mat=pairs(states,tag)
        support=[sum(bool(p[i]) for p in mat.values()) for i in range(SIZE)]
        vals=smith(mat.copy());assert len(vals)<=8
        out[tag]=dict(coefficient_support=support,elementary_divisor_valuations=vals,
                      required_scalar_jet_lengths=[SIZE-j for j in vals],
                      matrix_multiply_terms=sum((SIZE-j)*(SIZE-j+1)//2 for j in vals))
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    r=compute();publish('B19-upper-charges.json',r,v.verify);print({k:q['elementary_divisor_valuations'] for k,q in r.items()})
