"""Reconstruct the 14 public source graphs and resolve all 262 positive readings by neutral pair."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
from math import factorial
import json,sys
import numpy as np
import hard_centre as hc
from neutral_pair_space import determinant,unit

SEWN=hc.CERT/"20261116T124603Z-sewn-replay.zip"
SEWN_HASH="6a1b4a72f66b3462acff6f5eb380b16479e2bca9dce26026475b9a7aecf44089"
pairs=tuple(combinations(range(8),2))
slots=(0,1,3,4,5,6)
perm=np.array(list(permutations(range(8))),np.int8)
index=np.zeros((8,8),int)
for k,(i,j) in enumerate(pairs):index[i,j]=index[j,i]=k
pairkey=index[perm[:,2],perm[:,7]]

def graphs():
    assert sha256(SEWN.read_bytes()).hexdigest()==SEWN_HASH
    with hc.ZipFile(SEWN) as z:
        root="physical-fixtures/night-rank4/"
        g=lambda k:[list(map(int,r.split())) for r in z.read(root+f"gram-graphs-{k}.txt").splitlines()]
        a=g(2)[0]; b=g(4); ix=json.loads(z.read(root+"gram-independent-bases.json"))["W2"]["cols"]
        gg=[a+[3+j for j in b[i]] for i in ix]
        z0,z1=json.loads(z.read(root+"gram-rational-pullback.json"))["lower_span"]
    return gg,[8*x-y for x,y in zip(z0,z1)]

def coefficients(h):
    t=np.array([[[[determinant((v,unit(i),x,y)) for i in range(4)] for y in h] for x in h] for v in h],np.int64)
    d=np.array([[[[determinant((x,unit(i),y,unit(j))) for j in range(4)] for i in range(4)] for y in h] for x in h],np.int64)
    return t,d

def split(gg,weighted,h,a,co,with_w=True):
    t0,w0=co
    a=np.asarray(a,dtype=np.int64); t=np.einsum('ixyz,iz->ixy',t0,a)
    d=np.einsum('ijab,ia,jb->ij',w0,a,a)
    s0=d[perm[:,2],perm[:,7]] if with_w else np.ones(len(perm),np.int64)
    bound=int(abs(s0).max())*int(abs(t).max())**6*len(perm)*sum(map(abs,weighted))
    assert bound<2**63
    whole=[]; by_pair=[0]*28
    for gg0,weight in zip(gg,weighted):
        live=np.flatnonzero(s0); v=s0[live]
        for k,slot in enumerate(slots):
            p=perm[live]; a0=t[p[:,slot],p[:,gg0[2*k]],p[:,gg0[2*k+1]]]
            nz=np.flatnonzero(a0);live=live[nz];v=v[nz]*a0[nz]
        sums=np.zeros(28,np.int64);np.add.at(sums,pairkey[live],v)
        whole.append(int(sum(sums)))
        for k,x in enumerate(sums):by_pair[k]+=weight*int(x)
    return whole,by_pair

def main():
    for p,v in hc.PINS.items():assert sha256(p.read_bytes()).hexdigest()==v
    fx=hc.archive(hc.FIX,"compact-fixed-reference-tests.json")
    ref=hc.archive(hc.DUAL,"d2-lower-graphs.json")
    dual=hc.archive(hc.DUAL,"d2-source-only-dual.json")
    gg,w=graphs(); assert w==[8*x-y for x,y in zip(ref["weight0"],ref["weight1"])]
    assert all(g.count(2)==2 and g.count(7)>=2 for g in gg)
    _,h,a=fx["fixtures"][0]; co=coefficients(h); acc=[0]*28
    specimen=None
    for i,(ct,hs,aa) in enumerate(fx["fixtures"]):
        assert h==hs and ct==[1]*8
        whole,q=split(gg,w,h,aa,co)
        assert whole==ref["numerators"][i]
        assert sum(q)*fx["positive_denominator"]==80*fx["positive_numerators"][i]
        if i==0:specimen=q
        for k,c in enumerate(q):acc[k]+=int(dual["raw_integer_covector"][i])*c
    assert Q(sum(acc),80)==Q(dual["value"])
    rec=dict(pair_order=pairs,denominator=80,weights=w,first_fixture=specimen,
             weighted_numerators=list(map(str,acc)),weighted_total=str(Q(sum(acc),80)),
             graph_checks=14*len(fx["fixtures"]),tested_fixtures=len(fx["fixtures"]))
    if "--save" in sys.argv:(hc.HERE/"neutral-sewn-factor.json").write_text(json.dumps(rec,indent=2)+"\n",encoding="ascii")
    print("first unnormalized 28 contributions",specimen)
    print("nonzero assembled pair contributions",sum(bool(v) for v in acc),"of 28, normalized sum",sum(Q(c,sum(acc)) for c in acc))
    print("mod1009 pair numerators",[c%1009 for c in acc],"replayed graphs",rec["graph_checks"],flush=True)
if __name__=="__main__":main()

