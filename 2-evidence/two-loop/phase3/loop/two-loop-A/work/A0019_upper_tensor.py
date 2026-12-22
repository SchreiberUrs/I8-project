"""Ordinary plane contact control for the stationary upper extraction.

The control is an ordered ten-three-form local tensor with twenty actual
derivative labels and one normal projector. It tests both Laurent charts
and, on one chart direction, the independent 289-point ordinary recoil.
"""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import prod
from pathlib import Path
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0019_upper_pencil import ROOT,upper_rows,P as PRIME
from A0019_eleven_volume import blade,vec,wedge,iv,clean,dual
from A0019_nine_forms import chart,vp,form,weight,inner,lower
from A0013_angular_transfer import controls

def sd(x,y):return sum(v*y.get(dual(i),0) for i,v in x.items())
def maskvec(f):return {m.bit_length()-1:v for m,v in f.items()}
def transformed(c,maps):
    out={}
    for mask,a in c.items():
        v={0:1}
        for j in range(11):
            if mask>>j&1:v=wedge(v,blade(maps[j]))
        for k,b in v.items():out[k]=out.get(k,0)+a*b
    return clean(out)
def waves(fidx,oa,s,t,G1,divided=True):
    H,V,P=chart();fs,_=vp.load_public();charges=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged'][oa]
    b=8+oa//4;m=9-oa//4
    forms=[form(H[i],tuple(fs[fidx][2][i])+(0,))[1][1] for i in range(8)]+[{},{}]
    forms[b]={int(k):Q(v)*s**((3-weight(int(k)))//2) for k,v in charges['charged_C']}
    forms[m]={int(k):Q(v)*s**((1-weight(int(k)))//2-int(divided)) for k,v in charges['physical']['C']}
    M=[[t*G1[i][j]/2+s*(V[8][i] if j==4 else 0) for j in range(5)] for i in range(5)]
    mom=[];fields=[]
    for j,h in enumerate(H):
        w=[sum(x*y for x,y in zip(row,h)) for row in M];mom.append(vec(list(h)+w+[0]))
        delta=[t*sum(x*y for x,y in zip(row,h))/2 for row in G1]
        k=next(i for i,x in enumerate(h) if x)
        n=[Q(int(i==k),h[k]) for i in range(5)]
        maps=[{i:1} if i>=5 else clean({i:1,**{5+a:n[i]*delta[a]-delta[i]*n[a] for a in range(5)}}) for i in range(11)]
        fields.append(transformed(forms[j],maps))
        assert not iv(fields[-1],mom[-1])
    def normal(x):
        return vec(list(x)+[-sum(M[k][j]*x[k] for k in range(5)) for j in range(5)]+[0])
    return mom,fields,normal,b,m
def pairvec(field,p,q):return maskvec(iv(field,p,q))
def find_operator(mom,F,n,b,m):
    pairs=list(combinations(range(10),2));trip=list(combinations(range(10),3))
    ids=list(range(8));i=next((j for j in ids if inner(F[b],lower(F[j]))),None)
    if i is None:return None
    ids.remove(i)
    candidates=[(a,pairvec(F[m],*(mom[k] for k in a))) for a in pairs]
    candidates=[v for v in candidates if v[1]]
    hit=None
    for j in ids:
        for a,u in candidates:
            hit=next(((j,a,c) for c in pairs if sd(u,pairvec(F[j],*(mom[k] for k in c)))),None)
            if hit:break
        if hit:break
    if not hit:return None
    j,a,c=hit;ids.remove(j)
    tr=[next((q for q in trip if iv(F[k],*(mom[b] for b in q)).get(0,0)),None) for k in ids[:4]]
    nr=[next((q for q in pairs if iv(F[k],n,*(mom[b] for b in q)).get(0,0)),None) for k in ids[4:]]
    if any(q is None for q in tr+nr):return None
    return [i,j,a,c,ids,tr,nr]
def evaluate(z,n,op):
    mom,F,_,b,m=z;i,j,a,c,ids,tr,nr=op
    v=inner(F[b],lower(F[i]))*sd(pairvec(F[m],*(mom[k] for k in a)),pairvec(F[j],*(mom[k] for k in c)))
    for k,inds in zip(ids[:4],tr):v*=iv(F[k],*(mom[k] for k in inds)).get(0,0)
    for k,inds in zip(ids[4:],nr):v*=iv(F[k],n,*(mom[k] for k in inds)).get(0,0)
    return v/sd(n,n)
def mod(x):return int(x.numerator)*pow(int(x.denominator),-1,PRIME)%PRIME if isinstance(x,Q) else int(x)%PRIME
DUAL=np.array([dual(i) for i in range(11)])
def dense(v):return np.array([mod(v.get(i,0)) for i in range(11)],dtype=np.int64)
def tensor(f):
    T=np.zeros((11,11,11),dtype=np.int64)
    for mask,v in f.items():
        ids=sorted(i for i in range(11) if mask>>i&1)
        for a in permutations(ids):
            sg=(-1)**sum(a[i]>a[j] for i in range(3) for j in range(i+1,3))
            T[a]=sg*mod(v)%PRIME
    return T
def push(T,A):
    for j in range(3):T=np.moveaxis(np.tensordot(A,T,axes=(1,j))%PRIME,0,j)
    return T
def d2(T,p,q):return ((p[DUAL]@T.reshape(11,121)%PRIME).reshape(11,11).T@q[DUAL])%PRIME
def full(z,n,op):
    mom,F,b,m=z;i,j,a,c,ids,tr,nr=op
    v=int((F[b]*F[i][np.ix_(DUAL,DUAL,DUAL)]).sum())*pow(6,-1,PRIME)%PRIME
    v=v*int(d2(F[m],*(mom[k] for k in a))[DUAL]@d2(F[j],*(mom[k] for k in c)))%PRIME
    for k,inds in zip(ids[:4],tr):v=v*int(d2(F[k],mom[inds[0]],mom[inds[1]])@mom[inds[2]][DUAL])%PRIME
    for k,inds in zip(ids[4:],nr):v=v*int(d2(F[k],n,mom[inds[0]])@mom[inds[1]][DUAL])%PRIME
    return v*pow(int(n@n[DUAL])%PRIME,-1,PRIME)%PRIME
def ordinary(z,norms,op,site,G):
    h=chart()[0];d=mod
    pp,ff,_,b,m=z
    fields=[tensor(f) for f in ff];before=[dense(v) for v in pp]
    normals=[dense(v) for v in norms]
    expected=[full((before,fields,b,m),n,op) for n in normals]
    g=np.array([[mod(v) for v in r] for r in G],dtype=np.int64)
    H=np.array(h,dtype=np.int64)%PRIME;I=site['leg_order'];R=site['reference'];dirs=site['transverse_directions']
    basis=np.vstack([before[i] for i in (0,2,4,5,8)]).T
    assert np.array_equal((basis@H.T).T%PRIME,np.array(before))
    q=lambda x,y:int((x@g%PRIME)@y)%PRIME
    def ref(v):
        sq=int(v@v[DUAL])%PRIME;assert sq
        return (np.eye(11,dtype=np.int64)-2*(v[:,None]*v[DUAL][None,:]%PRIME)*pow(sq,-1,PRIME))%PRIME
    starts=[ref((before[i]-before[a])%PRIME) for i,a in zip(I,R)]
    vals=[];nodes=site['nodes'];dena=None
    for w in [0]+nodes:
        if w%32==0:controls()
        Qrows=[]
        for j in range(9):
            p=H[I[j]];r=H[R[j]];u=np.array(dirs[j],dtype=np.int64)%PRIME
            Qrows.append((p+w*u-w*w*q(u,u)*pow(2*q(p,r)%PRIME,-1,PRIME)%PRIME*r)%PRIME)
        t=(-sum(Qrows[:8]))%PRIME;direction=Qrows[8]
        dd=2*q(t,direction)%PRIME
        ninth=q(t,t)*direction%PRIME
        tenth=(dd*t-ninth)%PRIME
        den=pow(dd,26,PRIME)*pow(q(ninth,H[R[8]]),3,PRIME)*pow(q(tenth,H[R[9]]),3,PRIME)%PRIME
        qq=Qrows[:8]+[ninth*pow(dd,-1,PRIME)%PRIME,tenth*pow(dd,-1,PRIME)%PRIME]
        mom=[None]*10;f=[None]*10
        for j,k in enumerate(I):
            mom[k]=basis@qq[j]%PRIME
            a=ref((mom[k]-before[R[j]])%PRIME)@starts[j]%PRIME
            f[k]=push(fields[k],a)
        ww=[full((mom,f,b,m),n,op) for n in normals]
        if w==0:
            dena=den;assert expected==ww
        else:vals.append(den*(ww[0]-ww[1])%PRIME)
    prodw=prod(nodes)%PRIME;weights=[prodw*pow(w*prod(v-w for v in nodes if v!=w)%PRIME,-1,PRIME)%PRIME for w in nodes]
    result=sum(w*v for w,v in zip(weights,vals))%PRIME*pow(dena,-1,PRIME)%PRIME
    assert result==(expected[0]-expected[1])%PRIME
    return dict(prime=PRIME,targets=expected,difference=result,regular_products=2*len(nodes),nonzero_numerators=sum(bool(v) for v in vals))
def main():
    st=perf_counter();g,h,x1,x2,scales,slopes,lam=upper_rows();target=None
    for f in range(4):
        for oa in range(8):
            z=waves(f,oa,Q(1),Q(0),h);n=z[2](x1);op=find_operator(z[0],z[1],n,z[3],z[4])
            if op:
                target=evaluate(z,n,op);break
        if target:break
    assert target
    raw=[];values=[]
    for i,s,t,G in slopes:
        z=waves(f,oa,s,t,h)
        v=[evaluate(z,z[2](x),op) for x in (x1,x2)]
        values.append(v[0]-v[1]);raw.append(list(map(str,v)))
    result=sum(a*b for a,b in zip(lam,values));assert result==target
    sites=json.loads((ROOT/'A0019-upper-pencil.json').read_bytes())['rows']
    i,s,t,G=slopes[1];z=waves(f,oa,s,t,h)
    direct=ordinary(z,[z[2](x) for x in (x1,x2)],op,sites[1],G)
    print(json.dumps(dict(fixture=f,orientation_axis=oa,ordered_operator=op,original=str(target),reconstructed=str(result),
        twelve_comparisons=raw,direct_regular_recoil=direct,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
