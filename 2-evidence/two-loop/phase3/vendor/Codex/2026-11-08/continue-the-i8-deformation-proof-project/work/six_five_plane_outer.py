"""Two pole-free extreme 5D Grassmann sectors of the six-point order-two amplitude."""
from itertools import combinations,permutations
from collections import Counter
from fractions import Fraction as Q
from math import prod,factorial
from pathlib import Path
import numpy as np,json
import six_four_plane_body as W
S=W.S;B=S.B;m=S.m;F=S.F;H=S.H
def gaussian_product(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def eigendet(mask,fac=1):
    pairs=[(i,j,int(B.T[1,i,j])) for i,j in combinations(range(8),2) if B.T[1,i,j]]
    cols=[];v=(1,0)
    for i,j,s in pairs:
        hits=[a for a in (i,j) if mask>>a&1]
        if len(hits)!=1:return (0,0)
        cols.append(hits[0])
        if hits[0]==j:v=gaussian_product(v,(0,fac*s))
    sg=H.parity(cols);return v[0]*sg,v[1]*sg
def read_wave(z,side=1):
    a=b=0
    for k,v in z.items():
        x,y=gaussian_product(eigendet(k&255,side),eigendet(k>>8,side))
        a+=v*x;b+=v*y
    assert not b;return a
def invariants(l,t):
    s={(i,j):m.s(l,t,i,j) for i,j in H.edges}
    return sum(a**3 for a in s.values()),sum(s[i,j]*s[i,k]*s[j,k] for i,j,k in H.tri)
def flag_only(l,t):
    shapes=json.loads((S.ROOT/'six-lower-contact-14.json').read_text())['shapes']
    coeff=list(map(Q,json.loads((S.ROOT/'six-four-plane-solution.json').read_text())['contact_per_c']))
    u2=[m.br(t[i],t[j]) for i,j in F.minors[2]]
    u4=[H.parity(g+tt)*m.br(l[tt[0]],l[tt[1]]) for g in F.minors[4] for tt in [tuple(i for i in range(6) if i not in g)]]
    # Only the determinant Cayley column remains on a maximal isotropic four-space.
    r=next(r for r in shapes if r['a']==r['b']==4)
    tabs=r['tables'];ev=[]
    for tab in tabs:
        z=S.C.phase(tuple(map(tuple,tab)),r['sign']).astype(object)
        for raw in tab:
            g=tuple(raw);assert len(g) in (2,4)
            vals=u2 if len(g)==2 else u4
            z=z*np.array(vals,dtype=object)[F.maps[g]]
        ev.append(sum(z))
    return sum(x*v for x,v in zip(coeff[3:5],ev))*read_wave(B.det4)
def cubic_dimension():
    S3=0
    for pm in permutations(range(6)):
        def ch(k):
            arr=list(range(6))
            for i in range(k):arr=[pm[x] for x in arr]
            f=sum(i==v for i,v in enumerate(arr))
            return sum({arr[i],arr[j]}=={i,j} for i,j in H.edges)-f
        S3+=ch(1)**3+3*ch(1)*ch(2)+2*ch(3)
    assert S3//4320==2 and S3%4320==0
def main():
    cubic_dimension();data=[]
    assert read_wave(B.basis(4,4,0)[0])==0
    assert all(not read_wave(v) for n,b in [(8,0),(6,2)] for v in B.basis(n,b,0))
    assert read_wave(B.det4)==read_wave(B.det4,-1) and read_wave(B.det4)
    for seed in range(130,160):
        try:l,t=m.frame(6,seed)
        except (ZeroDivisionError,ValueError):continue
        value=flag_only(l,t);s,v=invariants(l,t);data.append((s,v,value))
        if len(data)==8:break
    a,b=data[:2];d=a[0]*b[1]-a[1]*b[0];assert d
    x=(a[2]*b[1]-a[1]*b[2])/d;y=(a[0]*b[2]-a[2]*b[0])/d
    assert all(x*s+y*t==v for s,t,v in data)
    print('plane extreme sector (unnormalized isotropic spinor pairs):',x,y,'Cayley determinant read',read_wave(B.det4),flush=True)
    (S.ROOT/'six-five-plane-outer.json').write_text(json.dumps(dict(orientation='w=e_i+i*T1_ij e_j for each independent labelled pair i<j',cubic_dimension=2,coefficients=[str(x),str(y)],det4=read_wave(B.det4),frames=[[str(z) for z in row] for row in data]),indent=1))
if __name__=='__main__':main()
