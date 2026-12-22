"""Residual partial Fourier coefficient read at a physical four-plane."""
from itertools import combinations
from fractions import Fraction as Q
from functools import cache
import numpy as np,json
import six_four_plane_body as W
import five_quartic_pencil as P
import six_five_plane_outer as outer
B=W.B
pairs=[(i,j,int(B.T[1,i,j])) for i,j in combinations(range(8),2) if B.T[1,i,j]]
def ins(v,z):
    out={}
    for mask,c in z.items():
        for k,x in v.items():
            if mask>>k&1:B.add(out,mask^(1<<k),(-1)**((mask% (1<<k)).bit_count())*c*x)
    return out
def plus(a,b):
    y=a.copy()
    for k,z in b.items():B.add(y,k,z)
    return y
def slot(coeff,vec):
    return {k+8*r:a*b for r,a in enumerate(coeff) for k,b in vec.items() if a*b}
def readforms(detectors,phase=1):
    # p is a vector in ker(t)/l and q a covector in ker(l)/t.
    # This routine uses integer coordinates for its reusable operator controls.
    ans={0:1}
    for i,j,s in pairs:
        w={i:1,j:1j*s};b={i:1,j:-1j*s}
        z=B.wedge({1<<k:v for k,v in w.items()},{1<<(8+k):v for k,v in w.items()})
        for pc,qc in detectors:
            ip=slot(pc,b);flower=slot(qc,b)
            z=plus({k:phase*v for k,v in ins(ip,z).items()},B.wedge({1<<k:v for k,v in flower.items()},z))
        ans=B.wedge(ans,z)
    return ans
def ev(poly,read,k):
    # Here the operator coefficients were Gaussian integers of moderate size.
    re=im=0
    for m,x in poly.items():
        a=read.get(m,0)
        assert int(a.real)==a.real and int(a.imag)==a.imag
        re+=int(a.real)*x;im+=int(a.imag)*x
    return Q(re,2**(4*k)),Q(im,2**(4*k))
def matrix(l,t,frm,tests):
    u,v,e,f=frm
    Z=np.zeros((4+len(tests),12),dtype=object);Z[:2,::2]=np.array(l).T;Z[2:4,1::2]=np.array(t).T
    for k,(p,q) in enumerate(tests):
        Z[4+k,::2]=W.c4.lincomb(p,(e,f));Z[4+k,1::2]=W.c4.lincomb(q,(u,v))
    return Z
def main():
    fs=[]
    for seed in (137,142):
        l,t=W.m.frame(6,seed);pol,ex,frm=W.body(l,t)
        assert outer.read_wave(pol)==ev(pol,readforms([]),0)[0]
        for pc,qc in [((1,2),(3,-1)),((2,1),(1,-3)),((1,-2),(-1,1))]:
            ts=[(pc,qc)];Z=matrix(l,t,frm,ts)
            _,actual,_,_=P.attempt(Z,31)
            rs=[]
            for phase in (1,-1,1j,-1j):
                r=readforms(ts,phase);x,y=ev(pol,r,1);h,k=ev(ex,r,1)
                rs.append([str(x/actual),str(y/actual),str(h),str(k)])
            print(seed,pc,qc,rs,flush=True);fs.append(rs)
    (P.root/'five-fourier-calibration.json').write_text(json.dumps(fs,indent=1))
if __name__=='__main__':main()
