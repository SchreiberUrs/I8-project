"""Build the full strict upper source and nuisance tensor in each physical polarization quotient."""
from functools import cache
from itertools import product
from math import prod
from time import process_time
import argparse,json
from upper_color_orbit_screen import COST,ULTRA,read,check_stop,np,canonical
from fixed_harmonic_species import Family,calc
from fixed_harmonic_planes import H,PAT
from lagrangian_exact_detector import primes
from clebsch_fourier_exact import system
from two_color_harmonic import bases
from rank_three_quadratic_center import det,transpose
from bench_b21_join import single_core
from fractions import Fraction as Q
AX=tuple(tuple(int(a==b) for b in range(4)) for a in range(4))
SIMP=((1,0,0),(0,1,0),(0,0,1))
QUAD=SIMP+((1,1,0),(1,0,1),(0,1,1))
FREQ=tuple(tuple(map(int,h)) for h in H)
DIMS=(6,6,3,3,3,3)
def directions(i):
    pivot=next(b for b,u in enumerate(FREQ[i]) if u);return pivot,tuple(j for j in range(4) if j!=pivot)
def lift(i,v):
    _,ids=directions(i);return tuple(v[ids.index(j)] if j in ids else 0 for j in range(4))
def project(i,v):
    j,ids=directions(i);h=FREQ[i];return tuple(v[k]-Q(v[j],h[j])*h[k] for k in ids)
def angular(i,v):
    a,b,c=project(i,v)
    if i>=2:return (a,b,c)
    return (a*a-a*b-a*c,b*b-a*b-b*c,c*c-a*c-b*c,a*b,a*c,b*c)
@cache
def pair(i,v,j,w):return det(transpose([FREQ[i],v,FREQ[j],w]))
def factors():
    file=COST/'single-site-polynomial-factors.npz';F=Family(H)
    if file.exists():
        with np.load(file) as f:K=f['keys'];C=f['coeffs']
    else:
        print('forming exact labelled Fourier factors',flush=True);K,C=F.factors(PAT);check_stop()
        np.savez_compressed(file,keys=K,coeffs=C)
    return F,K,C
def table(z):
    st=process_time();F,K,C=factors()
    fields=[[lift(i,v) for v in (QUAD if i<2 else SIMP)] for i in range(6)]
    menus=list(product(*(range(n) for n in DIMS)));out=COST/'single-site-raw-grid';out.mkdir(exist_ok=True)
    print('factors',len(K),len(C),'cpu',round(process_time()-st,2),flush=True)
    n=0
    for a in range(0,len(menus),54):
        file=out/f'raw-{a:04d}.npy'
        if file.exists():continue
        check_stop();vv=[]
        for sel in menus[a:a+54]:
            b=[v[j] for v,j in zip(fields,sel)]
            vv.append([sum(x*y for x,y in zip(b[i],j)) if isinstance(j,tuple) else pair(i,b[i],j,b[j]) for i,j in F.labels])
        V=np.array(vv,np.int64)
        # Exact range bound on all 788 weighted sums, allowing signed int64 to compute modulo 2^64 first.
        bound_terms=np.prod(np.max(np.abs(V),axis=0)[K-1].astype(object),axis=1)
        bounds=np.zeros(788,dtype=object);np.add.at(bounds,C[:,0],bound_terms[C[:,1]]*np.abs(C[:,2]).astype(object))
        bound=max(map(int,bounds));w=calc(K,C,V,0);actual=w
        if bound>=2**63:
            assert 2*bound<2**64*499979
            p=499979;assert int(np.max(np.bincount(C[:,0],weights=np.abs(C[:,2]))))*p<2**63
            mod=calc(K,C,V,p);unsigned=w.astype(np.uint64).astype(object)
            ex=unsigned+2**64*((mod-np.asarray(unsigned%p,np.int64))*pow(2**64,-1,p)%p).astype(object)
            ex=np.where(ex>2**63*p,ex-2**64*p,ex);assert int(abs(ex).max())<2**63
            actual=ex.astype(np.int64)
        assert np.all(np.max(np.abs(actual),axis=0).astype(object)<=bounds)
        if a in (0,54,540,2862):
            assert np.array_equal(calc(K,C,V,1009),actual%1009)
        check_stop();np.save(file,actual);n+=1
        if n==1 or n%10==0:print('basis rows through',a+54,'bound bits',bound.bit_length(),'cpu',round(process_time()-st,2),flush=True)
        if process_time()-st>z.cap:break
    return len(list(out.glob('raw-*.npy')))
def make_exact():
    out=COST/'single-site-raw-grid';files=sorted(out.glob('raw-*.npy'));assert len(files)==54
    T=[];vv=None;tic=process_time()
    for i,p in enumerate(files):
        check_stop();r=np.load(p);v=system(r[:,:-1],r[:,-1])
        if vv is None:vv=v[len(r):];nn=len(r)
        else:assert np.array_equal(vv,v[len(r):]) and len(r)==nn
        T.append(v[:len(r)])
        if i%10==0:print('projected',i+1,'cpu',round(process_time()-tic,2),flush=True)
    arr=np.vstack(T);file=COST/'single-site-exact-tensor.npz';check_stop()
    np.savez_compressed(file,tensor=arr.astype('S'),aux=vv.astype('S'))
    # Old four angular tensors recovered at independent ordinary input points, including repeated-frequency symmetrization.
    M,V=canonical();assert np.array_equal(vv,V);m=arr.reshape(DIMS+(376,));basis=bases(4);checked=0
    pcounts=list(product(*(range(n+1) for n in PAT)))
    for plane,ts in product(range(4),((1,-1,0,2,1,0),(0,1,1,0,-2,3),(-1,0,2,1,0,1))):
        u,v=basis[plane];waves=[tuple(map(int,u+t*v)) for t in ts];x=m
        for i,b in enumerate(waves):
            w=angular(i,b);assert all(Q(v).denominator==1 for v in w)
            x=np.tensordot(np.array([int(v) for v in w],dtype=object),x,axes=1)
        row=np.array([prod(t**j for t,j in zip(ts,k)) for k in pcounts],dtype=object)@M[plane]
        assert np.array_equal(x,row);checked+=1
    print('exact tensor',arr.shape,'checks',checked,'cpu',round(process_time()-tic,2),flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['raw','project']);p.add_argument('--cap',type=int,default=150)
    z=p.parse_args();check_stop();single_core()
    if z.mode=='raw':print('completed blocks',table(z),'of 54',flush=True)
    else:make_exact()
if __name__=='__main__':main()
