"""Degree-minus-22 simultaneous ultraviolet numerator of the complete routed nine-form ghost sector."""
import argparse
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
from time import perf_counter

from B8_nine_plane_d9 import fmpz_mat as M
from B18_flags import publish
from B18_replay import check_controls
from B19_lower_ghost import prep,kin,close
from B19_upper_pairs import add,sc,slash


def matrix(v):
    return M(slash(v).tolist())


def inputs(base,sgn,sums):
    a=kin(base);g=matrix(base);cs=[];bs=[];gs=[]
    for p in sums:
        v=sc(sgn,p);c=kin(v);b=kin(add(base,v))-a-c
        assert kin(add(base,sc(2,v)))==a+2*b+4*c
        cs.append(c);bs.append(b);gs.append(matrix(v))
    return a,g,bs,cs,gs


def layers(base,sgn,sums,flux,reverse,J):
    a,g,bs,cs,gs=inputs(base,sgn,sums);n=len(flux);Z=M(32,32)
    old={0:[g]+[Z]*J}
    yield old
    for k in range(1,n+1):
        nxt={}
        for m in range(1,1<<n):
            if m.bit_count()!=k:continue
            if not m%32:check_controls()
            bits=[(i,m^(1<<i)) for i in range(n) if m>>i&1]
            Y=[];z=[]
            for j in range(J+1):
                s=M(32,32)
                for i,q in bits:
                    x=old[q][j]
                    if not x.is_zero():s+=x*flux[i] if reverse else flux[i]*x
                Y.append(s)
                if reverse:
                    h=s*g
                    if j:h+=(Y[j-1]*gs[m])*a
                else:
                    h=g*s
                    if j:h+=(gs[m]*Y[j-1])*a
                if j:h-=z[j-1]*bs[m]
                if j>1:h-=z[j-2]*(a*cs[m])
                z.append(h)
            nxt[m]=z
        old=nxt
        yield old


def literal(base,sgn,index,sums,flux,rev,J):
    # Rebuild a fixed ordering's polynomial numerator and scalar product of denominators.
    a,g,bs,cs,gs=inputs(base,sgn,sums)
    q=0;num=[g];den=[a]
    for i in index:
        q|=1<<i
        pn=[]
        for j in range(min(J,len(num))+1):
            x=M(32,32)
            if j<len(num):x=num[j]*flux[i]*g if rev else g*flux[i]*num[j]
            if j:x+=num[j-1]*flux[i]*gs[q] if rev else gs[q]*flux[i]*num[j-1]
            pn.append(x)
        num=pn
        poly=[0]*min(J+1,len(den)+2)
        for j,x in enumerate(den):
            for u,y in enumerate((a,bs[q],cs[q])):
                if j+u<=J:poly[j+u]+=x*y
        den=poly
    result=[]
    for j in range(J+1):
        den0=a**(len(index)+1)
        x=(num[j] if j<len(num) else M(32,32))*a**j
        for h in range(1,min(j+1,len(den))):
            w=result[j-h]*(den[h]*a**h)
            entries=w.entries()
            assert all(v%den0==0 for v in entries)
            x-=M(32,32,[v//den0 for v in entries])
        result.append(x)
    return result


def run(J=11):
    from B19_price import b
    start=perf_counter();ps,waves,sums,flux,charges=prep();n=len(ps);full=(1<<n)-1
    old=b('B19-lower-ghost');left,right=map(tuple,old['routings']);rad=tuple(old['exchange'])
    a,b0=kin(left),kin(right);sew,unused,nz=close(rad)
    packet={};checks=0
    for k,layer in enumerate(layers(left,1,sums,flux,False,J)):
        packet.update(layer)
        if k in (2,3):
            ix=(0,2) if k==2 else (0,2,6);m=sum(1<<i for i in ix)
            lit=[M(32,32) for _ in range(J+1)]
            for p in permutations(ix):
                for j,x in enumerate(literal(left,1,p,sums,flux,False,J)):lit[j]+=x
            assert all(u==v for u,v in zip(lit,layer[m]));checks+=1
        print('forward layer',k,round(perf_counter()-start,2),flush=True)
    totals=[Q() for _ in range(n+1)];nonzero=[0]*(n+1);lits=[]
    for k,layer in enumerate(layers(right,-1,sums,flux,True,J)):
        check_controls()
        if k==2:
            ix=(1,3);mask=sum(1<<i for i in ix)
            lit=[M(32,32) for _ in range(J+1)]
            for p in permutations(ix):
                for j,x in enumerate(literal(right,-1,p,sums,flux,True,J)):lit[j]+=x
            assert all(u==v for u,v in zip(lit,layer[mask]));checks+=1
        for m,v in layer.items():
            q=full^m;L=packet.pop(q);deg=n-k;z=Q()
            for j in range(J+1):
                if L[j].is_zero() or v[J-j].is_zero():continue
                den=a**(deg+1+j)*b0**(k+1+J-j)
                w=int(sew(L[j],v[J-j]))
                z+=Q(w,den)
                if w and len(lits)<3 and 0<j<J and j not in [p[1] for p in lits]:
                    s=0
                    for aa,bb in unused:
                        h=aa*v[J-j]*bb*L[j];s+=sum(int(h[i,i]) for i in range(32))
                    assert s==w;lits.append([q,j,str(Q(w,den))])
            totals[deg]+=z
            nonzero[deg]+=bool(z)
        print('reverse/sew layer',k,round(perf_counter()-start,2),flush=True)
    assert not packet and sum(totals) and len(lits)==3
    norm=Q(old['normalization']);uv=norm*sum(totals)
    # 11 ghost slashes, 2 exchange flux momenta, 12 quadratic denominators and
    # J additional inverse powers from the expansion at fixed external fluxes.
    hom=n+2+2-2*(n+3)-J
    assert hom==-22 and n+J==20
    return dict(ordered_routings=(n+1)*factorial(n),external_strength_momenta=n,external_Taylor_order=J,
                total_external_degree=n+J,simultaneous_loop_homogeneity=hom,
                forward_recursive_matrices=(J+1)*(1<<n),reverse_recursive_matrices=(J+1)*(1<<n),
                independently_multiplied_arc_polynomials=checks,complete_virtual_index_checks=lits,
                raw_by_first_arc_length=list(map(str,totals)),nonzero_splits_by_first_arc_length=nonzero,
                common_flux_and_exchange_normalization=str(norm),routed_UV_coefficient=str(uv),
                scope='Complete local simultaneous UV Taylor integrand for this charged ghost family at the two specified rays, before its angular integral and matched proper-face prescription.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=run();publish('B19-ghost-uv.json',z,v.verify);print(z['routed_UV_coefficient'])
