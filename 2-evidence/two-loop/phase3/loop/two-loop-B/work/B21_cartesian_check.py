"""Independent unspecialized Cartesian contractions and signed pole interpolation on the limiting site."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations,permutations
from math import prod
from pathlib import Path
from struct import Struct
import gzip
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_kernels import C4,EYE,dC,free
from B21_mixed import OPEN as MIX
from B21_spin import OPEN as SPIN
from B21_fermion import flat
from B21_hessian import dual,dualform
from B21_three_periods import simplex,parameters
from A0022_boson_tree import deriv
from A0022_compiled_maxwell import cs
from A0012_physical_kernels import M3,IX3,M4,IX4,C3
from flint import fmpq,fmpq_mat,fmpz_mat

I=Struct('<i');E=[tuple(int(i==j) for i in range(11)) for j in range(11)]
ROUTE=(2,-1,0,2,1,1,2,0,-1,0,0)
def add(*xs):return tuple(map(sum,zip(*xs)))
def scale(z,x):return tuple(z*t for t in x)


def read_chosen(path,sizes,wanted):
    data=memoryview(gzip.decompress(path.read_bytes()));at=0;out={}
    def number(keep):
        nonlocal at
        n=I.unpack_from(data,at)[0];at+=4
        val=int.from_bytes(data[at:at+n],'little',signed=True) if keep else 0
        at+=n;return val
    for k,size in enumerate(sizes):
        keep=k in wanted;den=number(keep);rows=[]
        for i in range(size):
            n=I.unpack_from(data,at)[0];at+=4;r={}
            for j in range(n):
                col=I.unpack_from(data,at)[0];at+=4;v=number(keep)
                if keep:r[col]=v
            if keep:rows.append(r)
        if keep:out[k]=(den,rows)
    assert at==len(data);return out


def spin_axes(A,B):
    C,g,S,lower=free();_,R,_=flat()
    cols=defaultdict(list)
    for j,row in enumerate(B):
        for i,v in row.items():cols[i].append((j,v))
    result=defaultdict(dict)
    for l,rs in enumerate(R):
        rs=rs.tocsr()
        for i,row in enumerate(A):
            out=defaultdict(int)
            for a,v in row.items():
                p,q=rs.indptr[a:a+2]
                for b,w in zip(rs.indices[p:q],rs.data[p:q]):
                    for jj,n in cols[b]:out[jj]+=v*int(w)*n
            for j,w in out.items():
                if w:result[i,j][l]=w
    return result


def lower_complex(F,k):
    # Literal lower-coordinate CS Euler derivative at incoming k; both C metrics cancel the index conversions.
    kl=[k[i] for i in dual]
    out={}
    for j,m in enumerate(M3):
        for bit,z in cs(F,deriv(kl,{m:1})).items():
            if z:out[IX3[bit],j]=int(z)
    return out


def CS_evaluator(site,v,m,A,B):
    den0,L=A;den1,R=B;spin=spin_axes(L,R)
    data=site['currents'][v-1]['curvature_four_form'];den=1
    from math import lcm
    den=lcm(*(F(z).denominator for z in data.values()));flux={int(k):int(F(v)*den) for k,v in data.items()}
    p=add(site['momenta'][7],*[site['momenta'][i] for i in range(7) if m>>i&1])
    P=scale(-1,tuple(sum(site['momenta'][i][j] for i in range(7) if v>>i&1) for j in range(11)))
    def cut(f,x):
        a=C4[f]
        return [(IX3[M4[f]^(1<<i)],(-1)**j*x[i]) for j,i in enumerate(a) if x[i]]
    @cache
    def value(k):
        y=add(k,P);r=add(k,p);H=lower_complex(flux,y)
        xx={i:cut(i,k) for i,j in spin};yy={j:cut(j,y) for i,j in spin}
        u=0
        for (i,j),c in spin.items():
            z=sum(r[l]*w for l,w in c.items())
            if z:u+=z*sum(a*b*H.get((s,t),0) for s,a in xx[i] for t,b in yy[j])
        return F(u,den*den0*den1)
    return value,p,P


def independently_integrated(site,A,B):
    v,m=32,14;f,p,P=CS_evaluator(site,v,m,A,B);out=[]
    for h,d in ((1,2),(2,0)):
        xs=[(a,b) for a in range(d+1) for b in range(d+1-a)]
        yy=[]
        for a,b in xs:
            q=add(scale(-a,p),scale(-b,P),E[4]);literal=f(q)
            if h==1:yy.append(literal);continue
            val=F()
            for j in range(4):
                k=dual[j]
                val+=sum(s*t*f(add(q,scale(s,E[j]),scale(t,E[k]))) for s in (-1,1) for t in (-1,1))/4
            val+=(f(add(q,E[10]))+f(add(q,scale(-1,E[10])))-2*literal)/4
            # Three e4 and one e9 can be distinguished by odd reflection of the e9 coefficient.
            val+=F(9,8)*(f(add(q,E[9]))-f(add(q,scale(-1,E[9]))))
            yy.append(val)
        mat=fmpq_mat([[a**i*b**j for i,j in xs] for a,b in xs])
        c=mat.solve(fmpq_mat([[str(z)] for z in yy]))
        A0,B0,U0=parameters(p,P)
        out.append(sum(F(str(c[row,0]))*simplex(h,i,j,A0,B0,U0) for row,(i,j) in enumerate(xs)))
    filename=WORK/'B21-outer'/('v%03d.txt.gz'%v)
    values=[F(int(r[4]),int(r[5])) for line in gzip.decompress(filename.read_bytes()).splitlines()
            if (r:=line.split()) and tuple(map(int,r[:4]))==(v,m,0,1)]
    assert values==[sum(out)] and values[0],(values,out)
    return dict(mask=v,spinor7_mask=m,single_and_double_Wick_terms=list(map(str,out)),total=str(sum(out)),direct_Cartesian_queries=f.cache_info().misses)


def dense(rows,cols):
    a=[0]*(len(rows)*cols)
    for i,row in enumerate(rows):
        for j,z in row.items():a[i*cols+j]=z
    return fmpz_mat(len(rows),cols,a)


def kinetic(t,k):
    a=[{} for _ in range(352)]
    for ix,axes in enumerate(C3):
        for i,p,b in permutations(axes):
            w=k[p]*(-1)**((i>p)+(i>b)+(p>b))
            if w:
                for s in range(32):
                    r=a[32*i+s]
                    for j,z in t[32*ix+s].items():r[32*b+j]=r.get(32*b+j,0)+w*z
    return dense(a,352)


def direct_central(inputs,mats,rs):
    C=free()[0].tocsr();R=flat()[1];raw=[]
    for v,m,want in inputs:
        site=json.loads((WORK/'B21-site.json').read_bytes());ps=site['momenta'];left=mats[m];right=mats[128+(127^m^v)]
        p=add(ps[7],*[ps[i] for i in range(7) if m>>i&1]);P=add(p,*[ps[i] for i in range(7) if v>>i&1])
        def go(A,B,k,r,s):
            ad,al=A;bd,bl=B
            r1=sum((x*g for x,g in zip(r,R) if x),0*R[0]);r2=sum((x*g for x,g in zip(s,R) if x),0*R[0])
            d=fmpz_mat(dC(k).T.toarray().tolist());L=(d*dense(al,352))*fmpz_mat(r1.toarray().tolist())
            Y=(fmpz_mat(C.toarray().tolist())*(d*dense(bl,352)))*fmpz_mat(r2.toarray().tolist());ys=Y.entries()
            cd,cc=rs[2*v];td,tt=rs[2*v+1]
            vals=[]
            for h,den in ((kinetic(tt,r),td),(dense(cc,352),cd)):
                z=L*h.transpose();vals.append(F(int(sum(a*b for a,b in zip(z.entries(),ys))),ad*bd*den))
            return vals
        r=add(ROUTE,p);s=add(ROUTE,P);vals=go(left,right,ROUTE,r,s)
        rev=go(right,left,scale(-1,ROUTE),scale(-1,s),scale(-1,r))
        assert vals==want and sum(rev)==-sum(vals),(v,m,vals,want,rev)
        raw.append([v,m,*map(str,vals),str(sum(rev))])
    return raw


def main(verify):
    tic=perf_counter();site=json.loads((WORK/'B21-site.json').read_bytes());probes=[]
    for v,m in ((32,7),(97,2),(127,0),(8,3)):
        shard=WORK/'B21-center'/('v%03d.txt.gz'%v)
        if not shard.is_file():continue
        val=[]
        for z in gzip.decompress(shard.read_bytes()).splitlines():
            a=list(map(int,z.split()))
            if a[1]==m:assert a[6];val.append(F(a[7],a[8]))
        probes.append((v,m,val))
    assert len(probes)==4
    active={(32,14),*((a,b) for a,b,_ in probes)}
    mats=read_chosen(MIX,[330]*256,{q for v,m in active for q in (m,128+(127^v^m))})
    rs=read_chosen(SPIN,[352,165*32]*128,{2*v+j for v,m,_ in probes for j in (0,1)})
    prep=perf_counter();g=independently_integrated(site,mats[14],mats[128+(127^32^14)]);tc=perf_counter()
    raw=direct_central(probes,mats,rs)
    res=dict(exterior_CS=g,central_forward_and_reverse_kinetic_and_constant=raw,
        method='Literal lower-coordinate Chern-Simons Euler action, Pauli and RS contractions at integer vectors. First and fourth plane derivatives are extracted by signed evaluations and exact polynomial interpolation in the two mean parameters, independently of the native coordinate moment atlas. The middle-path controls multiply the full 352-dimensional affine Hessian and both propagators directly and reverse each route.')
    print(record('cartesian-three-check',res,verify),flush=True)
    timing('cartesian-three-check',dict(read_seconds=prep-tic,exterior_interpolated_loop_seconds=tc-prep,central_direct_sews_seconds=perf_counter()-tc,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
