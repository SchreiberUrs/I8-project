"""Stationary five-dimensional local cubic and its genuine opposite-normal derivative.
Tensor-product signs are retained when rearranging the two active legs."""
from A0011_cubic_fold import fuse,rotate,compose,Counter,sparse,GEN,op
from A0011_normal_root_map import Q,np,align,parts,rev,little,vol,du,O,physical,rays,central,data,Scalars,momentum,pf
from A0011_higher_blocks import red,P
from functools import cache
from itertools import product
from math import prod
def tuple2(M):return tuple(tuple(red(x) for x in row) for row in M)
@cache
def sl(m,g):
    ls=[]
    for f in range(4):
        a=m>>(2*f)&3
        ls.append([(a,1)] if a in (0,3) else [(i,c) for i,c in zip((1,2),g[a-1]) if c])
    return {sum(a<<(2*f) for f,(a,c) in enumerate(seq)):prod(c for a,c in seq)%P for seq in product(*ls)}
@cache
def derivative(m,K):
    z=Counter()
    for coeff,g in zip((K[0][1],K[1][0],K[0][0]),GEN):
        if not coeff:continue
        for s,v in op(m,g).items():z[s]+=coeff*red(v)
    return {s:v%P for s,v in z.items() if v%P}
def sign(ids):return (-1)**sum(a>b for i,a in enumerate(ids) for b in ids[i+1:])
@cache
def joint(a,b):
    idx=[4*f+2*i+k for k,m in enumerate((a,b)) for f in range(4) for i in (0,1) if m>>(2*f+i)&1]
    return sum(1<<i for i in idx),sign(idx)
def push(c,z,d=1):
    for k,x in z.items():c[k]+=d*x
def mp(c):return {k:x%P for k,x in c.items() if x%P}
def node(j,i,sc,th,ud):
    plus,minus,z=physical(j,i,sc,th,ud);gs,C,tri=align(plus[j],plus[i])
    gm,Cm,other=align(minus[j],minus[i]);s,a,b=tri;sm=O.T@other[0]
    ix=next(k for k,x in enumerate(sm) if du(x).a);kap=vol(s,a,b)[ix]/sm[ix];scalar=-kap*kap
    rest=[k for k in range(7) if k not in (j,i)]
    D=[C,*[plus[k] for k in rest]];L=np.column_stack([parts(x)[0] for x in D])
    rg=[tuple2(-little(*parts(x))) for x in D]
    Ks=[tuple2(rev(parts(g)[0])@parts(g)[1]) for g in gs];gg=[tuple2(parts(g)[0]) for g in gs]
    src,base=data(rays(),central.XI,sc,0,Q(0),Scalars);m0=pf(momentum(base[j])+momentum(base[i]))
    @cache
    def root(a,b):
        v=Counter();w=Counter()
        for a0,c in sl(a,gg[0]).items():
            for b0,d in sl(b,gg[1]).items():
                def glue(x,y):
                    h,sg=joint(x,y);return {z:sg*q for z,q in fuse(h).items()}
                g=glue(a0,b0);val=c*d%P;push(v,g,val)
                for x,q in derivative(a0,Ks[0]).items():push(w,glue(x,b0),q*val)
                for y,q in derivative(b0,Ks[1]).items():push(w,glue(a0,y),q*val)
                for x,q in g.items():push(w,derivative(x,rg[0]),q*val)
        return mp(v),mp(w)
    # Actual geometric +sigma; B7 z_perp will use a minus sign.
    return L,root,rg[1:],red(du(scalar).a/m0),red(du(scalar).b/m0),z
def rawlegs(key):
    soft=[sum(((key>>(8*f+2*j))&3)<<(2*f) for f in range(4)) for j in range(4)]
    return (85,85,170,*soft)
def orderphase(legs,order):
    # Take the incoming species-major, leg-major (within each species) raw exterior
    # to leg-major order, optionally moving the two members of a cut to the front.
    return sign([2*(len(legs)*f+k)+b for k in order for f in range(4) for b in (0,1) if legs[k]>>(2*f+b)&1])
def species(legs):
    return tuple(sum((m>>(2*f)&3)<<(2*k) for k,m in enumerate(legs)) for f in range(4))
def aggregate(rows,j,i,sc,th,ud):
    L,root,g,cf,dcf,z=node(j,i,sc,th,ud);rest=[k for k in range(7) if k not in (j,i)]
    @cache
    def expand(legs):
        w0,w1=root(legs[j],legs[i]);extra=tuple(legs[k] for k in rest);sg=orderphase(legs,(j,i,*rest));a=Counter();b=Counter()
        for k,c in w0.items():
            v=(k,*extra);a[v]+=sg*c
            for h,m in enumerate(extra):
                for u,val in derivative(m,g[h]).items():
                    tgt=list(v);tgt[h+1]=u;b[tuple(tgt)]+=sg*c*val
        for k,c in w1.items():b[k,*extra]+=sg*c
        return mp(a),mp(b)
    a=Counter();b=Counter()
    for key,v in rows.items():
        x,y=expand(rawlegs(key));push(a,x,v);push(b,y,v)
    def back(z):
        out=Counter()
        for legs,c in mp(z).items():
            sp=species(legs);sizes=[k.bit_count() for k in sp]
            if len(set(sizes))!=1 or not 4<=sizes[0]<=8:continue
            out[sp]+=c*orderphase(legs,range(6))
        return mp(out)
    a,b=back(a),back(b);result=Counter()
    push(result,b,cf);push(result,a,dcf)
    return L,{k:cf*v%P for k,v in a.items()},mp(result)

