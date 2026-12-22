"""Full external-state order-two six-point wave on the dense four-plane chart.

Return two coefficient dictionaries (seed c, then exchange lambda^2) in the
16 residual Grassmann generators. Multiply by the standard delta^16 Q.
Nonpole inputs have independent first two spinors in each chirality.
"""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import comb
import json,numpy as np
import six_four_plane_contact as S
m=S.m;c4=S.c4;H=S.H;F=S.F;B=S.B
def dualbasis(l,t):
    anti=c4.dual(l,t);src=c4.dual(t,l)
    u=c4.lincomb((2,-3,5,7),anti);v=c4.lincomb((-4,13,-7,11),anti)
    ids=(0,1,2,3);com=(4,5)
    def minor(ids):
        mat=[*zip(*t),u,v];return sum(H.parity(q)*S.prod(mat[i][ids[j]] for i,j in enumerate(q)) for q in permutations(range(4)))
    valid=next((s for s in combinations(range(6),4) if minor(s) and m.br(*(l[j] for j in range(6) if j not in s))),None)
    if valid is None:raise ValueError('dependent chosen covectors')
    ids=valid;com=tuple(j for j in range(6) if j not in ids);w=-H.parity(ids+com)*m.br(l[com[0]],l[com[1]])/minor(ids)
    v=m.scale(v,w)
    assert minor(ids)==-H.parity(ids+com)*m.br(l[com[0]],l[com[1]])
    for x,y in combinations(src,2):
        a,b,c,d=c4.dot(u,x),c4.dot(u,y),c4.dot(v,x),c4.dot(v,y);det=a*d-b*c
        if det:
            e=c4.lincomb((d/det,-c/det),(x,y));f=c4.lincomb((-b/det,a/det),(x,y))
            assert [c4.dot(w,r) for w in (u,v) for r in (e,f)]==[1,0,0,1]
            return u,v,e,f
    raise ValueError('dependent quotient frame')
def ordinary_star(poly):
    return {65535^k:H.parity(tuple(i for i in range(16) if k>>i&1)+tuple(i for i in range(16) if not (k>>i&1)))*x for k,x in poly.items()}
def powers(l,t,u,v,anti_only=False):
    vals=[];ts=[]
    for z in range(11,88):
        w=c4.lincomb((1,z),(u,v))
        try:
            cay=c4.evaluate(l,t,w,713)
            octic=None if anti_only else S.O.evaluate(l,t,w,118)
        except ValueError:continue
        vals.append([cay] if anti_only else [cay,octic[2]-2*octic[5],-2*octic[6]])
        ts.append(z)
        if len(ts)==(5 if anti_only else 9):break
    if len(ts)!=(5 if anti_only else 9):raise ValueError('singular shifts or external frame')
    co=S.iv(ts)@np.array(vals,dtype=object)
    if not anti_only:assert not any(co[5:,0])
    def one(k,col):
        return B.summed((Q(co[j,col],comb(k,j)),x) for j,x in enumerate(B.basis(k,0,0)))
    return [one(4,0)] if anti_only else [one(4,0),one(8,1),one(8,2)]
def body(l,t,physical_frame=None):
    l=[tuple(map(Q,v)) for v in l];t=[tuple(map(Q,v)) for v in t]
    assert all(not sum(p[a]*q[b] for p,q in zip(l,t)) for a in range(2) for b in range(2))
    u,v,e,f=physical_frame or dualbasis(l,t)
    c,cs,ls=powers(l,t,u,v);other,=powers(t,l,e,f,True)
    v0=m.safe(l,t,2,m.f5,178);v16=m.safe(t,l,2,m.f5,294)
    x=[];y=[]
    for i,j,k in H.tri:
        weights=[m.br(t[j],t[k]),m.br(t[k],t[i]),m.br(t[i],t[j])]
        x.append(sum(a*u[b] for a,b in zip(weights,(i,j,k))));y.append(sum(a*v[b] for a,b in zip(weights,(i,j,k))))
    u2=[m.br(t[i],t[j]) for i,j in F.minors[2]]
    u4=[H.parity(pairs+comp)*m.br(l[comp[0]],l[comp[1]]) for pairs in F.minors[4] for comp in [tuple(i for i in range(6) if i not in pairs)]]
    shapes=json.loads((S.ROOT/'six-lower-contact-14.json').read_text())['shapes']
    coeff=list(map(Q,json.loads((S.ROOT/'six-four-plane-solution.json').read_text())['contact_per_c']))
    cts=S.columns(shapes,*[np.array(z,dtype=object) for z in (x,y,u2,u4)])
    seed=B.summed([(1,{0:v0}),(1,{65535:v16}),(Q(1,4),c),(-1,cs),(Q(1,4),ordinary_star(other)),*zip(coeff,cts)])
    return seed,{k:-a for k,a in ls.items()},(u,v,e,f)
def change(poly,mat):
    # Transform each residual vector (alpha,beta) to mat @ (alpha,beta).
    out={}
    for mask,z in poly.items():
        terms={0:z}
        for i in range(16):
            if mask>>i&1:
                col=i//8;g=i%8
                terms=B.wedge(terms,{1<<g:mat[0][col],1<<(8+g):mat[1][col]})
        for k,a in terms.items():B.add(out,k,a)
    return out
def checks():
    rec=[]
    for seed in (135,137,139,142,145,306,739):
        try:l,t=m.frame(6,seed);s,x,(u,v,e,f)=body(l,t)
        except (ZeroDivisionError,ValueError):continue
        new=(c4.lincomb((1,2),(u,v)),c4.lincomb((1,3),(u,v)),
             c4.lincomb((3,-1),(e,f)),c4.lincomb((-2,1),(e,f)))
        ss,xx,_=body(l,t,new)
        assert change(s,((1,2),(1,3)))==ss and change(x,((1,2),(1,3)))==xx
        perm=(5,3,1,0,2,4)
        # Odd label permutation changes the normalized determinant of the dual frame.
        sg=H.parity(perm)
        def per(w):return [w[i] for i in perm]
        frm=(per(u),m.scale(per(v),sg),per(e),m.scale(per(f),sg))
        ss,xx,_=body(per(l),per(t),frm)
        assert change(s,((1,0),(0,sg)))==ss and change(x,((1,0),(0,sg)))==xx
        rec.append(dict(seed=seed,seed_components=len(s),exchange_components=len(x),bose_sign=sg))
        if len(rec)==2:break
    assert len(rec)==2
    # Exact physical enhancement on independent three-plane frames.
    fs=json.loads((S.ROOT/'radial-flag-injection.json').read_text())['frames'][6:]
    hard=[]
    for i,fr in enumerate(fs):
        try:
            l,t,u,v,*_=S.frame(fr);signs=list(map(int,H.sgn));e=[d*a for d,a in zip(signs,v)];f=[d*a for d,a in zip(signs,u)]
            s,x,_=body(l,t,(u,v,e,f))
        except (ZeroDivisionError,ValueError):continue
        d1=B.broken(s);d2=B.broken(x)
        assert not B.summed([(3,d1),(10,d2)])
        hard.append(i+6)
        if len(hard)==3:break
    assert len(hard)==3
    print('generic four-plane coordinates and Bose checks',rec,'independent Spin8 frames',hard,flush=True)
    (S.ROOT/'six-four-plane-evaluator-controls.json').write_text(json.dumps(dict(generic=rec,extra_hard_frames=hard),indent=1))
if __name__=='__main__':checks()
