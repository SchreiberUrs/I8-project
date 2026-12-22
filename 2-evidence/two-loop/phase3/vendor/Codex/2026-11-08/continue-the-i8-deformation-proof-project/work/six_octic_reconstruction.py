"""Cartan octic projection at six waves from physical pair and triple cuts."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json,random
import six_cayley_reconstruction as c4
m=c4.m
def poles(l,t,u,seed):
    rnd=random.Random(seed);a=c4.vector_shift(t,u,rnd);chi=tuple(Q(v) for v in rnd.sample(range(-8,10),2))
    zs=[];out=[Q(0)]*7
    for i,j in combinations(range(6),2):
        h=m.br(l[i],l[j]);dh=a[i]*m.br(chi,l[j])+a[j]*m.br(l[i],chi);z=-h/dh
        if z in zs:raise ValueError
        zs.append(z);r=m.br(chi,l[j])/m.br(chi,l[i])
        ll=[m.add(b,m.scale(chi,z*d)) for b,d in zip(l,a)]
        keep=[k for k in range(6) if k not in (i,j)]
        ls=[ll[i]]+[ll[k] for k in keep];ts=[m.add(t[i],m.scale(t[j],r))]+[t[k] for k in keep]
        us=[u[i]+r*u[j]]+[u[k] for k in keep]
        pref=m.br(t[i],t[j])/(h*r*r)*c4.dot(us,c4.residual_vector(ls,ts))**8
        for order in range(3):out[order]+=pref*m.f5(ts,ls,order)
    for A in combinations(range(6),3):
        if 0 not in A:continue
        B=tuple(i for i in range(6) if i not in A);pairs=list(combinations(A,2))
        h=sum(m.s(l,t,i,j) for i,j in pairs)
        dh=sum((a[i]*m.br(chi,l[j])+a[j]*m.br(l[i],chi))*m.br(t[j],t[i]) for i,j in pairs)
        z=-h/dh
        if z in zs:raise ValueError
        zs.append(z)
        ll=[m.add(b,m.scale(chi,z*d)) for b,d in zip(l,a)]
        mat=[[sum(ll[k][i]*t[k][j] for k in A) for j in (0,1)] for i in (0,1)]
        col=tuple(row[0] for row in mat);tr=(Q(1),mat[0][1]/mat[0][0])
        assert all(mat[i][j]==col[i]*tr[j] for i in (0,1) for j in (0,1))
        pol=sum(u[i]*m.br(col,ll[i]) for i in A)**8
        fs=[];ps=[]
        for side,sg in [(A,-1),(B,1)]:
            ls=[ll[k] for k in side]+[m.scale(col,sg)];ts=[t[k] for k in side]+[tr]
            fs.append(m.f4(ls,ts,0))
            ps.append(m.s(ls,ts,0,1)*m.s(ls,ts,0,2)*m.s(ls,ts,0,3))
        unit=fs[0]*fs[1]*pol/h
        for j,v in enumerate((1,sum(ps),ps[0]**2+ps[1]**2,ps[0]*ps[1])):out[3+j]+=unit*v
    return out
def evaluate(l,t,u,seed):
    for j in range(100):
        try:return poles(l,t,u,seed+41*j)
        except (ZeroDivisionError,ValueError):pass
    raise ValueError('no regular octic deformation')
def main():
    out=[];norm=None
    for seed in range(131,153):
        try:l,t=m.frame(6,seed)
        except (ZeroDivisionError,ValueError):continue
        ds=c4.dual(l,t);u=c4.lincomb((2,-3,5,7),ds);v=c4.lincomb((-4,13,-7,11),ds)
        facts=[]
        for j in range(10):
            u0=c4.lincomb((1,j),(u,v))
            x=evaluate(l,t,u0,118);y=evaluate(l,t,u0,713)
            if norm is None:norm=-(x[0]-y[0])/(x[3]-y[3]);print('classical normalized sewing',norm,flush=True)
            vals=[x[o]+norm*x[o+3] for o in range(3)]+[norm*x[6]]
            ref=[y[o]+norm*y[o+3] for o in range(3)]+[norm*y[6]]
            if vals!=ref:print('difference components',[v-w==0 for v,w in zip(vals,ref)],flush=True)
            assert vals==ref
            facts.append(vals)
        from math import comb
        assert all(not sum((-1)**j*comb(9,j)*line[k] for j,line in enumerate(facts)) for k in range(4))
        out.append(dict(seed=seed,values=[[str(w) for w in v0] for v0 in facts]))
        if len(out)==3:break
    assert len(out)==3
    print('exact independent c and lambda^2 octics',len(out),'frames, 10 polarizations per frame',flush=True)
    (Path(__file__).parent/'six-octic-reconstruction.json').write_text(json.dumps(dict(classical_sewing=str(norm),frames=out),indent=1))
if __name__=='__main__':main()
