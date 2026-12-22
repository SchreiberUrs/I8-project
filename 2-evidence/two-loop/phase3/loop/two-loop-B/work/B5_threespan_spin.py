"""First-jet four- and eight-degree Spin(3) equations on a three-span."""
from functools import cache
from itertools import combinations,product
import B5_threespan_first as T
from B5_fourspan_positive import S as old, projection
from B5_fourspan_casimir import scale
import B5_fourspan_extreme as E
P=E.P
g=(1,-1,1)
@cache
def modes(n):
    return [(sum(1<<j for j in ids),sum((1,-0,-1,-1,0,1)[j] for j in ids),sum(1 if j<3 else -1 for j in ids)) for ids in combinations(range(6),n)]
def masks(n,h):
    k=(n-2*h)//4
    if k<0:return []
    occ=(k+h,k+h,k,k);out=[]
    for a,b,c,d in product(*(modes(s) for s in occ)):
        if sum(x[1] for x in (a,b,c,d))!=3 or sum(x[2] for x in (a,b,c,d)):continue
        m=0
        for f,raw in enumerate((a,b,c,d)):
            for j in range(6):
                if raw[0]>>j&1:m|=1<<(4*j+f)
        out.append(m)
    return out
def apply(v,ops):
    out={}
    for m,x in v.items():
        for a,b,s in ops:
            q=E.move(m,a,b)
            if q:E.add(out,q[0],s*x*q[1])
    return out
def perm(v,fn):
    out={}
    for m,c in v.items():
        ids=[];s=1
        for j in range(24):
            if m>>j&1:
                i,a=fn(j);ids.append(i);s*=a
        s*=(-1)**sum(a>b for k,a in enumerate(ids) for b in ids[k+1:])
        E.add(out,sum(1<<j for j in ids),s*c)
    return out
def summ(x,y,a=1,b=1):
    z={}
    for v,s in ((x,a),(y,b)):
        for k,c in v.items():E.add(z,k,c*s)
    return z
def nuisance(n):
    ms=masks(n,1);ops=[[(4*j+f,4*j+f+1,1) for j in range(6)] for f in range(3)]
    ops+=[[(4*a+f,4*b+f,c) for a,b,c in ((0,1,1),(1,2,1),(4,3,-1),(5,4,-1)) for f in range(4)]]
    rows={}
    for i,m in enumerate(ms):
        for t,op in enumerate(ops):
            for k,c in apply({m:1},op).items():rows.setdefault((t,k),{})[i]=c
    vs=E.reduce(rows.values(),len(ms));out=[]
    for w in vs:
        v={ms[j]:c for j,c in w.items()};z=summ(v,perm(v,lambda j:(4*(j//4)+(j%4+2)%4,1)))
        out.append(z)
    print('nuisance',n,len(ms),len(vs),flush=True)
    return out
def heads():
    h=T.L.module(T.nu,T.nu)[0][1]
    chans=[((1,-1,-1),(0,1,2)),((-1,1,1),(2,0,1))]
    u=[T.change(h,*ch) for ch in chans]
    op=[(3+2-i,i,g[i]) for i in range(3)]
    ker=T.kernel(u,lambda x:T.gen(x,op))
    assert len(ker)==1;coeff=ker[0];print('shape211 line',coeff,flush=True)
    assert len(T.kernel(u,lambda x:T.gen(x,[(b,a,k) for a,b,k in op])))==1
    def make(z):
        v=perm(scale(z),lambda j:(4*(j%6)+j//6,1))
        out={}
        for h0,(eps,pi) in enumerate(chans):
            def mapping(j):
                i,f=divmod(j,4);r=i%3;side=i//3
                return 4*(pi[r]+3*(side^(eps[r]<0)))+f,(-1 if side and eps[r]<0 else 1)
            out=summ(out,perm(v,mapping),1,coeff[h0])
        # Invariance under both root rotations makes the diagonalizing symplectic frame change invisible.
        for ops in (op,[(b,a,k) for a,b,k in op]):
            assert not apply(out,[(4*a+f,4*b+f,s) for a,b,s in ops for f in range(4)])
        return out
    z6=old.highest(6,1)[0][0];z10=projection(old.highest(10,2)[0][1],10,3)
    return [make(z) for z in (z6,z10,old.dual(z10),old.dual(z6))]
def bparts(z):
    up={};down={}
    for i in range(3):
        for a,b in ((0,1),(2,3)):
            x=4*i+a;y=4*(2-i)+b
            u=(1<<x)|(1<<y);s=g[i]*(1 if x<y else -1)
            for m,c in z.items():
                if not m&u:E.add(up,m|u,c*s*old.R.sg(u,m))
                f=u<<12
                if m&f==f:E.add(down,m^f,c*s*old.R.sg(f,m^f))
    return up,down
def main():
    a=heads()
    for h in (6,10,14,18):
        b=nuisance(h)
        print('spin3 nuisance terms',h,list(map(len,b)),flush=True)
        if h==6:cols=[]
        cols+=[(h,False,x) for x in b]+[(h,True,a[(h-6)//4])]
        if h not in (10,18):continue
        outputs={}
        for i,(n,forbidden,w) in enumerate(cols):
            up,down=bparts(w)
            for ey,z in ((n+2,up),(n-2,down)):
                if ey>h-2 and h!=18:continue
                for k,d in z.items():outputs.setdefault(k,{})[i]=d
        ker=E.reduce(outputs.values(),len(cols))
        forbidden=[i for i,t in enumerate(cols) if t[1]]
        image=[{j:v[i] for j,i in enumerate(forbidden) if i in v} for v in ker]
        p={}
        for u in image:T.L.pivot(u,p)
        print('leading through',h,'cols',len(cols),'ker',len(ker),'forbidden image',len(p),p,flush=True)
if __name__=='__main__':main()
