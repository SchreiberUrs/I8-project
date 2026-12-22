"""Exact rational compact y/seven-z physical and missing projectors for the raised-high 3330 test."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as Q
from B7_3330_high import geometry
from flint import fmpq_mat as Mat
from B7_3330_high import geometry,words,wedge,star,np,W,Path,sha256,json
from B7_intrinsic_char import padded,physical
from B5_soft_clifford_modules import sg
om,_=geometry()
def rat(x):return Q(int(x.p),int(x.q))
def scale(v,c):return {k:c*x for k,x in v.items() if c*x}
def dot(a,b):return sum(v*b.get(k,0) for k,v in a.items())
def sparse(cols):return [[(int(k),str(v)) for k,v in sorted(c.items()) if v] for c in cols]
def embed(y,z=()):
    a=Counter(y)
    for i,v in enumerate(z):
        for m,c in v.items():a[256*(i+1)+m]+=c
    return {k:v for k,v in a.items() if v}
@cache
def omega_word(seq,m):
    w={m:1}
    for i in seq:w=wedge(om[i],w)
    return w
def cartan(k,d):
    ys=[]
    for seq in combinations_with_replacement(range(7),k-d):
        for m in words(d):
            z=[{} for i in range(7)]
            for i,n in Counter(seq).items():
                ss=list(seq);ss.remove(i);z[i]=scale(omega_word(tuple(ss),m),n)
            ys.append( embed(omega_word(seq,m),z) )
    return ys
@cache
def bottom():
    G=np.zeros((7,8,8),int)
    for i,s in enumerate(om):
        for a,b in combinations(range(8),2):
            G[i,a,b]=s.get((1<<a)+(1<<b),0);G[i,b,a]=-G[i,a,b]
    adj=[{(1<<a)+(1<<b):int((G[i]@G[j])[a,b]) for a,b in combinations(range(8),2) if (G[i]@G[j])[a,b]} for i,j in combinations(range(7),2)]
    Y=[wedge(f,b) for f in om for b in adj];ids=words(4)
    U=Mat([[int(v.get(m,0)) for v in Y] for m in ids])
    V,r=U.rref();js=[next(j for j in range(V.ncols()) if V[i,j]) for i in range(r)]
    assert r==42
    physical_cols=[]
    for j in js:
        y=Y[j];zs=[]
        for i,f in enumerate(om):
            z=Counter()
            for b in adj:
                c=-Q(dot(wedge(f,b),y),4)
                for m,s in b.items():z[m]+=c*s
            zs.append(z)
        physical_cols.append(embed(y,zs))
    return physical_cols

def states(k,w,d):
    return [256*(i+1)+m for i in range(-1,7 if w else 0)
            for m in (words(2*k-d-(2 if i>=0 else 0)) if 0<=2*k-d-(2 if i>=0 else 0)<=8 else [])]
@cache
def factor(k,w,d):
    idx=states(k,w,d);n=len(idx);p=physical(k,w,d)
    assert n==padded(k,w,d)
    if p==n:return 'missing',[],[]
    if not p:return 'physical',[],[]
    if w==1:
        if (k,d)==(3,2):which,cols='physical',bottom()
        else:which,cols='missing',cartan(k,d)
    else:
        assert k==3 and d==0
        which,cols='missing',[star(f) for f in om]
    assert len(cols)==(p if which=='physical' else n-p)
    G=Mat([[str(dot(a,b)) for b in cols] for a in cols]);I=G.inv()
    assert all(set(c)<=set(idx) for c in cols)
    inv=[{j:rat(I[i,j]) for j in range(len(cols)) if I[i,j]} for i in range(len(cols))]
    return which,cols,inv
def proj(k,w,d,v,physical_part=True):
    """Apply the selected exact projector; key 0..255 is y, 256*(i+1)+mask is z_i."""
    which,cols,inv=factor(k,w,d);t=[dot(v,c) for c in cols]
    out=Counter()
    for b,row in zip(cols,inv):
        x=sum(c*t[j] for j,c in row.items())
        if x:
            for m,c in b.items():out[m]+=x*c
    if (which=='physical')!=physical_part:
        for m,c in v.items():out[m]-=c
        out=scale(out,-1)
    return {m:c for m,c in out.items() if c}
def qmap(v,i,raise_):
    ans={}
    for key,c in v.items():
        m=key%256;h=1<<i
        if bool(m&h)!=raise_:
            t=m^h;ans[key^h]=c*sg(h,t if not raise_ else m)
    return ans
def qedges(k,w,d,i,v):
    """The one marked ordinary term, before its external Koszul sign."""
    return proj(k,w,d-1,qmap(proj(k,w,d,v,False),i,True))
def generate():
    rows={};checks=0
    for k,w,ds in [(3,1,[0,1,2]),(1,1,[0]),(3,0,[0])]:
        for d in ds:
            which,cs,inv=factor(k,w,d);idx=states(k,w,d)
            for c in cs:
                assert proj(k,w,d,c,which=='physical')==c
            # A physical image stays physical after exterior multiplication.
            # Equivalently a missing image stays missing under the transpose contraction.
            if which=='missing':
                for c in cs:
                    for i in range(8):
                        assert not proj(k,w,d+1,qmap(c,i,False))
                        checks+=1
            else:
                for c in cs:
                    for i in range(8):
                        assert not proj(k,w,d-1,qmap(c,i,True),False)
                        checks+=1
            rows[f'{k}/{w}/{d}']=dict(which=which,ambient=len(idx),physical=physical(k,w,d),basis=sparse(cs),inverse_gram=sparse(inv))
    p=W/'B7-3330-slot-projectors.json';p.write_text(json.dumps(dict(
        coordinate='key=mask in y; key=256*(i+1)+mask in compact z_i, 0<=i<7; normalized mask orthonormal',
        matrices=rows,literal_charge_checks=checks,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (
            Path(__file__),W/'B7_3330_high.py',W/'B7_intrinsic_char.py',W/'B7-3330-high.json')}),separators=(',',':'))+'\n')
    print(checks,rows.keys(),sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':generate()
