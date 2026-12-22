"""Six-plus-three branching of the rank-three oscillator and the fourth-plane axial helicity selection."""
from three_plane_jet_fibres import *
from A0020_gale_terms import character
from time import monotonic
@cache
def kron(m,g,d):
    size=sum(m);t=sum(factorial(size)//zc(c)*character(m,c)*character(g,c)*character(d,c) for c in parts(size))
    assert t>=0 and t%factorial(size)==0;return t//factorial(size)
def kr(mu,lam,ell):
    a,b,c=lam;u,v,w=b-c,a-b,b+c
    # These SU(4) Dynkin weights interchange under c -> -c; both are included.
    g=(u+v+w,v+w,w,0);size=sum(mu);pad=size-sum(g)
    if pad<0 or pad%4:return 0
    sh=tuple(i+pad//4 for i in g if i+pad//4);s2=(size-2*ell)//2
    if s2<0 or (size-2*ell)%2:return 0
    d=tuple(t for t in (s2+2*ell,s2) if t);return kron(conjugate(mu),sh,d)
def allowed(lam,order):
    if order==4:return lam in ((2,0,0),(1,1,0))
    return lam in ((2,0,0),(2,2,0),(2,1,1),(2,1,-1),(1,1,0),(3,1,0))
def run(save):
    src=ROOT/'horizontal-label-intervals.json';raw=json.loads(src.read_bytes())['rows'];R=[]
    old=ROOT/'three-plane-jet-fibres.json';old9=next(v['rows'] for v in json.loads(old.read_bytes())['rows'] if v['n']==9)
    for ar in raw:
        n=ar['n']
        if n not in (8,9):continue
        s=n-4;rows=[(tuple(nu),tuple(b),L) for nu,b,L,U,*_ in ar['rows'] if len(nu)==4 and L];assert all(L==1 for nu,b,L in rows)
        bb=sorted(b for b in partitions_box(s,8) if sum(b)<=4*s and not sum(b)%2 and len(b)+sum(x>=2 for x in b)<=s)
        mu=sorted(m for m in partitions_box(s,8) if sum(m)<=4*s and not sum(m)%2);M=branching(s,mu,bb)
        use={b for nu,b,L in rows};degrees=(4,5);res=[];totals=Counter();signed=False
        # Maximal Cartan weight of a spatial two-plane in the spin oscillator is 2s.
        lams=[(a,b,c) for a in range(1,2*s+1) for b in range(min(a,2)+1) for c in range(-min(b,1),min(b,1)+1)]
        for lam in lams:
            a,b,c=lam;vec=int(a>=1>=b>=0>=abs(c));s2=int(a>=2>=b>=0>=abs(c));al=int(a>=1>=b>=1>=abs(c))
            if not(vec or s2 or al):continue
            # The vector of W4 occurs once in each of the allowed W5 source types.
            for ell in (2,4,6,8,10):
                vals=np.array([kr(m,lam,ell)+(kr(m,(a,b,-c),ell) if sum(m)<4*s else 0) for m in mu],np.int64)
                data=M.T@vals
                if not data.any():continue
                res.append([lam,ell,[[be,int(data[bb.index(be)])] for be in sorted(use) if data[bb.index(be)]]])
                for nu,be,L in rows:
                    j=sum(nu);oldcount=vec if j==4 else s2+al
                    u=int(data[bb.index(be)])*L
                    totals[j,be,ell,'full']+=u*oldcount;totals[j,be,ell,'axial']+=u*int(allowed(lam,j))
        if n==9:
            for nu,be,L,m,gr in old9:
                if (tuple(nu),tuple(be),1) not in rows:continue
                for ell,expected in zip((2,4,6,8,10),gr):assert totals[sum(nu),tuple(be),ell,'full']==expected,(n,nu,be,ell,expected,totals[sum(nu),tuple(be),ell,'full'])
        archive=[[j,be,l,totals[j,be,l,'full'],totals[j,be,l,'axial']] for nu,be,L in rows for j in [sum(nu)] for l in (2,4,6,8,10)]
        ts=[[ell,sum(v[3] for v in archive if v[2]==ell),sum(v[4] for v in archive if v[2]==ell)] for ell in (2,4,6,8,10)]
        print(n,ts,flush=True);R.append(dict(n=n,dimensions=ts,sectors=archive,spin_types=res))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,old,ROOT/'three_plane_jet_fibres.py',ref/'A0020_gale_terms.py')},arities=R)
    if save:(ROOT/'axial-spin-six.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
