"""The order-four off-four-plane symbol as a simultaneously invariant polynomial on three normal axes."""
from four_pencil_allocation import *
from collections import Counter
from itertools import product
from math import comb
def harmonic(s):
    # Spin(5) harmonic tensors restricted to SO(3) x SO(2); the radial trace gives one copy for each pair.
    return [(p,q) for p in range(s+1) for q in range(-s+p,s-p+1,2)]
def sp4dim(a,b):return (a-b+1)*(a+b+3)*(a+2)*(b+1)//6
def cliff(i,j):
    sign=(-1)**(sum(bool(i&(1<<a)) and bool(j&(1<<b)) for a in range(3) for b in range(a+1)));return i^j,sign
def lie(s):
    # Close the Lie algebra in Cl(0,3) times the symmetric and skew s-by-s matrices.
    from flint import nmod_mat
    P=65521;m=s*s;basis={k:[] for k in range(8)}
    sym=[];sk=[]
    for i in range(s):
        for j in range(i,s):
            a=[0]*m;a[i*s+j]=a[j*s+i]=1;sym.append(a)
            if i!=j:b=a.copy();b[j*s+i]=-1;sk.append(b)
    def unit(x):return nmod_mat([x[j*s:(j+1)*s] for j in range(s)],P)
    def flat(x):return [int(y) for row in x.tolist() for y in row]
    # All bivectors follow by commuting with the identity on labels; the volume-skews follow by a third bracket.
    ident=unit([int(i==j) for i in range(s) for j in range(s)])
    for i,a in enumerate(sym):
        A=unit(a)
        for e in (1,2,4):
            basis[e].append(a)
            for f in (1,2,4):
                if e>=f:continue
                k,z=cliff(e,f);_,y=cliff(f,e);basis[k].append(flat(z*A*ident-y*ident*A))
        for b in sym[:i]:
            B=unit(b);basis[0].append(flat(B*A-A*B));k,z=cliff(3,4);_,y=cliff(4,3);basis[k].append(flat(z*B*A-y*A*B))
    ranks=[int(nmod_mat(v,P).rank()) if v else 0 for v in basis.values()]
    assert sum(ranks)==2*s*(2*s+1)
    return ranks
def run(save):
    src=ROOT/'horizontal-label-intervals.json';horizontal=load(src)['rows'];body=load(TRACK/'A0020-gale-rank.json')['rows'];native=load(TRACK/'A0020-angular-gale-rank.json')['rows']
    out=[]
    for n in (7,8,9):
        s=n-4
        ar=next(a for a in horizontal if a['n']==n);z=[(nu,b,L,U) for nu,b,L,U,*_ in ar['rows'] if U and sum(nu)-max(nu,default=0)>=4]
        assert z==[([2,2,2],[],1,1)],(n,z)
        for source in (body,native):
            S=[(j,m,mu,nu,U) for nn,j,m,mu,nu,old,_,U,c,t,I in source if nn==n and j>=4 and U and I]
            assert S==[(4,4,[4]*s,[2,2],1)]
        weights=harmonic(s);dim=sum(2*p+1 for p,q in weights);cauchy=sum(2*(a-b)+1 for a in range(s+1) for b in range(a+1));assert dim==sp4dim(s,s)==cauchy
        # Tensor of two symmetric harmonic irreps of SO(5); independent Weyl-dimension check.
        types=[(2*s-2*k-v,v) for k in range(s+1) for v in range(s-k+1)]
        assert sum(sp4dim(u+v,u-v) for u,v in types)==dim**2 and len(types)==(s+1)*(s+2)//2
        amp={};tr={}
        for ell in range(2*s+1):
            occ=[(p1,p2,q) for p1,q in weights for p2,r in weights if q==-r and abs(p1-p2)<=ell<=p1+p2]
            amp[ell]=len(occ);tr[ell]=sum(p1==p2 for p1,p2,q in occ)
        assert amp[0]==len(types) and tr[0]==len(types)
        native_cap=[(amp[l]+tr[l])//2 if l<=2*s else 0 for l in (2,4,6,8,10)]
        abs_cap=(amp[0]+1+s//2)//2
        assert abs_cap==sum(not v%2 for u,v in types)
        ranks=lie(s)
        out.append(dict(n=n,schur=[4]*s,clifford_graded_ranks=ranks,sp4_dimension=dim,absolute_connected=amp[0],absolute=abs_cap,native_connected=[amp.get(l,0) for l in (2,4,6,8,10)],native=native_cap,all_types=types))
        print(n,ranks,dim,abs_cap,native_cap,flush=True)
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,TRACK/'A0020-gale-rank.json',TRACK/'A0020-angular-gale-rank.json')},rows=out)
    if save:(ROOT/'gram-symplectic-bound.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
