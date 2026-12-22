"""Resolve the four-plane Schur fibres and three-plane spherical traces over common O(n-4) types."""
from ordinary_site_bounds import *
from A0022_three_spherical import pairs
from A0022_three_parity import coefficients
from A0022_orthogonal import hroots
from flint import nmod_mat
from random import Random
def run(save):
    files=[ref/nm for nm in ('A0022_three_spherical.py','A0022_three_parity.py','A0022_orthogonal.py','A0021-lowrank.json','A0022-three-parity.json')]
    raws=json.loads(files[3].read_bytes())['rows'];sps=json.loads(files[4].read_bytes())['rows'];out=[]
    for n in range(4,10):
        s=n-4;old=[v for v in sps[str(n)]['spherical_and_twined'] if not v[0]%2]
        mu=sorted({tuple(x[2]) for x in raws if x[0]==n})
        bb=sorted(v for v in partitions_box(s,8) if not sum(v)%2 and sum(v)<=4*s and len(v)+sum(h>=2 for h in v)<=s)
        pair=[pairs(s,a,b) for a,b,*_ in old];co=coefficients(s,[v[:3] for v in old])
        shape=sorted({a for row in pair for xy in row for a in xy}|set(mu));size=len(bb);labels=[crossed(n,(12,12)+b) for b in bb]
        def solve(p):
            rng=Random(n+398);A=[];R=[]
            for j in range(2*size+10):
                eig=[1,-1] if s and not s%2 and j%2 else ([1] if s%2 else [])
                while len(eig)<s:
                    x=rng.randint(2,p-2);eig.extend([x,pow(x,-1,p)])
                h=hroots(eig,s+10,p);tab={a:schur(a,h,False,p) for a in shape}
                E=[1]+[0]*s
                for x in eig:
                    for k in range(s,0,-1):E[k]=(E[k]+x*x*E[k-1])%p
                A.append([schur(b,h,True,p) for b in bb])
                R.append([tab[x] for x in mu]+[sum(v*tab[a]*tab[b] for (a,b),v in d.items())%p for d in pair]+[sum(v*prod(E[k] for k in a) for a,v in d.items())%p for d in co])
            M=nmod_mat(A,p);Y=nmod_mat(R,p);RR,r=M.transpose().rref();assert r==size
            pivot=[next(j for j in range(RR.ncols()) if RR[i,j]) for i in range(r)]
            sol=nmod_mat([A[i] for i in pivot],p).solve(nmod_mat([R[i] for i in pivot],p));assert M*sol==Y
            return [[(int(sol[i,j])+p//2)%p-p//2 for i in range(size)] for j in range(sol.ncols())]
        S=solve(1000000007);T=solve(1000003);assert all((x-y)%1000003==0 for aa,bb0 in zip(S,T) for x,y in zip(aa,bb0))
        h=hroots([1]*s,s+10,1000000007);d=[schur(b,h,True,0) for b in bb]
        rows=[]
        for z,v in zip(mu,S):
            assert min(v)>=0 and sum(x*y for x,y in zip(d,v))==schur(z,h,False,0)
            rows.append([z,v])
        orth=[]
        for q,(a,b,total,tr,oldcap) in enumerate(old):
            u=S[len(mu)+q];v=S[len(mu)+len(old)+q]
            assert all(i>=abs(j) and not (i-j)%2 for i,j in zip(u,v))
            assert sum(x*y for x,y in zip(u,labels))==total
            assert sum(x*y for x,y in zip(v,labels))==tr
            orth.append([a,b,u,v])
        out.append(dict(n=n,beta=bb,label=labels,dimensions=d,schur=rows,spherical=orth));print(n,len(mu),len(bb),len(orth),flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in [*files,Path(__file__),ROOT/'ordinary_site_bounds.py']},rows=out)
    if save:(ROOT/'rank-three-branch-atlas.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
