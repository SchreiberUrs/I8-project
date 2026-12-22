"""Chart-free hard and shear defects for the explicit common nonet lift on raw leg coordinates."""
from B9_exact_parent_tools import *
from B9_upper_firstjet import E as planes,U
from flint import fmpq_mat
def main():
    sol=json.loads((W/'B9-exact-common-53.json').read_bytes());x=[Q(v) for v in sol['coefficients']]
    dx=lcm(*[v.denominator for v in x]);cw=fmpz_mat([[int(dx*v) for v in x]])
    G=json.loads((W/'B9-raw-9-2600-0.json').read_bytes())['graphs'];gp=save_graphs(G,'B9-chart-free')
    data=[];checked=0
    for seed,ab in [(53,(0,1)),(53,(0,4)),(71,(0,9))]:
        a,b=ab;h=geometry(seed);c=[0,0,0,0,1,0,0,0,0,-1]
        rr=[i for i in range(10) if i not in (a,b)];hh=[tuple(x+y for x,y in zip(h[a],h[b]))]+[h[i] for i in rr];cc=[c[a]+c[b]]+[c[i] for i in rr]
        tag=f'B9-parent-{seed}-{176 if seed==53 else 160}-0-{a}-{b}';J,L,V,den,C,Y=make_exact(hh,cc,tag,gp,len(G))
        t,g,rho=square_data(hh,cc,tag);K,_=hard_basis(J);raw=len(J.raw)
        V0,d0=exact_raw(hh,cc,J,eye(raw),gp,tag+'-FULL',len(G))
        F0=Mat(raw,raw);q=(cw*fmpz_mat(V0.tolist())).entries()
        for l,(i,j) in enumerate(combinations(range(raw),2)):
            F0[i,j]=fmpq(q[l],dx*d0);F0[j,i]=-F0[i,j]
        naked=K.transpose()*F0*K;fjet=(cw*fmpz_mat(V.tolist())).entries()
        assert [naked[i,j] for i,j in combinations(range(K.ncols()),2)]==[fmpq(q,dx*den) for q in fjet]
        R={}
        for r,s in planes:
            alpha=Mat(1,raw);w=Mat(1,raw)
            for j,(i,u) in enumerate(J.raw):
                alpha[0,j]=rho[i][r]*J.sig[s,j]-rho[i][s]*J.sig[r,j]
                w[0,j]=-vol(hh[i],U[r],U[s],U[u])
            y=w*F0-alpha;R[r,s]=cols(y,J.hard)*J.A.inv()
            assert R[r,s]*J.sig==y
        v=[]
        for u in range(4):
            Tr=sum((R[u,a][0,a] if u<a else -R[a,u][0,a]) for a in range(4) if a!=u)
            gamma=sum(vol(hh[i],U[u],U[j],U[k])*F0[o,p] for (o,(i,j)),(p,(l,k)) in combinations(enumerate(J.raw),2) if i==l)
            val=sum(cc[i]*gi[u]-rho[i][u] for i,gi in enumerate(g))+gamma-Tr
            assert not val
            v.append(str(Tr));checked+=1
        data.append(dict(seed=seed,child=ab,traces=v))
    out=W/'B9-affine-universal-identity.json';out.write_text(json.dumps(dict(checks=checked,observations=data,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),W/'B9_affine_hard_identity.py',W/'B9-exact-common-recheck.json',W/'B9-hard-jet-ceiling.json')}),separators=(',',':'))+'\n')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()

