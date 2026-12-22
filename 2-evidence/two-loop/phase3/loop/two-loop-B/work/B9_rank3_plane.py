"""Full first-normal nine-plane symbol at a nonsoft spanning isotropic three-plane."""
from B9_rank3_strict import Mat,E,gamma,join,axis,eye,weight
from B8_nine_plane_d9 import W,sha256,json
from itertools import product,combinations
from pathlib import Path

def check_clifford():
    ix=(0,8,16,24)
    vac=join([axis(32,j) for j in ix])
    def restricted(p):
        v=gamma(p)*vac
        a=Mat([[v[i,j] for j in range(4)] for i in ix])
        assert v==vac*a
        return a
    Z=Mat([[int(i==j)*(1 if i<2 else -1) for j in range(4)] for i in range(4)])
    chart=eye(4);chart[3,3]=-1
    # Split tangent three-space. All nondegenerate choices are conjugate over the algebraic closure.
    A=[chart*restricted(p)*Z*chart for p in (E[3]/2,E[8],E[10])]
    G=[]
    for a in A:
        u=Mat([[a[i,j] for j in range(2)] for i in range(2)])
        assert all(a[i,j]==(u[i%2,j%2] if i//2==j//2 else 0) for i,j in product(range(4),repeat=2))
        G.append(u)
    e,f,h=G
    assert e*f-f*e==h and h*e-e*h==2*e
    # The four signed maximal minors of a -> a g are det(g) times d(det)_g, as identities of cubic polynomials.
    # Integer grid 0..3 in each coordinate separates these cubics.
    ratios=set()
    for u,v,x,y in product(range(4),repeat=4):
        g=Mat(2,2,[u,x,v,y]);vec=[]
        for t in G:
            a=t*g;vec.append(Mat(4,1,[a[0,0],a[1,0],a[0,1],a[1,1]]))
        Q=join(vec);d=u*y-v*x
        for i,co in enumerate((y,-x,-v,u)):
            z=(-1)**i*Mat([Q.tolist()[j] for j in range(4) if j!=i]).det()
            if d*co:ratios.add(str(z/(d*co)))
            else:assert z==0
    assert len(ratios)==1
    return dict(tangent_Gamma_sl2=[[[str(u[i,j]) for j in range(2)] for i in range(2)] for u in G],
        four_minors_common_ratio=next(iter(ratios)),identity_grid=256)

def line(degree):
    # P1 cohomology of the SO2-invariant coefficient in O(degree).
    return (int(degree>=0 and degree%2==0),int(degree<=-2 and degree%2==0))

def cohom(s,la,lb):
    # SL2-A Borel weight-0 and root-weight fibres. The differential is a nonzero
    # scalar times y_plus*y_minus when both weights of Sym^s N exist.
    at=lambda q:abs(q)<=s and (s-q)%2==0
    d0=la+lb;lhs=line(d0) if at(la) else (0,0);rhs=line(d0+2) if at(la+2) else (0,0)
    rank=[min(a,b) for a,b in zip(lhs,rhs)]
    h=[lhs[0]-rank[0],rhs[0]-rank[0]+lhs[1]-rank[1],rhs[1]-rank[1]]
    if at(la) and at(la+2):
        assert h==[0,2*int(d0==-2),0]
    return h

def main():
    spin=check_clifford();data={}
    for m in range(4,11):
        M=m-4;t=m-3;delta=26-2*m
        poss=[]
        for k in range(4):
            for D in range(delta+4*M+4):
                a=D-k;holes=D-delta+k
                if a<0 or holes<0:continue
                if a==0:
                    if holes>M:continue
                    # The only occurrence at m<=10 is the strict-slice degree-three top.
                    assert (m,k,D,holes)==(10,3,3,0)
                    assert all(weight(5,b,0,0)==weight(5,b,1,-1) for b in range(6))
                    continue
                if k==3 or M==0:continue
                for e in range(min(M-1,holes)+1):
                    b=holes-e
                    if b>M:continue
                    j=1-k;u=j-t
                    la=2*a-b+e+u;lb=-holes+u
                    assert la==D+delta+1-t-4*k+2*e and la+lb==2*(delta+1-t-3*k+e)
                    for s in range(t+1):
                        val=cohom(s,la,lb)[k]
                        if val:poss.append(dict(geometric=k,normal_order=D,c_degree=a,K_holes=b,E_holes=e,
                            symN=s,line_A=la,line_B=lb,multiplicity_per_flavour=val))
        assert m==10 or not poss
        print('m',m,'associated-graded candidates',len(poss),'orders',sorted({x['normal_order'] for x in poss}),flush=True)
        data[m]=poss
    target=W/'B9-rank3-plane.json'
    target.write_text(json.dumps(dict(clifford=spin,first_page_candidates=data,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9_rank3_strict.py',W/'B9-rank3-strict.json')}),separators=(',',':'))+'\n')
    print(sha256(target.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
