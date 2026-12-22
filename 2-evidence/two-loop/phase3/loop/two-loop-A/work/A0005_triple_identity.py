"""Polynomial identity certificate for the generic D=11 three-particle cut."""
from pathlib import Path
from hashlib import sha256
from itertools import combinations,product
from math import prod
import sys,json,time
from A0005_triple_cut import LTS,RTS,topology,det,mat,invdet
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'work/order2-explicit/runtime-local'))
from flint import fmpz_mpoly_ctx

ROOT=Path(__file__).resolve().parents[1]
def controls():
    if any((p/s).exists() for p in (ROOT,ROOT.parent) for s in ('STOP','PAUSE')):
        raise SystemExit('Control file present')

def side(S,r,x,y,left):
    D=y-x
    A,B=(1,x),(1,y)
    ah=tuple(y*S[j]-S[2+j] for j in (0,1))
    bh=tuple(S[2+j]-x*S[j] for j in (0,1))
    mi=[det(t,A)*det(t,B) for t in r]
    ai=[det(t,ah)*det(t,bh) for t in r]
    ext=(0,1) if left else (2,3)
    edge={}
    for idx,l,h in zip(ext,(A,B),(ah,bh)):
        for j,t in enumerate(r,4):
            edge[idx,j]=-det(l,t)*det(h,t)
    for i,j in combinations(range(3),2):
        edge[i+4,j+4]=det(r[i],r[j])**2
    fixed=prod(v for k,v in edge.items() if min(k)>=4)
    Hm=D**2*sum(mi)*prod(ai)*fixed
    Ha=det(ah,bh)**2*sum(ai)*prod(mi)*fixed
    trees={}
    for tree in (LTS if left else RTS):
        ch={tuple(sorted(q)) for q in tree[1:]}
        if tuple(ext) in ch:
            continue
        e=sum(int(min(q)<4) for q in ch)
        trees[tree]=D**e*prod(v for k,v in edge.items() if k not in ch)
    sg=1 if left else -1
    return D,[tuple(sg*j for j in mat((v,h))) for v,h in ((A,ah),(B,bh))],Hm,Ha,trees

def main():
    ctx=fmpz_mpoly_ctx.get(('a','b','x','y','z','w'))
    a,b,x,y,z,w=ctx.gens()
    r=[(1,0),(0,1),(a,b)]
    S=(1+a*a,a*b,a*b,1+b*b)
    D,P,M,A,L=side(S,r,x,y,True)
    E,Q,N,B,R=side(S,r,z,w,False)
    idx={(0,1):0,(2,3):0,(0,2):1,(1,3):1,(0,3):2,(1,2):2}
    # Collect rational denominators by s,t,u before combining the three pieces.
    polys=[ctx.constant(0) for j in range(3)]
    counts=[0]*3
    for lt,lp in L.items():
        controls()
        for rt,rp in R.items():
            pair=topology(lt,rt)
            if pair:
                group=idx[tuple(sorted(pair))]
                polys[group]+=lp*rp
                counts[group]+=1
    norm=(D*E)**2
    uplus=(M*B+A*N)*norm
    uminus=(M*N+A*B)*norm
    max_terms=0;verified=[]
    for h in (-1,0,1):
        controls()
        # 2*D*E times invariant. Multiplying the sewn numerator by 4
        # below clears the half-angle denominators on the tree side as well.
        atoms=[2*D*E*(1+a*a+b*b)]
        for j in range(2):
            atoms.append(2*invdet(P[0],Q[j])+(h-1)*(P[0][1]-P[0][2])*(Q[j][1]-Q[j][2]))
        lhs=(1+h)**2*uplus+(1-h)**2*uminus
        rhs=sum(v*t**2 for v,t in zip(polys,atoms))
        max_terms=max(max_terms,len(lhs),len(rhs))
        difference=lhs-rhs
        assert difference.is_zero(),(h,len(difference))
        verified.append([h,len(lhs),len(difference)])
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
          domain='Z[a,b,x,y,z,w]; exact coefficient subtraction; all generic angles by degree two',
          denominators_grouped=counts,max_nonzero_coefficients=max_terms,
          angle_term_counts=verified),indent=2))
if __name__=='__main__':
    main()
