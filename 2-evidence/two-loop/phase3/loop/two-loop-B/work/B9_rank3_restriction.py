"""Restriction of the ambient degree-zero geometric edge to rank-one ghost on the nine-plane."""
from B9_rank3_ambient import bw,W,sha256,json,Mat
from pathlib import Path
from math import comb
def spin_mult(t,s):
    # Exterior Cauchy: multiplicity of Sym^s in Lambda(Y tensor Q^2),
    # using weight-s minus weight-(s+2), with all exterior degrees retained.
    return comb(2*t,t-s)-(comb(2*t,t-s-2) if t-s>=2 else 0)
def on_quadric():
    # S=A tensor B, eps_A tensor (symmetric split B form). Ordered by (A,B).
    ea=Mat([[0,1],[-1,0]]);qb=Mat([[0,1],[1,0]])
    om=Mat([[ea[i//2,j//2]*qb[i%2,j%2] for j in range(4)] for i in range(4)])
    checks=0
    for x in ((1,0),(0,1),(2,-1)):
        for y in ((1,0),(0,1),(1,2)):
            w=(0,1) if y[0] else (1,0)
            g=Mat([[a*b] for a in x for b in y]);u=Mat([[a*b] for a in x for b in w])
            assert not (g.transpose()*om*u)[0,0]
            v=g*u.transpose()-u*g.transpose()
            assert v.rank()==2 and not any((v*om*g).entries())
            # Primitive bivector g wedge u represents the tangent nilpotent x^2.
            vo=v*om;assert sum(vo[i,i] for i in range(4))==0
            expected=Mat([[x[i//2]*x[j//2]*ea[i%2,j%2] for j in range(4)] for i in range(4)])
            assert v==expected*(y[0]*w[1]-y[1]*w[0])
            # The surviving ambient hole covector is nonzero at every nonzero g.
            assert (g.transpose()*om).rank()==1
            checks+=1
    return checks
def run():
    M,t=6,7;out=[]
    for D in range(6,13):
        b=D-6
        r=comb(M+D-1,D)*comb(M,b)*(spin_mult(t,D) if D<=t else 0)
        out.append((D,r))
    assert out==[(6,6468),(7,4752),(8,0),(9,0),(10,0),(11,0),(12,0)]
    f=W/'B9-rank3-restriction.json';f.write_text(json.dumps(dict(spin_edge_rows=out,clifford_samples=on_quadric(),
        ambient_BWB=sorted((k,d,r) for d in range(-9,7) for r in range(13) for k in range(4) if bw(d,r)==(k,(0,0))),
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9-rank3-ambient.json',W/'B9-rank3-plane.json')}),separators=(',',':'))+'\n')
    print(out,sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()

