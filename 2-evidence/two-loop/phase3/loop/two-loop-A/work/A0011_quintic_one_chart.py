"""Single exceptional mass chart for the complete two outer quintic six-wave sectors.
Everything on this chart is independent of the potential lifts and of residual Ward representatives."""
from A0011_quintic_outer_gauge import *
from A0011_quintic_covariant import fixture,pair
from A0011_quintic_potential import decomp
from A0011_pair_dual import dual
from itertools import permutations
def fix(P,w,ref):
    C=np.column_stack([P[:,2*i:2*i+2] for i in ref]);r=np.concatenate([w[i]@P[:,2*i:2*i+2] for i in ref])
    q=N.inv(C.T)@r
    return [z-q for z in w]
def sector(P,rr,ref,optional_seed=41):
    x=rr[0] if len(rr)==1 else dual(rr,T.little(6))
    w=potentials(P,[[x]],optional_seed)[0][0]
    return sumrow(P,fix(P,w,ref),True)
def polar(fun,us):
    # Degree four on one residual row. Complete, symmetric four-flavour form.
    from itertools import combinations
    acc=np.array([Q(0),Q(0)],object)
    for n in range(1,5):
        for ix in combinations(range(4),n):
            u=sum((us[i] for i in ix),np.array(us[0])*0)
            acc+=(-1)**n*np.array(fun(u),object)
    return (acc/24).tolist()
def atcut(P,r,ref):
    w=fix(P,potentials(P,[[r]],91)[0][0],ref);p=momenta(P);k=[q@v for q,v in zip(p,w)]
    V=[Vof(q,v) for q,v in zip(p,w)];other=[2,3,4,5];ps=[p[0]+p[1]]+[p[i] for i in other]
    ma=np.array([[-bil(a,b) for a in ps] for b in ps],object)
    d=bil(V[0],p[1])-bil(V[1],p[0])+2*k[0]@O@k[1]
    return [d*d*v for v in seed(ma)]
def main():
    controls();from A0011_normal_sewing import M
    P=M.S.frame(428)[:4];ker=S.P.kernel(P@T.little(6));rng=Random(465818)
    r=np.array([rng.randint(-3,3) for _ in ker],object)@ker;s=r+np.array(list(map(Q,(3,-5,7,11))),object)@P
    b=sector(P,[r],(0,1));b1=sector(P,[s],(0,1),19);d=sector(P,[r],(2,3));assert b==b1 and b!=d
    perm=(4,2,0,5,3,1);ix=[2*k+a for k in perm for a in (0,1)]
    assert sector(P[:,ix],[r[ix]],tuple(perm.index(q) for q in (0,1)))==b
    check=[]
    for seed0 in (132,137,142):
        X=fixture(seed0);ker=S.P.kernel(X@T.little(6));rs=[np.array([rng.randint(-3,3) for _ in ker],object)@ker for i in range(4)]
        r=rs[0];truth=pair(X,[[r]]*4)
        for ref in ((0,2),(2,3),(3,5)):assert atcut(X,r,ref)==truth
        truth=pair(X,[[r] for r in rs]);assert polar(lambda u:atcut(X,u,(2,3)),rs)==truth
        check.append(dict(seed=seed0,polarized_cut=list(map(str,truth))))
    return dict(chart_01=list(map(str,b)),chart_23=list(map(str,d)),common_shift_and_individual_lift_and_relabel=True,
        single_exceptional_pair_per_chart=True,physical_projected_residues=check,inputs={p.name:digest(p) for p in
        (Path(__file__),W/'A0011_quintic_outer_gauge.py',W/'A0011_quintic_potential.py',W/'A0011-quintic-covariant.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
