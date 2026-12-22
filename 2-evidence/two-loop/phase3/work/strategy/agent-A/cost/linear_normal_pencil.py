"""One rational normal pole, separated from all physical propagator poles, with literal eleven-dimensional controls."""
from functools import cache
from fractions import Fraction as Q
from itertools import product
from time import process_time
import json
from geometry_rules import COST,ULTRA,read,check_stop,PAT
from one_center_upper import centered,nsites,vertices,A,fmatrix,image,hc
from projected_poles import center,unit,H,sumh,proj,inverse,RHO,dot,primitive
from charged_killing_born import dot as lorentz,rotmom
from physical_double_pole import lagrange
from bench_b21_join import single_core

def normal(z):
    return tuple(Q(1 if i==9 else 0)-(A[i]/(1+z) if i<4 else 0) for i in range(11))
def main():
    single_core();check_stop();st=process_time();data=read(COST/'projected-poles.json');old=centered()['old'][4];opt=data['best'][0][1]
    parts=[q for q in product(*(range(n+1) for n in PAT)) if any(q) and q!=tuple(PAT)]
    candidates=[]
    def audit(c):
        h=vertices(c);ps=[tuple(sum(n*v[j] for n,v in zip(q,h)) for j in range(4)) for q in parts]
        pairs=[(dot(RHO[0],p),dot(RHO[1],p)) for p in ps];assert all(x and y for x,y in pairs)
        coll=sum(x==y for x,y in pairs)
        return dict(geometry=c,real_degree=nsites(c)//4-20,normal_mass_collisions=coll,checked_subtotals=len(parts),
                    min_mass_at_normal=str(min(abs(x-y) for x,y in pairs)),regular_nodes_per_strict=4*(10+nsites(c)//4-20))
    candidates.append(dict(name='old4',**audit(old)))
    for s in (0,1,2,3):
        candidates.append(dict(name='minimum'+str(s),**audit(center(opt,s,separate=True))))
    assert all(r['normal_mass_collisions']==0 for r in candidates[1:])
    assert all(r['real_degree']==data['minimum_degree'] for r in candidates[1:])
    # The unipotent split normal is the old target at zero, including all four hard inputs.
    from clebsch_pencil_physical import at
    targets=0;invariants=0
    for j in (0,1):
        rho,sigma=RHO[j],RHO[1-j]
        for ax in (0,1):
            k,l,b,y,u,orig=at(Q(0),2*j+ax);assert tuple(orig)==normal(Q(0))
            for z in map(Q,[0,1,2,-2,3,-3]):
                v=normal(z);eta=tuple(x+z*y for x,y in zip(rho,sigma));k,l=[rotmom(hc.geom()[i],eta) for i in (8,9)]
                assert lorentz(u,u)==lorentz(v,v)==lorentz(u,k)==lorentz(u,l)==lorentz(v,k)==lorentz(v,l)==0
                assert lorentz(u,v)==1;invariants+=7
            targets+=1
    # The interpolation functional is evaluated on a full partial-fraction basis at the smallest regular center.
    from flint import fmpq as F,fmpq_poly as P
    from joint_upper_currents import pencil,choices,plus
    c=candidates[1]['geometry'];func=pencil(c);roots={}
    for a in choices(PAT,4):
        for b in choices(tuple(k-q for k,q in zip(PAT,a)),2):
            for r,v in plus(func(a),func(b)).items():roots[r]=max(v,roots.get(r,0))
    assert -1 not in roots and sum(roots.values())==30
    x=P([0,1]);D=P([1]);K=10;N=K+sum(roots.values())
    for r,m in roots.items():D*= (x-F(str(r)))**m
    M=(x+1)**K;g,U,V=D.xgcd(M);assert g==P([1]);inverseD=U%M
    xs=[a for a in range(1,N+len(roots)+3) if Q(a) not in roots][:N]
    nodal=P([1])
    for a in xs:nodal*=x-a
    def ev(f,q):return Q(str(f(F(str(q)))))
    weights=[]
    for a in xs:
        lag=(nodal//(x-a))/nodal.derivative()(a)
        weights.append(ev(((lag*inverseD)%M),0)*ev(D*M,a))
    tests=[]
    for pole,order in [(Q(-1),K),*roots.items()]:
        for n in range(1,order+1):
            v=sum(w/(a-pole)**n for a,w in zip(xs,weights));assert v==int(pole==-1)
            tests.append([str(pole),n,str(v)])
    assert len(tests)==N and targets==4
    out=dict(centers=candidates,normal_pole='-1',normal_pole_order=10,physical_target_comparisons=targets,geometric_identities=invariants,
        test_center=candidates[1]['name'],integer_nodes=xs,ordinary_weights=list(map(str,weights)),partial_fraction_tests=tests,
        nonzero_weights=sum(bool(x) for x in weights),cpu_s=process_time()-st)
    check_stop();(COST/'linear-normal-pencil.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('physical centers',[(r['name'],r['normal_mass_collisions'],r['regular_nodes_per_strict']) for r in candidates],'complete functional tests',N,'cpu',out['cpu_s'],flush=True)
if __name__=='__main__':main()
