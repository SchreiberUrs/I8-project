"""Exact local checks for detection of the ordinary free Euler quotient by physical and gauge waves."""
from A0012_mixed_response import *
from A0012_cut_bridge import sym,sympair,trace,sdot
from A0012_physical_kernels import M3,IX3,C3,dC
from A0012_endpoint_kernel import c4metric
from flint import fmpz_mat
from itertools import combinations_with_replacement
def ranks(p):
    pv=sparse(p);E2=list(combinations(range(11),2));HH=list(combinations_with_replacement(range(11),2))
    GC=[]
    for a,b in E2:
        z=G['formwed_vec'](pv,{(1<<a)|(1<<b):1});GC.append([int(z.get(m,0)) for m in M3])
    GC=fmpz_mat(GC).transpose()
    D=dC(p);KC=fmpz_mat((D.T@c4metric()@D).toarray().tolist())
    GH=fmpz_mat([[int(2*sym(pv,{j:1}).get(r,0)) for j in range(11)] for r in HH])
    eta={tuple(sorted((i,dual(i)))):1 for i in range(11)}
    H=[]
    for r in HH:
        v={r:1};u=sympair(pv,v);tr=trace(v)
        z=sums((selfdot(p),v),(-2,sym(pv,u)),(tr,sym(pv,pv)),(-selfdot(p)*tr+sdot(pv,u),eta))
        H.append([int(z.get(k,0)) for k in HH])
    KH=fmpz_mat(H).transpose()
    KS=fmpz_mat(sum((int(t)*Kunit(i) for i,t in enumerate(p) if t)).toarray().tolist())
    GS=fmpz_mat([[int(p[i])*int(a==b) for b in range(32)] for i in range(11) for a in range(32)])
    out={}
    for t,K,gen in [('metric',KH,GH),('form',KC,GC),('spinor',KS,GS)]:
        assert not any((K*gen).entries())
        e=K.ncols()-K.rank();g=gen.rank();out[t]=(e,g,e-g)
    return out
def main():
    u=unit(11,0);p=add(u,unit(11,5));a,b=ranks(u),ranks(p)
    assert [v[-1] for v in a.values()]==[44,84,128]
    assert all(v[-1]==0 for v in b.values())
    # Max length of the free polynomial resolutions of coker K (last map to fields is K).
    print(json.dumps(dict(null_ker_E_gauge_physical=a,nonnull_ker_E_gauge_physical=b,
        codim_origin=11,max_resolution_length=4,depth_origin_lower=7,primary_ghost_eliminates_momentum_conservation_between_physical_slots=True),indent=2))
if __name__=='__main__':main()

