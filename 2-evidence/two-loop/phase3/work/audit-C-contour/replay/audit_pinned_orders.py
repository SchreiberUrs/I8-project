"""Pinned coordinate polynomials for the four unshifted skeletons on one chart.

All operator rows are in the spin-orbit frame at s=1. Their normalized tensor
is constant along s in this frame. Only the fixed epsilon rows vary. Their
determinantal expansion gives a polynomial of degree at most 22-m.
"""
from audit_e3 import P, det, detB, eye, frames, here, inv, json, nmod_mat, np, parity, probe, Surplus, contourize

def kernel_rows(E):
    reduced, rank = nmod_mat(E.tolist(),P).rref()
    assert rank == len(E)
    piv = [next(j for j in range(22) if int(reduced[i,j])) for i in range(rank)]
    free = [j for j in range(22) if j not in piv]
    kernel = np.eye(22,dtype=np.int64)[free]
    for i,j in enumerate(piv):
        kernel[:,j] = [-int(reduced[i,f])%P for f in free]
    assert not (E@kernel.T%P).any()
    return kernel, (-1)**parity(free+piv)*det(E[:,piv])%P

def main():
    base,fibre = frames()
    gens = fibre+base
    f0 = np.stack([g[:,31] for g in gens])
    f1 = np.stack([g[:,24] for g in gens])
    complement = [i for i in range(32) if not np.any(np.vstack((f1[:6],f0[6:],eye[24]))[:,i])]
    assert len(complement)==9
    st = Surplus(Aprime=(0,1,2,3,4))
    t=5
    contourize(st,1,7)
    normal = inv(detB(st,t))
    orbit = (f0+f1)%P
    rng = np.random.default_rng(4321)
    u = {j:rng.integers(0,P,32,dtype=np.int64) for j in range(5)}
    results = {}
    for external in ((),(1,),(1,3),(1,2,3)):
        m=4+len(external)
        k=22-m
        eps = np.random.default_rng(99).integers(0,P,(k,32),dtype=np.int64)
        ss=list(range(1,k+4))
        ys=[]
        jac_unit=None
        for s in ss:
            if (here.parent/"STOP").exists(): return
            frame=(f0+s*f1)%P
            J=det(np.vstack([frame,eye[24],eye[complement]]))
            unit=J*pow(s,-6,P)%P
            if jac_unit is None: jac_unit=unit
            assert unit==jac_unit and unit!=0
            H,scalar=kernel_rows(eps@frame.T%P)
            values=probe(st,t,H@orbit%P,external,u)
            ys.append(sum(values)%P*normal%P*scalar%P)
        n=k+1
        vand=nmod_mat([[pow(s,i,P) for i in range(n)] for s in ss[:n]],P)
        coeff= vand.inv()*nmod_mat([[y] for y in ys[:n]],P)
        coeff=[int(coeff[i,0]) for i in range(n)]
        assert all(sum(c*pow(s,i,P) for i,c in enumerate(coeff))%P==y for s,y in zip(ss,ys))
        order=next((i for i,c in enumerate(coeff) if c),None)
        results[m]=dict(vertices=list(external),degree_bound=k,coefficients=coeff,
                        coordinate_order=order,coordinate_leading=(coeff[order] if order is not None else None),
                        flat_order=(order-6 if order is not None else None),jacobian_over_s6=jac_unit,
                        s=ss,values=ys,extra_checks=len(ss)-n)
        print("m",m,"order",order,"leading",results[m]["coordinate_leading"],flush=True)
    assert results[7]["coefficients"][0]==json.loads((here/"audit-e3.json").read_bytes())["coordinate_constant"]
    out=dict(prime=P,t=t,kinematics_seed=4711,epsilon_seed=99,rank_one_seed=4321,results=results)
    (here/"audit-pinned-orders.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
if __name__=="__main__":
    main()

