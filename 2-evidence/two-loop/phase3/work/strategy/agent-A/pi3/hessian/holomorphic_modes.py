"""Exact mixed test with nine labeled one-form modes on the holomorphic slice."""
from time import process_time
import numpy as np
from cjs_aux import B,DUAL,G,PAIRS,Rat,word,write_result
from check_finite import at,spin_E
from fibre_determinant import Fiber,set3

def main():
    start=process_time()
    fiber=Fiber()
    q=np.zeros(32,dtype=np.int64);q[0]=1
    D3=[k for k in range(32) if k.bit_count()==3]
    zz=[p for p in PAIRS if min(p)>=5 and max(p)<10]
    basis=np.array([2*(B[0]@word(p))[D3] for p in zz])
    assert np.array_equal(basis.T@basis,4*np.eye(10,dtype=np.int64))
    ks=np.asarray([[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1],
                  [1,-1,0,0,0],[0,1,1,0,0],[0,0,0,1,-1],[-1,0,0,0,1]],dtype=np.int64)
    amps=np.asarray([[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1],[1,0,0,0,0],
                    [0,0,1,0,0],[0,0,0,0,1],[0,1,0,0,0],[0,0,0,1,0]],dtype=np.int64)
    mom=-ks.sum(axis=0)
    pol=np.array([mom[1],-mom[0],0,0,0])
    assert np.any(pol) and pol@mom==0
    ds=[Rat(m.tolist()).det() for m in fiber.blocks]
    results=[]
    e0=np.eye(11,dtype=np.int64)
    for coeff,physical_shear in (([1]*9,False),([1,-1,1,-1,1,-1,1,-1,1],True)):
        totals=sum(2*b*(k[:,None]*a[None,:]-a[:,None]*k[None,:]) for k,a,b in zip(ks,amps,coeff))
        W=np.array([totals[i-5,j-5] for i,j in zz])
        eta4=basis.T@W
        assert not np.any(eta4%4)
        w=q.copy();w[D3]=eta4//4
        assert np.array_equal(np.array([w@B@word(p)@w for p in zz]),W)
        shift=np.zeros_like(e0)
        if physical_shear: shift[:5,5:10]=pol[:,None]*pol[None,:]
        assert not np.any(shift@shift)
        e=e0+shift
        A=np.zeros((11,11,11),dtype=np.int64)
        if physical_shear: set3(A,0,1,7,1)
        mats=at(fiber,e,e0-shift,1,A,w,spin_E(w),None)
        ratios=[str(Rat(m.tolist()).det()/d) for m,d in zip(mats,ds)]
        modes=np.array([w@B@G[DUAL[i]]@w for i in range(11)])
        assert np.any(modes[5:10]) and not np.any(modes[:5]) and modes[10]==0
        assert ratios==["1","1","1"]
        results.append(dict(wave_coefficients=coeff,additional_metric_shear=physical_shear,
                         finite_matrices_changed=[int(np.count_nonzero(m-b)) for m,b in zip(mats,fiber.blocks)],
                         exact_determinant_ratios=ratios,
                         residual_vector=modes[5:10].tolist(),maximum_absolute_entry=max(int(np.abs(m).max()) for m in mats)))
    data=dict(nine_holomorphic_momenta=ks.tolist(),nine_potential_polarizations=amps.tolist(),
              tenth_vector_momentum=mom.tolist(),divergence_free_vector=pol.tolist(),cases=results,
              note="The holomorphic diffeomorphism ghost occurs in the constraint forcing only and drops out of the three determinant blocks.",
              cpu_seconds=process_time()-start)
    write_result("holomorphic-modes.json",data)
    print(results)
if __name__=="__main__":
    main()
