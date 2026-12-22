"""Local CJS canonical ranks and a weight ceiling for the physical Weyl contraction.

Uses a rational complexified spatial Clifford basis. The conventional scalar
density, time gamma and i are stripped only in the invertibility test.
"""
from itertools import product,combinations
from math import comb
from fractions import Fraction as Q
import json
import numpy as np
from A0017_physical_cut import G,S


def canonical():
    eye=np.eye(320,dtype=np.int64)
    T=np.block([[S[j]*G[i]@G[j] for j in range(10)] for i in range(10)])
    assert np.array_equal(T@T,10*T) and np.trace(T)==320
    kinetic=eye-T
    inverse9=9*eye-T
    assert np.array_equal(kinetic@inverse9,9*eye) and np.array_equal(inverse9@kinetic,9*eye)
    # On symmetric metric momenta the DeWitt trace eigenvalue is 1-d=-9.
    g=np.diag(S[:10])
    K=np.arange(100,dtype=np.int64).reshape(10,10)
    K=K+K.T
    momentum=K-g*np.trace(g@K)
    assert np.array_equal(9*momentum-g*np.trace(g@momentum),9*K)
    wedge=[comb(9,j) for j in range(3)]
    assert wedge==[1,9,36] and comb(10,2)-wedge[1]==wedge[2]
    return dict(spatial_vector_spinor_Dirac_rank=320,spatial_gamma_trace_dimension=32,
                spatial_gamma_traceless_dimension=288,scaled_inverse_product=9,
                gravity_trace_eigenvalue=-9,ordinary_metric_momenta=55,
                spatial_three_form_momenta=120,nonzero_covector_gauge_ranks=wedge,
                physical_boson_configurations=[55-11,120-36],
                physical_fermion_phase_dimensions=320-2*32,one_particle_gravitini=128)


def weights():
    # (number of gravitational momenta, spinors, form momenta, form potentials).
    # F=dA has one potential. The electric Π-CS displacement may be Π or A dA.
    # Coefficients are unrestricted functions of the spatial frame and its jets.
    H={'curvature':(0,0,0,0),'DeWitt':(2,0,0,0),'magnetic':(0,0,0,2),
       'electric_pp':(0,0,2,0),'electric_pAF':(0,0,1,2),'electric_AF2':(0,0,0,4),
       'RS':(0,2,0,0),'spin_momentum':(1,2,0,0),'Pauli_magnetic':(0,2,0,1),
       'Pauli_electric':(0,2,1,0),'Pauli_displacement':(0,2,0,2),'four_fermions':(0,4,0,0)}
    S0={'derivative':(0,1,0,0),'momentum':(1,1,0,0),'magnetic':(0,1,0,1),
        'electric':(0,1,1,0),'displacement':(0,1,0,2),'cubic_spinor':(0,3,0,0)}
    doubled=lambda k:6*k[0]+3*k[1]+4*k[2]+2*k[3]
    assert max(map(doubled,H.values()))==12 and max(map(doubled,S0.values()))==9
    def physical(first,second,remaining_spin):
        support=[]
        for name,a in first.items():
            for label,b in second.items():
                for ag,bg,ac,bc,sc in product(range(4),repeat=5):
                    # ag gravitational p derivatives on first, bg on second.
                    # ac form p on first, b then needs ac form coordinates etc.
                    if ag+bg+ac+bc+sc!=3:continue
                    if ag>a[0] or bg>b[0] or ac>a[2] or bc>b[2] or ac>b[3] or bc>a[3]:continue
                    if sc>min(a[1],b[1]) or a[1]+b[1]-2*sc!=remaining_spin:continue
                    rem=(a[0]+b[0]-ag-bg,remaining_spin,a[2]+b[2]-ac-bc,a[3]+b[3]-ac-bc)
                    assert rem[0]==rem[2]==rem[3]==0
                    support.append([name,label,ag,bg,ac,bc,sc])
        return support
    hs=physical(H,S0,1)
    ss=physical(S0,S0,0)
    assert hs and ss
    return dict(canonical_weights_doubled={'g':0,'p_g':6,'A':2,'Pi_A':4,'psi':3},
                maximum_H_doubled=12,maximum_S_doubled=9,
                physical_three_poisson_pairs_weight_doubled=18,
                one_spinor_H_S_remaining_types=hs,zero_spinor_S_S_remaining_types=ss,
                includes_ghost_momentum_contractions=False)


if __name__=='__main__':
    print(json.dumps(dict(canonical=canonical(),physical_triple=weights()),indent=2))
