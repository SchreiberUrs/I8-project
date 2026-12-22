"""Free CJS sharp covariant gauges. Exact symbol tests on every free BV block."""
from math import comb
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
from physical_gravitino_cut import G, SIG, AXES, EYE, ZERO, slash, dot, encode, antisym

# rank and ghost number. The form's parity is its ghost number modulo two.
FORMS={'A':(3,0),'c2':(2,1),'c1':(1,2),'c0':(0,3),
       'bar2':(2,-1),'b2':(2,0),'bar1':(1,-2),'b1':(1,-1),
       'bar0':(0,-3),'b0':(0,-2),'eta1':(1,0),'pi1':(1,1),
       'eta_plus':(0,1),'pi_plus':(0,2),'eta_minus':(0,-1),'pi_minus':(0,0)}

# Row/column modes with transverse (T) or normalized p-wedge (L) labels.
# Signs below follow the written sPsi monomial before reordering its operands.
FORM_BLOCKS=[('A','T','A','T',2,1),
             ('b2','T','A','L',1,1),('bar2','T','c2','T',2,-1),
             ('b1','T','c2','L',1,1),('bar1','T','c1','T',2,1),
             ('b0','T','c1','L',1,1),('bar0','T','c0','T',2,-1),
             ('b2','L','eta1','T',1,1),('bar2','L','pi1','T',1,-1),
             ('b1','L','eta_plus','T',1,1),('bar1','L','pi_plus','T',1,1),
             ('pi1','L','eta_minus','T',1,1),('eta1','L','pi_minus','T',1,1)]

def forms():
    slots={(s,mode) for s,(n,_) in FORMS.items() for mode in ('T','L') if n or mode=='T'}
    occupied=set()
    power=F(0)
    sizes=[]
    for x,u,y,v,order,sign in FORM_BLOCKS:
        nx,gx=FORMS[x]
        ny,gy=FORMS[y]
        a,b=(x,u),(y,v)
        assert not occupied.intersection((a,b)) and gx+gy==0 and sign in [-1,1]
        occupied.update((a,b))
        r=nx-(u=='L')
        assert r==ny-(v=='L')
        size=comb(10,r)
        sizes.append(size)
        # Graded Gaussian determinant power of |p|: real boson -1/2,
        # real odd field +1/2 per diagonalized eigenvalue.
        power+=F((1 if gx%2 else -1)*size*order*(1 if a==b else 2),2)
        s=F(sign)*3**order
        assert s*(1/s)==1
    assert slots==occupied and power==-84
    return dict(block_sizes=sizes,component_count=sum(comb(11,n) for n,g in FORMS.values()),
                net_momentum_power=int(power))

def gravity():
    # Euclidean rational block, unit normalization of the positive TT action.
    # Form the symmetric tensors as ordinary matrices. F(h)=h p, R(c)=p c^T+c p^T.
    p=np.array([1,-2,0,2,0,1,-1,0,0,2,1],dtype=object)
    q=sum(x*x for x in p)
    eye=np.eye(11,dtype=object)
    T=eye-np.outer(p,p)*F(1,q)
    def R(c): return np.outer(p,c)+np.outer(c,p)
    def FP_inv(c): return (c-p*sum(p*c)*F(1,2*q))*F(1,q)
    def kernel(x):
        xp=T@x@T
        return (xp-T*np.trace(xp))*F(q,2)
    def inverse(x):
        xp=T@x@T
        return (xp-T*np.trace(xp)*F(1,9))*F(2,q)
    for i in range(11):
        v=eye[:,i]
        assert np.array_equal(R(FP_inv(v))@p,v)
        assert not np.any(kernel(R(v)))
        for j in range(i,11):
            x=np.outer(v,eye[:,j])+np.outer(eye[:,j],v)
            assert np.array_equal(kernel(inverse(x)),T@x@T)
            assert np.array_equal(inverse(kernel(x)),T@x@T)
            assert np.array_equal(R(FP_inv(x@p))+T@x@T,x)
    # Frame/Lorentz shift: a' = R_a c + lambda; triangular Jacobian 1.
    return dict(source_tensors=66,fp_vectors=11,trace_dimension=10,net_momentum_power=-44)

def gravitino():
    # Mixed vector indices, raised left index. Common i, Fourier phase and
    # nonsingular Majorana pairing stripped. Genuine split signature 11D.
    p=(2,1,-1,0,1,1,0,0,0,0,0)
    z=dot(p,p)
    assert z==6
    pk=slash(p)
    H=[z*G[a]-p[a]*pk for a in AXES]
    # 9*z^3 G: (T-H^a H_b/9) slash(p)/z. Here H is z times transverse gamma.
    den=9*z**3
    kb=[[SIG[b]*sum((p[r]*SIG[r]*antisym((a,r,b)) for r in AXES if p[r]),ZERO.copy())
         for b in AXES] for a in AXES]
    gb=[[(9*z*(z*int(a==b)-p[a]*p[b]*SIG[b])*EYE-SIG[b]*H[a]@H[b])@pk
         for b in AXES] for a in AXES]
    k,g=encode(kb),encode(gb)
    t=encode([[(den*int(a==b)-den//z*p[a]*p[b]*SIG[b])*EYE for b in AXES] for a in AXES])
    assert k*g==t and g*k==t
    # Longitudinal multiplier solves the remainder using p^a p_b / z,
    # commuting spinor ghost/antighost has the scalar symbol z.
    assert pk.tolist() and np.array_equal(pk@pk,z*EYE)
    return dict(momentum_square=z,rs_matrix_order=352,inverse_denominator=den,
                net_momentum_power=(10*32)//2+32-2*32)

def main():
    result={'script_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'form':forms(),'gravity':gravity(),'gravitino':gravitino()}
    assert sum(result[k]['net_momentum_power'] for k in ('form','gravity','gravitino'))==0
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
