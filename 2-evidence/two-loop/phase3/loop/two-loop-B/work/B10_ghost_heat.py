"""Genuine CJS commuting spinor ghost: physical null fluxes, local heat and massive-resolvent replay."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial as fac
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
A=W.parents[1]/'two-loop-A'
UNITS=((1,0),(0,1),(-1,0),(0,-1))

@cache
def gamma_action(axis,state):
    if axis==10:
        return state,2*(state.bit_count()%2)
    k=axis//2
    phase=2*((state% (1<<k)).bit_count()%2)
    if axis%2:
        phase += 1+2*((state>>k)&1)
    return state^(1<<k),phase%4

@cache
def clifford_trace(word):
    result=[0,0]
    for s in range(32):
        k=s
        j=0
        for axis in reversed(word):
            k,step=gamma_action(axis,k)
            j+=step
        if k==s:
            v=UNITS[j%4]
            result[0]+=v[0]
            result[1]+=v[1]
    return tuple(result)

def flux(orientation):
    # Phi=-slash(p wedge e2 wedge e4 wedge z)/12, p=e0 +/- i e1, z=e6+i e8.
    # Both endpoint interactions carry a factor -1/12.
    return [((q,2,4,n),(i+j)%4) for q,i in ((0,0),(1,orientation))
                              for n,j in ((6,0),(8,1))]

def tensor(sign):
    tab={}
    for r,s in product(range(11),repeat=2):
        re=im=0
        for a,h in flux(sign):
            for b,j in flux(-sign):
                x,y=clifford_trace((r,)+a+(s,)+b)
                c,d=UNITS[(h+j)%4]
                re+=c*x-d*y
                im+=d*x+c*y
        if re or im:
            tab[r,s]=(Q(re,144),Q(im,144))
    expected={(6,6):(Q(-8,9),0),(6,8):(0,Q(-8,9)),(8,6):(0,Q(-8,9)),(8,8):(Q(8,9),0)}
    assert tab==expected,tab
    return tab

def heat(j):
    # Label-summed coefficient after the normal derivative. Heat kernel is normalized
    # by the free scalar diagonal factor, with strict spin trace (no division by 32).
    return Q(8*(-4)**(j-1)*fac(j-1),9*fac(2*j))

def massive(j):
    # Two distinct fluxes. Taylor-expand the shifted denominators at unit mass
    # before integrating. Strip the common Gamma(1+j-d/2) of the radial Mellin.
    ans=Q()
    for m in range(2*j-1):
        for n in range(2*j-1-m):
            rem=2*j-2-m-n
            if rem%2 or m>n or (n-m)%2:
                continue
            w=rem//2
            r=(n-m)//2
            # Wick: pair both transverse z indices, then all m null q indices
            # with P, then the 2r remaining P's. q.P=2, P^2=4.
            match=Q(fac(n)*2**m*4**r,2**r*fac(r)*2**(1+(m+n)//2))
            expansion=(-1)**(m+n+w)*2**(m+n)*4**w*comb(n+w,w)
            ans+=Q(expansion,fac(2+m+n+w))*match
    return 2*Q(8,9)*ans

def main():
    assert tensor(1)==tensor(-1)
    qa={}
    for j in range(1,11):
        out=heat(j)
        assert massive(j)==out
        qa[j]=str(out)
    metrics=json.loads((W/'B10-metric-samples.json').read_bytes())['tables']['12']
    values=[(Q(16,16+i)**2,Q(16,16+j)**2,Q(w)) for i,j,w in metrics]
    assert sum(w*(Q(1,2)*(u+v)-1) for u,v,w in values)==1
    # Straight transport at j=0 on a displacement rho*e6, where p.q is
    # nonzero but both plane-wave phases are constant along the line.
    a0_line = 2*Q(-1,4)*Q(1,2)*tensor(1)[6,6][0]
    assert a0_line==Q(2,9)
    src=[Path(__file__),W/'B10-metric-samples.json',A/'outbox/NOTE-A-0012-27.md']
    out=dict(physics='commuting SUSY ghost operator p_S^2 + slash(p) Phi with Phi=-slash(F)/12; spin trace 32',
        kinematics='p=e0+i*e1, q=e0-i*e1, p.q=2; C=e2^e4^(e6+i*e8); compact normals 8,10',
        nonzero_open_trace={str(k):list(map(str,v)) for k,v in tensor(1).items()},
        both_orders_normal_derivative_diagonal_a=qa,strict_diagonal_a='0 for both polarized fluxes',
        strict_offdiagonal_a0_rho_squared=str(a0_line),independent_massive_orders=10,
        inputs={str(p.name):sha256(p.read_bytes()).hexdigest() for p in src})
    dest=W/'B10-ghost-heat.json'
    dest.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(qa,a0_line,sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
