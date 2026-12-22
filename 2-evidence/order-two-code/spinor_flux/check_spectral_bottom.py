"""Independent Clifford-pair calculation and residual checks for a physical spectral input."""
from spectral_bottom import *
from flint import fmpq_poly
# A second single-leg Clifford read uses adjacent Witt-pair factorization.
def direct_gamma(ix,state):
    if len(set(ix))!=len(ix):return state,0
    I,s=idxsort(ix)
    for j in reversed(range(6)):
        A=[a for a in I if a//2==j]
        if len(A)==2:
            s*=Q(1,2) if state&(1<<j) else Q(-1,2)
        elif A:
            state,u=gamma(A[0],state);s*=u
    return state,s
def direct_flux(F,s):
    def spin(ix):
        val=Q()
        for m,x in s.items():
            j,z=direct_gamma(ix,m);j,t=charge(j);val+=s.get(j,0)*x*z*t
        return val
    R=M(11,11)
    for a,b in combinations(range(11),2):
        z=Q()
        for A,f in F.items():
            for perm in permutations(A):
                ff=f*sg(perm)
                if perm[:2]==(a,b):z+=ff*spin(perm[2:])
                # The raising and lowering on the contracted four cancel.
                z+=Q(lower(a)*lower(b),24)*ff*spin((flip(a),flip(b))+perm)
        v=z/6
        R[flip(a),b]+=fmpq(str(up(a)*v))
        R[flip(b),a]-=fmpq(str(up(b)*v))
    R2=R*R;R4=R2*R2
    return Q(str(sum(R4[i,i] for i in range(11))-sum(R2[i,i] for i in range(11))**2/4))
def run():
    F={(4,5,8,10):Q(2),(0,2,4,6):Q(2)}
    # Degree-eight univariate interpolation takes ordinary evaluations of
    # the endomorphism trace; these do not use antisymmetrization recursion.
    nodes=list(range(-4,5));values=[direct_flux(F,{0:1,31:t}) for t in nodes]
    V=M([[t**j for j in range(9)] for t in nodes]);x=V.solve(M([[str(q)] for q in values]))
    R=blocks(F,Q(1,6));X=coeff_reader(R)
    assert all(str(x[k,0])==str(X((0,)*(8-k)+(31,)*k)) for k in range(9))
    assert str(x[2,0])=='16/81'
    w=(4,)*5;sol,rec=solve(0,8,w,lambda _,t:X(t))
    sample=((0,),(0,0,0,0,1,31));assert sol[sample]==Q(272,2187)
    # An even permutation of the first three creation modes preserves the
    # spin vacuum, volume, charge conjugation and all coordinate norms.
    perm=(1,2,0,3,4)
    def va(a):return 2*perm[a//2]+a%2 if a<10 else 10
    def ss(m):
        q=[perm[j] for j in range(5) if m&(1<<j)]
        return sum(1<<j for j in q),sg(q)
    F2={tuple(sorted(map(va,A))):v*sg(tuple(map(va,A))) for A,v in F.items()}
    X2=coeff_reader(blocks(F2,Q(1,6)));y,_=solve(0,8,w,lambda _,t:X2(t))
    z={}
    for (A,S),v in sol.items():
        V=tuple(map(va,A));spins=[ss(m) for m in S]
        z[tuple(sorted(V)),tuple(sorted(i for i,_ in spins))]=v*sg(V)*prod(s for _,s in spins)
    assert y==z
    return dict(physical_flux_components=[[list(A),str(v)] for A,v in F.items()],weight=w,**rec,
                orthogonal_solution_nonzeros=len(sol),spinor_trace_coefficient=str(x[2,0]),
                k_1_6_sample=str(sol[sample]),permutation_checked=True,raw_single_spin_node_checks=9)
if __name__=='__main__':print(json.dumps(run()))
