"""Rational invariant rows on the eight-form. D extracts O2 + 5/32 O1."""
from normal_forms import *
def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))
def solve(rows,rhs):
    n=len(rows[0])
    ns=rref([list(r)+[-v] for r,v in zip(rows,rhs,strict=True)],n+1)
    particular=next((v for v in ns if v[-1]),None)
    if particular is None:raise ValueError("Inconsistent inputs")
    return [x/particular[-1] for x in particular[:-1]], [v[:-1] for v in ns if not v[-1]]
@cache
def get_tests(kind):
    vs=invariant_basis(kind)
    P4,PS,PZ=geom_vars(kind)
    j=omega(P4)
    j2=power(j,2)
    tests=detector_rows(kind,vs)
    def add(k,form):
        vec=[inner(v,form) for v in vs]
        if any(vec) and vec not in tests.values() and [-x for x in vec] not in tests.values():tests[k]=vec
    js=[omega([p]) for p in P4]
    for a,b,c,d in combinations(range(8),4):
        for i,k,l in [(b,c,d),(c,b,d),(d,b,c)]:
            prim=wedge(combo([(1,js[a]),(-1,js[i])]),combo([(1,js[k]),(-1,js[l])]))
            add('720diag'+str((a,i,k,l)),wedge(j2,prim))
    for four in combinations(range(8),4):
        for plus in combinations(four,2):
            paired=[(a,b,sg if i in plus else -sg) for i,(a,b,sg) in enumerate(P4) if i in four]
            add('720mix'+str((four,plus)),wedge(j2,hol(paired)))
    return tests
def sphere_tensor(d_g):
    vs=invariant_basis('IIB')
    data=get_tests('IIB')
    # Independent left/right Spin(7) allows the volume sum and Cayley product.
    allowed=(0,5)
    rows=[[data['g'][i] for i in allowed]]
    rhs=[d_g]
    for k,v in data.items():
        if k.startswith('720'):
            rows.append([v[i] for i in allowed])
            rhs.append(0)
    a,ns=solve(rows,rhs)
    assert not ns
    return [a[allowed.index(i)] if i in allowed else 0 for i in range(len(vs))]

def z_gradient_row():
    P4,_,_=geom_vars('IIB')
    terms=[]
    for sel in product((0,1),repeat=4):
        n=sum(sel)
        if n%2:continue
        ids=[i+4*sel[i] for i in range(4)]
        parity=(-1)**sum(a>b for a,b in combinations(ids,2))
        terms.append((Q((-1)**(n//2)*parity,4),paired_hol(P4,sorted(ids))))
    form=wedge(power(omega(P4),2),combo(terms))
    return [inner(v,form) for v in invariant_basis('IIB')]

def solve_iib(g,sphere,free_z=0):
    data=get_tests('IIB')
    zrow=z_gradient_row()
    zscale=dot(zrow,sphere)
    d_g=dot(data['g'],sphere)
    # The homogeneous O2 coefficient is zero by default in both conjugate reads.
    d_z=Q(5,32)*Q((3-2*g)*(4-2*g),3)+free_z
    eqs=[data['g'],data['Z'],data['70_0123'],zrow]
    rhs=[d_g,d_z,Q(6-g,6)*dot(data['70_0123'],sphere),Q(3-2*g,3)*zscale]
    for k,v in data.items():
        if k.startswith('720'):
            eqs.append(v)
            rhs.append(0)
    tau,ns=solve(eqs,rhs)
    assert all(dot(data['S'],a)==0 for a in ns)
    return dot(data['S'],tau)

def solve_classical(sphere):
    sphere_gradient=dot(get_tests('IIB')['70_0123'],sphere)
    data=get_tests('11D')
    keys=['70_0123']+[k for k in data if k.startswith('720')]
    tau,ns=solve([data[k] for k in keys],[Q(4,6)*sphere_gradient]+[0]*(len(keys)-1))
    assert all(dot(data['S'],a)==0 for a in ns)
    return dot(data['S'],tau)

