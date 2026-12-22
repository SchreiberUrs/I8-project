"""Ordinary CJS wave testers of the raw D9 pure-ghost read on the fixed nine-plane."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import isqrt
from pathlib import Path
import gzip,hashlib,json,runpy,sys
from A0012_nine_plane import TRACK,PUBLIC,R,add,scale,dot,hdata,project,duals,momenta,slopes
from A0012_ward_charts import neg_matrix,basis,PAIRS
from A0012_graph_adjoint import STRATEGY
sys.path.insert(0,str(STRATEGY))
import verify_detector_polarizations as vp

G=runpy.run_path(str(PUBLIC.parents[3]/'2-evidence/two-loop/gateA/A2-clifford-lab.py'))
unit=lambda n,i:tuple(int(i==j) for j in range(n))
def sparse(v):return {i:x for i,x in enumerate(v) if x}
def acc(d,k,v):
    if v:
        d[k]=d.get(k,0)+v
        if not d[k]:del d[k]
def lin(v,rows):
    d={}
    for k,c in v.items():
        for l,b in rows[k].items():acc(d,l,c*b)
    return d
def gslash(v,s):
    return G['spinadd'](*[(c,G['gamma'](i,s)) for i,c in v.items()])
def iota(v,z):
    y={}
    for a,c in enumerate(v):
        if not c:continue
        for k,b in G['formcontract'](z,a).items():acc(y,k,c*b)
    return y
def form(h,a):
    nu=iota(h,{31:1});return (0,({}, {k<<5:v for k,v in iota(a,nu).items()}))
def odd(h,x):
    assert dot(h,x)==0
    return (1,{(i+5,k):c*w for i,c in enumerate(x) for k,w in iota(h,{31:1}).items() if c*w})
def physical(p,psi):
    # Test all three free vector-spinor equations in the transverse gauge.
    rows=[{k:v for (a,k),v in psi.items() if a==i} for i in range(11)]
    t=G['spinadd'](*[(v,rows[G['dual'](i)]) for i,v in p.items()])
    gam=G['spinadd'](*[(1,G['gamma'](i,z)) for i,z in enumerate(rows)])
    return not t and not gam and all(not gslash(p,v) for v in rows)
def rs_gauge(h,n,psi):
    out=dict(psi);longitudinal={}
    for (i,k),v in psi.items():
        if i<5:acc(longitudinal,k,n[i]*v)
    for i,c in enumerate(h):
        for k,v in longitudinal.items():acc(out,(i,k),-c*v)
    assert physical(sparse(h),out)
    return out
def shear_basis(n,v):
    return [sparse(tuple(int(i==j)+(v[j-5]*n[i]-n[j-5]*v[i] if i<5 and 5<=j<10 else 0) for j in range(11))) for i in range(11)]
def vectorboost(rho):
    out=[]
    for i in range(11):
        d={i:1}
        if i==4:
            for j,c in enumerate(R):acc(d,j,(rho-1)*c)
        if 5<=i<10:acc(d,9,(1/rho-1)*R[i-5])
        out.append(d)
    return out
def wedge_images(forms,transform):
    ans={}
    for mask,value in forms.items():
        piece={0:value}
        for i in range(11):
            if mask&(1<<i):piece=G['formwed_vec'](transform[i],piece)
        # formwed_vec wedges each new vector on the left, reversing order.
        k=mask.bit_count();sg=(-1)**(k*(k-1)//2)
        for key,v in piece.items():acc(ans,key,sg*v)
    return ans
def moved(state,h,n,vel,rho):
    trans=shear_basis(n,vel);boost=vectorboost(rho)
    M=[lin(x,boost) for x in trans]
    neg=sparse((0,)*5+tuple(n));dual=sparse((0,)*5+tuple(vel))
    def spin(s):
        z=G['spinadd']((1,s),(Q(1,2),gslash(dual,gslash(neg,s))))
        pr=gslash(sparse(R),G['gamma'](9,z))
        return G['spinadd']((1,z),(Q(rho-1,2),pr))
    # Spin boost computed after multiplying the spinor by sqrt(rho).
    p=lin(sparse(h),M)
    if state[0]:
        psi=rs_gauge(h,n,state[1]);out={}
        for a in range(11):
            z=spin({k:v for (i,k),v in psi.items() if a==i})
            for i,c in M[a].items():
                for k,w in z.items():acc(out,(i,k),c*w)
        assert physical(p,out)
        return p,('psi',out)
    hh,C=state[1];assert not hh
    c=wedge_images(C,M);assert c and not iota([p.get(G['dual'](i),0) for i in range(11)],c)
    return p,('C',c)
def slot_n(h0,h,endpoint):
    for j in range(4):
        a=unit(4,j)+(-R[j],)
        if dot(a,h0) and dot(a,endpoint):return scale(Q(1,dot(a,h)),a)
    for t in range(1,9):
        y=tuple(t**k for k in range(4));a=y+(-dot(y,R[:4]),)
        if dot(a,h0) and dot(a,endpoint):return scale(Q(1,dot(a,h)),a)
    raise ArithmeticError('zero projected hard momentum')
def coeffs(q):
    kind,t=q
    return [kind,[[list(k) if isinstance(k,tuple) else k,str(v)] for k,v in sorted(t.items())]]
def transport(x,rho,sigma):
    z=json.loads((TRACK/'work/A0012-nine-plane.json').read_bytes())
    h0,v,cuts=hdata();H=[add(h,scale(x,t)) for h,t in zip(h0,v)]
    N=[slot_n(a,h,add(a,d)) for a,h,d in zip(h0,H,v)]
    xyz=duals(H,z['pivots'],z['free_coordinates']);A,B,C=xyz
    legs=momenta(H,xyz,rho,sigma)
    slopes_at_h=slopes(H,xyz,cuts)
    unit_masses=sum(bool(a+sigma*b+rho*rho*c) for a,b,c in slopes_at_h)
    if x==1:assert unit_masses==501
    velocities=[]
    for i,h in enumerate(H):
        y=add(A[i],scale(sigma,B[i]),scale(rho*rho,C[i]))
        velocities.append(y+(rho*rho*h[4]-dot(y,R[:4]),))
        assert dot(velocities[-1],h)==0
    pair=(0,2)
    nb=basis(neg_matrix(H,pair),pair,15)
    assert [i for i,j in nb['positive']]==[0]*5+[2]
    groups=[[] for _ in range(10)]
    for i,j in nb['positive']:
        mask=1<<j if j<5 else sum(1<<a for a in PAIRS[j-5]);groups[i].append({mask:1})
    def move(i,state):
        p,w=moved(state,H[i],N[i],velocities[i],rho)
        # Equal to the independently constructed fixed-plane table, expanded
        # back into the original e_i,f_i basis.
        q=legs[i];actual=add(tuple(q[:4])+(0,)+(0,)*6,
            scale(q[4],R+(0,)*4+(1,0)),(0,)*5+tuple(q[5:])+(-dot(q[5:],R[:4]),0))
        assert p==sparse(actual),(i,p,actual)
        return w
    states=[];ranks=[]
    for i in range(8):
        skip=next(j for j in range(4) if h0[i][j])
        nstates=[]
        for j in range(4):
            if j==skip:continue
            u=form(H[i],unit(5,j))
            for eps in groups[i]:u=G['charge'](sparse(H[i]),eps,u)
            nstates.append(move(i,u))
        support=sorted({k for _,s in nstates for k in s})
        from A0012_nine_plane import qmatrix
        rank=qmatrix([[s.get(k,0) for k in support] for _,s in nstates]).rank()
        assert rank==3,ranks
        states.append([coeffs(s) for s in nstates]);ranks.append(rank)
    for i in (8,9):
        nstates=[]
        for j in range(4):
            base=unit(5,j);xx=add(base,scale(-Q(h0[i][j],h0[i][4]),unit(5,4)))
            xt=add(xx,scale(-dot(xx,H[i]),N[i]))
            nstates.extend((move(i,form(H[i],base)),move(i,odd(H[i],xt))))
        states.append([coeffs(s) for s in nstates])
    # The pure rigid ghost is a scalar Fock vacuum before the common boost.
    # Its scaled boost is computed without any per-leg null shear.
    ghost=G['spinadd']((1,{0:1}),(Q(rho-1,2),gslash(sparse(R),G['gamma'](9,{0:1}))))
    # Three gravitini and one symmetry parameter each carry a removed sqrt(rho).
    return dict(x=x,rho=str(rho),sigma=str(sigma),det=nb['determinant'],hard_duals=nb['positive'],
                centered_quotient_rank=ranks,proper_mass_units=unit_masses,states=states,
                ghost=[[k,str(v)] for k,v in ghost.items()],spin_boost_factor=str(1/rho**2),
                charge_unit='six rQ factors: r^6=-8, hard determinant in normalized physical q units')
def main():
    outputs=[transport(i,Q(4),Q(7)) for i in (0,1)]
    fun,w=vp.load_public()
    weights=[(i,str(x),vp.screens(fun[i])) for i,x in enumerate(w) if x]
    raw=json.dumps(dict(charts=outputs,raw_row=weights,trace='alternating two orientations times four axes, 1/8'),
                   separators=(',',':')).encode()
    (TRACK/'work/A0012-top-waves.json.gz').write_bytes(gzip.compress(raw,mtime=0))
    print(json.dumps(dict(charts=[{k:v for k,v in out.items() if k not in ('states','ghost')} for out in outputs],
        slot_basis_species=[[s[0] for s in leg] for leg in outputs[-1]['states']],
        pure_products=8*len(weights),weighted_spin_source=['rigid epsilon','3 gravitini','7 three-forms'],
        mom_degree='top ghost-one observable prior to lower attachments',hash=hashlib.sha256(raw).hexdigest()),indent=2))
if __name__=="__main__":main()

