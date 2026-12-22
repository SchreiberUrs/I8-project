"""Marked CK cubic. Direct r^3,r^4 source and independent UV rank/forest controls."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
import json
import numpy as np
from E0006_b_audit import AX,SP,S,GG,C,E,PAIRS,alternator,blade,fixture,form,rvec,sparse

def two(v,w):
    a=np.zeros((11,11),dtype=object)
    for i,j in PAIRS:
        a[i,j]=v@C@blade((i,j))@w
        a[j,i]=-a[i,j]
    return a

sig=rvec(S)
metric=sig[:,None]*sig

def trans(B,P):
    # B^ab P^cd Gamma_bcd with ordered c,d.
    out=np.zeros((11,32,32),dtype=object)
    for b in AX:
        tmp=np.zeros((32,32),dtype=object)
        for i,j in PAIRS:
            if P[i,j] and b not in (i,j):
                tmp+=2*P[i,j]*S[b]*S[i]*S[j]*form((b,i,j))
        for a in AX:
            if B[a,b]: out[a]+=B[a,b]*tmp
    return out

class Fibre:
    def __init__(self,l,b,rr):
        self.l=l;self.b=b;self.rr=rr
        self.M=two(l,l)*metric;self.B=two(b,b);self.P=[two(b,r) for r in rr]
        self.eta=(self.M*self.B).sum()
        self.phi=[(self.M*P).sum() for P in self.P]
        self.one=[trans(self.B,P) for P in self.P]
        self.two={(i,j):trans(self.P[i],self.P[j])-trans(self.P[j],self.P[i]) for i,j in combinations(range(len(rr)),2)}
        e=self.eta
        # R0=B p/eta. These R1,R2 signs obey the projected Q descent.
        self.H={}
        for i,h in enumerate(self.one): self.H[i,]=h*F(1,e**2)
        for (i,j),h in self.two.items():
            self.H[i,j]=2*h*F(1,e**2)-4*(self.phi[i]*self.one[j]-self.phi[j]*self.one[i])*F(1,e**3)
        self.R={ij:H@l for ij,H in self.H.items()}

    def on_right(self,a,ij,u):
        # u^alpha d_lambda^alpha [M_ab R_ij^b]; includes all denominators.
        dm=2*two(self.l,u)*metric
        de=(dm*self.B).sum()
        e=self.eta
        if len(ij)==1:
            dh=-2*self.one[ij[0]]*F(de,e**3)
        else:
            i,j=ij
            dpi=(dm*self.P[i]).sum();dpj=(dm*self.P[j]).sum()
            dh=-4*(self.two[ij]*de+dpi*self.one[j]-dpj*self.one[i])*F(1,e**3)
            dh+=12*(self.phi[i]*self.one[j]-self.phi[j]*self.one[i])*F(de,e**4)
        deriv=self.H[ij]@u+dh@self.l
        return self.M[a]@deriv,dm[a]@self.R[ij]

    def compose(self,n):
        # External test theta at n=3 or lambda at n=4, no x dependence.
        # Only the outer R2 can act on the coefficient of the inner differential.
        terms=[];density=[]
        allslots=tuple(range(n))
        for left in combinations(allslots,2):
            right=tuple(i for i in allslots if i not in left)
            sg,_=alternator(left+right)
            val=np.zeros(32,dtype=object);den=val.copy()
            # The simple ambient R2 represents a tangent operator modulo
            # the vector shift. Test every M-contracted direction.
            for v in self.M.T@self.R[left]:
                assert not any(self.l@C@g@v for g in GG)
            for a,u in enumerate(self.R[left]):
                if any(u):
                    x,y=self.on_right(a,right,u)
                    val+=sg*x;den+=sg*y
            terms.append(val);density.append(den)
        assert not any(sum(density))
        return sum(terms)+sum(density),terms

def sigma_zeta(b,rr):
    x,y,z=rr
    return 2*((b@C@x)*(y@C@z)-(b@C@y)*(x@C@z)+(b@C@z)*(x@C@y))

def contracted_current(B,l):
    return sum((2*B[i,j]*S[i]*S[j]*(blade((i,j))@l) for i,j in PAIRS),np.zeros(32,dtype=object))

def source_values(f):
    # T=8 eta^-3 B^ab (bar r)(rr) N_ab; Q=q+r d_bar.
    # The full three- and four-forms are evaluated before choosing a D slot.
    l,b,r=f.l,f.b,f.rr;e=f.eta;mb=f.M
    current=contracted_current(f.B,l)
    volume=sigma_zeta(b,r[:3])
    s3=8*F(volume,e**3)*current
    s4=np.zeros(32,dtype=object)
    for a,v in enumerate(r):
        others=[t for i,t in enumerate(r) if i!=a]
        w=sigma_zeta(b,others);dw=sigma_zeta(v,others)
        de=2*(mb*f.P[a]).sum()
        dbcur=2*contracted_current(f.P[a],l)
        s4+=8*(-1)**a*(F(1,e**3)*(dw*current+w*dbcur)-F(3*de*w,e**4)*current)
    return s3,s4


def contact_control():
    l,b,_,p=fixture()
    gens=[(0,2),(0,6),(2,6),(1,2)]
    f=Fibre(l,b,[blade(ij)@b for ij in gens])
    # Independently pin the R1 sign to R0 in the CK D convention.
    g=-2*C@sum((int(p[i])*GG[i] for i in AX),np.zeros_like(E))
    r0=(f.B@p)*F(1,f.eta)
    first=[]
    for i in range(4):
        ds=2*(f.P[i]@p-r0*f.phi[i])*F(1,f.eta)
        qx=f.R[i,]@g@l
        assert not any(f.M@(ds-qx))
        first.append(sparse(f.M@ds))
    assert any(first)
    raw3,raw4=source_values(f)
    lhs3,parts3=f.compose(3);lhs4,parts4=f.compose(4)
    # One conversion between the explicitly defined raw current and the
    # canonical T in R^a M_ab R^b=3/2 {Q,T}. Fix one r^3 component only.
    conversion=F(2,3)*lhs3[31]/raw3[31]
    assert conversion==F(-1,2)
    assert not any(lhs3-F(3,2)*conversion*raw3) and any(lhs3)
    assert not any(lhs4-F(3,2)*conversion*raw4) and any(lhs4)
    return dict(generators=gens,eta=int(f.eta),triple_volume=str(sigma_zeta(b,f.rr[:3])),
                raw_to_canonical_T=str(conversion),projected_R1_descent=first,
                RMR_theta_r3=sparse(lhs3),canonical_QT_theta_r3=sparse(conversion*raw3),
                RMR_lambda_r4=sparse(lhs4),canonical_QT_lambda_r4=sparse(conversion*raw4),
                r3_uncombined_spin31=[str(v[31]) for v in parts3],
                r4_uncombined_spin7=[str(v[7]) for v in parts4])

def cyclic_signs():
    # Exact constant term on a two-torus, three independent odd waves.
    # R1=partial_x, R2=exp(m x) partial_y; the density divergence is zero.
    # M12=1; S=[R1,R2] is live. Odd sources are ordered E,L,H.
    m=1;e=(1,2);l=(2,3);h=(-4,-5)
    assert e[0]+l[0]+h[0]+m==e[1]+l[1]+h[1]==0
    def val(u,v): return u[0]*v[1]-u[1]*v[0]
    bare,left,right=val(l,h),val(h,e),val(e,l)
    source_right=m*h[1];source_left=-m*l[1]
    assert (bare,left,right)==(2,-3,-1)
    assert left==bare+source_right and right==bare+source_left
    return dict(bare_external=bare,bare_left=left,bare_right=right,
                S_on_right=source_right,S_on_left_in_ELH_order=source_left)

def order_rank():
    shape={'planar':(3,3,1),'nonplanar':(3,2,2)}
    table={}
    for name,ns in shape.items():
        assert sum(ns)==7
        losses=sum(n//2 for n in ns)
        table[name]=dict(raw_bare_orders=2*7+9,ordinary_original_normal_rows=18,
            bare_coarse_numerator_power=2*7+9-18-2,
            one_R_or_source_orders=2*7+8,
            saturated_path_losses=losses,
            one_R_or_source_quadratic_path_ceiling=2*7+8-18-losses,
            proper_cycle_hard_lines=[7-n for n in ns],
            common_forest_upper_degrees=[11-2*(7-n)+5 for n in ns])
    # Three compulsory odd derivatives in U and one arbitrary bare field.
    # All eight three-index tensors and all four choices of bare slot.
    xy=[(1,2),(3,-1),(-2,4),(-2,-5)]
    assert list(map(sum,zip(*xy)))==[0,0]
    def altern(rows):
        out=[]
        for pi in permutations(range(4)):
            sg,_=alternator(pi)
            out.append(sg*prod(rows[i][pi[i]] for i in range(4)))
        return out
    x,y=zip(*xy);ones=[1]*4
    count=0
    for b in range(4):
        for inds in product((0,1),repeat=3):
            rows=[(x,y)[i] for i in inds];rows.insert(b,ones)
            terms=altern(rows)
            assert all(terms) and sum(terms)==0
            count+=1
    escape=sum(altern([ones,x,y,[a*b for a,b in xy]]))
    assert escape
    return dict(shapes=table,rank_tensors_checked=count,nonzero_assignments_per_tensor=24,
                differentiated_slot_escape_control=escape)

if __name__=='__main__':
    print(json.dumps(dict(contact=contact_control(),cyclic=cyclic_signs(),orders=order_rank()),indent=2))
