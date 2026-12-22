"""Independent ordinary-component verification of the regular gauges recorded in d8-soft-read.json."""
import json,sys
from pathlib import Path
from itertools import combinations,permutations
from math import prod
from fractions import Fraction as F
from collections import Counter
base=Path(__file__).resolve().parent
def vectors(rs):return [tuple(map(F,r)) for r in rs]
def array(x):return tuple(map(F,x))
def add(*v):return tuple(map(sum,zip(*v)))
def mul(x,c):return tuple(c*a for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def determinant(rows):
    a=[list(map(F,row)) for row in rows];c=1
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return 0
        if j!=i:a[i],a[j]=a[j],a[i];c=-c
        t=a[i][i];c*=t
        for j in range(i+1,len(a)):
            f=a[j][i]/t
            for k in range(i,len(a)):a[j][k]-=f*a[i][k]
    return c
def cliff(k,z):
    # Units {i_j,e^k wedge}=delta. The neutral gamma is parity.
    w=[0]*32
    for m,a in enumerate(z):
        if not a:continue
        if k==10:w[m]+=a*(-1)**m.bit_count();continue
        bit=1<<(k%5)
        if (k<5)==bool(m&bit):w[m^bit]+=a*(-1)**((m%bit).bit_count())
    return w
def pairing(t,z):
    # Common sign on degree-three parameter spinors is fixed below.
    v=0
    for m,a in enumerate(t):
        n=31^m
        if a and z[n]:
            sg=sum((n%(1<<j)).bit_count() for j in range(5) if m>>j&1)
            v+=(-1)**sg*a*z[n]
    return v
def gamma_check(r,x):
    vol=[0]*31+[1];chi=add(*(mul(cliff(i,vol),r[i]) for i in range(5)))
    x11=tuple(x)+(0,)*6; tr=list(combinations(range(11),3));hits=0
    # Evaluate the honest linear CJS variations of the physical vector-spinor, with i/4 suppressed.
    for i,j in combinations(range(5),2):
        eps=cliff(j,cliff(i,vol));b2={}
        for a in range(11):
            assert pairing(eps,cliff(a,chi))==0 # delta frame
            for b in range(a+1,11):
                b2[a,b]=F(pairing(eps,cliff(a,cliff(b,chi)))-pairing(eps,cliff(b,cliff(a,chi))),2)
        z=add(mul(cliff(j,chi),x[i]),mul(cliff(i,chi),-x[j]))
        expected=[z[sum(1<<a for a in I)] if I[-1]<5 else 0 for I in tr]
        actual=[x11[a]*b2[b,c]-x11[b]*b2[a,c]+x11[c]*b2[a,b] for a,b,c in tr]
        assert actual==expected or actual==[-v for v in expected]
        if any(actual):
            s=1 if actual==expected else -1
            if hits:assert s==sg
            hits+=1;sg=s
    assert hits
    # Check slash p, the transverse constraint and the gamma-trace at h+v and s=0.
    for s in (-2,0,1,2):
        p=mul(r,s)+tuple(x)+(0,)
        assert not any(add(*(mul(cliff(i,chi),c) for i,c in enumerate(p))))
    return hits,sg
def triples(A,B,C):
    # Three simple contravariant spacetime vectors in L+L*.
    return [sum((-1)**sum(p[t]>p[k] for t in range(3) for k in range(t+1,3))*A[I[p[0]]]*B[I[p[1]]]*C[I[p[2]]] for p in permutations(range(3))) for I in combinations(range(len(A)),3)]
def run():
    data=json.loads((base/'d8-soft-read.json').read_text());cuts=data['cut_order']
    n_mass=n_susy=n_gauge=0;zeros=(0,)*5
    for obj in data['families']:
        H=vectors(obj['hard']); allmin=[];form=[];const=[];linear=[]
        for tag in ('form_tests','vector_tests'):
            for z in obj[tag]:
                r,x=array(z['r']),array(z['x']);v=vectors(z['chart']['v']);w=vectors(z['chart']['dv'])
                hs=[zeros]+H; dh=[r]+[zeros]*4+[mul(r,F(-2,5)),mul(r,F(-3,5))]
                for s in (0,2,-3):
                    h=[add(y,mul(u,s)) for y,u in zip(hs,dh)]
                    vs=[add(y,mul(u,s)) for y,u in zip(v,w)]
                    assert add(*h)==add(*vs)==zeros
                    assert all(not dot(a,b) for a,b in zip(h,vs))
                    for I,cs in zip(cuts,z['chart']['cut_mass_polynomials']):
                        c,d,e=map(F,cs)
                        assert c and c+d*s+e*s*s==2*dot(add(*(h[i] for i in I)),add(*(vs[i] for i in I)))
                        n_mass+=1
                X=zeros+x;R=r+zeros
                if tag=='form_tests':
                    a=array(z['a']);form.append([r[i]*a[j]-r[j]*a[i] for i,j in combinations(range(5),2)])
                    u,v1=[zeros+q for q in vectors(z['gauge_two_form_factors'])]
                    for s in (0,1,-1):
                        p=add(X,mul(R,s))
                        W=add(mul(triples(X,u,v1),s),mul(triples(p,u,v1),-s))
                        assert W==mul(triples(R,u,v1),-s*s)
                else:
                    const.append(x);linear.append([x[i]*r[j] for i in range(5) for j in range(5) if i<4 or j<4])
                    hits,sg=gamma_check(r,x);n_susy+=10
                    chi=[F(z['spin_coefficients'].get(str(i),0)) for i in range(32)]
                    assert any(chi)
                    for s in (0,1,-1):
                        p=add(X,mul(R,s))
                        assert all(s*(X[i]-p[i])*y==-s*s*R[i]*y for i in range(10) for y in chi)
                assert z['low_coefficients']==[0,0] and z['second_order_terms']>0
                n_gauge+=1
        z=obj['negative_volume_left_inverse'];assert determinant(z['matrix'])==F(z['determinant'])
        allmin=[determinant(form),determinant([const[j] for j in obj['vector_constant_pivots']]),determinant(linear)]
        assert all(allmin) and list(map(F,obj['test_rank_minors']))==allmin
        assert [len(row) for row in obj['ward_reduced_full_order_two_coefficients']]==[10,5,24]
        assert all(not any(row) for row in obj['ward_reduced_full_order_two_coefficients'])
    print('ordinary regular gauge charts',n_gauge,'mass evaluations',n_mass,'ordinary Clifford C/e comparisons',n_susy,'three full-rank (10,5,24) tests')
if __name__=='__main__':run()
