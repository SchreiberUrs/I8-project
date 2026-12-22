"""An exact canonical T on a transverse 11D wave and a second-fibre descent test."""
import json
from fractions import Fraction as F
from itertools import combinations
import numpy as np
from E0006_b_audit import AX,SP,PAIRS,C,GG,S,E,blade,fixture,rvec,exterior3,plus,sparse
from E0006_marked import Fibre,two,metric,sigma_zeta,contracted_current,source_values
from E0006_horizontal import kernel

def exterior_grad(l,velocity,indices):
    y=[l@C@GG[a] for a in indices]
    terms=[]
    for j,a in enumerate(indices):
        args=y.copy();args[j]=velocity@C@GG[a]
        terms.append((F(-3,4),exterior3(*args)))
    return plus(*terms)

def top_field(l,indices):
    return plus((F(-3,4),exterior3(*(l@C@GG[a] for a in indices))))

def physical():
    l,b,_,_=fixture()
    gens=[(0,2),(0,6),(2,6),(1,2)]
    f=Fibre(l,b,[blade(i)@b for i in gens])
    raw3,raw4=source_values(f)
    u,v=-raw3*F(1,2),-raw4*F(1,2)
    g3,_=f.compose(3);g4,_=f.compose(4)
    assert np.array_equal(g3,F(3,2)*u) and np.array_equal(g4,F(3,2)*v)
    p=[3,0,0,0,0,5,4,0,0,0,0];indices=(2,4,8)
    assert sum(s*k*k for s,k in zip(S,p))==0
    assert all(p[i]==0 for i in indices) and p[0]!=0
    assert all(S[i]==1 for i in indices) and all(not l@C@g@u for g in GG)
    phi=top_field(l,indices);t=exterior_grad(l,u,indices);qt4=exterior_grad(l,v,indices)
    # Degree-one Taylor coefficients of the cubic polynomial, independently
    # recovered by interpolation at four integer translations.
    def secant(vec):
        return plus((F(2,3),top_field(l+vec,indices)),(F(-2,3),top_field(l-vec,indices)),
                    (F(-1,12),top_field(l+2*vec,indices)),(F(1,12),top_field(l-2*vec,indices)))
    assert t==secant(u) and qt4==secant(v)
    assert t[2068]==F(-3,256) and qt4[2564]==F(3,512)
    assert exterior_grad(l,g4,indices)==plus((F(3,2),qt4))
    def report(w):
        m=min(w);return dict(components=len(w),theta=[i for i in SP if m>>i&1],value=str(w[m]))
    return dict(momentum=p,transverse_three_form=indices,eta=int(f.eta),generators=gens,
                original_wave=report(phi),T_lambda=sparse(u),T_wave_r3=report(t),
                QT_wave_r4=report(qt4),G_wave_r4=report(exterior_grad(l,g4,indices)))

def descent():
    l,b,_,_=fixture();M=two(l,l)*metric
    def lin(v):return np.array([int(q) for q in v],dtype=np.int64)
    mats=[blade(a) for a in PAIRS]
    bare_rank,_=kernel([a@b for a in mats]);assert bare_rank==23
    B=two(b,b); piv=next((i,j) for i,j in PAIRS if B[i,j])
    matrix=[]
    for a in mats:
        dB=2*two(b,a@b)
        matrix.append([dB[i,j]-B[i,j]*F(dB[piv],B[piv]) for i,j in PAIRS])
    # Select independent actual Spin lifts to the projective plane.
    from E0003_contact import rref
    _,cols=rref(np.asarray(matrix,dtype=object).T.tolist(),len(mats))
    assert len(cols)==15
    copies=[b,rvec(E[31]+3*E[10]),rvec(3*E[31]-2*E[10])]
    forms=[];centres=[]
    for v in copies:
        bv=two(v,v);eta=(M*bv).sum();assert eta and not (bv-F(bv[piv],B[piv])*B).any()
        gens=[mats[i] for i in cols];tans=[lin(a@v) for a in gens]
        sig=[int(v@C@t) for t in tans]
        zeta={}
        for i,j in combinations(range(15),2):
            zeta[i,j]=2*int(tans[i]@C@tans[j])
            bracket=(gens[i]@gens[j]-gens[j]@gens[i])
            assert zeta[i,j]==-int(v@C@bracket@v)
        current=contracted_current(bv,l)
        form={}
        for i,j,k in combinations(range(15),3):
            vol=sig[i]*zeta[j,k]-sig[j]*zeta[i,k]+sig[k]*zeta[i,j]
            assert vol==sigma_zeta(v,[tans[i],tans[j],tans[k]])
            if vol:form[i,j,k]=sparse(current*F(-4*vol,eta**3))
        assert form;forms.append(form);centres.append(str(eta))
    assert forms[0]==forms[1]==forms[2]
    return dict(barred_spin_orbit=bare_rank,projective_plane_lifts=len(cols),spin_generator_pairs=[PAIRS[i] for i in cols],
                tested_full_three_form_slots=455,copies_eta=centres,nonzero_slots=len(forms[0]))
if __name__=='__main__':print(json.dumps(dict(physical=physical(),descent=descent()),indent=2))
