"""Reusable exact sparse operators for the first four-form descent.

Scalar polynomials are dicts {sorted spinor-index tuples: rational}.
One-form polynomials are dicts {(vector index, spinor tuple): rational}.
Uses the NULL vector frame of spencer_general, without factorials.
These functions do not differentiate physical fields. Supply r=-d1(c)
in that frame. Boundary checking is mandatory: a failed source is never
silently projected to the ideal. No physical normalization is assumed.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json,time
import numpy as np
import spencer_general as g
from spinor_quartic_harmonic_projector import setup
root=Path(__file__).parent
K2=setup()
PAIR={(i,j):[(int(a),int(K2[a,i,j])) for a in np.flatnonzero(K2[:,i,j])]
      for i in range(32) for j in range(i,32)}

def clean(p):return {k:v for k,v in p.items() if v}
def plus(p,q,scale=1):
    r=defaultdict(F,p)
    for k,v in q.items():r[k]+=scale*v
    return clean(r)

@lru_cache(None)
def contract_monomial(mon):
    # K2=2*kappa coefficient; ordered second derivatives supply factor2.
    out=defaultdict(int)
    for i in range(len(mon)):
        for j in range(i+1,len(mon)):
            rem=mon[:i]+mon[i+1:j]+mon[j+1:]
            for a,co in PAIR[mon[i],mon[j]]:out[a,rem]+=co
    return tuple(clean(out).items())

def kappa(p):
    out=defaultdict(F)
    for mon,v in p.items():
        for key,co in contract_monomial(mon):out[key]+=v*co
    return clean(out)

def tau(k):
    out=defaultdict(F)
    for (a,mon),v in k.items():
        for vv,co in g.VP[a].items():out[tuple(sorted(vv+mon))]+=v*co
    return clean(out)

def N(p):return tau(kappa(p))

def polynomial_N(coeff,p):
    out={}
    for co in reversed(coeff):out=plus(N(out),p,F(co))
    return out

def quintic_lift(r):
    assert all(len(k)==5 and tuple(sorted(k))==k for k in r)
    spec=json.loads((root/'spinor_quintic_homotopy.json').read_text())
    assert spec['status']=='CERTIFIED_QUINTIC_POLYNOMIAL_KOSZUL_HOMOTOPY'
    result=kappa(polynomial_N(spec['H_coefficients_ascending'],r))
    residual=plus(tau(result),r,-1)
    if residual:raise ValueError('The supplied quintic is not in the pure-spinor ideal; no Koszul lift was returned.')
    return result

def quartic_harmonic(r):
    assert all(len(k)==4 and tuple(sorted(k))==k for k in r)
    spec=json.loads((root/'spinor_quartic_harmonic_projector.json').read_text())
    assert spec['status']=='CERTIFIED_QUARTIC_SPINOR_HARMONIC_PROJECTOR'
    result=polynomial_N(spec['projector_polynomial_ascending'],r)
    assert not kappa(result)
    return result

def form_operator(column,form):
    out=defaultdict(F)
    for key,a in form.items():
        for row,b in column(key).items():out[row]+=a*b
    return clean(out)

def remaining_fourform_lift(r,p,q):
    """Lift r of degree(p-1,q+2) to(p,q), or reject it exactly.

    Form dictionary keys are(exterior vector tuple, spinor tuple).
    Only(p,q)=(2,2),(3,1),(4,0) is certified here.
    """
    from fourform_koszul_homotopies import tau_column,kappa_column
    assert (p,q) in [(2,2),(3,1),(4,0)]
    assert all(len(th)==p-1 and len(ss)==q+2 for th,ss in r)
    spec=json.loads((root/'fourform_koszul_homotopies.json').read_text())
    assert spec['status']=='CERTIFIED_FOURFORM_ALGEBRAIC_HOMOTOPIES'
    entry=next(v for v in spec['results'] if v['primitive_bidegree']==[p,q])
    source=form_operator(kappa_column,r);out={}
    for co in reversed(entry['H_coefficients_ascending']):
        out=plus(form_operator(kappa_column,form_operator(tau_column,out)),source,F(co))
    if plus(form_operator(tau_column,out),r,-1):
        raise ValueError('The supplied form is not in im(tau); no Koszul lift was returned.')
    return out

def main():
    start=time.time();rows=[]
    witnesses=[{(0,(0,7,31)):1},
      {(0,(0,7,31)):2,(4,(3,15,24)):-3,(10,(1,16,30)):1}]
    for k in witnesses:
        r=tau(k);lift=quintic_lift(r)
        assert tau(lift)==r
        rows.append({'input_terms':len(r),'lift_terms':len(lift),'exact_polynomial_equality':True})
        print('lift PASS',rows[-1],time.time()-start,flush=True)
    rejected=False
    try:quintic_lift({(0,)*5:1})
    except ValueError:rejected=True
    assert rejected
    r={(0,7,15,31):1,(3,12,20,25):-2};harm=quartic_harmonic(r)
    assert quartic_harmonic(harm)==harm
    ideal=tau({(0,(0,31)):1,(5,(7,24)):-2})
    assert not quartic_harmonic(ideal)
    higher=[]
    from fourform_koszul_homotopies import tau_column
    for p,q in [(2,2),(3,1),(4,0)]:
        k={(tuple(range(p)),tuple([7,24][:q])):1}
        source=form_operator(tau_column,k);out=remaining_fourform_lift(source,p,q)
        assert form_operator(tau_column,out)==source
        higher.append({'primitive_bidegree':[p,q],'source_terms':len(source),'primitive_terms':len(out),'exact_polynomial_equality':True})
    rejected_higher=False
    try:remaining_fourform_lift({((0,),(0,)*4):1},2,2)
    except ValueError:rejected_higher=True
    assert rejected_higher
    out={'status':'PASS_REUSABLE_POLYNOMIAL_KOSZUL_LIFT','lift_checks':rows,
      'nonboundary_rejected':True,'quartic_projector_idempotent':True,'quartic_ideal_annihilated':True,
      'harmonic_output_terms':len(harm),'higher_lift_checks':higher,'higher_nonboundary_rejected':True,'seconds':time.time()-start,'scope':__doc__,
      'limits':'These are implementation replay checks, not a replacement for the full weight-block operator certificates. No physical c* derivatives or full I8 prolongation are computed here.'}
    (root/'polynomial_koszul_lift.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
if __name__=='__main__':main()
