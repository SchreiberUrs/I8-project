"""Exact sparse image test with a dual obstruction witness.

This is a general algebraic helper for the next I8 source calculation.
It does NOT construct that source. Row labels may be the cochain keys
used by spencer_dimension_two_fields.py, and entries are rationals.
"""
from fractions import Fraction as F
import secondary_exact as e

def clean(v):return {k:F(a) for k,a in v.items() if a}

def pairing(l,v):return sum((a*v.get(k,0) for k,a in l.items()),F(0))

def solve(columns,source):
    columns=[clean(v) for v in columns];source=clean(source)
    basis={}
    for j,col in enumerate(columns):
        rem,co=e.reduce(col,basis,True)
        origin={j:F(1)};e.submul(origin,co,F(1))
        if rem:
            p=min(rem);a=rem[p]
            basis[p]=({k:v/a for k,v in rem.items()}, {k:v/a for k,v in origin.items()})
    rem,coords=e.reduce(source,basis,True)
    if not rem:
        rebuilt={}
        for j,a in coords.items():
            for k,b in columns[j].items():rebuilt[k]=rebuilt.get(k,F(0))+a*b
        assert clean(rebuilt)==source
        return {'in_image':True,'rank':len(basis),'coordinates':coords}
    r=min(rem);dual={r:F(1)}
    # Transpose the actual forward reduction, in reverse pivot order.
    for p,(b,_) in reversed(sorted(basis.items())):
        a=pairing(dual,b)
        if a:dual[p]=dual.get(p,F(0))-a
    dual=clean(dual)
    assert all(pairing(dual,col)==0 for col in columns)
    value=pairing(dual,source);assert value==rem[r] and value
    return {'in_image':False,'rank':len(basis),'dual_obstruction':dual,'value':value,'residual':rem}

def regression():
    # A source in the image, a source violating a relation, and redundant
    # columns exercise both branches and the returned exact witnesses.
    cols=[{0:2,1:1,3:3},{1:3,2:2,3:-1},{0:4,1:2,3:6}]
    src={0:F(2,3),1:F(1,3)+6,2:4,3:1-2}
    good=solve(cols,src);assert good['in_image']
    bad=solve(cols,{0:1});assert not bad['in_image']
    assert solve([], {})['in_image']
    assert not solve([], {5:1})['in_image']
    print('PASS_EXACT_AFFINE_SOURCE_HELPER; actual I8 source not supplied')

if __name__=='__main__':regression()
