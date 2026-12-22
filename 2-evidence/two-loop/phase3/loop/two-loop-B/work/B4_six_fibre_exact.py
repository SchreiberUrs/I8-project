"""Rational rank of the allowed local low-mode adjustments used in the upper bound."""
from fractions import Fraction
from B4_six_three_plane import ROOT,sys,json
import spin7_trace_fibre as B
import five_soft_boundary as S
def rank(vs):
    piv={}
    for v in vs:
        a={m:Fraction(z) for m,z in v.items() if z}
        while a:
            k=min(a);z=a[k]
            if k not in piv:
                piv[k]={i:q/z for i,q in a.items()};break
            for i,c in piv[k].items():
                a[i]=a.get(i,0)-z*c
                if not a[i]:del a[i]
    return len(piv)
def main():
    r=json.loads((ROOT/'geometric-flag-basis.json').read_bytes())
    vs=[v for row in r for h in range(row['geometric_multiplicity']) for v in B.basis(row['a'],row['b'],h)]
    broken=[B.broken(v) for v in vs]
    soft=[B.summed((w,S.soft_casimir(k)) for k,w in v.items()) for v in vs]
    out=[rank(vs),rank(broken),rank(soft)]
    print('exact Q low fibre ranks',out,flush=True)
    return out
if __name__=='__main__':main()
