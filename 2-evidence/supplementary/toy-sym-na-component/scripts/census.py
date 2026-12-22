"""Exact degree/arity exclusion of the lower source in the selected component residue."""
from pathlib import Path
from math import comb
import json
ROOT=Path(__file__).resolve().parents[1]
def degree(m,j):return 4-m+4*j
def ceiling(m):return 2*m-5-(m%2==0)
def main():
 rows=[]
 for k in (3,4,5):
  l=10-k;external=k-1;count=comb(8,external)//(2 if k==l else 1)
  for a,b in ((0,3),(1,2),(2,1),(3,0)):
   reason=None;survives=False
   if ceiling(k)+ceiling(l)<10:reason='summed component ceiling is below residue weight10'
   elif (k==3 and a>0) or (l==3 and b>0):reason='positive-weight supersymmetric three-point amplitude is zero'
   elif degree(k,a)<ceiling(k) or degree(l,b)<ceiling(l):reason='odd extremal daughter is pole-free and has negative dual polynomial degree'
   else:
    assert (k,l,a,b)==(3,7,0,3);survives=True;reason='classical cubic attached to unknown order-three seven-leg upper'
   rows.append({'daughter_arities':[k,l],'orders':[a,b],'unordered_colour_dressed_cuts':count,'degrees':[degree(k,a),degree(l,b)],'ceilings':[ceiling(k),ceiling(l)],'survives':survives,'reason':reason})
 assert sum(r['survives'] for r in rows)==1
 assert all(not r['survives'] for r in rows if r['orders'] in ([1,2],[2,1]))
 out={'order_three_eight_point_degree':8,'residue_weight':10,'balanced_upper_arity':7,
 'upper_degree':9,'stripped_degree':'13/2','top_spinor_test_degree':'7/2','scalar_polynomial_degree':10,
 'all_unordered_cuts':28+56+35,'planar_cubic_cuts':8,'colour_dressed_cubic_cuts':28,'rows':rows,
 'lower_source_identically_zero':True,
 'proof_dependency':'Odd extremal projections are polynomial in all transverse directions because every proper residue has strictly smaller summed daughter ceiling. A negative homogeneous dual degree then forces zero. Positive-weight cubics vanish by the unique three-point SYM Ward line and zero Mandelstam invariants.'}
 (ROOT/'results/source-census.json').write_text(json.dumps(out,indent=2))
 print('119 colour-dressed cuts; only28 classical cubic-upper cuts survive; projected lower source identically0',flush=True)
if __name__=='__main__':main()

