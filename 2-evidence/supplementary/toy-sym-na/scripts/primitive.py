"""Construct a rational primitive map for every closed universal Omega^3 source."""
from cyclic9 import *
def inverse(a):
 n=len(a);a=[[Q(x) for x in row]+[Q(int(i==j)) for j in range(n)] for i,row in enumerate(a)]
 det=Q(1)
 for k in range(n):
  j=next(i for i in range(k,n) if a[i][k])
  if j!=k:a[k],a[j]=a[j],a[k];det=-det
  x=a[k][k];det*=x;a[k]=[v/x for v in a[k]]
  for i in range(n):
   if i==k:continue
   x=a[i][k]
   if x:a[i]=[v-x*w for v,w in zip(a[i],a[k])]
 return [row[n:] for row in a],det
def main():
 d=json.loads((ROOT/'results/cyclic9.json').read_text());du=[{int(k):v for k,v in x.items()} for x in d['incoming']]
 rows=d['incoming_pivot_rows'];m=[[c.get(i,0) for c in du] for i in rows];inv,det=inverse(m);assert det
 assert all(sum(inv[i][k]*m[k][j] for k in range(22))==int(i==j) for i in range(22) for j in range(22))
 out={'selected_raw_source_rows':rows,'minor_determinant':str(det),'inverse':[[str(x) for x in row] for row in inv],
 'formula':'For any closed universal source w, primitive = sum_j U_j * (inverse * w[selected_rows])_j; d primitive = w.',
 'scope':'Unconstrained odd Omega sector. Pure-spinor/physical realization additionally uses the Q-closed correspondence explained in TOYSYM-NA.md.'}
 from plane_complex import restrict7,MONS
 plane=[restrict7(v) for v in du];rank=SparseRank();[rank.add(v) for v in plane]
 prows=rank.pivots;pm=[[c.get(i,0) for c in plane] for i in prows];pinv,pdet=inverse(pm)
 assert pdet and all(sum(pinv[i][k]*pm[k][j] for k in range(22))==int(i==j) for i in range(22) for j in range(22))
 out['five_plane']={'selected_polynomial_rows':prows,'row_encoding':'OmegaExteriorBasisIndex * 56 + monomialIndex; monomialIndex lists x-monomials of degrees 0..3 lexicographically','monomials':MONS,'minor_determinant':str(pdet),'inverse':[[str(x) for x in row] for row in pinv],
 'formula':'For any closed five-plane source w, expand after p0..p4=e0..e4 and p5=x. Read selected polynomial coefficients, multiply by inverse, and combine the same 22 covariant upper columns. This is a polynomial primitive, with constant rational coefficients.'}
 (ROOT/'results/primitive-map.json').write_text(json.dumps(out,indent=2))
 print('rational 22x22 primitive map; determinant',det,flush=True)
if __name__=='__main__':main()

