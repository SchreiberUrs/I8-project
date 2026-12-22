"""A regular conserving component chart at a zero longitudinal leg."""
from component import *
from linear import inverse
def main():
 rng=random.Random(283);hfull=fixture(7,11);r=hfull[0]
 hs=list(hfull);hs[0]=(0,)*5;hs[-1]=add(hs[-1],r)
 j=next(i for i,x in enumerate(r) if x);k=next(i for i in range(5) if i!=j)
 x=[Q(1),Q(2),Q(3),Q(5),Q(7)];x[j]=-sum(r[a]*x[a] for a in range(5) if a!=j)/r[j]
 assert all(sum(h[a]*x[a] for a in range(5)) for h in hs[1:])
 # Six on-shell constraints and five conservation constraints for hard dual momenta.
 A=[[Q(hs[i][a]) if i==b else Q(0) for b in range(1,7) for a in range(5)] for i in range(1,7)]
 A += [[Q(int(a==j)) for b in range(1,7) for a in range(5)] for j in range(5)]
 rhs=[Q(0)]*6+[-v for v in x]
 # Select a genuine rational full-rank pivot block at s=0.
 aug=[row[:] for row in A];pivs=[];row=0
 for c in range(30):
  p=next((i for i in range(row,11) if aug[i][c]),None)
  if p is None:continue
  aug[row],aug[p]=aug[p],aug[row];v=aug[row][c];aug[row]=[a/v for a in aug[row]]
  for i in range(11):
   if i!=row:
    v=aug[i][c];aug[i]=[a-v*b for a,b in zip(aug[i],aug[row])]
  pivs.append(c);row+=1
  if row==11:break
 assert len(pivs)==11
 ai,minor=inverse([[row[j] for j in pivs] for row in A]);free=[i for i in range(30) if i not in pivs]
 cs=[I for n in (2,3) for I in combinations(range(7),n)]
 for trial in range(100):
  vals=[Q(0)]*30
  for c in free:vals[c]=rng.randint(-5,5)
  residual=[r-sum(a[c]*vals[c] for c in free) for a,r in zip(A,rhs)]
  for c,rr in zip(pivs,ai):vals[c]=sum(a*b for a,b in zip(rr,residual))
  vs=[tuple(x)]+[tuple(vals[5*i:5*i+5]) for i in range(6)]
  masses=[2*sum(sum(hs[i][j] for i in I)*sum(vs[i][j] for i in I) for j in range(5)) for I in cs]
  if all(masses):break
 else:raise AssertionError('No regular chart')
 assert all(sum(h[j]*v[j] for j in range(5))==0 for h,v in zip(hs,vs))
 assert all(sum(v[j] for v in vs)==0 for j in range(5))
 assert sum(r[j]*x[j] for j in range(5))==0
 out={'h_at_s0':hs,'soft_r':r,'dual_at_s0':[[str(v) for v in row] for row in vs],
 'hard_constraint_pivot_columns':pivs,'pivot_minor_at_s0':str(minor),
 'nonzero_proper_masses':list(map(str,masses)),
 'regular_extension':'h0(s)=s*r,h6(s)=h6(0)-s*r; v0=x fixed; keep free hard dual entries fixed and solve the same pivot block. Its determinant is nonzero at s=0.',
 'soft_spinor':'chi0(s)=s*i_r Omega; (i_(s*r)+2*x wedge)chi0(s)=0, since x(r)=0',
 'positive_order':1}
 (ROOT/'results/zero-leg-chart.json').write_text(json.dumps(out,indent=2))
 print('regular zero-longitudinal-leg chart: exact pivot minor',minor,'and56 nonzero proper masses')
if __name__=='__main__':main()

