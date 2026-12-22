"""Totally isotropic five-plane restriction of the exact cubic-attachment complex.
No propagator is evaluated on the plane. All checks use integer polynomials.
"""
from cyclic9 import *
import random
def dot10(a,b):return sum(a[i]*b[i+5]+a[i+5]*b[i] for i in range(5))
def vecadd(a,b):return tuple(x+y for x,y in zip(a,b))
def unit(i,n=10):return tuple(int(j==i) for j in range(n))
def negv(a):return tuple(-x for x in a)
def omega_map():
 # Spinors are exterior forms on Q^5. bar-lambda=1 and r in Lambda^2.
 # Clifford creation gamma(e_i) wedges e_i. Chevalley pairing reverses r.
 twos=list(combinations(range(5),2));rows=[]
 for tri in triples(5):
  row=[]
  for two in twos:
   key,sgn=parity_sort(two+tri);row.append(-sgn if key==tuple(range(5)) else 0)
  rows.append(row)
 assert all(sum(abs(x) for x in row)==1 for row in rows)
 assert all(sum(abs(rows[i][j]) for i in range(10))==1 for j in range(10))
 # Pure-spinor and tangent conditions pair degrees 0+1 and 2+1, never 5.
 return rows

def evalform(v,n,hs):
 assert len(hs)==n and all(sum(h[i] for h in hs)==0 for i in range(5))
 images=[{i:x for i,x in enumerate(h) if x} for h in hs[:-1]]
 return subst(v,n-1,images,5)
def direct_attachment(u,hs):
 n=len(hs)-1;out=defaultdict(int)
 for i in range(n):
  args=list(hs);args[i]=tuple(a+b for a,b in zip(args[i],args[i+1]));del args[i+1]
  addto(out,evalform(u,n,args),(-1)**i)
 args=[tuple(a+b for a,b in zip(hs[-1],hs[0]))]+list(hs[1:-1])
 addto(out,evalform(u,n,args),(-1)**n)
 return clean(out)
def main():
 rec=json.loads((ROOT/'results/cyclic9.json').read_text())
 u=[{int(k):c for k,c in v.items()} for v in rec['upper_columns']]
 du=[{int(k):c for k,c in v.items()} for v in rec['incoming']]
 v=[{int(k):c for k,c in v.items()} for v in rec['middle_columns']]
 rng=random.Random(321);frames=[];tests=0;nonzero=0;reads=[]
 for f in range(3):
  hs=[tuple(rng.randint(-3,3) for _ in range(5)) for _ in range(6)]
  hs.append(tuple(-sum(h[i] for h in hs) for i in range(5)))
  ps=[h+(0,)*5 for h in hs]
  assert all(dot10(p,q)==0 for p in ps for q in ps)
  rr=SparseRank();[rr.add({i:x for i,x in enumerate(h) if x}) for h in hs];assert len(rr.rows)==5
  vals=[]
  for a,b in zip(u,du):
   left=evalform(b,7,hs);right=direct_attachment(a,hs);assert left==right
   tests+=1;nonzero+=bool(left);vals.append(left)
  reads.append([evalform(x,7,hs) for x in v])
  frames.append({'momenta':ps,'source_component_count':sum(len(x) for x in vals),
  'example_delta_upper':{str(k):c for k,c in vals[0].items()}})
 # Test that plane evaluation is substantial, not a zero-source shortcut.
 rank=SparseRank()
 for j in range(len(v)):
  col={}
  for f,read in enumerate(reads):
   for k,c in read[j].items():col[120*f+k]=c
  rank.add(col)
 p=[unit(0),unit(1),negv(vecadd(unit(0),unit(1)))]
 e=[unit(6),unit(5),unit(0)]
 assert all(dot10(p[i],e[i])==0 for i in range(3))
 cubic=sum(dot10(e[i],e[(i+1)%3])*dot10(vecadd(p[i],negv(p[(i+1)%3])),e[(i+2)%3]) for i in range(3))
 assert cubic==2
 out={'omega_r2_matrix':omega_map(),'omega_rank':10,'Omega_cubed_coefficient_count':120,
 'frames':frames,'integer_attachment_commutation_checks':tests,'nonzero_attachment_checks':nonzero,
 'sampled_middle_plane_rank_mod_1009':len(rank.rows),'YM_cubic':{'p':p,'e':e,'value':cubic},
 'note':'These are restriction/attachment controls. Vanishing of the physical BI obstruction follows from the cyclic exactness proof and its Q-closed pure-spinor realization, not from a zero sampled source.'}
 (ROOT/'results/isotropic.json').write_text(json.dumps(out,indent=2))
 print('isotropic attachments',tests,'nonzero',nonzero,'middle plane rank',len(rank.rows),'cubic',cubic,flush=True)
if __name__=='__main__':main()

