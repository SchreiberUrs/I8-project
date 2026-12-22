"""Exact two-transverse-direction regularity and colour soft-root controls."""
from component import *
from spaces import ROOTB,rootrotate,rootcoords,plus
from linear import Rank
def cuts(n):
 return [I for k in range(2,n-1) for I in combinations(range(n),k)
         if k<n-k or (k==n-k and 0 in I)]
def slopes(hs,bs,cs):
 return [2*sum(sum(hs[i][j] for i in I)*sum(bs[i][j] for i in I) for j in range(5)) for I in cs]
def main():
 records=[];cs=cuts(8);assert len(cs)==119
 for hseed in (0,1,2):
  hs=tuple(fixture(8,hseed));found=False
  for trial in range(100):
   a=recoil(hs,400+2*trial);b=recoil(hs,401+2*trial)
   A=slopes(hs,a,cs);B=slopes(hs,b,cs)
   if all(B) and all(A[i]*B[j]!=A[j]*B[i] for i,j in combinations(range(119),2)):
    found=True;break
  assert found,('no regular transverse pair',hseed)
  records.append({'h_seed':hseed,'trial':trial,'h':hs,'a':[[str(x) for x in row] for row in a],
   'b':[[str(x) for x in row] for row in b],'A':list(map(str,A)),'B':list(map(str,B)),
   'nonzero_pairwise_slope_minors':119*118//2})
 # Seven colour insertions: commutator at each hard leg is a difference of two insertions.
 incidence=[[int(j==i)-int(j==(i-1)%7) for j in range(7)] for i in range(7)]
 rank=Rank();[rank.add({j:x for j,x in enumerate(row) if x}) for row in incidence]
 assert len(rank.rows)==6
 defects=[rootcoords(plus((1,f),(-1,rootrotate(f)))) for f in ROOTB]
 rank=Rank();[rank.add({j:x for j,x in enumerate(row) if x}) for row in defects]
 assert len(rank.rows)==12
 # Direct colour-ordered YM vertex with a longitudinal soft leg.
 def dot(v,w):return sum(v[i]*w[i+5]+v[i+5]*w[i] for i in range(5))
 def v3(ps,es):
  return sum(dot(es[i],es[(i+1)%3])*dot(tuple(ps[i][j]-ps[(i+1)%3][j] for j in range(10)),es[(i+2)%3]) for i in range(3))
 controls=[]
 for t in (1,2,3):
  q=tuple(t*int(i==5) for i in range(10));k=tuple(int(i==0) for i in range(10))
  e=tuple(int(i==1) for i in range(10));f=tuple(int(i==6) for i in range(10))
  p=tuple(-x-y for x,y in zip(q,k));num=v3((q,k,p),(q,e,f));den=dot(p,p)
  assert num==den==2*t
  controls.append({'tau':t,'longitudinal_vertex':num,'channel_mass':den,'ratio':1})
 out={'cuts':[list(I) for I in cs],'regular_frames':records,
 'families':'p_i(z,t)=h_i+z*a_i+t*b_i in L+L*, exactly null and conserving',
 'colour_insertion_incidence':incidence,'colour_incidence_rank':6,
 'polynomial_root_defect_rank':12,'soft_gluon_vertex_controls':controls}
 (ROOT/'results/regularity-soft-root.json').write_text(json.dumps(out,indent=2))
 print('3 regular frames; 119 nonzero slopes and 7021 distinct-root minors each; colour rank6, soft-root rank12')
if __name__=='__main__':main()

