"""Exact component controls: physical charge algebra, soft fermion, and cubic attachment."""
from component import *
from cubic_control import omega
from linear import Rank
from itertools import product
def qcols(hs):
 return [[(-1)**i*project(h,a,j) for i,h in enumerate(hs) for j in screen(h)] for a in range(5)]
def positive(hs,a,b):
 return [(-1)**i*(h[a]*int(j==b)-h[b]*int(j==a)) for i,h in enumerate(hs) for j in screen(h)]
def wedge_read(hs,start,masks):
 occ=[4*i+j for i,m in enumerate(masks) for j in range(4) if m>>j&1]
 assert len(occ)==6
 H=add(hs[start],hs[(start+1)%8]);ans=Q(0)
 for pos,v in enumerate(occ):
  i,j=divmod(v,4)
  if i not in (start,(start+1)%8):continue
  hp=screen(hs[i])[j]
  w=(-1)**i*(Q(H[hp])-Q(hs[i][hp],hs[i][pivot(hs[i])])*H[pivot(hs[i])])
  m=list(masks);m[i]^=1<<j
  ans+=(-1)**(5-pos)*volume(hs,tuple(m))*w
 return (-1)**(start+1)*ans
def masks_of(occ,n):
 out=[0]*n
 for x in occ:i,j=divmod(x,4);out[i]|=1<<j
 return tuple(out)
def main():
 rng=random.Random(987);records=[];sewchecks=0;wardchecks=0
 for seed in (0,1,2):
  hs=tuple(fixture(8,seed));q=qcols(hs);ps=[positive(hs,a,b) for a,b in combinations(range(5),2)]
  assert all(sum(a*b for a,b in zip(row,p))==0 for row in q for p in ps)
  for k in range(8):
   masks=masks_of(sorted(rng.sample(range(32),6)),8)
   for a in range(8):assert sewn(hs,a,masks)==wedge_read(hs,a,masks);sewchecks+=1
  outputs=[]
  while len(outputs)<2:
   m=masks_of(sorted(rng.sample(range(32),5)),8)
   if volume(hs,m):outputs.append(m)
  for recseed in (17,31):
   bs=recoil(hs,recseed)
   for m in outputs:
    base=volume(hs,m);reads=read_attachment(hs,bs,m)
    assert reads==[(-1)**a*base/2 for a in range(8)]
    wardchecks+=8
    physical=[]
    for u in range(2):
     val=Q(0)
     for a in range(8):
      order=[(a+j)%8 for j in range(8)]
      daughter=[add(hs[order[0]],hs[order[1]])]+[hs[i] for i in order[2:]]
      val+=2*reads[a]*upper(daughter)[u]/base
     physical.append(val)
    assert physical==attachment(hs)
    records.append({'physical_attachment':list(map(str,physical)),'seed':seed,'recoil_seed':recseed,'h':hs,'b':[[str(x) for x in b] for b in bs],'masks':m,'volume':str(base),'unit_cubic_reads':list(map(str,reads))})
 # At three points, five creators and seven independent annihilators leave a unique Ward line.
 hs=tuple(fixture(3,17));q=qcols(hs);pc=[positive(hs,a,b) for a,b in combinations(range(5),2)]
 def rational_rank(rows):
  from fractions import Fraction
  rr={};pivs=[]
  for row in rows:
   row=list(map(Q,row))
   for p,v in sorted(rr.items()):
    x=row[p]
    if x:row=[a-x*b for a,b in zip(row,v)]
   p=next((i for i,x in enumerate(row) if x),None)
   if p is not None:rr[p]=[x/row[p] for x in row]
  return len(rr)
 assert rational_rank(q)==5 and rational_rank(pc)==7
 # Soft fermion: chi=s i_r Omega, p=x+s r. Dirac equation follows from x(r)=0.
 # Verify exterior gamma anticommutators and this identity as integer maps.
 def wedge(form,j):
  out={}
  for mask,c in form.items():
   if mask>>j&1:continue
   out[mask|1<<j]=c*(-1)**((mask&((1<<j)-1)).bit_count())
  return out
 def contract(form,j):
  out={}
  for mask,c in form.items():
   if not mask>>j&1:continue
   out[mask^(1<<j)]=c*(-1)**((mask&((1<<j)-1)).bit_count())
  return out
 def ad(*terms):
  d={}
  for t in terms:
   for k,c in t.items():d[k]=d.get(k,0)+c
  return {k:c for k,c in d.items() if c}
 for mask in range(32):
  for i in range(5):
   for j in range(5):
    got=ad(contract(wedge({mask:1},j),i),wedge(contract({mask:1},i),j))
    assert got==({mask:1} if i==j else {})
 r=(1,2,-1,3,1);x=(2,-1,0,0,0);nu=ad(*[{k:r[j]*c for k,c in contract({31:1},j).items()} for j in range(5)])
 assert sum(a*b for a,b in zip(r,x))==0
 for s in (1,2,3):
  chi={k:s*c for k,c in nu.items()}
  dr=ad(*[{k:s*r[j]*c for k,c in contract(chi,j).items()} for j in range(5)])
  dx=ad(*[{k:2*x[j]*c for k,c in wedge(chi,j).items()} for j in range(5)])
  assert not ad(dr,dx)
 out={'direct_sewing_equals_exterior_identity':sewchecks,'slope_cancelled_component_reads':wardchecks,
 'records':records,'three_point_creator_rank':5,'three_point_annihilator_rank':7,
 'physical_multiplet':'Lambda^*(L/<h>), parity 1+exterior_degree: 8 bosons + 8 fermions',
 'Clifford_checks':32*25,'soft_spinor_checks':3,'soft_spinor_r':r,'soft_spinor_x':x,
 'note':'No pure-spinor variables or results enter these component checks.'}
 (ROOT/'results/component-controls.json').write_text(json.dumps(out,indent=2))
 print('sewing identities',sewchecks,'slope-cancelled component reads',wardchecks,'ordinary Clifford checks800; soft spinor verified',flush=True)
if __name__=='__main__':main()

