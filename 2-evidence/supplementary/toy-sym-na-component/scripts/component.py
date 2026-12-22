"""Ordinary on-shell 10D SYM multiplet and cubic sewing in a Witt frame.
Finite physical module Lambda^*(L/<h>), 8 bosons + 8 fermions.
No pure-spinor variables, auxiliary superfields, or pure-spinor identities.
"""
from symbols import *
from functools import lru_cache
from itertools import combinations
from math import comb
def parity_sort(seq):
 return (-1)**sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))
def pivot(h):return next(i for i,x in enumerate(h) if x)
def screen(h):return tuple(i for i in range(5) if i!=pivot(h))
def project(h,a,j):
 r=pivot(h);return Q(int(a==j))-Q(h[j],h[r])*int(a==r)
@lru_cache(None)
def volume(hs,masks):
 occ=[(i,j) for i,mask in enumerate(masks) for j in range(4) if mask>>j&1]
 if len(occ)!=5:return Q(0)
 return det([[(-1)**i*project(hs[i],a,screen(hs[i])[j]) for i,j in occ] for a in range(5)])
@lru_cache(None)
def sewn(hs,start,masks):
 n=len(hs);assert n==8
 order=[(start+j)%n for j in range(n)];a,b=order[:2];rest=order[2:];H=add(hs[a],hs[b])
 left=(hs[a],hs[b],tuple(-x for x in H));right=(H,)+tuple(hs[i] for i in rest)
 k=5-masks[a].bit_count()-masks[b].bit_count()
 if k<0 or k>4:return Q(0)
 grades=[(1+m.bit_count())%2 for m in masks]
 sign=(-1)**sum(grades[order[i]]*grades[order[j]] for i in range(8) for j in range(i+1,8) if order[i]>order[j])
 omega=(-1)**pivot(left[2])*left[2][pivot(left[2])]
 ans=Q(0)
 for inds in combinations(range(4),k):
  mask=sum(1<<j for j in inds);other=15^mask
  eps=parity_sort(list(inds)+[j for j in range(4) if other>>j&1])
  ans+=eps*volume(left,(masks[a],masks[b],mask))*volume(right,(other,)+tuple(masks[i] for i in rest))
 return sign*omega*ans
def read_attachment(hs,bs,outmasks):
 occ=[4*i+j for i,m in enumerate(outmasks) for j in range(4) if m>>j&1]
 assert len(occ)==5
 vals=[]
 for a in range(8):
  c=Q(0)
  for v in range(32):
   if v in occ:continue
   i,j=divmod(v,4);m=list(outmasks);m[i]|=1<<j
   c+=(-1)**(i+sum(x<v for x in occ))*bs[i][screen(hs[i])[j]]*sewn(hs,a,tuple(m))
  H=add(hs[a],hs[(a+1)%8]);b=add(bs[a],bs[(a+1)%8]);slope=2*sum(x*y for x,y in zip(H,b));assert slope
  vals.append(c/slope)
 return vals
def recoil(hs,seed):
 n=len(hs);rng=random.Random(seed);mat=[]
 for i,h in enumerate(hs):mat.append([Q(h[j]) if k==i else Q(0) for k in range(n) for j in range(5)])
 for j in range(5):mat.append([Q(int(j==a)) for i in range(n) for a in range(5)])
 piv=[];r=0
 for c in range(5*n):
  p=next((i for i in range(r,len(mat)) if mat[i][c]),None)
  if p is None:continue
  mat[p],mat[r]=mat[r],mat[p];x=mat[r][c];mat[r]=[v/x for v in mat[r]]
  for i in range(len(mat)):
   if i!=r:
    x=mat[i][c]
    if x:mat[i]=[a-x*b for a,b in zip(mat[i],mat[r])]
  piv.append(c);r+=1
  if r==len(mat):break
 free=[i for i in range(5*n) if i not in piv]
 while True:
  b=[Q(0)]*(5*n)
  for i in free:b[i]=Q(rng.randint(-3,3))
  for j,c in enumerate(piv):b[c]=-sum(mat[j][i]*b[i] for i in free)
  bs=[tuple(b[5*i:5*i+5]) for i in range(n)]
  if all(sum(x*y for x,y in zip(add(hs[i],hs[(i+1)%n]),add(bs[i],bs[(i+1)%n]))) for i in range(n)):break
 assert all(sum(x*y for x,y in zip(h,b))==0 for h,b in zip(hs,bs))
 assert all(sum(b[j] for b in bs)==0 for j in range(5))
 return bs
def main():
 hs=tuple(fixture(8,0));bs=recoil(hs,123);rng=random.Random(12)
 while True:
  occ=sorted(rng.sample(range(32),5));m=[0]*8
  for x in occ:i,j=divmod(x,4);m[i]|=1<<j
  base=volume(hs,tuple(m))
  if base:break
 vals=read_attachment(hs,bs,tuple(m))
 print('masks',m,'base',base,'ratios',[str(x/base) for x in vals],flush=True)
 out={'h':hs,'b':[[str(x) for x in b] for b in bs],'masks':m,'five_charge_volume':str(base),'cubic_attachment_over_slope':list(map(str,vals)),'ratios':list(map(str,[x/base for x in vals]))}
 (ROOT/'results/component-sewing-initial.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()

