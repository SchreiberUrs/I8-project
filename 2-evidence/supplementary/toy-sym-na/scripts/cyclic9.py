"""Exact cyclic cubic-attachment complex in the Omega^3, nine-derivative sector.
Odd Omega is an unconstrained 3-form. Momentum conservation is eliminated first.
No physical BI solution coefficients are inputs.
"""
from itertools import combinations,product
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json,time,math
ROOT=Path(__file__).resolve().parents[1]

@lru_cache(None)
def triples(d):return tuple(combinations(range(d),3))
@lru_cache(None)
def basis(d):return tuple(combinations(range(len(triples(d))),3))
@lru_cache(None)
def index(d):return {x:i for i,x in enumerate(basis(d))}
def parity_sort(xs):
 if len(set(xs))<len(xs):return None,0
 return tuple(sorted(xs)),(-1)**sum(xs[i]>xs[j] for i in range(len(xs)) for j in range(i+1,len(xs)))
def addto(out,part,scale=1):
 for k,v in part.items():out[k]+=scale*v
 return out
def clean(out):return {k:v for k,v in out.items() if v}
def momentum(i,d):
 return {i:1} if i<d else {j:-1 for j in range(d)}
def plus(a,b):
 z=defaultdict(int);addto(z,a);addto(z,b);return clean(z)
@lru_cache(None)
def triple_map(srcd,dstmom,dd):
 # dstmom is tuple of source-generator images in the destination momentum basis.
 dstmom=[dict(v) for v in dstmom]
 ti={t:i for i,t in enumerate(triples(dd))};out=[]
 for tri in triples(srcd):
  z=defaultdict(int)
  for choice in product(*(list(dstmom[i].items()) for i in tri)):
   key,sgn=parity_sort([a for a,c in choice])
   if sgn:z[ti[key]]+=sgn*math.prod(c for a,c in choice)
  out.append(clean(z))
 return tuple(out),dd
def mapped_monomial(mon,tm,dd):
 out=defaultdict(int);ix=index(dd)
 for choice in product(*(list(tm[i].items()) for i in mon)):
  key,sgn=parity_sort([a for a,c in choice])
  if sgn:out[ix[key]]+=sgn*math.prod(c for a,c in choice)
 return clean(out)
@lru_cache(maxsize=50000)
def mapped_cached(sd,imagekey,dd,k):
 tm,dd=triple_map(sd,imagekey,dd)
 return mapped_monomial(basis(sd)[k],tm,dd)
def subst(vec,sd,images,dd):
 imagekey=tuple(tuple(sorted(x.items())) for x in images);out=defaultdict(int)
 for k,c in vec.items():addto(out,mapped_cached(sd,imagekey,dd,k),c)
 return clean(out)
def cyclic_projection(n,k):
 d=n-1;out=defaultdict(int)
 for r in range(n):
  images=[momentum((i+r)%n,d) for i in range(d)]
  addto(out,subst({k:1},d,images,d),(-1)**((n-1)*r))
 return clean(out)
def delta(n,vec):
 # n-input cyclic functional -> n+1 inputs; Hochschild boundary dual.
 out=defaultdict(int);dst=n;sd=n-1
 for i in range(n):
  args=[momentum(j,dst) for j in range(n+1)]
  args[i]=plus(args[i],args[i+1]);del args[i+1]
  addto(out,subst(vec,sd,args[:sd],dst),(-1)**i)
 args=[plus(momentum(n,dst),momentum(0,dst))]+[momentum(j,dst) for j in range(1,n)]
 addto(out,subst(vec,sd,args[:sd],dst),(-1)**n)
 return clean(out)
def char_wedge3(tr1,tr2,tr3):return Q(tr1**3-3*tr1*tr2+2*tr3,6)
def cyclic_dimension(n):
 # trace std(r^k)=#fixed points in permutation representation minus one
 def h(k):return n-1 if k%n==0 else -1
 def a(k):return char_wedge3(h(k),h(2*k),h(3*k))
 vals=[char_wedge3(a(k),a(2*k),a(3*k)) for k in range(n)]
 dim=sum((-1)**((n-1)*k)*vals[k] for k in range(n))/n
 assert dim.denominator==1
 return int(dim),list(map(str,vals))

class SparseRank:
 def __init__(self,p=1009):self.p=p;self.rows={};self.pivots=[]
 def add(self,vec):
  p=self.p;v={k:c%p for k,c in vec.items() if c%p}
  while v:
   k=min(v)
   if k not in self.rows:
    inv=pow(v[k],-1,p);v={i:c*inv%p for i,c in v.items()};self.rows[k]=v;self.pivots.append(k);return True
   mul=v[k];rr=self.rows[k]
   for i,c in rr.items():
    x=(v.get(i,0)-mul*c)%p
    if x:v[i]=x
    elif i in v:del v[i]
  return False

def projected_basis(n,p=1009):
 dim,ch=cyclic_dimension(n);rank=SparseRank(p);cols=[];seeds=[]
 for k in range(len(basis(n-1))):
  v=cyclic_projection(n,k)
  if rank.add(v):cols.append(v);seeds.append(k)
  if len(cols)==dim:break
 assert len(cols)==dim
 return cols,seeds,ch

def main():
 start=time.time();u,us,uc=projected_basis(6);print('upper',len(basis(5)),'cyclic',len(u),'sec',time.time()-start,flush=True)
 v,vs,vc=projected_basis(7);print('middle',len(basis(6)),'cyclic',len(v),'sec',time.time()-start,flush=True)
 du=[delta(6,x) for x in u]
 for x in du:assert subst(x,6,[momentum((i+1)%7,6) for i in range(6)],6)==x
 ddu=[delta(7,x) for x in du];assert all(not x for x in ddu)
 r1=SparseRank();[r1.add(x) for x in du];print('incoming rank',len(r1.rows),'d2 integer zeros',len(ddu),flush=True)
 dv=[];r2=SparseRank()
 for i,x in enumerate(v):
  y=delta(7,x)
  assert subst(y,7,[momentum((j+1)%8,7) for j in range(7)],7)=={k:-c for k,c in y.items()}
  dv.append(y);r2.add(y)
  if i%20==0:print('outgoing',i+1,'rank',len(r2.rows),'sec',round(time.time()-start,2),flush=True)
 assert len(r1.rows)+len(r2.rows)==len(v),(len(r1.rows),len(r2.rows),len(v))
 out={'sector':'Lambda^3(Lambda^3 conserved momentum labels); odd Omega; cyclic odd Psi',
 'raw_dimensions':[len(basis(5)),len(basis(6)),len(basis(7))],
 'cyclic_dimensions':[cyclic_dimension(n)[0] for n in (6,7,8)],
 'characters':{'6':uc,'7':vc},'prime':1009,
 'upper_seeds':us,'middle_seeds':vs,'incoming_rank':len(r1.rows),'outgoing_rank':len(r2.rows),
 'incoming_pivot_rows':r1.pivots,'outgoing_pivot_rows':r2.pivots,'cyclic_membership_checked':True,'integer_d_squared_zero':True,'cohomology_dimension_Q':0,
 'upper_columns':[{str(k):c for k,c in x.items()} for x in u],
 'middle_columns':[{str(k):c for k,c in x.items()} for x in v],
 'incoming':[{str(k):c for k,c in x.items()} for x in du],
 'outgoing':[{str(k):c for k,c in x.items()} for x in dv]}
 (ROOT/'results/cyclic9.json').write_text(json.dumps(out,separators=(',',':')))
 print('EXACT characteristic-zero cohomology vanishes by integer complex and rank saturation.',flush=True)
if __name__=='__main__':main()

