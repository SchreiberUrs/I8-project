"""Exact quotient of the cyclic sector on a totally isotropic five-plane.
Six conserved independent formal momenta at seven fields have two Schouten
relations in the cyclic Omega^3 sector. We compute them as polynomial identities.
"""
from cyclic9 import *
from itertools import combinations_with_replacement
import random
MONS=tuple(m for k in range(4) for m in combinations_with_replacement(range(5),k))
MI={m:i for i,m in enumerate(MONS)}
@lru_cache(None)
def restrict_raw(k):
 # Fix p0,...,p4 to a basis. Set p5=sum_i x_i p_i.
 ti={t:i for i,t in enumerate(triples(5))};images=[]
 for q in basis(6)[k]:
  tri=triples(6)[q];z=[]
  if 5 not in tri:z=[(ti[tri],(),1)]
  else:
   for a in range(5):
    key,sgn=parity_sort(tuple(a if i==5 else i for i in tri))
    if sgn:z.append((ti[key],(a,),sgn))
  images.append(z)
 out=defaultdict(int)
 for choice in product(*images):
  key,sgn=parity_sort([c[0] for c in choice])
  if sgn:
   mon=tuple(sorted(i for c in choice for i in c[1]))
   out[index(5)[key]*len(MONS)+MI[mon]]+=sgn*math.prod(c[2] for c in choice)
 return clean(out)
def restrict7(v):
 out=defaultdict(int)
 for k,c in v.items():addto(out,restrict_raw(k),c)
 return clean(out)
class TrackedRank:
 def __init__(self,p=1000003):self.p=p;self.rows={};self.rel=[]
 def add(self,v,col):
  p=self.p;v={k:c%p for k,c in v.items() if c%p};w={col:1}
  while v:
   k=min(v)
   if k not in self.rows:
    inv=pow(v[k],-1,p);self.rows[k]=({i:c*inv%p for i,c in v.items()},{i:c*inv%p for i,c in w.items()});return
   rr,ww=self.rows[k];mul=v[k]
   for target,src in ((v,rr),(w,ww)):
    for i,c in src.items():
     x=(target.get(i,0)-mul*c)%p
     if x:target[i]=x
     elif i in target:del target[i]
  self.rel.append(w)
def lift(c,p):
 for d in range(1,101):
  n=(c*d)%p;n=n if n<=p//2 else n-p
  if abs(n)<=100:return Q(n,d)
 raise ValueError(c)
def main():
 start=time.time();data=json.loads((ROOT/'results/cyclic9.json').read_text())
 cols=lambda name:[{int(k):c for k,c in v.items()} for v in data[name]]
 middle=cols('middle_columns');incoming=cols('incoming');outgoing=cols('outgoing')
 rcols=[restrict7(v) for v in middle];rk=TrackedRank()
 for i,c in enumerate(rcols):rk.add(c,i)
 relations=[]
 for rel in rk.rel:
  q={i:lift(c,rk.p) for i,c in rel.items()}
  check=defaultdict(Q)
  for i,c in q.items():addto(check,rcols[i],c)
  assert not clean(check)
  relations.append(q)
 assert len(rk.rows)==160 and len(relations)==2
 # Independence: each tracked relation has its own last nonzero column with 1.
 assert len(set(max(r) for r in relations))==2
 ri=SparseRank();[ri.add(restrict7(v)) for v in incoming];assert len(ri.rows)==22
 print('exact five-plane middle dimension 160; incoming 22; two integer-polynomial relations',flush=True)
 rng=random.Random(741);frames=[];images=[]
 for f in range(3):
  hs=[tuple(int(i==j) for j in range(5)) for i in range(5)]
  hs += [tuple(rng.randint(-3,3) for _ in range(5)) for _ in range(2)]
  hs += [tuple(-sum(h[j] for h in hs) for j in range(5))]
  image=[{j:x for j,x in enumerate(h) if x} for h in hs[:-1]]
  framecols=[subst(v,7,image,5) for v in outgoing]
  images.append(framecols);frames.append(hs)
  print('outgoing frame',f+1,'seconds',round(time.time()-start,2),flush=True)
 ro=SparseRank();selected=[]
 for j in range(len(outgoing)):
  col={120*f+k:c for f,fc in enumerate(images) for k,c in fc[j].items()}
  if ro.add(col):selected.append(j)
 assert len(ro.rows)==138
 # The outgoing restriction annihilates the exact Schouten relations.
 for rel in relations:
  for fc in images:
   z=defaultdict(Q)
   for j,c in rel.items():addto(z,fc[j],c)
   assert not clean(z)
 out={'raw_polynomial_rows':120*len(MONS),'middle_dimension_Q':160,'incoming_rank_mod_1009':22,
 'outgoing_rank_mod_1009':138,'cohomology_dimension_Q':0,'relation_rank_prime':rk.p,
 'exact_relations':[{str(k):str(c) for k,c in rel.items()} for rel in relations],
 'frames':frames,'outgoing_selected_columns':selected,'outgoing_pivot_rows':ro.pivots,
 'proof':'Exact two kernel vectors plus modular rank 160 bound the polynomial restriction rank over Q. Cubic attachment preserves these identities; integer d^2=0 bounds outgoing rank by 160-22. A sampled modular rank 138 attains that bound. Hence no cohomology on the entire five-plane polynomial sector.',
 'middle_restriction':[{str(k):c for k,c in v.items()} for v in rcols],
 'outgoing_evaluations':[[{str(k):c for k,c in v.items()} for v in fc] for fc in images]}
 (ROOT/'results/plane-complex.json').write_text(json.dumps(out,separators=(',',':')))
 print('FIVE-PLANE H=0: 22+138=160',flush=True)
if __name__=='__main__':main()

