"""Exact colour-ordered action evaluation, including classical YM dressing."""
from algebra import *
from pathlib import Path
import gzip,json,random,math
ROOT=Path(__file__).resolve().parents[1]

def bracket(a,b):return a[0]*b[1]-a[1]*b[0]
SCALARS={3:(4,1),12:(5,1),5:(6,1),10:(7,-1),9:(8,1),6:(9,1)}
def fixture(seed,n=6):
 rng=random.Random(seed);ls=[(1,i+1) for i in range(n-2)]+[(1,0),(0,1)]
 ts=[(rng.randint(-4,4),rng.randint(-4,4)) for _ in range(n-2)]
 ts += [tuple(-sum(ls[i][a]*ts[i][b] for i in range(n-2)) for b in range(2)) for a in range(2)]
 ps=[outer(l,t) for l,t in zip(ls,ts)]
 assert add(*ps)==(0,)*D and all(dot(p,p)==0 and any(p) for p in ps)
 assert all(dot(p:=add(*(ps[(s+j)%n] for j in range(le))),p) for s in range(n) for le in range(2,n-1))
 return ls,ts,ps
def pols(ls,ts,states):
 es=[]
 for i,s in enumerate(states):
  if s in SCALARS:
   axis,sgn=SCALARS[s];es.append(tuple(sgn*int(j==axis) for j in range(D)))
  elif s==0:es.append(tuple(Q(x,bracket((1,9),ls[i])) for x in outer((1,9),ts[i])))
  elif s==15:es.append(tuple(-Q(x,bracket(ts[i],(2,7))) for x in outer(ls[i],(2,7))))
  else:raise ValueError(s)
 return es
def perturbiner(ps,es):
 n=len(ps);cap=n-3;P={};A={};F={}
 for le in range(1,n+1):
  for s in range(n):P[s,le]=add(*(ps[(s+j)%n] for j in range(le)))
 for le in range(1,cap+1):
  for s in range(n):
   p=P[s,le];a=es[s] if le==1 else (0,)*D
   f=[[p[i]*a[j]-p[j]*a[i] for j in range(D)] for i in range(D)]
   for k in range(1,le):
    al=A[s,k];ar=A[(s+k)%n,le-k]
    for i in range(D):
     for j in range(D):f[i][j]+=al[i]*ar[j]-al[j]*ar[i]
   if le>1:
    pl=lower(p);nv=[sum(pl[i]*f[i][j] for i in range(D)) for j in range(D)]
    for k in range(1,le):
     al=lower(A[s,k]);ar=lower(A[(s+k)%n,le-k]);fl=F[s,k];fr=F[(s+k)%n,le-k]
     for j in range(D):nv[j]+=sum(al[i]*fr[i][j]-fl[i][j]*ar[i] for i in range(D))
    a=tuple(-Q(x,dot(p,p)) for x in nv)
    assert dot(a,p)==0
    for i in range(D):
     for j in range(D):f[i][j]+=p[i]*a[j]-p[j]*a[i]
   A[s,le]=a;F[s,le]=f
 return [P[s,le] for s in range(n) for le in range(1,n+1)]+[A.get((s,le),(0,)*D) for s in range(n) for le in range(1,n+1)]

class Evaluator:
 def __init__(self,n=6):
  self.data=json.load(gzip.open(ROOT/'results'/f'planar-{n}.json.gz','rt'))['basis']
  self.arrays=None
 def mod(self,vs,p=1009):
  import numpy as np
  if self.arrays is None:
   self.arrays=[(np.array([m for m,c in b['terms']],dtype=np.int64),np.array([c for m,c in b['terms']],dtype=np.int64),b['denominator']) for b in self.data]
  def cv(x):x=Q(x);return x.numerator*pow(x.denominator,-1,p)%p
  vv=[[cv(x) for x in v] for v in vs]
  gram=np.array([[dot(a,b)%p for b in vv] for a in vv],dtype=np.int64)
  out=[]
  for inds,cs,den in self.arrays:
   if len(cs)==0:out.append(0);continue
   vals=np.ones(len(cs),dtype=np.int64)
   for k in range(6):vals=vals*gram[inds[:,k,0],inds[:,k,1]]%p
   out.append(int(np.sum(vals*(cs%p))%p)*pow(den,-1,p)%p)
  return out
 def rational(self,vs):
  scale=math.lcm(*(Q(x).denominator for v in vs for x in v))
  vv=[tuple(int(x*scale) for x in v) for v in vs]
  gram=[[dot(a,b) for b in vv] for a in vv]
  return [Q(sum(c*math.prod(gram[i][j] for i,j in mon) for mon,c in b['terms']),b['denominator']*scale**12) for b in self.data]

def source(ps,es):
 n=len(ps);assert n==6;out=Q(0)
 for s in range(3):
  left=[(s+j)%n for j in range(3)];right=[(s+3+j)%n for j in range(3)]
  p=add(*(ps[i] for i in left))
  jl=Poly([(ps[i],es[i]) for i in left]).current(neg(p),V4)
  jr=Poly([(ps[i],es[i]) for i in right]).current(p,V4)
  out-=Q(dot(jl,jr),36*dot(p,p))
 Poly.power.cache_clear();Poly.trace.cache_clear();Poly.mon.cache_clear()
 return out

if __name__=='__main__':
 import time
 ev=Evaluator();print('basis',len(ev.data),[len(b['terms']) for b in ev.data],flush=True)
 seed=0
 while True:
  try:ls,ts,ps=fixture(seed);break
  except AssertionError:seed+=1
 es=pols(ls,ts,(3,12,5,10,9,6));start=time.time()
 vs=perturbiner(ps,es)
 print('seed',seed,'mod',ev.mod(vs),'source',str(source(ps,es)),'sec',time.time()-start,flush=True)
 for k in range(6):
  ee=list(es);ee[k]=ps[k];a=ev.mod(perturbiner(ps,ee));print('gauge',k,a,flush=True);assert not any(a)

