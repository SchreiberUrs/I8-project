"""Colour-ordered six-point supersymmetry Ward extraction, without BI coefficients."""
from evaluate import *
from itertools import product,permutations,combinations_with_replacement
import argparse,time

def gsign(states):
 order=[4*i+A for A in range(4) for i,s in enumerate(states) if s>>A&1]
 return (-1)**sum(order[i]>order[j] for i in range(len(order)) for j in range(i+1,len(order)))
@lru_cache(None)
def assignments(m):return tuple(set(permutations(m)))
def wardrow(ls,ts,states):
 counts=[sum(s>>a&1 for s in states) for a in range(4)]
 assert len(set(counts))==1
 if counts[0]==2:
  c=gsign(states)
  for A in range(4):
   i,j=[i for i,s in enumerate(states) if s>>A&1];c*=bracket(ls[i],ls[j])
  return [c]
 assert counts[0]==3
 rows=[]
 for A in range(4):
  a,b,c=[i for i,s in enumerate(states) if s>>A&1];vals=[]
  for j in range(2):
   ms={j:bracket(ts[2],ts[3]),2:bracket(ts[3],ts[j]),3:bracket(ts[j],ts[2])}
   vals.append(bracket(ls[a],ls[b])*ms.get(c,0)-bracket(ls[a],ls[c])*ms.get(b,0)+bracket(ls[b],ls[c])*ms.get(a,0))
  rows.append(vals)
 return [gsign(states)*sum(rows[0][a]*rows[1][b]*rows[2][c]*rows[3][d] for a,b,c,d in assignments(m)) for m in combinations_with_replacement(range(2),4)]

class Elim:
 def __init__(self,p):self.p=p;self.piv={}
 def cv(self,x):
  x=Q(x)
  return x.numerator*pow(x.denominator,-1,self.p)%self.p if self.p else x
 def add(self,row):
  row=list(map(self.cv,row));p=self.p
  for j,rr in sorted(self.piv.items()):
   x=row[j]
   if x:row=[(a-x*b)%p if p else a-x*b for a,b in zip(row,rr)]
  j=next((i for i,x in enumerate(row[:-1]) if x),None)
  if j is None:
   if row[-1]:return False
   return True
  x=pow(row[j],-1,p) if p else 1/row[j];row=[a*x%p if p else a*x for a in row]
  for k,rr in list(self.piv.items()):
   x=rr[j]
   if x:self.piv[k]=[(a-x*b)%p if p else a-x*b for a,b in zip(rr,row)]
  self.piv[j]=row
  return True
def samples(count,seed=456):
 rng=random.Random(seed)
 pools={}
 for degree in (2,3):
  for m in range(degree+1):
   # m negative gluons, h positive gluons, remaining scalars.
   nscalar=2*(degree-m);h=6-m-nscalar
   if h<0:continue
   pools[degree,m]=[s for s in product(SCALARS,repeat=nscalar) if all(sum(v>>A&1 for v in s)==degree-m for A in range(4))]
 keys=list(pools)
 for ix in range(count):
  degree,m=keys[ix%len(keys)];st=list(rng.choice(pools[degree,m]))+[15]*m+[0]*(6-2*degree+m);rng.shuffle(st)
  yield degree,tuple(st)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--count',type=int,default=100);ap.add_argument('--seed',type=int,default=0);ap.add_argument('--prime',type=int,default=1009);ap.add_argument('--rational',action='store_true');args=ap.parse_args()
 p=0 if args.rational else args.prime;ev=Evaluator();seed=args.seed
 while True:
  try:ls,ts,ps=fixture(seed);break
  except AssertionError:seed+=1
 el=Elim(p);data=[];start=time.time()
 for ix,(degree,st) in enumerate(samples(args.count)):
  es=pols(ls,ts,st);vs=perturbiner(ps,es)
  vals=ev.mod(vs,p) if p else ev.rational(vs);src=source(ps,es)
  wr=wardrow(ls,ts,st);wv=wr+[0]*5 if degree==2 else [0]+wr
  row=vals+[-x for x in wv]+[-src]
  ok=el.add(row)
  data.append({'states':st,'degree':degree,'row':list(map(str,row)),'consistent':ok})
  out={'seed':seed,'prime':p,'lambda':ls,'tilde_lambda':ts,'momenta':ps,'columns':'19 action coefficients, MHV function, 5 NMHV functions, RHS','data':data,'rref':{str(k):list(map(str,v)) for k,v in el.piv.items()}}
  (ROOT/'results'/f'ward-{seed}-{p}.json').write_text(json.dumps(out,indent=2))
  print(ix+1,'rank',len(el.piv),'ok',ok,'sec',round(time.time()-start,2),flush=True)
  if not ok:raise AssertionError('Second-order sampled system inconsistent: inspect conventions/ansatz; not an order-three obstruction.')
 print('pivots',sorted(el.piv),flush=True)
if __name__=='__main__':main()

