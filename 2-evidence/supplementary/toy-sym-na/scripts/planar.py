"""Compile single-trace covariant actions to exact planar Gram polynomials.
Noncommutative word intervals encode colour; no finite-N trace identities used.
Classical Yang-Mills dressing is supplied numerically by Berends-Giele currents.
"""
from functools import lru_cache
from itertools import permutations,product
from collections import defaultdict
from math import factorial
from pathlib import Path
import json,gzip,time,argparse
from basis import BASIS
ROOT=Path(__file__).resolve().parents[1]

def compositions(n,k):
 if k==1:
  if n>=1:yield (n,)
  return
 for a in range(1,n-k+2):
  for rest in compositions(n-a,k-1):yield (a,)+rest

class Compiler:
 def __init__(self,n):self.n=n;self.maxa=n-3
 def vid(self,kind,start,length):return kind*self.n*self.n+(start%self.n)*self.n+length-1
 def a(self,start,length):return self.vid(1,start,length) if length<=self.maxa else None
 @lru_cache(None)
 def jet(self,ops,start,length):
  # Index slots are operator indices, in order, followed by the two F slots.
  out=defaultdict(int);start%=self.n
  if not ops:
   a=self.a(start,length);p=self.vid(0,start,length)
   if a is not None:out[(p,a)]+=1;out[(a,p)]-=1
   for left in range(1,length):
    x=self.a(start,left);y=self.a(start+left,length-left)
    if x is not None and y is not None:out[(x,y)]+=1;out[(y,x)]-=1
  else:
   op,tail=ops[0],ops[1:]
   if op[0]=='D':
    p=self.vid(0,start,length)
    for vec,c in self.jet(tail,start,length).items():out[(p,)+vec]+=c
    for left in range(1,length):
     x=self.a(start,left);y=self.a(start+left,length-left)
     if x is not None:
      for vec,c in self.jet(tail,(start+left)%self.n,length-left).items():out[(x,)+vec]+=c
     if y is not None:
      for vec,c in self.jet(tail,start,left).items():out[(y,)+vec]-=c
   else:
    # [D_i,D_j]=ad(F_ij), [D_i,[D_j,D_k]]=ad(D_i F_jk).
    coeff_ops=() if op[0]=='C' else (('D',op[1]),)
    for left in range(1,length):
     for vv,c in self.jet(coeff_ops,start,left).items():
      for ww,d in self.jet(tail,(start+left)%self.n,length-left).items():out[vv+ww]+=c*d
     for vv,c in self.jet(coeff_ops,(start+left)%self.n,length-left).items():
      for ww,d in self.jet(tail,start,left).items():out[vv+ww]-=c*d
  return {k:v for k,v in out.items() if v}
 def compile(self,entities):
  n=self.n;k=len(entities);out=defaultdict(int)
  # Cyclicity removes rotations of the entities; keep entity zero first.
  for rest in permutations(range(1,k)):
   order=(0,)+rest
   labels=[x for idx in order for x in tuple(i for op in entities[idx][0] for i in op[1:])+entities[idx][1]]
   pairs=[tuple(j for j,x in enumerate(labels) if x==i) for i in range(1,7)]
   for lens in compositions(n,k):
    for start in range(n):
     pos=start;jets=[]
     for idx,le in zip(order,lens):
      jets.append(self.jet(entities[idx][0],pos%n,le));pos+=le
     if any(not j for j in jets):continue
     for factors in product(*(list(j.items()) for j in jets)):
      vec=tuple(v for vs,c in factors for v in vs);coef=1
      for vs,c in factors:coef*=c
      mon=tuple(sorted(tuple(sorted((vec[a],vec[b]))) for a,b in pairs))
      out[mon]+=coef
  out={k:v for k,v in out.items() if v}
  return {'denominator':factorial(k-1),'terms':[[list(map(list,mon)),c] for mon,c in sorted(out.items())]}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=6);args=ap.parse_args();comp=Compiler(args.n);start=time.time();data=[]
 for i,entities in enumerate(BASIS):
  row=comp.compile(entities);data.append(row);print('n',args.n,'basis',i,'monomials',len(row['terms']),'seconds',round(time.time()-start,2),flush=True)
 payload=json.dumps({'n':args.n,'vector_count':2*args.n**2,'basis':data},separators=(',',':')).encode()
 target=ROOT/'results'/f'planar-{args.n}.json.gz';tmp=target.with_suffix('.tmp')
 tmp.write_bytes(gzip.compress(payload,mtime=0));tmp.replace(target)
 print('Compiled',len(data),'operators',flush=True)
if __name__=='__main__':main()
