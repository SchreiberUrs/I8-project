"""Calibrate the ordinary three-gluon cubic against the finite component Ward line."""
from component import *
def omega(h):return (-1)**pivot(h)*h[pivot(h)]
def vector_wave(h,mask):
 inds=[screen(h)[j] for j in range(4) if mask>>j&1]
 if len(inds)==1:return tuple(int(i==inds[0]) for i in range(5))+(0,)*5
 assert len(inds)==3
 vectors=[tuple(int(i==j) for i in range(5)) for j in inds]
 alpha=[det([h]+vectors+[tuple(int(i==j) for i in range(5))]) for j in range(5)]
 return (0,)*5+tuple(alpha)
def dot(a,b):return sum(a[i]*b[i+5]+a[i+5]*b[i] for i in range(5))
def cubic(ps,es):
 return sum(dot(es[i],es[(i+1)%3])*dot(tuple(a-b for a,b in zip(ps[i],ps[(i+1)%3])),es[(i+2)%3]) for i in range(3))
def main():
 hs=tuple(fixture(3,17));ps=[tuple(-x for x in h)+(0,)*5 for h in hs];ratios=set();nonzero=0;checks=0
 ones=[1<<j for j in range(4)];threes=[15^m for m in ones]
 from itertools import product
 for oneleg in range(3):
  for masks in product(*[ones if i==oneleg else threes for i in range(3)]):
   comps=tuple(15^m for m in masks)
   predicted=volume(hs,comps)
   for h,c,m in zip(hs,comps,masks):
    predicted*=omega(h)*parity_sort([j for j in range(4) if c>>j&1]+[j for j in range(4) if m>>j&1])
   actual=cubic(ps,[vector_wave(tuple(-x for x in h),m) for h,m in zip(hs,masks)])
   if predicted:ratios.add(actual/predicted);nonzero+=1
   else:assert actual==0
   checks+=1
 print('cubic checks',checks,'nonzero',nonzero,'ratios',list(map(str,ratios)),flush=True)
 assert len(ratios)==1 and next(iter(ratios))
 (ROOT/'results/cubic-calibration.json').write_text(json.dumps({'checks':checks,'nonzero':nonzero,'ratio':str(next(iter(ratios))),'momenta':hs},indent=2))
if __name__=='__main__':main()

