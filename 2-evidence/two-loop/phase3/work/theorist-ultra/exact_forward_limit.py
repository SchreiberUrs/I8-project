"""Evaluate each BCFW rational function over Q(t) and sum its Laurent coefficients at zero."""
import os,sys,hashlib,json,time,random
from pathlib import Path
from fractions import Fraction as Q
if os.environ.get('I8_FLINT_PATH'):sys.path.insert(0,os.environ['I8_FLINT_PATH'])
from flint import fmpq_poly as Poly,fmpq
import recoil_supergravity as grav
import three_cut_susy as three
from exceptional_gravity_suite import fixture
from exceptional_gravity_check import box
def poly(a):
    if isinstance(a,Poly):return a
    if isinstance(a,Q):return Poly([fmpq(a.numerator,a.denominator)])
    return Poly([a])
class Rat:
    def __init__(self,a,b=1):
        n,d=poly(a),poly(b)
        if not d:raise ZeroDivisionError
        if not n:self.n,self.d=Poly(),Poly([1]);return
        if len(d)>1:
            g=n.gcd(d)
            if len(g)>1:n=n//g;d=d//g
        lead=d.leading_coefficient()
        self.n,self.d=n/lead,d/lead
    def __bool__(self):return bool(self.n)
    def __eq__(self,x):
        if x==0 and not isinstance(x,Rat):return not self.n
        x=r(x);return self.n==x.n and self.d==x.d
    def __neg__(self):return Rat(-self.n,self.d)
    def __add__(self,x):
        x=r(x)
        if not x:return self
        if not self:return x
        if self.d==x.d:return Rat(self.n+x.n,self.d)
        return Rat(self.n*x.d+x.n*self.d,self.d*x.d)
    __radd__=__add__
    def __sub__(self,x):return self+-r(x)
    def __rsub__(self,x):return r(x)+-self
    def __mul__(self,x):
        x=r(x)
        return Rat(self.n*x.n,self.d*x.d)
    __rmul__=__mul__
    def __truediv__(self,x):
        x=r(x);return Rat(self.n*x.d,self.d*x.n)
    def __rtruediv__(self,x):return r(x)/self
    def __pow__(self,k):return Rat(self.n**k,self.d**k)
def r(x):return x if isinstance(x,Rat) else Rat(x)
def scalar(a=0,b=1):
    if isinstance(a,Rat) or isinstance(b,Rat):return r(a)/b
    return Q(a,b)
def ord0(p):return next(j for j in range(len(p)) if p[j])
def laurent(f):
    f=r(f)
    if not f:return {}
    i,j=ord0(f.n),ord0(f.d);v=i-j
    if v>0:return {}
    A,B=f.n.right_shift(i),f.d.right_shift(j);out=[]
    for k in range(1-v):
        out.append((A[k]-sum(B[u]*out[k-u] for u in range(1,k+1)))/B[0])
    return {v+i:Q(str(x)) for i,x in enumerate(out) if x}
def exact(site,a,recoil,order):
    source=fixture(site,recoil);target,count=box(a,source)
    oldG,oldT=grav.F,three.F
    grav.F=three.F=scalar
    try:
        L,R=source(4,a,Rat(Poly([0,1])))
        rid=list(range(a,4))+[4,5,6];p=list(range(len(R)));random.Random(order).shuffle(p)
        R=[R[i] for i in p];rid=[rid[i] for i in p];lid=list(range(a))+[4,5,6]
        (A,left),=grav.trees(L,2)
        from collections import Counter
        total=Counter();pieces=0;lowest=0
        for B,right in grav.trees(R,3):
            w=0
            for I,x in left.items():
                xs=tuple(lid[i] for i in I)
                for J,y in right.items():
                    ys=tuple(rid[i] for i in J)
                    if set(xs)&set(ys) or set(xs+ys)!={0,1,4,5,6}:continue
                    seq=xs+ys
                    w+=x*y*(-1)**sum(i>j for k,i in enumerate(seq) for j in seq[k+1:])
            coeff=laurent(A*B*w**8)
            if coeff:lowest=min(lowest,min(coeff))
            total.update(coeff);pieces+=1
        assert all(not v for i,v in total.items() if i<0),total
        assert total[0]==-target,(total[0],target)
        return dict(site=site,small_side=a,recoil=recoil,recursion_order=order,tree_terms=pieces,
                    lowest_individual_power=lowest,box_terms=count,exact_coefficient=str(total[0]))
    finally:grav.F=oldG;three.F=oldT
def main():
    import argparse
    pa=argparse.ArgumentParser();pa.add_argument('small',type=int);pa.add_argument('--save',action='store_true');args=pa.parse_args()
    ans=exact(71,args.small,19,3);here=Path(__file__).resolve().parent
    sources=[Path(__file__),here/'recoil_supergravity.py',here/'exceptional_gravity_suite.py',here/'exceptional_gravity_check.py',
             here/'three_cut_susy.py',here/'exceptional_tree_forest.py',three.BOX]
    ans['sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    print(json.dumps(ans,indent=2))
    if args.save:(here/f'exact-forward-limit-{args.small}.json').write_text(json.dumps(ans,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
