"""Scale discontinuity with one virtual root. All displayed residues are Euclidean in units pi."""
from fractions import Fraction as F
from math import factorial,prod
from pathlib import Path
import hashlib,json,sys
from ward_single_cut import half,simple_phase_residue

def signed(n):return -1 if n%2 else 1
def ga(x):
    x=F(x)
    if x.denominator==1:return F(factorial(int(x)-1)),0
    assert x.denominator==2
    return half(int(x-F(1,2))),1
def gammas(numer,denom):
    a=F(1);b=0
    for G,exp in [(numer,1),(denom,-1)]:
        for x in G:
            c,t=ga(x);a*=c**exp;b+=exp*t
    return a,b
def rising(x,n):
    return prod((x+j for j in range(n)),start=F(1)) if n>=0 else 1/rising(x+n,-n)
def harmonic(h):
    return sum((F(1,j) for j in range(1,h+1)),F())
def wick(h):return prod(range(1,2*h,2))
def bubble(d):
    z=F(d,2)
    g,t=gammas((2-z,z-1,z-1),(d-2,))
    assert t==3
    return g
def direct(d,h,root,weighted):
    z=F(d,2);c=2-z;J=d-4+h
    idx=[F(1),F(1),c]
    edge=(0,2) if root=='hub' else (0,1)
    modified=[v+(J if i in edge else 0) for i,v in enumerate(idx)]
    beta,t=gammas(modified,[c,sum(modified)])
    assert t==-1
    return bubble(d)*F(signed(J)*wick(h),2**(h+1)*factorial(J))*beta*(harmonic(h) if weighted else 1)
def geometry(d,h,weighted):
    return F(wick(h),prod(d-2+2*j for j in range(h)))*(harmonic(h) if weighted else 1)
def triple(d,h,weighted):
    a=F(d-2,2);b=2*h-1
    # Energy fraction and relative spatial angle. The two explicit powers of two cancel.
    energy=rising(2*a,b)/rising(3*a,b)
    ang=rising(a,h-1)*rising(a,h)/rising(2*a,b)
    return signed(d-4+h)*simple_phase_residue(d)*energy*ang*geometry(d,h,weighted)
def double(d,h,weighted):
    a=F(d-2,2)
    moment,t=gammas([2*a-1+h,a+h,2*a],[3*a-1+2*h,a,a])
    assert t==-2
    return signed(d-4+h+(d+1)//2)*bubble(d)**2*moment*geometry(d,h,weighted)/2
def run():
    count=0;eleven={}
    for d in (5,7,9,11,13,15):
        for h in range(7):
            for weighted in (False,True):
                for root,cut in (('hub',triple),('middle',double)):
                    val=cut(d,h,weighted)
                    assert val==direct(d,h,root,weighted),(d,h,root,val,direct(d,h,root,weighted))
                    count+=1
                    if d==11 and (not h and not weighted or h and weighted):
                        eleven[f'{root}_rank{2*h}']=str(val)
    assert F(eleven['hub_rank0'])/simple_phase_residue(11)==F(-25,7)
    assert F(eleven['hub_rank2'])/simple_phase_residue(11)==F(1,27)
    here=Path(__file__).resolve().parent
    receipt=dict(exact_checks=count,dimensions=[5,7,9,11,13,15],eleven_dimensional_over_pi=eleven,
                 inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),here/'ward_single_cut.py')})
    print(json.dumps(receipt,indent=2))
    if '--save' in sys.argv:(here/'rooted-compact-cuts.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run()
