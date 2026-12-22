"""Exact Clifford coefficient check of the two algebraic flux Bianchi equations.
No assumed gamma trace and no random spinor evaluation. 12H and 12K are used
to keep all coefficients Gaussian integers. Euclidean central volume is i.
"""
from itertools import combinations
from collections import defaultdict
import json,time
from pathlib import Path

D=11; FULL=(1<<D)-1
def sign(seq):return (-1)**sum(x>y for j,x in enumerate(seq) for y in seq[j+1:])
def mask(seq):return sum(1<<x for x in seq)
def prod(a,b,lorentz=False):
    sg=(-1)**sum((b&((1<<j)-1)).bit_count() for j in range(D) if a>>j&1)
    if lorentz and a&b&1:sg=-sg
    out=a^b; imag=0
    if out.bit_count()>5:
        comp=FULL^out;k=comp.bit_count()
        sg*=(-1)**(k*(k-1)//2)
        sg*=(-1)**sum((comp&((1<<j)-1)).bit_count() for j in range(D) if out>>j&1)
        if lorentz and comp&1:sg=-sg
        out=comp;imag=0 if lorentz else 1
    return out,sg,imag
def add(out,m,sg,imag=0):
    if m.bit_count() in (1,2,5):out[(m,imag)]+=sg
def evaluate(flux,lorentz=False):
    h={}
    for a in range(D):
        if a in flux:
            rem=tuple(x for x in flux if x!=a)
            h[a]=(mask(rem),2*sign((a,)+rem)*(-1 if lorentz and 0 in rem else 1))
        else:h[a]=(mask((a,)+flux),-sign((a,)+flux)*(-1 if lorentz and 0 in flux else 1))
    comp=tuple(a for a in range(D) if a not in flux)
    ksign=sign(comp+flux)*(-1 if lorentz and 0 in flux else 1)
    fail=[];count=0
    for size in (3,6):
        for inds in combinations(range(D),size):
            out=defaultdict(int)
            for pos,a in enumerate(inds):
                m,c,im=prod(mask(x for x in inds if x!=a),h[a][0],lorentz)
                add(out,m,-2*((-1)**pos)*c*h[a][1],im)
            if size==3:
                if set(inds)<set(flux):
                    a=next(x for x in flux if x not in inds)
                    add(out,1<<a,12*sign((a,)+inds)*(-1 if lorentz and a==0 else 1))
            else:
                if set(inds)<set(comp):
                    a=next(x for x in comp if x not in inds)
                    # K = i * star_E F, so that the Lorentz-volume convention is real.
                    add(out,1<<a,12*ksign*sign((a,)+inds)*(-1 if lorentz and a==0 else 1),0 if lorentz else 1)
                if set(flux)<set(inds):
                    pair=tuple(x for x in inds if x not in flux)
                    add(out,mask(pair),-12*sign(pair+flux))
            nz={str(k):v for k,v in out.items() if v}
            if nz:fail.append((size,inds,nz))
            count+=1
    return count,fail
if __name__=='__main__':
    start=time.time();bad=[];count=0
    for lorentz in (False,True):
      for flux in combinations(range(D),4):
        n,fail=evaluate(flux,lorentz);count+=n
        if fail:bad.append((lorentz,flux,fail[:2]))
    report={'status':'PASS' if not bad else 'FAIL','flux_basis_elements':330,
      'coframe_components_checked':count,'symmetric_Clifford_ranks':[1,2,5],
      'arithmetic':'Gaussian integers, no modular reduction',
      'equations':'dG4=0; dG7 - G4^2/2=0, at odd degree 2',
      'euclidean_volume':'i','euclidean_dual':'K=i star_E F',
      'lorentz_volume':'1','lorentz_metric':'diag(-1,+1,...,+1)',
      'lorentz_dual':'K=star_L F, epsilon_0123456789A=+1',
      'failures':bad[:3],'seconds':time.time()-start}
    print(json.dumps(report,indent=2))
    Path(__file__).with_name('flux-particular.json').write_text(json.dumps(report,indent=2))
    assert not bad

