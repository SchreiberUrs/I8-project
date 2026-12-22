"""Charge flow of a CJS inverse and its two cubic endpoints on a flux background."""
import argparse
from collections import Counter
from functools import cache
import inspect
from time import perf_counter
import sys

from B8_nine_plane_d9 import fmpz_mat
from B18_flags import WORK,publish
from B18_replay import check_controls
from B19_price import A,a

sys.path.insert(0,str(A))
from A0021_lower_flow import read_hist
from A0012_ordinary_species import FP,ordinary,insert


def internal_derivatives(s,z,family,d):
    if family=='P':
        # Every C in Maxwell and Pauli is differentiated. In the cubic CS term
        # integration by parts lets one choose any leg as the undifferentiated C.
        return max(0,d-z[1])
    if s.startswith('ww') and z[1]:
        # The entire explicit C dependence in the spinor FP operator is through F=dC.
        return 0
    return d


@cache
def counter():
    # Retain the independently checked Burnside and grouped-bubble census verbatim.
    # Only the number of independent loop derivatives at a local insertion is changed.
    source=inspect.getsource(read_hist)
    line="            if abs(charge)>sum(W[i] for i in s)+2*d:continue"
    assert source.count(line)==1
    src=source.replace(line,"            d=internal_derivatives(s,z,fam,d)\n"+line)
    ctx=dict(read_hist.__globals__,internal_derivatives=internal_derivatives,controls=check_controls)
    exec(compile(src,__file__,'exec'),ctx)
    return ctx['read_hist']


def monomials():
    from itertools import product
    # Check every generated C-bearing ordinary word against the three classical monomials.
    hist=Counter()
    for m in (2,3):
        for letters in product('HCS',repeat=m):
            s=''.join(letters)
            for h,c,f in product(range(10),range(10),range(0,10)):
                if h+c+f>9 or not c:continue
                z=h,c,f
                if not ordinary(s,z):continue
                H=h+s.count('H');C=c+s.count('C');S=f+s.count('S')
                if C==2 and S==0 and H>=1:term='Maxwell'
                elif C==3 and not H and not S:term='Chern-Simons'
                elif C==1 and S==2:term='Pauli'
                else:raise ValueError((s,z))
                d=2-S//2;new=internal_derivatives(s,z,'P',d)
                assert new==max(0,d-c)
                hist[term,d,new]+=1
        for a,b in product('vw',repeat=2):
            for physical in ([''] if m==2 else 'HCS'):
                s=a+b+physical
                for h,c,f in product(range(10),range(1,10),range(10)):
                    z=h,c,f
                    if h+c+f>9 or not FP(a,b,insert(physical,z)):continue
                    assert a==b=='w' and c==1 and f==0 and internal_derivatives(s,z,'F',1)==0
                    hist['spinor ghost',1,0]+=1
    return {','.join(map(str,k)):v for k,v in sorted(hist.items())}


def patterns(k):
    from B19_form_trees import cases
    out=set()
    for w,ws in cases():
        if ','.join(str(w.count(x)) for x in 'HCS')!=k:continue
        out.add(tuple(x for t in 'HCS' for x in sorted(ws[i] for i,l in enumerate(w) if l==t)))
    return sorted(out)


def compute(tags,with_old=False):
    table=[];im=counter();start=perf_counter()
    for tag in tags:
        word=''.join(t*n for t,n in zip('HCS',map(int,tag.split(','))))
        for w in patterns(tag):
            check_controls()
            z=im(word,w,True)
            if with_old:
                safe=read_hist(word,w,True)
                assert all(u<=v for u,v in zip(z['orbits'],safe['orbits']))
                z['all_derivatives_before_flux_specialization']=safe['orbits']
            print(tag,w,z['orbits'],round(perf_counter()-start,2),flush=True)
            table.append(dict(hist=tag,**z))
    return dict(local_monomials=monomials(),rows=table)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',nargs='+');p.add_argument('--comparison',action='store_true')
    p.add_argument('--verify',action='store_true');o=p.parse_args()
    z=compute(o.tag,o.comparison)
    stem='-'.join(k.replace(',','') for k in o.tag)
    publish('B19-flux-flow-'+stem+'.json',z,o.verify)
