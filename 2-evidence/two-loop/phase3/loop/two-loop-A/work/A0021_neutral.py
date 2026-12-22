"""Consecutive neutral fluxes at all twelve full-rank A20 centers."""
from collections import Counter
from itertools import combinations
from time import perf_counter
import json
from A0013_neutral_towers import fluxes,bosonic,pauli,Basis,image,controls
from scipy.sparse import eye
from A0019_upper_pencil import ROOT,upper_rows
from A0019_upper_tensor import waves
from A0019_eleven_volume import wedge,blade
from fractions import Fraction as Q
def main():
    st=perf_counter();controls();g=fluxes()+[{(1<<9)|sum(1<<(5+i) for i in a):1} for a in combinations(range(4),3)]
    b=Basis()
    for f in g:b.offer(f.copy())
    assert len(b.cols)==24
    # All four neutral polarization directions obey the same two-form condition.
    from A0012_actual_cs import chart,form
    from A0012_integer_jets import unit
    from A0019_upper_tensor import transformed
    from math import lcm
    H,_,_=chart();_,h,_,_,_,slopes,_=upper_rows();tests=0;tail=0
    for _,s,t,G in slopes:
        z=waves(0,1,s,t,h)
        for i in range(8):
            for a in range(4):
                c=form(H[i],unit(5,a))[1][1];f=wedge(blade(z[0][i]),c)
                den=lcm(*(Q(x).denominator for x in f.values()))
                v={k:int(x*den) for k,x in f.items()};assert not b.remainder(v.copy())
                tests+=1;tail+=any(not (k&15) for k in v)
    ranks=[v['rank'] for v in pauli(g)]
    sizes,ops=bosonic(g,'all',return_ops=True);levels={s:eye(d,format='csr',dtype='int64') for s,d in sizes.items()}
    traces={};positive=set(levels);zeros=set()
    for n in range(1,12):
        out={}
        for w,M in levels.items():
            for s in sizes:
                key=s+w[-1]
                if key not in ops:continue
                v=image(ops[key],M,sizes[s]);a=w+s;traces[a]=v.record()
                if v.cols:out[a]=v.mat(sizes[s]);positive.add(a)
                else:zeros.add(a)
        levels=out
        if not levels:break
    assert not levels
    minimal=sorted((w for w in zeros if all(w[i:j] not in zeros for i in range(len(w)) for j in range(i+1,len(w)+1) if (i,j)!=(0,len(w)))),key=lambda w:(len(w),w))
    ref=json.loads((ROOT/'A0013-neutral-words.json').read_bytes())
    print(json.dumps(dict(flux_dimension=len(g),twelve_slope_polarizations=tests,nontrivial_pure_vertical=tail,
        RS_image_ranks=ranks,forbidden=minimal,older_forbidden=ref['first_forbidden_boson_words'],
        older_survive=[w for w in ref['first_forbidden_boson_words'] if w in positive],
        live_by_insertions=Counter(len(w)-1 for w in positive),cone_image=traces,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
