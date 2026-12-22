"""Momentum-only tests for adaptively correlated physical readings in the screened dictionary."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import factorial,prod
from pathlib import Path
from time import process_time
import argparse
import json
from B15_boson_dimensions import CAP,N,ONE,orbits,parts,shift,wedge,fold,unpack,sym_particles

ROOT=Path(__file__).resolve().parent
DEGREES=(10,12,14,16,18,20)


def physical():
    qty=[[0]*2 for d in DEGREES]
    for (x,m) in orbits():
        if any((d/k).is_file() for d in (ROOT.parent,ROOT.parents[1]) for k in ('STOP','PAUSE')):raise RuntimeError('control')
        T,H,C=parts(x);hh=sym_particles(H,2);cc=sym_particles(C,1)
        w=ONE.copy()
        for i,a in enumerate(x):
            for z in [a]+[a+s*b for s in (1,-1) for b in x[:i]]:
                w=[2*u-v-y for u,v,y in zip(w,shift(w,z),shift(w,-z))]
        def weights(ch):return [sum(v*w[(-j-i)%N] for j,v in enumerate(ch)) for i in range(N)]
        wt=[weights(wedge(T,j)) for j in range(12)]
        for ix,d in enumerate(DEGREES):
            for j,h in enumerate((0,2)):
                c=9-h;v=0
                for k in range(min(11,d-(2*h+c))+1):
                    z=fold(sum(hh[h][i]*cc[c][d-k-i] for i in range(2*h,d-k-c+1)))
                    v+=(-1)**k*sum(a*b for a,b in zip(unpack(z),wt[k]))
                qty[ix][j]+=m*v
    den=(N-1)*N**4
    assert all(z%den==0 for row in qty for z in row)
    return {str(d):[v//den for v in row] for d,row in zip(DEGREES,qty)}


def partitions(n,small=1):
    if not n:yield ()
    for i in range(small,n+1):
        for r in partitions(n-i,i):yield (i,*r)


def perm_of(part):
    start=0;out=[]
    for d in part:
        out.extend([start+(j+1)%d for j in range(d)]);start+=d
    return out


def cycles(f):
    seen=set();cs=[]
    for i in range(len(f)):
        if i in seen:continue
        a=i;k=0
        while a not in seen:
            seen.add(a);k+=1;a=f[a]
        cs.append(k)
    return sorted(cs)


def mass_dimensions(groups):
    from itertools import product as carts
    res=[Q(0)]*7;edges=list(combinations(range(9),2));idx={e:k for k,e in enumerate(edges)}
    for sets in carts(*(list(partitions(n)) for n in groups)):
        part=tuple(k for s in sets for k in s)
        scale=prod(k**m*factorial(m) for s in sets for k,m in Counter(s).items())
        f=perm_of(part);ed=cycles([idx[tuple(sorted((f[i],f[j])))] for i,j in edges])
        v=[1]+[0]*6
        for k in ed:
            for j in range(k,7):v[j]+=v[j-k]
        for k in part:
            for j in range(6,k-1,-1):v[j]-=v[j-k]
        for j,a in enumerate(v):res[j]+=Q(a,scale)
    assert all(a.denominator==1 for a in res)
    return list(map(int,res))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--verify',action='store_true');a=parser.parse_args()
    t=process_time();phi=physical()
    g={k:mass_dimensions(v) for k,v in [('all_nine',(9,)),('two_metrics_seven_forms',(2,7))]}
    assert phi['20']==[206734013178,879921220139] and g['all_nine'][:3]==[1,0,1]
    out={'bosonic_physical_rank_by_total_derivative_degree_F9_R2F7':phi,
         'mass_invariant_dimensions_by_Gram_degree_0_through_6':g,'seconds':round(process_time()-t,4)}
    path=ROOT/'B15-gram-separation.json'
    if a.verify:
        old=json.loads(path.read_bytes());assert all(old[k]==v for k,v in out.items() if k!='seconds')
    else:path.write_bytes((json.dumps(out,sort_keys=True,indent=2)+'\n').encode())
    print(out,flush=True)


if __name__=='__main__':main()

