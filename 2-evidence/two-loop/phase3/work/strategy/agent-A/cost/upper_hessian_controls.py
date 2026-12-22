"""Independent controls for the sparse metric Hessian and higher charged-path enumeration."""
from collections import Counter
from itertools import product
from random import Random
from time import process_time
import json
from higher_upper_paths import (COST,check_stop,Q,geometry,sources,apply,seagull,
    primitive_form,dm,split,bits,dual,trace_reverse,stress,cs)

def direct_seagull(h,n1,n2):
    def splitall(n):
        d={}
        for m,x in n.items():
            for i,r,s in split(m):
                d.setdefault(i,[]).append((bits(r),x*s))
        return d
    aa,bb=splitall(n1),splitall(n2)
    def deriv(a,b):
        def det(t):
            rr=[[int(dual(i)==j)+t*h.get((dual(i),dual(j)),0) for j in b] for i in a]
            x,y,z=rr
            return (x[0]*(y[1]*z[2]-y[2]*z[1])-x[1]*(y[0]*z[2]-y[2]*z[0])
                    +x[2]*(y[0]*z[1]-y[1]*z[0]))
        t=8*(det(1)-det(-1))-(det(2)-det(-2))
        assert t%12==0
        return t//12
    from functools import cache
    f=cache(deriv);z=Counter()
    for i,l in aa.items():
        for j,r in bb.items():
            x=sum(v*w*f(a,b) for a,v in l for b,w in r)
            z[i,j]+=x;z[j,i]+=x
    return trace_reverse(z)

def run():
    t=process_time();rng=Random(129873);stats=Counter()
    for ic,j,ax,leg in ((0,0,0,0),(3,1,1,0),(6,1,0,1),(11,0,1,1)):
        check_stop();cen,k,f,ns,mom=geometry(ic,j,ax,leg)
        for n in ns:
            a,b=sources(n)
            assert apply(a,f)==trace_reverse(stress(f,n)) and apply(b,f)==cs(f,n)
            stats['first source pairs']+=1
        for idx in ((0,1),(2,8),(1,10),(0,4),(3,5)):
            n1,n2=(ns[k] for k in idx)
            assert not stress(n1,n2) and not cs(n1,n2)
            h={}
            for i in range(11):
                for j2 in range(i,11):
                    v=rng.randint(-4,4);h[i,j2]=h[j2,i]=v
            ref=direct_seagull(h,n1,n2);s=seagull(n1,n2)
            val=apply(lambda key:s.get(key,{}),h)
            assert ref==val
            stats['metric Hessian controls']+=1;stats['nonzero Hessian controls']+=bool(ref)
    report=dict(controls=stats,cpu_s=process_time()-t)
    check_stop();(COST/'upper-hessian-controls.json').write_text(json.dumps(report,indent=2)+'\n',encoding='ascii')
    print(report,flush=True)
if __name__=='__main__':run()
