"""Independent 5-edge strict Schwinger check for the flux-quadratic physical ghost exchange."""
from B10_normal_trace import W
from flint import fmpq_mpoly_ctx, fmpq
from B10_ghost_sew import contraction, partial
from B10_angular_residue import half
from fractions import Fraction as Q
from functools import cache
from math import prod,factorial as fac
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import json

def shifts(seq):
    return tuple(sum(seq[i:]) for i in range(len(seq)+1))

@cache
def radial(a,b,c):
    d=35
    assert a+b+c==d
    return prod(half((d-1)//2-n)/fac(n-1) for n in (a,b,c))/(2*half((d-1)//2))

def run(m):
    ctx=fmpq_mpoly_ctx.get(tuple('abcde'))
    x=ctx.gens()
    labels=(1,-1)
    s=shifts(labels[:m]);t=shifts(labels[m:])
    i=len(s)
    n1=sum(x[:i]);n2=sum(x[i:4]);n3=x[4]
    u=n1*n2+n1*n3+n2*n3
    a=n1+n3;b=n2+n3;c=-n3
    v1=sum(X*Y for X,Y in zip(x[:i],s))+n3*s[0]
    v2=sum(X*Y for X,Y in zip(x[i:4],t))-n3*s[0]
    e=sum(X*Y**2 for X,Y in zip(x[:4],s+t))+n3*s[0]**2
    f=u*e-(b*v1**2-2*c*v1*v2+a*v2**2)
    k1=-b*v1+c*v2
    k2=-a*v2+c*v1
    means=[k1+h*u for h in s]+[k2+h*u for h in t]+[-k1+k2-s[0]*u]*2
    cov=((b,-c,-n2),(-c,a,n1),(-n2,n1,n1+n2))
    typ=(0,)*len(s)+(1,)*len(t)+(2,2)
    polys=[ctx.constant(0) for _ in range(4)]
    for pairs,singles in partial(tuple(range(6))):
        h=len(pairs)
        w=contraction(m,pairs)
        if w:
            v=ctx.constant(fmpq(str(w)))
            for k,l in pairs:v*=cov[typ[k]][typ[l]]
            for k in singles:v*=means[k]
            polys[h]+=v
    @cache
    def integrate(exp):
        assert sum(exp)==30
        return prod(fac(k) for k in exp)*radial(len(s)+sum(exp[:i]),len(t)+sum(exp[i:4]),1+exp[4])
    vals=[]
    sizes=[]
    for h,poly in enumerate(polys):
        expr=poly*(-f)**(6+h)
        sizes.append(len(expr))
        vals.append(sum((Q(str(c))*integrate(tuple(map(int,e))) for e,c in expr.terms()),Q())/(2**h*fac(6+h)))
    return list(map(str,vals)),sizes

def main():
    tick=perf_counter()
    tables={m:run(m) for m in range(3)}
    per=[sum(map(Q,tables[m][0])) for m in range(3)]
    assert per[0]==per[2]
    # The opposite flux ordering equals the first by reversing all external momenta.
    total=2*sum(per)
    dst=W/'B10-ghost-projective.json'
    docs=(Path(__file__),W/'B10_ghost_sew.py',W/'B10-ghost-sew.json',W/'B10_angular_residue.py')
    data=dict(by_pair_count=tables,one_external_order=list(map(str,per)),both_orders=str(total),
        four_flux_vertex_units=str(total/12**4),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in docs})
    dst.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(tables,per,total,round(perf_counter()-tick,3),sha256(dst.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
