"""Rational polynomial rank certificates for the compact-circle sextic response pencil."""
from B9_compact_gradient import *
from B8_nine_plane_d9 import Q as Rat
from flint import fmpq,fmpq_poly
from itertools import permutations
import random

def pol(co):
    return fmpq_poly([fmpq(x.numerator,x.denominator) for v in co for x in [Q(v)]])

Z=pol([0,1])
def array(c,g,delta,ang,power):
    term={'volume':delta*g,'B':delta,'angle':delta*ang,'radius':delta*power}
    keys=sorted(set().union(*(set(v) for p in c for v in p.values())))
    A=[]
    for k in keys:
        rr=[]
        for p in c:
            pair=lambda a,b:p[a].get(k,0)+g*p[b].get(k,0)
            rr.append(pol([pair('minus','minusg'),sum(s*p[t].get(k,0) for t,s in term.items()),pair('plus','plusg')]))
        A.append(rr)
    return keys,A

def det(A):
    out=pol([])
    for pp in permutations(range(4)):
        t=pol([eps(pp)])
        for i,j in enumerate(pp):t*=A[i][j]
        out+=t
    return out


def rank_mod(A,p):
    piv={};ids=[]
    for i,row in enumerate(A):
        rr=[x%p for x in row]
        for j in sorted(piv):
            c=rr[j]
            if c:rr=[(v-c*w)%p for v,w in zip(rr,piv[j])]
        j=next((j for j,z in enumerate(rr) if z),None)
        if j is not None:
            coeff,iv,_=rr[j].xgcd(p)
            assert coeff==1
            piv[j]=[(x*iv)%p for x in rr];ids.append(i)
            if len(ids)==4:break
    return ids


def rank_everywhere(X,g,d,a,power):
    keys,A=array(X,g,d,a,power)
    ids=exact_piv([[Q(str(v(1))) for v in row] for row in A])
    assert len(ids)==4
    cert=[]
    def keep(rows):
        h=det([A[i] for i in rows]);assert h
        cert.append(dict(keys=[keys[i] for i in rows],det=list(map(str,h.coeffs()))))
        return h
    h=keep(ids)
    bad=[]
    for f,exponent in h.factor()[1]:
        if f==Z:continue
        pp=rank_mod(A,f)
        if len(pp)<4:bad.append((str(f),len(pp)))
        else:h=h.gcd(keep(pp))
    if not bad:
        while h.degree()>0 and not h[0]:h=h//Z
        assert h.degree()==0
    return dict(minors=cert,exceptional=bad)


def run():
    input=W/'B9-compact-six.json';cores=basics();data={}
    for sign,X in cores.items():
        keys=sorted(set().union(*(set(c['radius']) for c in X)))
        actual=[[c['radius'].get(k,0) for c in X] for k in keys]
        ids=exact_piv(actual);assert len(ids)==4
        radial=det([[pol([v]) for v in actual[i]] for i in ids])
        data[sign]=dict(radial=dict(rows=[keys[i] for i in ids],det=str(radial)),cases=[])
        for g,power in ((2,0),(2,2),(3,0)):
            for d in (1,-1):
                for a in (1,-1):
                    c=rank_everywhere(X,g,d,a,power)
                    data[sign]['cases'].append(dict(genus=g,power=power,volume=d,normal=a,**c))
                    print(sign,g,power,d,a,'bad',c['exceptional'],flush=True)
    out=W/'B9-compact-pencil.json'
    out.write_text(json.dumps(dict(cases=data,inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),W/'B9_compact_gradient.py',input,S/'verify_seven_scalar_gradient.py')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)


if __name__=='__main__':run()

