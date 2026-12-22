"""Haar projection of a regular nine-plane contact on all 1,848 products of the A12 upper."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from functools import cache
from math import comb, prod
from pathlib import Path
from time import perf_counter
import json
import numpy as np
import B10_adapted_contact as base
from B10_normal_trace import fmpq_mat

def double_factorial(k):
    return prod(range(k,0,-2))

def sphere(x,y):
    if x%2 or y%2:return Q()
    return Q(double_factorial(x-1)*double_factorial(y-1),double_factorial(x+y+1))

def mean(i,j,k):
    # A=(1-X^2)/2, B=-(1-Y^2)/2, C=+i X Y/2. Physical products end in the Witt ten-space.
    if k%2:return Q()
    return Q((-1)**(j+k//2),2**(i+j+k))*sum(
      (-1)**(a+b)*comb(i,a)*comb(j,b)*sphere(2*a+k,2*b+k)
      for a in range(i+1) for b in range(j+1))

def reduction(q,p):
    return q.numerator*pow(q.denominator,-1,p)%p

def node_results(p,nodes):
    base.P=p
    mom,n,e,wt,waves,pol=base.data()
    s=list(n);s[4]=1
    assert all(base.dot(s,x)==0 for x in mom) and base.dot(n,s)==0
    assert all(1<<10>m for fs in waves for F in fs for m in F)
    flat=[base.dense(x,4) for x in waves]
    forms=[[[base.interior(v,f) for f in fs] for fs in waves] for v in (s,n)]
    def observe(i,j,g):
        return ((pol[i]@g%p)*pol[j]).sum(axis=1)%p
    w4={(i,j):observe(i,j,base.pair(flat[i],flat[j],4)) for i,j in combinations(range(10),2)}
    final=[0]*len(nodes)
    for a in range(10):
        dbl=[[base.dense([base.interior(mom[a],f) for f in fs],2) for fs in side] for side in forms]
        edges={}
        for i,j in combinations((v for v in range(10) if v!=a),2):
            edges[i,j]=[observe(i,j,base.pair(dbl[0][i],dbl[0][j],2)),
                        observe(i,j,base.pair(dbl[1][i],dbl[1][j],2)),
                        observe(i,j,(base.pair(dbl[0][i],dbl[1][j],2)+base.pair(dbl[1][i],dbl[0][j],2))%p)]
        for w,(A,B,C) in enumerate(nodes):
            val={key:(A*f+B*g+C*h)%p for key,(f,g,h) in edges.items()}
            @cache
            def haf(t):
                if not t:return 1
                return sum(val[t[0],j]*haf(t[1:i]+t[i+1:]) for i,j in enumerate(t) if i)%p
            for b in range(10):
                if a==b:continue
                mass=base.dot(mom[a],mom[b]);ab=w4[tuple(sorted((a,b)))]
                if mass and ab.any():
                    labels=tuple(i for i in range(10) if i not in (a,b))
                    final[w]=(final[w]+mass*(int((wt*ab%p)@haf(labels))%p))%p
    return final

def main():
    t=perf_counter()
    basis=[(4-j-k,j,k) for j in range(5) for k in range(5-j)]
    nodes=[(1,j,k) for j in range(5) for k in range(5-j)]
    M=fmpq_mat([[A**i*B**j*C**k for i,j,k in basis] for A,B,C in nodes])
    Inv=M.inv()
    info={}
    for p in (1009,1013,65537):
        vals=node_results(p,nodes+[(1,-1,0),(0,-1,0),(2,3,-1)])
        coeff=[sum(reduction(Q(str(Inv[r,l])),p)*vals[l] for l in range(15))%p for r in range(15)]
        def calc(A,B,C):
            return sum(c*A**i*B**j*C**k for c,(i,j,k) in zip(coeff,basis))%p
        assert all(calc(A,B,C)==v for (A,B,C),v in zip(nodes+[(1,-1,0),(0,-1,0),(2,3,-1)],vals))
        sinv=pow(2,-1,p)
        original=calc(0,-sinv,0)
        assert original=={1009:572,1013:522,65537:900}[p]
        trace=calc(sinv,-sinv,0)
        singlet=sum(c*reduction(mean(*m),p) for c,m in zip(coeff,basis))%p
        info[p]=dict(original=original,full_three_metric=trace,Haar_of_regular_contact=singlet,
                     positive_spin=(original-singlet)%p,coefficients=coeff,independent_vertices=vals[-3:])
        print(p,original,trace,singlet,(original-singlet)%p,round(perf_counter()-t,2),flush=True)
    W=base.W
    src=(Path(__file__),W/'B10_adapted_contact.py',W/'B10-contact-exact.json',base.PACK,base.SEP,base.D2,base.A/'A0012-onepoint-contact.json')
    dest=W/'B10-upper-spin.json'
    dest.write_text(json.dumps(dict(basis=basis,Haar_moments=[str(mean(*m)) for m in basis],results=info,
      external_products=1848,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':
    main()

