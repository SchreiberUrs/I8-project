"""A finite spanning enumeration of natural invariant densities and local SUSY laws.

Convert pairs of eleven-dimensional spinors to Clifford forms of ranks zero
through five. Contract the lower vector ports with metric pairs and at most
one oriented volume. Output test tensors are kept first in the physical word.
"""
from dataclasses import dataclass
from itertools import combinations,permutations,product
from math import factorial
from natural_atoms import *
from collections import defaultdict

@dataclass(frozen=True)
class Network:
    factors:tuple
    gamma:tuple
    pairs:tuple
    volume:tuple

def field_words(budget,count=None):
    alphabet=sorted((weights[s]+2*n,s,n) for s in ('psi','F','R')
                    for n in range(budget//2+1) if weights[s]+2*n<=budget)
    def visit(lo,left,word):
        if not left:
            if count is None or len(word)==count:yield tuple(word)
            return
        if count is not None and (len(word)>=count or left<count-len(word)):return
        for j in range(lo,len(alphabet)):
            cost,s,n=alphabet[j]
            if cost>left:break
            yield from visit(j,left-cost,word+[(s,n)])
    yield from visit(0,budget,[])

def shapes(halfweight,output='density',count=None):
    if output=='density':
        yield from field_words(halfweight,count)
        return
    for n in range((halfweight+1)//2+1):
        for word in field_words(halfweight+1-2*n,count):
            yield (('out_'+output,0),('eps',n))+word

def antisymmetric_groups(factors,gamma):
    count=0;sets=[]
    for s,n in factors:
        dim=ranks[s][0]
        if s in ('F','intr_f','intr_r','out_C','eq_C','out_lorentz','out_theta'):
            sets.append(tuple(range(count+n,count+n+dim)))
        if s in ('R','intr_k'):
            sets.extend(((count+n,count+n+1),(count+n+2,count+n+3)))
        count+=dim+n
    for k in gamma:
        sets.append(tuple(range(count,count+k)));count+=k
    return count,sets

def pairings(ports,forbidden):
    if not ports:
        yield ();return
    a=ports[0]
    for pos,b in enumerate(ports[1:],1):
        if (a,b) in forbidden:continue
        for rest in pairings(ports[1:pos]+ports[pos+1:],forbidden):
            yield ((a,b),)+rest

def networks(factors):
    spin=sum(ranks[s][1] for s,_ in factors)
    if spin%2:return
    for gamma in product(range(6),repeat=spin//2):
        n,groups=antisymmetric_groups(factors,gamma)
        forbidden={pair for group in groups for pair in combinations(group,2)}
        nv=11 if n%2 else 0
        for vol in combinations(range(n),nv):
            rest=tuple(i for i in range(n) if i not in vol)
            for pairs in pairings(rest,forbidden):
                yield Network(factors,gamma,pairs,vol)

def tests(s):
    if s=='out_vector':
        for a in range(11):yield (a,),a,ONE
    elif s=='out_spin':
        for j in range(32):yield (j,),j,ONE
    elif s in ('out_lorentz','out_theta'):
        for a,b in combinations(range(11),2):
            yield (a,b),(a,b),unit(0,Q(1,2))
            yield (b,a),(a,b),unit(0,Q(-1,2))
    elif s=='out_frame':
        for i,j in product(range(11),repeat=2):yield (i,j),(i,j),ONE
    elif s=='out_C':
        for A in combinations(range(11),3):
            for I in permutations(A):yield I,A,unit(0,Q(sgn(I),6))
    else:
        for a,j in product(range(11),range(32)):yield (a,j),(a,j),ONE

class Evaluation:
    def __init__(self,A,n):
        self.A=A;self.n=n;self.W=A.W
        self.raw_ports=[];self.spin_at=[];base=0
        for f,(s,k) in enumerate(n.factors):
            r,spin=ranks[s];r+=k
            self.raw_ports.append(tuple(range(base,base+r)));base+=r
            if spin:self.spin_at.append(f)
        self.gamma_ports=[]
        for k in n.gamma:
            self.gamma_ports.append(tuple(range(base,base+k)));base+=k
        # All lower slots within a metric pair share a coordinate and one eta.
        self.group={}
        for g,(a,b) in enumerate(n.pairs):self.group[a]=self.group[b]=g
        self.ng=len(n.pairs)+len(n.volume)
        for i,a in enumerate(n.volume):self.group[a]=len(n.pairs)+i
        if set(self.group)!=set(range(base)):raise ValueError('not a contraction of every port')
        self.sources=[]
        assigned=set()
        for pos,(species,order) in enumerate(n.factors):
            src=tests(species) if species.startswith('out_') else (
                (I,None,v) for I,v in A.read(species,order).items())
            groups=tuple(self.group[i] for i in self.raw_ports[pos])
            old=tuple(sorted(set(groups)&assigned))
            fresh=tuple(sorted(set(groups)-assigned))
            joined=defaultdict(list)
            for I,read,p in src:
                coordinates={}
                for g,b in zip(groups,I):
                    if g in coordinates and coordinates[g]!=b:break
                    coordinates[g]=b
                else:
                    key=tuple(coordinates[g] for g in old)
                    joined[key].append((tuple((g,coordinates[g]) for g in fresh),
                                        I[-1] if pos in self.spin_at else None,read,p))
            assigned.update(fresh)
            self.sources.append((old,joined))
        self.result=defaultdict(list)

    def legs(self,pos,x,spins,value,out):
        if pos==len(self.sources):
            self.assign(x,spins,value,out)
            return
        old,joined=self.sources[pos]
        key=tuple(x[g] for g in old)
        for fresh,spin,read,p in joined.get(key,()):
            z=self.W.mul(value,p)
            if z:
                self.legs(pos+1,x|dict(fresh),spins+(spin,) if spin is not None else spins,
                          z,read if read is not None else out)

    def assign(self,x,spin,v,out):
        ng=len(self.n.pairs);volume=[x[g] for g in range(ng,self.ng) if g in x]
        if len(set(volume))!=len(volume):return
        missing=tuple(g for g in range(self.ng) if g not in x)
        def complete(k):
            if k==len(missing):
                c=prod(ETA[x[g]] for g in range(ng))
                c*=sgn(tuple(x[g] for g in range(ng,self.ng)))
                ph=0
                for j,G in enumerate(self.gamma_ports):
                    word=tuple(x[self.group[port]] for port in G)
                    M=matrix(word,True,True)
                    if not M:return
                    i,num,iunit=M[spin[2*j+1]]
                    if i!=spin[2*j]:return
                    c*=num*(-1)**(ph*iunit);ph^=iunit
                self.result[out].append(scale(phase(self.W,v,ph),c));return
            g=missing[k]
            for b in range(11):
                if g>=ng and b in volume:continue
                x[g]=b
                if g>=ng:volume.append(b)
                complete(k+1)
                if g>=ng:volume.pop()
            del x[g]
        complete(0)

    def run(self):
        self.legs(0,{},(),ONE,None)
        return {k:v for k,w in self.result.items() if (v:=add(*w))}

def apply_network(A,net):
    values=Evaluation(A,net).run();s=net.factors[0][0] if net.factors else ''
    if not s.startswith('out_'):return A.W.mul(A.det,values.get(None,{}))
    W=A.W
    if s=='out_frame':
        return total(((mu,a),scale(W.mul(z,v),ETA[b])) for (b,a),v in values.items()
                     for (mu,c),z in A.e.items() if b==c),{},{}
    if s=='out_C':
        tang={sum(1<<a for a in I):scale(v,prod(ETA[a] for a in I)) for I,v in values.items()}
        return {},convert_form(W,A.e,tang),{}
    spin=[]
    for j,(i,sg,ph) in enumerate(matrix((),True)):
        assert ph==0
        for (a,k),v in values.items():
            if k==i:
                spin.extend(((mu,j),scale(W.mul(z,v),sg*ETA[a])) for (mu,b),z in A.e.items() if a==b)
    return {},{},total(spin)
