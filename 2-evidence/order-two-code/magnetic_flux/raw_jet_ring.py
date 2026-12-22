"""Exact finite-order component jet polynomials, optionally for one readout.

Ordinary bosonic jets commute and allow repetitions. Gravitino jets are
exterior generators. Auxiliary parameter and coframe probes are additional
independently polarized labels. A selected raw Taylor monomial defines a
finite differential quotient by discarding jets which no prolongation and
multiplication can bring to that monomial.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from local_spin_jets import JetWaves
from wave_jets import Q

def species_id(kind,index):
    if kind=='frame':
        mu,a=index;return 11*mu+a
    if kind=='C':return 121+sum(1<<a for a in index)
    if kind=='psi':
        mu,j=index;return 3000+32*mu+j
    raise ValueError(kind)

def coordinates():
    for mu in range(11):
        for a in range(11):yield 'frame',(mu,a),11*mu+a
    for A in combinations(range(11),3):
        m=sum(1<<a for a in A);yield 'C',m,121+m
    for mu in range(11):
        for j in range(32):yield 'psi',(mu,j),3000+32*mu+j

def canonical(variables):
    odds=[key for key in variables if key[0]>=3000]
    if len(set(odds))!=len(odds):return (),0
    neg=sum(x>y for j,x in enumerate(odds) for y in odds[j+1:])
    return tuple(sorted(variables)),(-1)**neg

@lru_cache(maxsize=32768)
def divides(I,J):
    return not (Counter(I)-Counter(J))

class Cutoff:
    def __init__(self,degree,target=None):
        self.degree=degree;self.target=target;self.byid=defaultdict(list)
        if target is not None:
            for i,J in target:self.byid[i].append(J)
        self.allowed=lru_cache(maxsize=65536)(self.allowed)
    def allowed(self,variables):
        if len(variables)>self.degree:return False
        if self.target is None:return True
        current=defaultdict(list)
        for i,J in variables:
            if i not in self.byid:return False
            current[i].append(J)
        for i,wanted in current.items():
            slots=self.byid[i]
            if len(wanted)>len(slots):return False
            assignment={}
            def attach(k,seen):
                for u,J in enumerate(slots):
                    if u in seen or not divides(wanted[k],J):continue
                    seen.add(u)
                    if u not in assignment or attach(assignment[u],seen):
                        assignment[u]=k;return True
                return False
            if any(not attach(k,set()) for k in range(len(wanted))):return False
        return True

class RawJets(JetWaves):
    def __init__(self,cutoff,aux=()):
        self.cutoff=cutoff;self.aux=tuple(aux);self.bound=len(aux)
        super().__init__([(0,)*11]*(self.bound+cutoff.degree),[i for i,v in enumerate(aux) if v])
        self.lowmask=(1<<self.bound)-1

    def prepend(self,aux):
        return RawJets(self.cutoff,tuple(aux)+self.aux)

    def build_key(self,auxmask,ph,external,variables):
        vv,sg=canonical(variables)
        if not sg or not self.cutoff.allowed(vv):return None,0
        m=auxmask|(((1<<len(vv))-1)<<self.bound)
        labels=external+tuple((self.bound+j,i,J) for j,(i,J) in enumerate(vv))
        return self.key(m,ph,labels),sg

    def raw_fields(self):
        out={'frame':{},'C':{},'psi':{}}
        for kind,coord,i in coordinates():
            k,s=self.build_key(0,0,(),((i,()),))
            if s:out[kind][coord]={k:Q(s)}
        return tuple(out[s] for s in ('frame','C','psi'))

    @lru_cache(maxsize=65536)
    def separate(self,key):
        m,ph,tags=self.parts(key)
        ext=tuple(v for v in tags if v[0]<self.bound)
        vals=tuple((j,J) for label,j,J in tags if label>=self.bound)
        return m&self.lowmask,ph,ext,vals

    @lru_cache(maxsize=131072)
    def product_key(self,left,right):
        a,i,L,lv=self.separate(left);b,j,R,rv=self.separate(right)
        if a&b:return None,0
        neg=i*j;v=a&self.odd;z=b&self.odd
        neg+=sum(k>=3000 for k,J in lv)*z.bit_count()
        while v:
            bit=v&-v;neg+=(z%bit).bit_count();v-=bit
        k,sg=self.build_key(a|b,i^j,tuple(sorted(L+R)),lv+rv)
        return k,sg*(-1)**neg

    def d(self,a,p):
        out=Counter()
        for k,v in p.items():
            m,ph,ext,variables=self.separate(k)
            for b,(label,j,J) in enumerate(ext):
                tags=ext[:b]+((label,j,tuple(sorted(J+(a,)))),)+ext[b+1:]
                new,sg=self.build_key(m,ph,tags,variables)
                if sg:out[new]+=v*sg
            for b,(j,J) in enumerate(variables):
                changed=variables[:b]+((j,tuple(sorted(J+(a,)))),)+variables[b+1:]
                new,sg=self.build_key(m,ph,ext,changed)
                if sg:out[new]+=v*sg
        return {i:v for i,v in out.items() if v}

    def read(self,p,target):
        values=[Q(0),Q(0)];mon=tuple(sorted(target))
        for key,v in p.items():
            m,i,ext,variables=self.separate(key)
            if not m and not ext and variables==mon:values[i]+=v
        return tuple(values)
