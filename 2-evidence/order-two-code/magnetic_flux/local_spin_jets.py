"""Frechet variation by a freely prolonged spinor, followed by covariant jet evaluation.

The extra Grassmann-odd label represents one local SUSY parameter. An entry
records its spin component and commuting coordinate derivative multi-index.
Distinct labels can be nested. The derivative of a parameter jet creates
the next jet, independently of the momenta of all ordinary physical waves.
"""
from collections import Counter,defaultdict
from functools import lru_cache,cached_property
from component_laws import *
from metric_flux import metric,connection

class JetWaves(Waves):
    def __init__(self,momenta,odd):
        super().__init__(momenta,odd)
        self.width=len(momenta)
        self.support_mask=(1<<self.width)-1
        self.tags=[()];self.ids={():0}

    def key(self,mask,phase,tags=()):
        idx=self.ids.get(tags)
        if idx is None:
            idx=len(self.tags);self.tags.append(tags);self.ids[tags]=idx
        return 2*(mask+(idx<<self.width))+phase

    @lru_cache(maxsize=65536)
    def parts(self,k):
        return (k>>1)&self.support_mask,k&1,self.tags[k>>(1+self.width)]

    def local_parameter(self,label):
        return {j:{self.key(1<<label,0,((label,j,()),)):Q(1)} for j in range(32)}

    @lru_cache(maxsize=65536)
    def product_key(self,left,right):
        a,i,L=self.parts(left);b,j,R=self.parts(right)
        if a&b:return None,0
        neg=i*j;v=a&self.odd;z=b&self.odd
        while v:
            bit=v&-v;neg+=(z%bit).bit_count();v-=bit
        return self.key(a|b,i^j,tuple(sorted(L+R))),(-1)**neg

    def d(self,axis,p):
        out=Counter()
        for k,v in p.items():
            mask,ph,tags=self.parts(k)
            out[k]+=self.momentum(mask)[axis]*v
            for pos,(lab,i,J) in enumerate(tags):
                T=tags[:pos]+((lab,i,tuple(sorted(J+(axis,)))),)+tags[pos+1:]
                out[self.key(mask,ph,T)]+=v
        return {k:v for k,v in out.items() if v}

def parts(W,k):
    return W.parts(k) if isinstance(W,JetWaves) else (k>>1,k&1,())

class Extension:
    """Prepend one zero-momentum odd label, with an exact inverse on its coefficients."""
    def __init__(self,W,odd=True):
        self.old=W
        odd_labels=tuple(a+1 for a in range(len(W.momenta)) if W.odd&(1<<a))
        if odd:odd_labels=(0,)+odd_labels
        self.W=W.prepend((odd,)) if hasattr(W,'prepend') else JetWaves(((0,)*11,)+W.momenta,odd_labels)

    @lru_cache(maxsize=65536)
    def lifted_key(self,k):
        m,ph,tags=parts(self.old,k)
        return self.W.key(m<<1,ph,tuple((a+1,i,J) for a,i,J in tags))

    def lift(self,p):
        return {self.lifted_key(k):v for k,v in p.items()}

    def tensor(self,X):
        return {i:self.lift(v) for i,v in X.items()}

    def strip(self,p):
        out=defaultdict(dict)
        for k,v in p.items():
            m,ph,tags=self.W.parts(k)
            if not m&1:continue
            key=None
            if tags and tags[0][0]==0:
                _,i,J=tags[0];key=i,J;tags=tags[1:]
            old_tags=tuple((a-1,i,J) for a,i,J in tags)
            if isinstance(self.old,JetWaves):j=self.old.key(m>>1,ph,old_tags)
            else:
                if old_tags:raise ValueError('unexpected local spinor')
                j=(m&~1)|ph
            out[key][j]=v
        return dict(out)

def coordinate_connections(W,h,C,psi):
    e,inv,oh,_=hatted(W,h,C,psi)
    spin=defaultdict(dict)
    for (mu,a,b),v in total(((mu,a,b),W.mul(w,v)) for (c,a,b),v in oh.items()
                            for (mu,j),w in e.items() if j==c).items():
        spin[mu][a,b]=v
    ch=connection(W,metric(W,e),metric(W,inv,True));coord=defaultdict(dict)
    for (c,b),d0 in ch.items():
        for m,v in d0.items():coord[axes(m)[0],b][c]=v
    return spin,coord

class NormalSpinJet:
    def __init__(self,E,h,C,psi):
        self.E=E;self.base=E.old;self.W=E.W
        self.h,self.C,self.psi=E.tensor(h),E.tensor(C),E.tensor(psi)
        self.spinor=self.W.local_parameter(0)
        self.covariant=lru_cache(None)(self.covariant)
        self.normal_row=lru_cache(None)(self.normal_row)

    @cached_property
    def connections(self):
        return coordinate_connections(self.W,self.h,self.C,self.psi)

    def covariant(self,J):
        """Symmetrized J-th covariant derivative on a freely prolonged spinor."""
        if not J:return self.spinor
        spin,coord=self.connections;W=self.W;terms=[]
        for a,rep in Counter(J).items():
            ix=list(J);ix.remove(a);tail=tuple(ix);old=self.covariant(tail);c=Q(rep,len(J))
            terms.extend((i,scale(W.d(a,v),c)) for i,v in old.items())
            for ab,omega in spin.get(a,{}).items():
                for i,v in act(W,ab,old).items():terms.append((i,scale(W.mul(omega,v),c/2)))
            for b,n in Counter(tail).items():
                rest=list(tail);rest.remove(b)
                for k,gamma in coord.get((a,b),{}).items():
                    for i,v in self.covariant(tuple(sorted(rest+[k]))).items():
                        terms.append((i,scale(W.mul(gamma,v),-n*c)))
        return total(terms)

    def normal_row(self,i,J):
        """Map a spinor value in the fibre to its ordinary coordinate jet."""
        if not J:return {i:ONE}
        entries=self.E.strip(self.covariant(J).get(i,{}))
        if entries.pop((i,J),None)!=ONE:raise ArithmeticError('missing symbol of symmetrized covariant jet')
        ans=[]
        for (j,I),p in entries.items():
            if len(I)>=len(J):raise ArithmeticError('unexpected principal spinor jet')
            for k,q in self.normal_row(j,I).items():ans.append((k,scale(self.base.mul(p,q),-1)))
        return total(ans)

    def evaluate(self,free):
        # The stripped parameter is leftmost; its normal jet coefficients are even.
        terms=[]
        for (i,J),v in self.E.strip(free).items():
            for j,p in self.normal_row(i,J).items():terms.append((j,self.base.mul(p,v)))
        return total(terms)

def spin_variation(W,h,C,psi,observable,coordinate_flux=None):
    """observable(ext, h', C', psi') returns a tensor of coefficients in ext.W.

    Holding every external tensor polarization fixed, first evaluate the full
    variation with a freely prolonged parameter. Only then set its positive
    symmetrized covariant jets to zero.
    """
    ext=Extension(W);normal=NormalSpinJet(ext,h,C,psi)
    h0,C0,p0=normal.h,normal.C,normal.psi
    F=ext.tensor(coordinate_flux) if coordinate_flux is not None else None
    dh,dc,dp=supersymmetry(ext.W,h0,C0,p0,normal.spinor,F)
    extra=() if F is None else (merge(F,d(ext.W,dc)),)
    vals=observable(ext,merge(h0,dh),merge(C0,dc),merge(p0,dp),*extra)
    return {a:d for a,v in vals.items() if (d:=normal.evaluate(v))}
