"""Apply certified direct-grade ranks on the available horizontal orthogonal label summands."""
from functools import cache
from collections import defaultdict
import numpy as np
from horizontal_grade_tests import casimir
from symplectic_shape_allocation import SymplecticCaps
from all_ward_menus import BothMenus,read,COST,costs

class HorizontalCaps(SymplecticCaps):
    def __init__(self,profile,simplex=False):
        super().__init__()
        m=BothMenus();nine,root=costs(m,read(COST/(profile+'.json'))['effective_prices'])
        self.cert=defaultdict(list);self.rates=defaultdict(set)
        for f in sorted(COST.glob('jet-grade-*.json')):
            a=read(f);w=a['w'];hs=[tuple(h) for h in a['menu']]
            for r in range(3,7):
                ds=root if a.get('mode')=='root' else nine
                rate=max(ds[w,h][r-3] for h in hs)
                for name,row in a['results'].items():
                    for code,q in row['blocks'].items():
                        nu=tuple(map(int,code.split(','))) if code else ()
                        for good in q.get('independent',()):
                            if good:
                                self.cert[w,r,name,nu].append((rate,tuple(good)))
                                self.rates[w,r].add(rate)
        self.simplex={}
        if simplex:
            z=read(COST/('simplex-label-prices-'+profile+'.json'))
            assert z['profile']==profile
            for q in z['rows']:
                w,h,b=q['w'],q['shape'],tuple(q['b']);j=self.beta.index(b)
                for r,p in enumerate(q['rates'][:4],3):
                    key=w,r,h
                    if key not in self.simplex:self.simplex[key]=np.full(len(self.beta),np.inf)
                    self.simplex[key][j]=p;self.rates[w,r].add(p)
        self.eigen=np.asarray([casimir(b) for b in self.beta],np.int64)

    @cache
    def certified(self,w,r,cap,missing):
        d=r-3;nus=[nu for nu in self.internal if len(nu)==d]
        guards={}
        for nu in nus:
            miss=np.zeros_like(self.ang[w,12]);H=self.horiz[nu]
            for key in missing:
                b,c=self.pleth[key];choices=[()]
                choices+=sorted({g for p,g in self.cert[w,r,key,nu] if p<=cap})
                baseline=b;best=int(H@b)
                fees=self.simplex.get((w,r,key))
                if fees is not None:
                    cheap=b*(fees>cap);n=int(H@cheap)
                    if n<best:best=n;baseline=cheap
                for good in choices[1:]:
                    keep=b*~np.isin(self.eigen,good);v=int(H@keep)
                    if v<best:best=v;baseline=keep
                miss+=baseline[:,None]*c
            guards[nu]=miss
        out={}
        for stop,orig in super().deficits(w,d,missing):
            out[stop]=sum(int(self.horiz[nu]@(np.minimum(miss,self.ang[w,stop])@self.internal[nu]))
                          for nu,miss in guards.items())
            assert 0<=out[stop]<=orig
        return tuple(out.items())
