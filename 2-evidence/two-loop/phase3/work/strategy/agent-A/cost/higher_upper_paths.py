"""Higher charged path tensors on the historical strict pencils, exact sparse arithmetic.
Each diagram has its own numerator. At a sample slope only their linear span
is needed for a zero test. All sampled polynomials have degree at most n-1.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations
from math import gcd,lcm
from time import process_time,perf_counter
import argparse,json
from joint_upper_currents import (COST,ULTRA,Q,read,check_stop,hc,pad,wedge,upper_pull,
    RHO,scale,H,C,choices,table,stress,cs)
from pair_upper_support import (dual,bits,insert,dw,interior,trace_reverse,maxwell_density,
    integer_form,clean)
from charged_killing_born import dm

def primitive_form(a):
    a=clean(a)
    if not a:
        return {}
    k=min(a)
    g=gcd(*a.values())*(1 if a[k]>0 else -1)
    return {i:v//g for i,v in a.items()}

def add_basis(basis,x):
    while x:
        k=min(x)
        if k not in basis:
            basis[k]=primitive_form(x)
            return
        b=basis[k];a0=b[k];b0=x[k];g=gcd(a0,b0)
        a0//=g;b0//=g
        y={m:v*a0 for m,v in x.items()}
        for m,v in b.items():
            y[m]=y.get(m,0)-v*b0
        x=primitive_form(y)

def apply(columns,x):
    out=Counter()
    for i,v in x.items():
        for k,c in columns(i).items():
            out[k]+=v*c
    return clean(out)

@cache
def split(mask):
    return tuple((i,mask^(1<<i),insert(mask^(1<<i),i)) for i in bits(mask))

@cache
def double(mask):
    return tuple((i,a,rr,si*sa) for i,r,si in split(mask) for a,rr,sa in split(r))

def sources(n):
    contractions=defaultdict(list)
    for m,v in n.items():
        for j,r,sg in split(m):
            s,t=dm(r)
            contractions[s].append((j,v*sg*t))
    nd={p:x*t for m,x in n.items() for p,t in (dm(m),)}
    @cache
    def hcol(m):
        z=Counter()
        for i,r,sg in split(m):
            for j,x in contractions[r]:
                z[i,j]+=sg*x;z[j,i]+=sg*x
        sc=nd.get(m,0)
        if sc:
            for i in range(11):
                z[i,dual(i)]-=sc
        return trace_reverse(z)
    @cache
    def ccol(m):
        return cs({m:1},n)
    return hcol,ccol

def seagull(n1,n2):
    # Variation of the 3-index metric contraction in the covariant Maxwell
    # stress. Free-index and scalar variations vanish on a zero neutral stress.
    # Two remaining internal indices pair in the unperturbed metric.
    rgt=defaultdict(list)
    for m,v in n2.items():
        for j,b,rr,sig in double(m):
            s,t=dm(rr)
            rgt[s].append((j,dual(b),v*sig*t))
    cols=defaultdict(Counter)
    for m,v in n1.items():
        for i,a,rr,sig in double(m):
            for j,b,w in rgt[rr]:
                c=v*sig*w
                if c:
                    key=(dual(a),b)
                    cols[key][i,j]+=c;cols[key][j,i]+=c
    return {k:trace_reverse(x) for k,x in cols.items() if any(x.values())}

def geometry(ic,j,axis,leg):
    cen=read(ULTRA/'rank-three-axis-centers.json')['centers'][ic]
    raw=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'][j][axis][leg]
    kk=tuple(pad(hc.geom()[8+leg]));hs=[];ns=[]
    f=integer_form(wedge(kk,upper_pull({int(m):Q(x) for m,x in raw.items()},scale(-1,RHO[j]))))
    for row in cen['centered_frequencies']:
        h=tuple(pad(tuple(map(Q,row))))
        for rep in ((-4,0,2,3),(Q(1,21),0,0,0)):
            hs.append(h);ns.append(integer_form(wedge(h,hc.form(h[:5],rep+(0,)))))
    hardden=lcm(*(v.denominator for v in kk))
    @cache
    def mom(labels):
        p=[sum(hs[i][d] for i in labels) for d in range(11)]
        drift=[sum(r[d]*p[d] for d in range(4)) for r in (RHO[j],RHO[1-j])]
        p[9]+=drift[0];p=[a+b for a,b in zip(kk,p)]
        den=lcm(hardden,drift[1].denominator,*(v.denominator for v in p))
        return tuple(int(x*den) for x in p),int(drift[1]*den)
    def momentum(labels,z):
        v,b=mom(labels)
        x=list(v);x[9]+=z*b
        return tuple(x)
    return cen,kk,f,ns,momentum

def needed(cen,leg):
    rule=read(ULTRA/'five-three-ordinary-exact.json')
    words=set()
    for pair,c in rule['support']:
        if pair!=cen['color_pair']:
            continue
        for x in choices(table(c),4 if not leg else 2):
            words.add(tuple(i for i,r in enumerate(x) for _ in range(r)))
    return sorted(words,key=lambda s:(len(s),s))

def fixture(ic,j,axis,leg,degree):
    st=process_time();cen,kk,f,ns,momentum=geometry(ic,j,axis,leg)
    words=[w for w in needed(cen,leg) if len(w)<=degree]
    maps=[sources(n) for n in ns]
    one=[(apply(h,f),apply(c,f)) for h,c in maps]
    @cache
    def sgal(i,k):
        return seagull(ns[i],ns[k])
    @cache
    def density(i,hkey):
        return maxwell_density(dict(hkey),ns[i])
    @cache
    def previous(w):
        return [(i,w[:p]+w[p+1:]) for p,i in enumerate(w) if not p or i!=w[p-1]]
    @cache
    def pairs(w):
        return {(min(i,k),max(i,k),v) for i,u in previous(w) for k,v in previous(u)}
    def single_pass(z):
        @cache
        def at(w):
            if len(w)==1:
                return tuple([x] if x else [] for x in one[w[0]])
            hbas={}; cbas={}; q=momentum(w,z)
            for i,u in previous(w):
                hp,cp=at(u);q0=momentum(u,z)
                for c0 in cp:
                    v=dw(q0,c0)
                    add_basis(hbas,apply(maps[i][0],v));add_basis(cbas,apply(maps[i][1],v))
                for h0 in hp:
                    d=density(i,tuple(sorted(h0.items())))
                    add_basis(cbas,interior(q,d))
            if len(w)>=3:
                for i,k,v in pairs(w):
                    if not v:continue
                    hp,_=at(v)
                    if hp:
                        cols=sgal(i,k)
                        for h0 in hp:
                            add_basis(hbas,apply(lambda key:cols.get(key,{}),h0))
            return list(hbas.values()),list(cbas.values())
        return at
    samples=[single_pass(z) for z in range(degree)]
    data={};stats=Counter()
    for ix,w in enumerate(words):
        if ix%12==0:check_stop()
        if not w:continue
        tag=0
        for z in range(len(w)):
            hp,cp=samples[z](w)
            tag|=int(bool(hp))+2*bool(cp)
            if tag==3:break
        data[','.join(map(str,w))]=tag
        stats[len(w),tag]+=1
    return dict(words=data,counts={str(k):v for k,v in stats.items()},
                n=len(data),cpu_s=process_time()-st)

def main():
    p=argparse.ArgumentParser();p.add_argument('ic',type=int);p.add_argument('--end',type=int)
    p.add_argument('--degree',type=int,default=4);p.add_argument('--axes',type=int,default=4)
    p.add_argument('--weak',action='store_true');o=p.parse_args()
    for ic in range(o.ic,(o.end if o.end is not None else o.ic)+1):
        for ja in range(o.axes):
            j,ax=divmod(ja,2)
            for leg in range(1+o.weak):
                check_stop()
                name=f'higher-upper-{ic}-{j}-{ax}-{leg}-d{o.degree}.json'
                if (COST/name).is_file():continue
                r=fixture(ic,j,ax,leg,o.degree);check_stop()
                (COST/name).write_text(json.dumps(r,separators=(',',':'))+'\n',encoding='ascii')
                print(name,'words',r['n'],'cpu',round(r['cpu_s'],2),r['counts'],flush=True)
if __name__=='__main__':main()
