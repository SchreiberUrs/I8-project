"""Polynomial-ghost Spencer differential, with explicit parity and replay.

Degrees are (form number p, internal homogeneity d). Rows are
(output kind, output basis index, exterior theta tuple, symmetric s tuple).
This file computes algebraic symbols, not the nonlinear superspace source.
"""
from collections import defaultdict,Counter
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
import numpy as np,json,time,sys,math
from dimension_one_spencer import setup,rank_blocks,root
from dimension_half_geometric_factorization import SW,weight,dominant,orbit
CG,VP,VW,lor=setup()
OW={'V':VW,'S':[tuple(map(int,w)) for w in SW], 'L':[x[0] for x in lor]}
NZDV=[[(b,int(t),2*int(B[t,r])) for b,B in enumerate(CG) for t in np.flatnonzero(B[:,r])] for r in range(32)]
NZL=[[(int(b),int(c),int(L[b,c])) for b,c in zip(*np.nonzero(L))] for _,X,L in lor]
NZS=[[(int(r),int(j),int(X[r,j])) for r,j in zip(*np.nonzero(X))] for _,X,L in lor]

def addtheta(th,c):
    if c in th:return None,0
    return tuple(sorted(th+(c,))),(-1)**sum(t>c for t in th)

def differential(key,p,d):
    kind,out,th,ss=key;v=defaultdict(int)
    # Mapping-cone sign on the Lorentz-valued part.
    for i,a in enumerate(th):
        rem=th[:i]+th[i+1:];sg=(-1)**i*(-1 if kind=='L' else 1)
        for mon,co in VP[a].items():v[kind,out,rem,tuple(sorted(ss+mon))]+=sg*co
    if kind=='S':
        sg=(-1)**(p+d)
        for b,t,co in NZDV[out]:v['V',b,th,tuple(sorted(ss+(t,)))]+=sg*co
    if kind=='L':
        for b,c,co in NZL[out]:
            new,sg=addtheta(th,c)
            if sg:v['V',b,new,ss]+=sg*co
        for r,j,co in NZS[out]:v['S',r,th,tuple(sorted(ss+(j,)))]+=co
    return {k:a for k,a in v.items() if a}

@lru_cache(None)
def monomials(n,q):
    groups=defaultdict(list)
    if n<0 or q<0 or n>11:return groups
    spins=[(s,weight(s) if s else (0,)*5) for s in combinations_with_replacement(range(32),q)]
    for th in combinations(range(11),n):
        tw=tuple(sum(VW[a][i] for a in th) for i in range(5))
        for ss,sw in spins:groups[tuple(tw[i]+sw[i] for i in range(5))].append((th,ss))
    return groups

def domain(p,d):
    groups=defaultdict(list);dims={}
    for kind,shift in [('V',2),('S',1),('L',0)]:
        n=d+shift-p;q=p-n
        if n<0 or q<0 or n>11:continue
        dims[kind]=len(OW[kind])*math.comb(11,n)*math.comb(31+q,q)
        for w,mons in monomials(n,q).items():
            for out,ow in enumerate(OW[kind]):
                ww=tuple(w[i]-ow[i] for i in range(5))
                if ww!=dominant(ww):continue
                groups[ww].extend((kind,out,th,ss) for th,ss in mons)
    return groups,dims

def sparse_minor(cols,labels):
    """Exact modular elimination on sparse columns; records a positive minor."""
    prime=2147483629;basis={};selected=[];pivots=[];det=1
    order=sorted(range(len(cols)),key=lambda j:len(cols[j]))
    for j in order:
        v={k:a%prime for k,a in cols[j].items() if a%prime}
        while v:
            pivot=min(v)
            if pivot not in basis:
                co=v[pivot];inv=pow(co,-1,prime);basis[pivot]={k:(a*inv)%prime for k,a in v.items()}
                selected.append(j);pivots.append(pivot);det=det*co%prime;break
            co=v[pivot]
            for k,a in basis[pivot].items():
                z=(v.get(k,0)-co*a)%prime
                if z:v[k]=z
                elif k in v:del v[k]
    return {'rank':len(basis),'prime':prime,'selected_domain':[labels[j] for j in selected], 'selected_rows':pivots,'triangular_pivot_product_mod_prime':int(det),'domain_size':len(cols)}

def run(p,d):
    start=time.time();groups,dims=domain(p,d);report=[];total=0
    out=root/('spencer_d'+str(d)+'_p'+str(p)+'.json')
    old=json.loads(out.read_text()) if out.exists() else {};done={tuple(b['weight']):b for b in old.get('blocks',[])}
    for w,keys in sorted(groups.items(),reverse=True):
        if w in done:entry=done[w]
        else:
            print('BUILD',p,d,w,len(keys),time.time()-start,flush=True)
            cols=[differential(k,p,d) for k in keys]
            # Check the complex coefficient by coefficient, before any reduction.
            for col in cols:
                zero=defaultdict(int)
                for row,a in col.items():
                    for r,b in differential(row,p+1,d).items():zero[r]+=a*b
                assert not any(zero.values()),(p,d,w)
            entry=sparse_minor(cols,keys);entry.update(weight=w,orbit=orbit(w),D_squared_zero=True)
        total+=entry['rank']*entry['orbit'];report.append(entry)
        ans={'form_number':p,'internal_homogeneity':d,'dimensions':dims,'domain_dimension':sum(dims.values()),'rank_lower_bound':total,'blocks':report,'status':'IN_PROGRESS','seconds':time.time()-start}
        out.write_text(json.dumps(ans,indent=2));print('RANK',p,d,w,entry['rank'],'total',total,'seconds',time.time()-start,flush=True)
    ans['status']='ALL_WEIGHT_BLOCKS_COMPLETE';out.write_text(json.dumps(ans,indent=2));return ans

if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
