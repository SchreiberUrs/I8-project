"""Permutation multiplicity bounds for each seven-site occupation histogram; no Ward rank inference."""
from ward_histogram_orbits import *
from flint import fmpz_mat
from collections import defaultdict

@lru_cache(None)
def skew_terms(shape,length,charge):
    if length==1:return [(s,1) for s in strips(shape,charge)]
    if length*charge>sum(shape):return []
    rows=len(shape);padded=shape+(0,)*length;target=sum(shape)-length*charge
    result=[]
    def walk(i,remain,prev,items):
        if i==rows:
            if remain:return
            dest=tuple(v for v in items if v)
            mat=[[int((val:=shape[a]-items[b]-a+b)>=0 and val%length==0) for b in range(rows)] for a in range(rows)]
            coeff=int(fmpz_mat(mat).det())
            if coeff:result.append((dest,coeff))
            return
        for x in range(padded[i+length],min(prev,shape[i],remain)+1):
            walk(i+1,remain-x,x,items+[x])
    walk(0,target,shape[0] if shape else 0,[])
    return result

@lru_cache(None)
def multicycle(shape,pairs):
    if not pairs:return int(not shape)
    if len(shape)>sum(l for l,d in pairs):return 0
    if pairs[-1][0]==1:return kostka(shape,tuple(sorted(d for _,d in pairs if d)))
    l,d=pairs[-1]
    return sum(c*multicycle(s,pairs[:-1]) for s,c in skew_terms(shape,l,d))

@lru_cache(None)
def fixed(cyc,hist):
    count=Counter(hist);out=Counter()
    def rec(i,pairs):
        if i==len(cyc):
            out[tuple(sorted(pairs))]+=1;return
        l=cyc[i]
        for d in tuple(count):
            if count[d]<l:continue
            count[d]-=l;rec(i+1,pairs+[(l,d)]);count[d]+=l
    rec(0,[]);return list(out.items())

@lru_cache(None)
def scalar_character(shape,hist,cyc):
    if all(x==1 for x in cyc):return capacity(shape,hist)
    comp=tuple(x for x in (8,)+tuple(8-v for v in reversed(shape)) if x)
    return sum(m*multicycle(comp,pairs) for pairs,m in fixed(tuple(sorted(cyc+(1,))),hist))

@lru_cache(None)
def char_rows(p):
    by=defaultdict(list)
    for i,g in enumerate(PERMS):by[cycles(g)].append(i)
    ans={}
    for typ,rep in transforms(p).items():
        out=[]
        for cyc,ixes in by.items():
            i=ixes[0];tr=int(rep[i].trace())%p
            out.append((cyc,len(ixes),tr if tr<p//2 else tr-p))
        ans[typ]=out
    return ans

@lru_cache(None)
def target_mult(shape,hist,p):
    ans={}
    for t,classes in char_rows(p).items():
        z=sum(count*tr*scalar_character(shape,hist,cyc) for cyc,count,tr in classes)
        assert z>=0 and z%720==0,(t,z,shape,hist)
        ans[t]=z//720
    assert sum(ans[t]*transforms(p)[t].shape[1] for t in ans)==capacity(shape,hist)
    return ans

def floor_by_type(w,rank,adaptive,p=65521):
    fees=menu(w,rank,adaptive)
    seq=sorted((c,h) for h,(c,a) in fees.items());D=20-2*w;ans=[]
    for x in combinations_with_replacement(range(9),5):
        if sum(x)!=D:continue
        sh=tuple(reversed(x));comp=tuple(8-v for v in reversed(sh));m=multiplicities(comp,p)
        totals=Counter()
        for j,(price,h) in enumerate(seq):
            if capacity(sh,h):totals.update(target_mult(sh,h,p))
            if all(totals[t]>=v for t,v in m.items()):break
        else:raise ValueError(sh)
        ans.append([j,price,sh])
    return sorted(ans,reverse=True)
if __name__=='__main__':
    w,r=map(int,sys.argv[1:3]);print(floor_by_type(w,r,'--fixed' not in sys.argv)[:8])

