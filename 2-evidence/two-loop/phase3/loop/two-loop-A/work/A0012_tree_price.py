"""Price shared two-anchor classical subcurrents on the published detector support.
Projective tensor labels are normalized over the whole hard pencil using constant ratios.
One oriented charged trace with four axes is repeated in each frequency orientation.
"""
from A0012_rigid_compensation import vp,hdata,TRACK
from math import gcd,comb
from functools import reduce
from itertools import combinations
from collections import Counter
import json
def representative(h,v,a):
    z=tuple(p[i]*a[j]-p[j]*a[i] for p in (h,v) for i,j in combinations(range(5),2))
    d=gcd(*z);assert d
    d*=1 if next(x for x in z if x)>0 else -1
    return tuple(w//d for w in z)
def bench():
    read=lambda x:json.loads((TRACK/'work'/x).read_bytes())
    C=read('A0012-boson-response.json')['stats'];S=read('A0012-spin-response.json')[0]['seconds']
    X=read('A0012-mixed-response.json')['stats']
    last=0;bos={}
    for s in C:
        k=s[0];bos[k]=(s[-1]-last)/comb(8,k);last=s[-1]
    return bos,S,{r['neutrals']:r['seconds']/r['subsets'] for r in X}
def main():
    H,V,_=hdata();fs,weights=vp.load_public();idx=[{} for _ in range(8)];record=[]
    for wave,w in zip(fs,weights):
        if not w:continue
        label=[]
        for i,a in enumerate(wave[2]):
            key=representative(H[i],V[i],tuple(a)+(0,));label.append(idx[i].setdefault(key,len(idx[i])))
        record.append(label)
    per=Counter();by={}
    for k in range(9):
        for sub in combinations(range(8),k):
            n=len({tuple(row[i] for i in sub) for row in record});per[k]+=n;by[','.join(map(str,sub))]=n
    bos,spin,mixed=bench();y={};tot=0
    for typ,c in [('boson',bos),('mixed',mixed)]:
        # For k>=2 use every eligible cached key, even if an individual tensor vanishes.
        # Each timing cost includes physics multiplication, not only the shared scalar denominators.
        rows=[(k,8*per[k],t,8*per[k]*t) for k,t in c.items()]
        y[typ]=rows;tot+=sum(x[3] for x in rows)
    # Explicit spin sampler measured all 36 nonempty one/two-subset derivatives and
    # 56 redundant third-depth zeros; retain its entire benchmark on every original product.
    y['spin_uncached']=(1848,spin,1848*spin);tot+=1848*spin
    print(json.dumps(dict(projective_neutral_counts=[len(d) for d in idx],per_neutral_degree=dict(per),pencil_projective_subsets=by,
        per_family_forecast=y,serial_seconds=tot,ideal_1000_seconds=tot/1000,one_raw_chart_only=True,
        excluded='curve jets or extra hard samples, observation assembly, all loop graphs, lower adjoint and cluster overhead'),indent=2))
if __name__=='__main__':main()

