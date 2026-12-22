"""Apply the audited one-merge and primary-sector graph tariffs to exactly the allowed transverse rows."""
from collections import defaultdict
from functools import cache
from itertools import combinations
import numpy as np
from B19_price import a
from B19_form_trees import parent
from B19_torus_trees import hard

def group_indices(ix,values):
    groups=defaultdict(list)
    for i in ix:groups[tuple(map(int,values[i]))].append(int(i))
    return ((v,np.asarray(sel,dtype=np.intp)) for v,sel in groups.items())
def permitted(k,arr):
    ab=np.abs(arr)
    if k=='H':return ((arr%2==0).all(axis=-1))&(ab.sum(axis=-1)<=4)
    if k=='C':return ((arr%2==0).all(axis=-1))&(ab.max(axis=-1)<=2)&(ab.sum(axis=-1)<=6)
    return ((arr%2==1).all(axis=-1))&(np.maximum(ab-1,0).sum(axis=-1)<=2)
def separate(k,chart):
    h,c,f=map(int,k.split(','));fixed=hard(chart,1)[0]
    return fixed+'H'*(h-fixed.count('H'))+'C'*(c-fixed.count('C'))+'S'*f
def bare_label(word,norm):
    # The track-A mixed input keeps the two marked H, then soft H; marked C, then soft C; soft S.
    return tuple(x for k in 'HCS' for j,x in enumerate(norm) if word[j]==k)
def apply(T,rates,unit,keys,kind,dim,outer,lab,extra=False):
    K={k:i for i,k in enumerate(keys)};audits={(q['hist'],tuple(q['weights'])):q for q in a('A0021-merger-screen')['rows']}
    mixt={(q['hist'],tuple(q['weights'])):q for q in a('A0021-mixed-screen')['rows']} if kind=='mixed' else {}
    if extra and kind=='mixed':
        mixt.update({(q['hist'],tuple(q['weights'])):q for q in a('A0021-outer-supplement')['rows']})
    hardw=np.array(hard(kind,3)[1]);ncheck=0
    for j,k in enumerate(keys):
        if sum(map(int,k.split(',')))!=9:continue
        ix=np.flatnonzero(outer==j)
        if not len(ix):continue
        word=separate(k,kind)
        for norm,rows in group_indices(ix,lab[:,:,0]):
            if kind=='mixed':
                z=mixt.get((k,bare_label(word,norm)))
                if z:T[j,rows]=np.minimum(T[j,rows],min(unit(k,z['orbits']),z['seconds_per_read']))
            for x,y in combinations(range(9),2):
                sumw=norm[x]+norm[y]
                for field in 'HCS':
                    if not parent(word[x]+word[y]+field):continue
                    if x<4 and y<4 and not permitted(field,hardw[x]+hardw[y]):continue
                    types={t:[] for t in 'HCS'}
                    for i,(t,w) in enumerate(zip(word,norm)):
                        if i not in (x,y):types[t].append(w)
                    types[field].append(sumw);tag=','.join(str(len(v)) for v in types.values());wtag=tuple(z for v in types.values() for z in sorted(v))
                    rec=audits.get((tag,wtag))
                    if not rec:continue
                    jsub=K[tag];save=max(0.,rates[jsub]-unit(tag,rec['orbits']))
                    if not save:continue
                    good=permitted(field,lab[rows,x,:dim]+lab[rows,y,:dim]);T[jsub,rows[good]]-=save
                    ncheck+=int(good.sum())
    assert T.min()>-1e-5
    return ncheck
