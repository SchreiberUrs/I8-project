"""Apply one rational exterior covector directly to the 204 published hook contact polynomials."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from pathlib import Path
import argparse,json,sys
import numpy as np
import B11_hook_exact as X
from B11_fibre import pattern,word_vectors,mod
from B11_physical_hook import faces,shuffle
from B11_contacts import SOURCE,exterior,masses
W,CHI=X.W,X.CHI
sys.path.insert(0,str(CHI/'work/hooks'))
import seven_gram_hook_exclusive_sections as H
from seven_gram_hook_epsilon import indices as eps_index
M=(3342387,15926067,11739447)
ELL=(-4,3,-7)
RELEASE=CHI/'HOOK-CONTACT-BLOCK.json'
EPS=SOURCE/'seven-gram-hook-mass-free-replay.json'
INDEX=CHI/'work/hooks/seven_gram_hook_exclusive_sections.py'
def reduce_product_words():
    queue=[((),{23:1})];piv={};n=0
    for w,v in queue:
        if not v:continue
        wt=X.wt(next(iter(v)))
        if not X.append_basis(piv.setdefault(wt,{}),v):continue
        assert H.products(w)=={faces(m):c*shuffle(m) for m,c in v.items()}
        for j in range(3):
            z=X.lower(v,j)
            assert H.products(w+(j,))=={faces(m):c*shuffle(m) for m,c in z.items()}
            queue.append((w+(j,),z));n+=1
    assert n==210
    return n
@cache
def functional():
    ms,zero,A=X.labels()
    words,inv=X.spin()
    flav=[[Q(str(inv[i,j])) for j in range(inv.ncols())] for i in range(inv.nrows())]
    entries=defaultdict(list)
    for i,v in enumerate(zero):
        for f,d in enumerate(word_vectors(v,words)):
            for k,c in d.items():entries[k].append((i,f,c))
    dot=[[Q(0) for _ in zero] for _ in zero]
    for mask,w in zip(M,ELL):
        ls,rs,vs=pattern(mask)
        for l,r,t in zip(ls,rs,vs):
            for i,f,a in entries.get(int(l),[]):
                for j,g,b in entries.get(int(r),[]):
                    dot[i][j]+=Q(int(t)*w,64)*a*b*flav[f][g]
    S=X.fmpq_mat(len(ms),len(ms))
    for i,m in enumerate(ms):S[i,i]=shuffle(m)
    A=A*S;F=X.qt(dot);K=A.transpose()*(F+F.transpose())*A
    return ms,K
def polynomials(l,lab,ext,zero,ends,groups):
    rows={f:ext([*l,*[lab[h] for h in f]]) for m in zero for f in faces(m)}
    ordinary=ext(l);sc,ep={},{}
    for a,(b,c) in enumerate(((4,5),(0,4),(0,1))):
        if ('scalar',a) not in groups:continue
        parts=[]
        for s in (0,1):
            ix,si=H.slots(s);jx,sj=H.base_indices(b,c,3,1-s)
            parts.append((ix,jx,si*sj*(-1)**s))
        sc[a]=np.stack([sum(s*rows[f][ix]*rows[g][jx] for ix,jx,s in parts) for f,g in map(faces,zero)])
    for i,e in enumerate(ends):
        if ('epsilon',i) not in groups:continue
        parts=[]
        for bits in product((0,1),repeat=4):
            x,y,k,c=eps_index(*bits,tuple(e));parts.append((x,y,ordinary[k]*c))
        ep[i]=np.stack([sum(c*rows[f][x]*rows[g][y] for x,y,c in parts) for f,g in map(faces,zero)])
    return dict(scalar=sc,epsilon=ep)
def factors(kind,recipe):
    a,b,seq,*edges=recipe
    return ('epsilon' if kind=='epsilon' else 'scalar',a),('scalar' if kind=='scalar' else 'epsilon',b),seq,edges
def evaluate(recipes,p=0):
    ms,K= functional()
    keep=[i for i in range(len(ms)) if any(K[i,j] for j in range(len(ms)))]
    assert keep and all(not K[i,j] for i in range(len(ms)) if i not in keep for j in range(len(ms)))
    zero=[ms[i] for i in keep]
    groups={g for kind,rec in recipes for g in factors(kind,rec)[:2]}
    ends=json.loads(EPS.read_bytes())['ends']
    l,lab,z=X.frame(89801,p or 1009);D=1
    if p:
        Kmat=np.array([[mod(str(K[i,j]),p) for j in keep] for i in keep],dtype=np.int64)
        allvals=polynomials(l,lab,lambda rows:exterior(rows,p),zero,ends,groups)
        ma=masses(l,p);clean=lambda v:v%p;den=1
    else:
        Z=X.fmpz_mat(z.tolist());D=int(Z.det())
        dual=(X.fmpq_mat(Z).inv()*D).transpose()
        frame=np.zeros((14,14),dtype=object);frame[:7,::2]=z.astype(object)
        frame[7:,1::2]=[[int(dual[i,j]) for j in range(7)] for i in range(7)]
        l=frame[[0,1,13,12]];lab=frame[[2,3,4,9,10,11]]
        allvals=polynomials(l,lab,X.integral_exterior,zero,ends,groups)
        from math import lcm
        scale=lcm(*(int(x.q) for x in K.entries()))
        Kmat=np.array([[int(K[i,j]*scale) for j in keep] for i in keep],dtype=object)
        from B11_contacts import emap
        ma=X.integral_exterior(l)[X.closed_masks(X.es)][emap]
        clean=lambda v:v;den=scale*D**16
    cov={g:clean(allvals[g[0]][g[1]]) for g in groups}
    weighted={g:clean(Kmat@v) for g,v in cov.items()}
    result=[];cached={}
    for kind,recipe in recipes:
        left,right,seq,edges=factors(kind,recipe);key=(left,right,tuple(seq))
        if key not in cached:
            cached[key]=clean((weighted[left]*cov[right][:,X.PERM(seq)]).sum(axis=0))
        v=cached[key]
        for e in edges:v=clean(v*ma[:,e])
        n=int(v.sum())
        result.append(n%p if p else Q(n,den))
    return result,zero
def main():
    p=argparse.ArgumentParser();p.add_argument('--exact',action='store_true');opts=p.parse_args()
    rec=json.loads(RELEASE.read_bytes())['recipes']
    count=reduce_product_words()
    mods={}
    for prime in (1009,1013):
        vals,zero=evaluate(rec,prime);mods[str(prime)]=vals
        print('prime',prime,'nonzero',Counter(k for (k,_),v in zip(rec,vals) if v),'support',len(zero),flush=True)
    exact={}
    if opts.exact:
        ix=[next(j for j,(k,_) in enumerate(rec) if k==kind and mods['1009'][j]) for kind in ('scalar','epsilon','mixed') if any(v and k==kind for (k,_),v in zip(rec,mods['1009']))]
        vals,_=evaluate([rec[i] for i in ix])
        for i,v in zip(ix,vals):
            assert all(mod(v,int(p))==rows[i] for p,rows in mods.items())
            exact[str(i)]=dict(recipe=rec[i],functional=str(v),residues={str(p):mod(v,p) for p in (1009,1013,65537)})
    dest=W/'B11-released-hook.json';deps=[Path(__file__),W/'B11_hook_exact.py',W/'B11_fibre.py',W/'B11_physical_hook.py',W/'B11_contacts.py',RELEASE,EPS,INDEX,CHI/'work/hooks/seven_gram_hook_epsilon.py',CHI/'REBUILD-HOOK-CONTACTS.py']
    dest.write_text(json.dumps(dict(frame=89801,normalization='even sum of the two chiral orientations, each Bose sum over 5040',witness_masks=M,
        functional=ELL,verified_archived_PBW_lowerings=count,K_supporting_slots=zero,columns=len(rec),
        nonzero_by_family={p:dict(Counter(k for (k,_),v in zip(rec,vals) if v)) for p,vals in mods.items()},
        residue_all_columns=mods,exact_selected=exact,inputs={f.name:X.digest(f) for f in deps}),indent=2)+'\n',encoding='utf-8')
    print('exact',[(k,v['residues']) for k,v in exact.items()],X.digest(dest),flush=True)
if __name__=='__main__':main()

