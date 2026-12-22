"""Entire quintic weight-twenty plane space tested by covariant superspace bottoms."""
from B9_quintic_gram import *
from B9_quintic_recheck import patterns,coefficients

def phi_values(aa,bb,pat,masks):
    R=coefficients(aa,bb)
    return tuple(sum(v*prod1(R[k,19 if m>>j&1 else 3] for j,k in enumerate(occ)) for occ,v in pat.get(m,[]))/
                 Q(aa[0]**4*bb[pairs.index((2,3))]**4) for m in masks)

def prod1(seq):
    r=1
    for v in seq:r*=v
    return r

def vector_wave():
    gs=[]
    for i,j in combinations((0,1,2,3,6),2):
        T=gn(i,j)
        gs.append({(x,y):v for (x,y),v in T.items() if x<4 and y<4}|
                  {(y,x):-v for (x,y),v in T.items() if x>=4 and y>=4})
    return {mask(k):v for k,v in invariant(gs,[(i,j) for i in range(4) for j in range(4,8)]).items()}

def vec_pats(typ,sgwave):
    fields={**ST,'v':sgwave}
    d=defaultdict(int)
    for terms in product(*(fields[t].items() for t in typ)):
        ms,ss=zip(*terms)
        occ=[tuple(i for i in range(5) if ms[i]>>j&1) for j in range(8)]
        if any(len(o)!=2 for o in occ):continue
        d[tuple(sorted(pairs.index(o) for o in occ))]+=prod1(ss)*reorder(ms)*reorder((255,255,0,0,0))
    return {a:v for a,v in d.items() if v}

def main():
    geoms=[]
    for seed in range(2340,2500):
        try:a,b=kin(seed)
        except AssertionError:continue
        geoms.append((seed,a,b,[x*y for x,y in zip(a,b)]))
        if len(geoms)==8:break
    chosen=[];rec=[];masks=list(sorted(TEST))
    def add(v,r):
        mat=fmpq_mat([[str(a) for a in c] for c in chosen+[v]])
        if mat.rank()>len(chosen):
            chosen.append(v);rec.append(r);return True
        return False
    for spec in ('++--s','+-sss','sssss'):
        word=tuple(spec);types=set(tuple(word[i] for i in p) for p in per)
        ctr={t:patterns(t) for t in types}
        vals=[[phi_values(a,b,ctr[t],masks) for t in sorted(types)] for _,a,b,_ in geoms]
        idx={t:i for i,t in enumerate(sorted(types))}
        for edge in combinations_with_replacement(pairs,2):
            data=[]
            for k,(_,a,b,ms) in enumerate(geoms):
                co=[Q(0),Q(0)]
                for pp in per:
                    t=tuple(word[i] for i in pp)
                    mul=prod1(ms[pairs.index(tuple(sorted(pp.index(v) for v in ij)))] for ij in edge)
                    for j,y in enumerate(vals[k][idx[t]]):co[j]+=mul*y
                data.extend(co)
            add(data,[spec,edge])
            if len(chosen)==6:break
        print('pure middle',spec,len(chosen),flush=True)
        if len(chosen)==6:break
    spin=vector_wave();vec=None
    for word in ('vv+-s','vvsss'):
        aset=sorted(set(tuple(word[i] for i in p) for p in per));vp={t:vec_pats(t,spin) for t in aset}
        for edge in pairs:
            reads=[]
            for _,a,b,m in geoms:
                vs={}
                for t in aset:
                    i,j=[i for i,u in enumerate(t) if u=='v']
                    vs[t]=b[pairs.index((i,j))]**2*sum(v*prod1(b[z] for z in subs) for subs,v in vp[t].items())
                reads.append(sum(vs[tuple(word[i] for i in pp)]*m[pairs.index(tuple(sorted(pp.index(v) for v in edge)))] for pp in per))
            if any(reads):
                vec=[word,edge,reads];break
        if vec:break
    assert vec
    print('extreme',vec,flush=True)
    mat=fmpq_mat([[str(t) for t in c] for c in chosen])
    cols=[]
    for j in range(mat.ncols()):
        trial=cols+[j]
        if fmpq_mat([[mat[i,k] for k in trial] for i in range(mat.nrows())]).rank()>len(cols):cols=trial
    M=fmpq_mat([[mat[i,j] for j in cols] for i in range(mat.nrows())]);det=M.det()
    out=W/'B9-quintic-all.json'
    out.write_text(json.dumps(dict(scalar_rank=len(chosen),scalar_recipes=rec,
        geometries=[g[0] for g in geoms],column_seeds_masks=[(geoms[j//2][0],masks[j%2]) for j in cols],
        scalar_minor=[[str(M[i,j]) for j in range(M.ncols())] for i in range(M.nrows())],
        scalar_det=str(det),vector_wave=spin,extreme=vec,inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
            (Path(__file__),W/'B9_quintic_gram.py',W/'B9_quintic_recheck.py',W/'B9-quintic-gram.json')}),
            separators=(',',':'))+'\n',encoding='utf-8')
    print('total lower bound',len(chosen)+1,'det mod1009',int(det)%1009,'hash',hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
