"""Later-block test: does B_hi(T-part of Phi) lie in span{B_hi(prior-label T copies)} at each weight?
If not, the cluster rows (which annihilate all prior-label columns) are nonzero on the column."""
import sys, pickle, json, time
import numpy as np
import n9_project as Pj, n9_fibre as F
PRIOR=[(0,0,0),(1,1,0),(2,2,0),(3,1,0),(4,0,0)]
LATER=[(3,2,1),(3,3,0),(4,1,1),(4,2,2),(4,4,0)]
DEG=int(sys.argv[3]) if len(sys.argv)>3 else 0
def low(d): return {m:c for m,c in Pj.E.higher(d).items() if (m.bit_count()==DEG if DEG else m.bit_count()<12)}
def tcopies(nu, wt):
    out=[]
    for n in (4,8,12):
        for x in Pj.lowered(nu,n,wt):
            if x[2]==-1: continue
            out.append(x)
    return out
def test(Phi, wt):
    prs=[Pj.project(Phi,wt,n) for n in (4,8,12)]
    tp=Pj.tpart(prs); o=low(tp)
    # later part separately
    later={}
    for pr in prs:
        if not pr.get('full'): continue
        for r,x in enumerate(pr['vecs']):
            a=int(pr['alpha'][r])
            if a and x[0] in LATER and x[2]!=-1:
                for m,c in x[4].items(): Pj.E.add(later,m,a*c)
    ol=low(later)
    pri=[low(x[4]) for nu in PRIOR for x in tcopies(nu,wt)]
    keys=sorted(set(o)|set(ol)|set().union(*[set(p) for p in pri]) if pri else set(o)|set(ol))
    ix={m:i for i,m in enumerate(keys)}
    def vec(d):
        v=np.zeros(len(keys),dtype=np.int64)
        for m,c in d.items(): v[ix[m]]=c%Pj.P
        return v
    Bp=np.array([vec(p) for p in pri],dtype=np.int64).reshape(len(pri),len(keys))
    r0=F.modrank(Bp) if len(pri) else 0
    r1=F.modrank(np.vstack([Bp,vec(o)])) if keys else 0
    r2=F.modrank(np.vstack([Bp,vec(ol)])) if keys else 0
    return dict(wt=wt, out_terms=len(o), prior_vectors=len(pri), prior_rank=r0,
                total_outside_prior_span=int(r1>r0), later_outside_prior_span=int(r2>r0))
if __name__=='__main__':
    pk=sys.argv[1]; cols=[int(x) for x in sys.argv[2].split(',')]
    ph=pickle.load(open(pk,'rb')); res=[]
    for c in cols:
        Phi=ph[c]; ws=sorted({Pj.wt24(m) for m in Phi})
        for w in ws:
            t=test(Phi,w); t['col']=c; res.append(t)
            if t['out_terms']: print(json.dumps(t),flush=True)
    json.dump(res,open(pk.replace('.pkl',f'_later_{sys.argv[2]}_deg{DEG}.json'),'w'))
    bad=[r for r in res if r['total_outside_prior_span']]
    print('weights where B_hi(T-part) is outside the prior span (cluster rows nonzero):',[(r['col'],r['wt']) for r in bad],flush=True)
