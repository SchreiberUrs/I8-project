"""Eliminate whole pure-neutral merger channels by symmetrizing polarization representatives within frequency groups."""
from two_color_harmonic import *
from collections import defaultdict,Counter
from itertools import combinations
from functools import cache
from fractions import Fraction as Q
from math import comb
P=1009
PAIRS=[e for e in combinations(range(6),2) if e!=(4,5)]
TT=list(product(*(range(s+1) for s in PAT)))
def parts(edges):
    x=list(range(6))
    for i,j in edges:
        a,b=x[i],x[j]
        if a!=b:x=[a if t==b else t for t in x]
    return tuple(tuple(j for j in range(6) if x[j]==x[i]) for i in range(6) if x.index(x[i])==i)
@cache
def group(part):
    groups=defaultdict(list)
    for ix,k in enumerate(TT):groups[tuple(sum(k[i] for i in block) for block in part)].append(ix)
    return groups
def run(save):
    st=monotonic();ref=hc.HERE/'two-color-harmonic-integers.npz';z=np.load(ref)['table'].astype(str)
    A=np.array([int(t) for t in z.flat],dtype=object).reshape(z.shape);ar=np.asarray(A%P,np.int64);pr=Projection(P);D=[]
    for a in ar:
        b,u=pr.project(a[:,:-1]);D.append(np.column_stack((b,u,a[:,-1])))
    cols=pivots(np.vstack(D),P)[0];D=[m[:,cols] for m in D];assert cols[-1]==430
    zeros=[{e for e in PAIRS if not det(H[e[0]],u,H[e[1]],v)} for u,v in bases(4)]
    flags={}
    for bits in range(1<<len(PAIRS)):
        E={e for i,e in enumerate(PAIRS) if bits>>i&1};cfg=tuple(parts(sorted(E-Z)) for Z in zeros)
        if cfg not in flags or len(E)>len(flags[cfg]):flags[cfg]=E
    @cache
    def select(i,part):
        r=np.stack([D[i][v].sum(axis=0)%P for v in group(part).values()])
        idx=pivots(r.T,P)[0];return r[idx]
    def rk(x):
        from clebsch_exact_detector import flint_types
        flint_types()
        from flint import nmod_mat
        return nmod_mat(x.tolist(),P).rank()
    print('distinct partition configurations',len(flags),'merged momentum channels',len(PAIRS),flush=True)
    data=[];winner=None
    for i,(cfg,edges) in enumerate(sorted(flags.items(),key=lambda e:(-len(e[1]),e[0]))):
        r=np.vstack([select(k,p) for k,p in enumerate(cfg)]);rr=rk(r[:,:-1]);adds=rk(r)>rr
        if adds:
            winner=cfg,edges;break
        data.append((len(edges),len(r)))
    assert winner
    cfg,edges=winner;print('first feasible modulo P',len(edges),'eliminated channels',sorted(edges),'surviving',sorted(set(PAIRS)-edges),'configs tried',len(data)+1,'seconds',round(monotonic()-st,1),flush=True)
    if not save:return
    # Evaluate one ordinary vector per group at integer interpolation nodes. Orbit-component sums are their monomial coefficients.
    allrows=[];labels=[];desc=[]
    for i,part in enumerate(cfg):
        g=group(part);ks=list(g);co=np.stack([A[i][ix].sum(axis=0) for ix in g.values()])
        deg=[sum(PAT[j] for j in q) for q in part];tt=list(product(*(range(j+1) for j in deg)))
        V=np.array([[prod(t**k for t,k in zip(node,key)) for key in ks] for node in tt],dtype=object)
        rr=V@co
        allrows.append(rr);labels.extend((i,node) for node in tt);desc.append(part)
    a=np.vstack(allrows);T=system(a[:,:-1],a[:,-1]);N=len(a);m=np.asarray(T%P,np.int64);c=pivots(m,P)[0];assert 375 in c
    prior=np.r_[np.arange(N,len(T)),np.arange(N)];rows=prior[pivots(m[prior][:,c].T,P)[0]].tolist();Z,R=flint_types()
    q=R(Z(T[rows][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon');u,de=q.numer_denom();ws=[int(u[i,0]) for i in range(len(rows))];de=int(de)
    assert all(sum(w*T[r,j] for r,w in zip(rows,ws))==80*de*int(j==375) for j in range(376))
    z=dict(H=H.tolist(),pattern=PAT,planes=[[u.tolist(),v.tolist()] for u,v in bases(4)],groups=desc,eliminated_pairs=sorted(edges),remaining_pairs=sorted(set(PAIRS)-edges),support=[labels[r] for r,w in zip(rows,ws) if r<N and w],numerators=[str(w) for r,w in zip(rows,ws) if r<N and w],auxiliary_rows=[r-N for r,w in zip(rows,ws) if r>=N and w],auxiliary_numerators=[str(w) for r,w in zip(rows,ws) if r>=N and w],denominator=str(de),configurations=len(flags),failed_modular_configurations=len(data),checked=376,rule='At each frequency in group j set polarization representative to u+t_j v. Divide each stored occupation weight by four to use a fully labelled eight-wave product.',table_sha256=sha256(ref.read_bytes()).hexdigest())
    (hc.HERE/'harmonic-merger-cut-exact.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact group-constant detector',len(z['support']),'products','digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

