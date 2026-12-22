"""Intrinsic first-arity projected eight-plane bodies with the four-plane helicity filtration."""
from axial_spin_six import *
@cache
def tableaux(shape,cycle):return character(shape,cycle)
def targets_(k,a,l):
    g0=(a,a,0,0);u=k-2*a
    if u<0 or u%4 or k<2*l or k%2:return None
    g=tuple(t+u//4 for t in g0 if t+u//4);d=tuple(t for t in (k//2+l,k//2-l) if t);return g,d
def fast(s,mu,bb,M):
    pairs=[(a,l) for a in range(2*s+1) for l in (2,4,6,8,10)]
    mul=np.zeros((len(bb),len(pairs)),np.int64)
    for k in range(0,4*s+1,2):
        ids=[i for i,m in enumerate(mu) if sum(m)==k];cs=list(parts(k));fac=factorial(k)
        dtd=[fac//zc(c) for c in cs]
        X=np.array([[tableaux(conjugate(mu[i]),c) for c in cs] for i in ids],object)
        Y=[]
        for a,l in pairs:
            ts=targets_(k,a,l)
            Y.append([tableaux(ts[0],c)*tableaux(ts[1],c)*u for c,u in zip(cs,dtd)] if ts else [0]*len(cs))
        dots=X@np.array(Y,object).T;assert not any(int(x)%fac for x in dots.flat) and all(x>=0 for x in dots.flat)
        mul+=(1+int(k<4*s))*M[ids].T@np.array(dots//fac,np.int64)
    return pairs,mul
def solve(save):
    atlas=ROOT/'rank-three-branch-atlas.json';old=ROOT/'three-plane-jet-fibres.json';raw=json.loads(atlas.read_bytes())['rows'];extra={r['n']:r['rows'] for r in json.loads(old.read_bytes())['rows']}
    out=[]
    for ar in raw:
        n=ar['n'];s=n-4;bb=[tuple(b) for b in ar['beta']];L=np.array(ar['label'],np.int64)
        mu=sorted(v for v in partitions_box(s,8) if sum(v)<=4*s and not sum(v)%2);M=branching(s,mu,bb);pairs,co=fast(s,mu,bb,M)
        by=co.T@L;rows=[];vals=[]
        for i,(a,l) in enumerate(pairs):
            if co[:,i].any():rows.append([a,l,co[:,i].tolist()])
        for l in (2,4,6,8,10):
            pre=sum(int(v) for (a,ell),v in zip(pairs,by) if ell==l);post=sum(int(v) for (a,ell),v in zip(pairs,by) if ell==l and a in (0,2,4));vals.append([l,pre,post])
        for nu,b,v,ab,ts in extra.get(n,[]):
            if not nu:
                j=bb.index(tuple(b))
                assert ts==[sum(co[j,i] for i,(a,ell) in enumerate(pairs) if ell==l) for l in (2,4,6,8,10)]
        out.append(dict(n=n,beta=bb,labels=L.tolist(),rows=rows,sectors=vals));print(n,vals,flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),atlas,old,ROOT/'three_plane_jet_fibres.py',ref/'A0020_gale_terms.py')},rows=out)
    if save:(ROOT/'native-axial-bodies.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':solve('--save' in sys.argv)
