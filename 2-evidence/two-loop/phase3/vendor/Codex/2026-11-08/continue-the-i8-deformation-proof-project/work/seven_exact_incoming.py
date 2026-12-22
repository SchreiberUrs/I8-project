"""Compute exact multiplicity ranks by spanning the true domain on its open orbit."""
from pathlib import Path
from fractions import Fraction as F
import pickle,json,sys
import seven_noncartan_hooks as H
A,B,K=H.A,H.B,H.K
root=Path(__file__).parent
def insert(piv,v):
    v=v.copy()
    while v:
        k=min(v)
        if k not in piv:
            x=F(v[k]);piv[k]={i:F(c)/x for i,c in v.items()}
            return True
        x=v[k]
        for i,c in piv[k].items(): A.M.add(v,i,-x*c)
    return False
def run(w):
    ch=json.loads((root/'seven-rank-one-characters.json').read_text())
    dims=[next((v['multiplicity'] for v in ch[str(q)]['branches'] if tuple(v['highest'])==w),0) for q in (2,4,6,7,9)]
    path=root/f'seven-exact-incoming-{w[0]}-{w[1]}.json'
    cache=path.with_suffix('.pickle')
    if cache.exists():
        with cache.open('rb') as f: dom,img,indices,tried=pickle.load(f)
    else:dom,img,indices,tried={},{},[],0
    A.E.BP=A.bp(6,9)
    seq=0
    for cg in (False,True):
        specs=H.specs(4,w) if cg else [(0,0,*e,1) for e in A.specifications(4,w)]
        for _,_,_,lam,pi,sig,pm,sm,n in specs:
            if seq+sm*pm*n<=tried:
                seq+=sm*pm*n;continue
            for si,s in enumerate(A.highest(lam,sig,4,6)):
                for pj,pol in enumerate(A.P.highest(lam,pi,pm)):
                    ls=K.highest_pairs(pol,s,pi,sig,w,n)[0] if cg else [None]
                    for ci,t in enumerate(ls):
                        seq+=1
                        if seq<=tried:continue
                        block=K.paired_terms(t) if cg else A.P.paired(pol,s)
                        v,dv=A.E.evalblock(block,B.Y)
                        v,dv,_=A.E.qtop(v,dv,B.Y,normalize='scale')
                        if insert(dom,v):
                            for short,actions in ((False,((3,2,1),(0,1,-1))),(True,((1,4,-1),(4,3,1)))):
                                raised=A.M.H(v,short)
                                for dst,src,sg in actions:
                                    for a in range(4):
                                        for k,x in dv[4*dst+a].items():A.M.add(raised,k,sg*B.Y[src][a]*x)
                                assert not raised
                            out=A.E.quotient(A.E.hook(dv))
                            assert all(not A.E.quotient(A.E.Q(out,B.Y,a)) for a in range(4))
                            added=insert(img,out)
                            indices.append(dict(lam=lam,pi=pi,sig=sig,si=si,pj=pj,cg=cg,ci=ci,image_added=added))
                            print(seq,len(dom),len(img),flush=True)
                        assert len(dom)<=dims[1] and len(img)<=dims[2]
                        rec=dict(dims=dims,domain_rank=len(dom),image_rank=len(img),tested=seq,columns=indices,
                                 domain_complete=len(dom)==dims[1])
                        temp=cache.with_suffix('.tmp')
                        with temp.open('wb') as f:pickle.dump((dom,img,indices,seq),f)
                        temp.replace(cache)
                        tmp=path.with_suffix('.json.tmp');tmp.write_text(json.dumps(rec));tmp.replace(path)
                        if len(dom)==dims[1]:return
if __name__=='__main__':run(tuple(map(int,sys.argv[1].split(','))))
