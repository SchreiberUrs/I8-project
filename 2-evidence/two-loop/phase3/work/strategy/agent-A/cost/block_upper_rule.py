"""Select complete three-dimensional reading blocks before solving the strict comparison."""
from collections import defaultdict
from itertools import product,combinations
from time import process_time
import argparse,json,sys
from single_site_selection import inttable,section,grid
from ray_incidence_screen import reduce,rref
from single_site_tensor import DIMS,PAT,COST,ULTRA,check_stop,read,np
from weighted_hard_basis import flint_types,pivots,verify
from flint import nmod_mat
from bench_b21_join import single_core
def blocks(kind,axes,feature):
    idx=np.arange(np.prod(DIMS)).reshape(DIMS);out=[];lens=range
    for free in ([(i,) for i in range(2,6)] if kind=='line' else list(combinations(range(2,6),3))):
        other=[i for i in range(6) if i not in free]
        limits=[(None,None)] if kind=='line' else [(d,tuple(v)) for d in free for v in combinations(range(3),2)]
        for loc in product(*(range(DIMS[i]) for i in other)):
            start=[None]*6
            for i,x in zip(other,loc):start[i]=x
            for short,pair in limits:
                ext=[list(range(DIMS[i])) if x is None else [x] for i,x in enumerate(start)]
                if short is not None:ext[short]=list(pair)
                pts=list(product(*ext));ids=[int(idx[v]) for v in pts]
                charge=sum(min(feature[i][p] for p in ext[i])*PAT[i] for i in range(6))
                charge+=sum(sum(feature[i][p] for p in ext[i])/len(ext[i]) for i in free)
                out.append((charge,tuple(free),tuple(start),short,pair,ids))
    return sorted(out,key=lambda b:(b[0],str(b[1:5])))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['line','pencil']);ap.add_argument('--version',type=int,default=0)
    ap.add_argument('--cap',type=int,default=170);z=ap.parse_args();sys.set_int_max_str_digits(0);single_core();check_stop();tic=process_time();p=65521
    data=read(COST/'single-site-kernels.json')['frequencies'];fs,axes=section(data,z.version)
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);V=inttable(f['aux'])
    mod=grid(np.asarray(base%p,np.int64),fs,p);A,aux=reduce(mod,np.asarray(V%p,np.int64),p);N=A.shape[1]
    feature=[[data[i]['directions'][j]['cost']+0.85*data[i]['directions'][j]['ranks'] for j in a] for i,a in enumerate(axes)]
    candidates=blocks(z.kind,axes,feature);R=np.zeros((0,N),np.int64);piv=[];wanted=np.zeros((1,N),np.int64);wanted[0,-1]=1
    target=False;active=[];basis_rows=[];owners=[];used=set();probed=0
    for threshold in ([3,2,1] if z.kind=='line' else [18,16,14,12,10,8,6,4,2,1]):
        if target:break
        for num,(_,free,loc,short,pair,ids) in enumerate(candidates):
            if target or N-len(piv)<threshold:break
            if num in used:continue
            if probed%32==0:
                check_stop()
                if process_time()-tic>z.cap:raise TimeoutError((z.kind,len(piv),len(active)))
            probed+=1;B=A[ids];B=(B-B[:,piv]@R)%p
            if not np.any(B) or nmod_mat(B.tolist(),p).rank()<threshold:continue
            ix,_=rref(B.T,p);sel=[ids[j] for j in ix];cols,extra=rref(B[ix],p);assert len(cols)==len(ix)
            R=np.vstack(((R-R[:,cols]@extra)%p,extra));piv+=cols
            assert np.array_equal(R[:,piv],np.eye(len(piv),dtype=np.int64))
            active.append(dict(free=free,fixed=loc,short=short,pair=pair,indices=ids,owned=sel))
            basis_rows.extend(sel);owners.extend([len(active)-1]*len(sel));used.add(num)
            target=not np.any((wanted-wanted[:,piv]@R)%p)
            if len(active)%15==0:print('groups',len(active),'rank',len(piv),'CPU',round(process_time()-tic,2),flush=True)
    assert target;X=grid(base,fs);raw=X[basis_rows];t=np.vstack((V,raw))
    mod=np.asarray(t%p,np.int64);cols=pivots(mod,p)[0];ix=pivots(mod[:,cols].T,p)[0];A0=t[ix,:]
    Z,F=flint_types();q=F(Z(A0[:,cols].tolist()).transpose()).solve(F(Z([[80*int(i==375)] for i in cols])),algorithm='dixon')
    nn,den=q.numer_denom();nums=[int(nn[i,0]) for i in range(len(ix))];den=int(den);verify(A0,list(range(len(A0))),nums,den)
    groups=[dict(**u,weights={}) for u in active];auxw=[]
    for j,num in zip(ix,nums):
        if not num:continue
        if j<len(V):auxw.append([j,str(num)])
        else:
            b=j-len(V);groups[owners[b]]['weights'][str(basis_rows[b])]=str(num)
    groups=[g for g in groups if g['weights']]
    out=dict(kind=z.kind,version=z.version,bases=axes,site=['old',4],groups=groups,auxiliary=auxw,denominator=str(den),
             ordinary_blocks=len(groups),scalar_coefficients=sum(len(b['weights']) for b in groups),verified=376,probed=probed,cpu_s=process_time()-tic)
    check_stop();(COST/f'block-upper-{z.kind}-{z.version}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('groups',len(groups),'nonzero scalars',out['scalar_coefficients'],'den digits',len(str(den)),'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
