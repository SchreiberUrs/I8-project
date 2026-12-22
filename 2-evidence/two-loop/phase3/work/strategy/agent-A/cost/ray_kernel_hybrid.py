"""Search measured low-cost ray and hard-kernel products within small extensions of a source-visible span."""
from collections import defaultdict
from functools import cache
from itertools import product
from math import prod
from time import process_time
import argparse,json,sys
from ray_incidence_screen import dictionary,grid,reduce,rref
from single_site_selection import inttable,section
from single_site_tensor import COST,ULTRA,FREQ,DIMS,PAT,np,check_stop,read
from one_center_upper import centered,fmatrix,image,primitive,pool,options
from weighted_hard_basis import flint_types,pivots,verify
from flint import nmod_mat
from bench_b21_join import single_core

def main():
    ap=argparse.ArgumentParser();ap.add_argument('key');ap.add_argument('--cap',type=int,default=65);z=ap.parse_args()
    assert z.key.replace('-','').isalnum();single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time();p=65521
    src=read(COST/f'ray-exact-upper-4-0-{z.key}.json');seed=read(COST/(z.key+'.json'))['best'][0]['ids']
    rayfee=read(COST/'ray-physical-price-4.json');cheapfee=read(COST/'single-site-tariffs.json')
    rs,rf=dictionary();kern=read(COST/'single-site-kernels.json')['frequencies'];sf,active=section(kern,0)
    si=list(product(*(range(d) for d in DIMS)));rayids=sorted(map(int,rayfee));cids=[];pr=[]
    for i,ids in enumerate(si):
        k=','.join(str(active[j][v]) for j,v in enumerate(ids))
        if k in cheapfee:cids.append(i);pr.append(cheapfee[k])
    with np.load(COST/'single-site-exact-tensor.npz') as f:bare=inttable(f['tensor']);V=inttable(f['aux'])
    tab=np.vstack((grid(bare,rf)[rayids],grid(bare,sf)[cids]));A,aux=reduce(np.asarray(tab%p,np.int64),np.asarray(V%p,np.int64),p)
    fees=[rayfee[str(i)] for i in rayids]+pr;nr=len(rayids);rlut={k:i for i,k in enumerate(rayids)}
    start=[rlut[j] for j in seed];col,rr=rref(A[start],p);D=(A-A[:,col]@rr)%p;classes=defaultdict(list)
    for j,v in enumerate(D):
        if np.any(v):v=v*pow(int(v[np.flatnonzero(v)[0]]),-1,p)%p
        classes[v.tobytes()].append(j)
    zero=np.zeros(A.shape[1],np.int64).tobytes();base=sorted(classes.pop(zero));assert set(start)<=set(base)
    target=np.zeros(A.shape[1],np.int64);target[-1]=1;seen=set();offers=[]
    def offer(indices,name):
        ids=sorted(indices,key=lambda j:(fees[j],j));key=tuple(ids)
        if key in seen:return None
        seen.add(key);m=A[ids];ix=pivots(m.T,p)[0];s=[ids[j] for j in ix];cc=pivots(A[s],p)[0]
        M=nmod_mat(A[s][:,cc].T.tolist(),p);w=M.solve(nmod_mat(target[cc].reshape(-1,1).tolist(),p))
        ws=[int(w[j,0]) for j in range(len(s))];assert np.array_equal(np.asarray(ws,np.int64)@A[s]%p,target)
        used=[j for j,k in zip(s,ws) if k];f=sum(fees[j] for j in used)
        ans=(f,s,name,used);offers.append(ans);return ans
    current=offer(base,'entire measured seed span');groups=[x for x in classes.values() if len(x)>1]
    groups.sort(key=lambda x:(-sum(j>=nr for j in x),-len(x),min(fees[j] for j in x)))
    offer(range(len(A)),'all measured input directions');selected=set(base);checks=0
    # Test complete small extensions first, so their extra directions can cancel in the normalized dual.
    for _ in range(3):
        best=None
        for j,g in enumerate(groups[:160]):
            if process_time()-st>z.cap:break
            check_stop() if checks%24==0 else None
            cand=offer(selected|set(g),'one-direction extension '+str(j));checks+=1
            if cand and cand[0]<current[0]-1 and (best is None or cand[0]<best[0][0]):best=(cand,g)
        if best is None:break
        current,g=best;selected.update(g);groups.remove(g)
    o=min(offers,key=lambda t:t[0]);sel=o[1];full=np.vstack((V,tab[sel]));red=np.asarray(full%p,np.int64)
    cols=pivots(red,p)[0];ix=pivots(red[:,cols].T,p)[0];F=full[ix];Z,R=flint_types()
    sol=R(Z(F[:,cols].tolist()).transpose()).solve(R(Z([[80*int(k==375)] for k in cols])),algorithm='dixon')
    nn,d=sol.numer_denom();nums=[int(nn[j,0]) for j in range(len(ix))];d=int(d);verify(F,list(range(len(F))),nums,d)
    rows=[];aw=[];cen=centered()['old'][4];T=fmatrix(cen['center'])
    sr=[primitive(image(T,h)) for h in FREQ[:5]]
    for j,n in zip(ix,nums):
        if not n:continue
        if j<len(V):aw.append([j,str(n)]);continue
        k=sel[j-len(V)]
        if k<nr:
            rays=rs[rayids[k]];vs=[sr[u] for u in rays];key=['rays',rayids[k]]
        else:
            ids=si[cids[k-nr]];vs=[];key=['kernel',cids[k-nr]]
            for l,u in enumerate(ids):
                raw=kern[l]['directions'][active[l][u]];from fractions import Fraction
                vs.append((raw['physical'],Fraction(raw['scale'])))
        mult=n*prod(s**h for (_,s),h in zip(vs,PAT));rows.append(dict(key=key,multiplier=[hex(mult.numerator),hex(mult.denominator)],
            physical=[[hex(x) for x in b] for b,s in vs],tariff=fees[k]))
    com=pool(cen,options()[1])['total'];total=com+sum(r['tariff'] for r in rows)
    out=dict(terms=rows,denominator=str(d),auxiliary=aw,center=cen,per_product_nodes=280,source=z.key,
        projected_seed_rank=len(col),seed_span_measured_rays=sum(k<nr for k in base),seed_span_kernels=sum(k>=nr for k in base),
        nontrivial_extension_classes=len(groups),checked_weighted_bases=len(seen),best_selection=o[2],common=com,
        offers=[dict(name='ray-kernel hybrid '+z.key,kind='small',products=len(rows),nodes=280*len(rows),total=total)],cpu_s=process_time()-st)
    check_stop();(COST/f'hybrid-upper-{z.key}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('seed rank',len(col),'additional kernels in span',out['seed_span_kernels'],'tested',len(seen),'exact',len(rows),
          'kernel terms',sum(r['key'][0]=='kernel' for r in rows),'total',total,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
