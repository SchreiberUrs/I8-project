"""Check mixed-minority and unsplit-repeat upper dictionaries in the original 376 comparisons."""
from itertools import product
from time import process_time
import json
from upper_color_orbit_screen import actions,modrank,canonical,COST,ULTRA,check_stop,read,np
def main():
    st=process_time();M,V=canonical();pat=read(ULTRA/'five-three-ordinary-exact.json')['pattern']
    cols=list(product(*(range(m+1) for m in pat)))
    orbits=read(COST/'extended-color-centers.json')['centers']
    ord0=[(v['color_pair'][1],v['color_pair'][2]) for v in orbits if v['color_pair'][0]==0]
    results=[];grid=[(0,0),(1,0),(0,1),*ord0]
    for p in (1009,65521):
        m=np.asarray(M%p,np.int64);aux=np.asarray(V%p,np.int64)
        for name,kset,strict in [('one/two',set((1,2)),False),('one/two uniform',{1,2},True),
              ('three only',{3},False),('through three',{1,2,3},False),('through three uniform',{1,2,3},True),
              ('four uniform',{4},True),('all uniform',set(range(1,8)),True),('all',set(range(1,8)),False)]:
            check_stop();hs=[q for q in cols if sum(q) in kset and (not strict or 1 not in q[:2])]
            A=actions(p,hs,grid);blocks=[A@z%p for z in m]
            # Stream each plane into a rank-sized independent row pool before the global comparison.
            from weighted_hard_basis import pivots
            pool=aux
            for b in blocks:
                X=np.vstack((pool,b));pool=X[pivots(X.T,p)[0]]
            r,left=modrank(pool,p);rec=dict(p=p,menu=name,patterns=len(hs),rows=4*len(A),rank=r,nuisance_rank=left,source=r>left)
            results.append(rec);print(p,name,r,left,r>left,flush=True)
    check_stop();(COST/'multi-occupation-screen.json').write_text(json.dumps(dict(rows=results,cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
