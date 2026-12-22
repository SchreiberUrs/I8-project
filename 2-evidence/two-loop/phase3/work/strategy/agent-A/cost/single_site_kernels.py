"""Physical one-neutral hard-current kernels on the three-dimensional polarization quotient."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from time import process_time
import json
from one_center_upper import centered,vertices,fmatrix,Fields,U,A,primitive,check_stop,COST,ULTRA,read,image,inverse,stress,cs,hc,wedge,pad
from single_site_tensor import SIMP,lift,project
from bare_upper_geometry_replay import dot
from rank_three_quadratic_center import H
def cross(x,y):return tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3))
def sp(a,b):return sum(x*y for x,y in zip(a,b))
def basis(rows):
    ws=[]
    for r in rows:
        if not any(r):continue
        r=primitive(r)[0]
        if not ws:ws.append(r)
        elif len(ws)==1 and any(cross(r,ws[0])):ws.append(r)
        elif len(ws)==2 and sp(r,cross(*ws)):ws.append(r);break
    return ws
def main():
    tic=process_time();check_stop();cen=centered()['old'][4];T=fmatrix(cen['center']);Ti=inverse(T)
    ims=Fields(cen,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],None);results=[]
    for i,h in enumerate(vertices(cen)):
        check_stop();bare=[image(T,lift(i,e)) for e in SIMP];k=tuple(pad(h));ff=[wedge(k,hc.form(k[:5],b+(0,))) for b in bare]
        maps=[];attached={};eq=set()
        for (j,l),(ignored,hard) in ims.paths.items():
            for s,op in [('H',stress),('C',cs)]:
                by=[[op(q,f) for f in ff] for q in hard];aa=list(set().union(*(set(d) for g in by for d in g)))
                W=[[[g[b].get(m,0) for b in range(3)] for m in aa] for g in by]
                for sc in ((1,0),(0,1),(1,1),(1,-1),(1,2),(2,1)):
                    rs=basis([tuple(sc[0]*v+sc[1]*u for v,u in zip(x,y)) for x,y in zip(*W)])
                    key=(j,l,s,sc);attached[key]=rs
                    if len(rs) in (1,2):eq.update(rs)
                    maps.append([j,l,s,sc,rs])
        candidates=set(primitive(v)[0] for v in product((-1,0,1),repeat=3) if any(v))
        for b in (U,A):candidates.add(primitive(project(i,image(Ti,b)))[0])
        for b in H:
            q=project(i,tuple(map(int,b)))
            if any(q):candidates.add(primitive(q)[0])
        for x,y in combinations(sorted(eq),2):
            z=cross(x,y)
            if any(z):candidates.add(primitive(z)[0])
        for x in eq:
            for e in SIMP:
                z=cross(x,e)
                if any(z):candidates.add(primitive(z)[0])
        dirs=[]
        for x in candidates:
            b=lift(i,x);phys=image(T,b);image_data=ims.one(i,primitive(phys)[0])
            records=[]
            for (j,l),(axes,flags) in image_data.items():
                for n,s in enumerate(('H','C')):
                    w=axes[n]
                    van=[all(not sp(d,x) for d in attached[(j,l,s,a)]) for a in ((1,0),(0,1))]
                    assert van==[not bool(f&(1<<n)) for f in flags]
                    records.append([j,l,s,len(w),van])
            # A single zero hard-axis sum saves one occurrence; a proportional image may fuse two occurrences at the join.
            cost=sum(2-sum(v) for j,l,s,n,v in records)
            ranks=sum(2 if n==1 else n//2 for j,l,s,n,v in records)
            vec,scale0=primitive(phys)
            dirs.append(dict(x=x,physical=vec,scale=str(scale0),cost=cost,ranks=ranks,records=records))
        dirs.sort(key=lambda r:(r['cost'],r['ranks'],max(abs(v).bit_length() for v in r['x']),r['x']))
        print('frequency',i,'direction candidates',len(dirs),'costs',dict(Counter(q['cost'] for q in dirs)),'cpu',round(process_time()-tic,2),flush=True)
        results.append(dict(frequency=i,directions=dirs,maps=maps))
    check_stop();(COST/'single-site-kernels.json').write_text(json.dumps(dict(site=['old',4],frequencies=results,cpu_s=process_time()-tic),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
