"""Reprice the full catalog of historical and partial classical grade certificates.

The direct nine-grade projection is GL(8)-equivariant at every regular
rank-three site. Full shape tests there remove that entire component at a
generic site. On its complement use the common six-plus-one simplex only.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement
from time import perf_counter,process_time
import argparse,json
from price_root_profiles import COST,ULTRA,check_stop,read
from refine_portfolio import BothMenus
from cyclic_nine_grades import dimension

def shapes(w):
    return sorted((tuple(reversed(s)) for s in combinations_with_replacement(range(9),5) if sum(s)==20-2*w),key=dimension)

def root_hists(w,cert,allh):
    if isinstance(cert,str):
        if cert=='three-metric-support':keep=lambda h:8 in h and all(d%2==0 for d in h)
        else:
            f=int(cert.split('-')[-1]);keep=lambda h:sum(d%2 for d in h)==f
        return [h for h in allh if keep(h)]
    if 'spatial_six_and_seventh' in cert:return [tuple(row[0]) for row in cert['spatial_six_and_seventh']]
    result=set()
    for h,*_ in cert['histograms']:
        for d in set(h):
            s=list(h);s.remove(d);result.add(tuple(s)+(d,))
    return sorted(result)

def costs(m,v):
    raw=defaultdict(list)
    for i,q in enumerate(m.q):raw[-sum(q)//2,tuple(sorted(4+d for d in q))].append(i)
    nine={k:tuple(max(v[i][j] for i in ix) for j in range(5)) for k,ix in raw.items()}
    rooted={}
    for w,h in m.constraints:
        rooted[w,h]=tuple(min(m.cap_components(w,r,v,h)) for r in range(3,8))
    return nine,rooted

def completed(w,d,root):
    return sorted(tuple(map(int,k.split(','))) for k,z in d['results'].items()
                  if z['total_rank' if root else 'rank']==z['dimension']==dimension(tuple(map(int,k.split(',')))))

def main():
    par=argparse.ArgumentParser();par.add_argument('--profile',default='restricted-ward-profiles')
    opt=par.parse_args();tic=process_time();st=perf_counter()
    m=BothMenus();name=opt.profile;v=read(COST/(name+'.json'))['effective_prices']
    a0,b0=costs(m,m.original);nine,rooted=costs(m,v)
    fol=defaultdict(list)
    for w,h in rooted:fol[w].append(h)
    certs={};rec={};rpts=defaultdict(list)
    def add(w,label,hs,ss,root):
        prepared=rooted if root else nine
        assert hs and all((w,h) in prepared for h in hs)
        stages=[max(prepared[w,h][j] for h in hs) for j in range(5)]
        rec[w,label]=stages
        for sh in ss:rpts[w,sh].append((label,stages))
        return stages
    tags={(w,tag) for w,r,tag,f,h in m.baseline['per_family_prices']}
    for w,tag in sorted(tags):
        check_stop();ss=shapes(w)
        if tag.startswith('ward-'):
            x=read(ULTRA/(tag+'.json'));hs=root_hists(w,x,fol[w])
            assert set(completed(w,x,True))==set(ss)
        else:hs=root_hists(w,tag,fol[w])
        add(w,tag,hs,ss,True)
        hist=[max(b0[w,h][j] for h in hs) for j in range(5)]
        for ww,r,l,f,_ in m.baseline['per_family_prices']:
            if (ww,l)==(w,tag):assert abs(f-hist[r-3])<1e-4,(w,r,tag,f,hist[r-3])
    for pat in ('ward-split-w*-r*-n*-p*.json','ward-histogram-*-w*-r*-n*-p*.json'):
        for path in sorted(ULTRA.glob(pat)):
            check_stop();x=read(path);w=x['weight']
            if (w,path.stem) in tags:continue
            ss=completed(w,x,True)
            if ss:add(w,path.stem,root_hists(w,x,fol[w]),ss,True)
    for pat in ('six-orbit-nine-w*-p*.json','cyclic-w*-p*.json','mixed-grades-*.json'):
        for path in sorted(COST.glob(pat)):
            check_stop();x=read(path);w=x['w'];root=x.get('mode')=='root'
            hs=[tuple(h) for h in x['menu']];ss=completed(w,x,root)
            if ss:add(w,path.stem,hs,ss,root)
    rows=[]
    for w in sorted(fol):
        for j in range(5):
            score={sh:min((stages[j],label) for label,stages in rpts[w,sh]) for sh in shapes(w)}
            cap=max(p for p,l in score.values())
            cutoff=[(sh,l) for sh,(p,l) in score.items() if p==cap]
            old=m.family[w,j+3][0]
            single=min((rec[k][j],k[1]) for k in tags if k[0]==w)
            rows.append(dict(w=w,r=j+3,original=old,whole_root=single,mixed=cap,limiting=cutoff,
                             by_shape={','.join(map(str,k)):v for k,v in score.items()}))
            if w in (2,4) and j<4:print(w,j+3,round(single[0]),'mixed',round(cap),cutoff[:2],flush=True)
    out=dict(profile=name,profile_sha256=sha256((COST/(name+'.json')).read_bytes()).hexdigest(),
             rows=rows,cpu_s=process_time()-tic,elapsed_s=perf_counter()-st)
    check_stop();(COST/('all-menus-'+name+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
