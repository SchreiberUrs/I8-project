"""Minimize the nine-leg price of the triangular five-ray residual polarization tests."""
from collections import defaultdict
from itertools import combinations_with_replacement,product
from time import process_time
import argparse,json
from joint_signed_ward import np,physical_blocks,read,COST,check_stop,BothMenus
from all_ward_menus import shapes,dimension

def prices(m,w,fee):
    st=process_time();types=sorted(m.types);typ={t:i for i,t in enumerate(types)};num=[1<<(4*i) for i in range(len(typ))]
    code=lambda v:sum(num[i] for i in v)
    index={code(typ[t] for t in zip(ww,qq)):k for k,(ww,qq) in enumerate(zip(m.word,m.q)) if -sum(qq)==2*w}
    irreps=[(d,n) for d in range(9) for n,f,a in physical_blocks(d,65521)[0]]
    assert len(irreps)==16
    ids={v:i for i,v in enumerate(irreps)};irfields={(d,n):f for d,n in irreps for a,f,B in physical_blocks(d,65521)[0] if a==n}
    maps=read(COST/'five-ray-pair-maps.json')['maps'];pairs=[{},{}]
    for b,i,f,j,g,ls in maps:
        raw=tuple(sorted((typ[f,i-4],typ[g,j-4])))
        e=i+j-8*b
        if ls:
            z=e,code(raw),tuple(sorted(ids[e,l] for l in ls))
            if raw in pairs[b]:assert pairs[b][raw]==z
            pairs[b][raw]=z
    halves=[]
    for side in (0,1):
        lrt=defaultdict(list)
        for x,y in combinations_with_replacement(pairs[side].values(),2):
            out=tuple(sorted({16*min(i,j)+max(i,j) for i,j in product(x[2],y[2])}))
            lrt[x[0]+y[0]].append((x[1]+y[1],out))
        halves.append(lrt)
    # Work one rank at a time so every max/min is computed at a single tariff.
    # A packed row labels the two unordered full-pair irreps, singleton, two empty-pair irreps.
    output=[];K=20-2*w
    for r in range(3,7):
        check_stop();rows={};times=0
        for k,(sd,sc) in enumerate(irreps):
            sg=num[typ[irfields[sd,sc],sd-4]]
            for l,ls in halves[1].items():
                rs=halves[0].get(K-sd-l,())
                for a,hit1 in ls:
                    for b,hit2 in rs:
                        i=index[a+b+sg];v=fee[i][r-3];times+=1
                        for u in hit1:
                            base=(u*16+k)*256
                            for t in hit2:
                                tag=base+t
                                if v<rows.get(tag,1.e30):rows[tag]=v
        levels={};witness={};bydim=defaultdict(int)
        for x in combinations_with_replacement(range(16),2):
            for k in range(16):
                for y in combinations_with_replacement(range(16),2):
                    z=x+(k,)+y;a=tuple(irreps[i][0] for i in z)
                    if sum(a)!=K:continue
                    rr=(16*x[0]+x[1])*4096+k*256+16*y[0]+y[1]
                    assert rr in rows
                    key=tuple(sorted(a[:2]))+(a[2],)+tuple(sorted(a[3:]));v=rows[rr]
                    if v>levels.get(key,0):levels[key]=v;witness[key]=z
        byshape=[]
        for sh in shapes(w):
            supp=[(a,v) for a,v in levels.items() if all(sum(sorted(a,reverse=True)[:h])<=sum(sh[:h]) for h in range(1,6))]
            assert supp
            cost,lim=max((v,a) for a,v in supp)
            byshape.append(dict(shape=sh,dimension=dimension(sh),price=cost,limiting=lim))
        out=dict(w=w,r=r,full=max(levels.values()),ordered_irrep_groups=len(rows),preparation_cases=times,
                 irreducible_prices=rows,degree_prices=[[a,v,list(witness[a])] for a,v in levels.items()],by_shape=byshape)
        output.append(out);print(w,r,'full',round(out['full']),'43333',next((round(q['price']) for q in byshape if tuple(q['shape'])==(4,3,3,3,3)),None),
            'irrep rows',len(rows),'raw case count',times,'CPU',round(process_time()-st,2),flush=True)
    return dict(w=w,irrep_labels=irreps,rows=output,cpu_s=process_time()-st)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('weights',nargs='+',type=int);ap.add_argument('--profile',default='joint');z=ap.parse_args();m=BothMenus()
    fees=read(COST/(z.profile+'-ward-profiles.json'))['effective_prices']
    for w in z.weights:
        check_stop();o=prices(m,w,fees)
        (COST/f'five-ray-pair-prices-{z.profile}-w{w}.json').write_text(json.dumps(o,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
