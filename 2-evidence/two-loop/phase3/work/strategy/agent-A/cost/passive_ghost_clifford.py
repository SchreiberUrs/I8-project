"""Direct physical ghost Clifford checks of the determinant-pair veto on the chosen upper frames."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from time import process_time
import json,sys
import numpy as np
from joint_upper_currents import COST,ULTRA,check_stop,read,pad,hc,wedge
from price_root_profiles import A
from bench_b21_join import WORK,single_core
from rank_three_quadratic_center import det,transpose
sys.path.append(str(WORK))
from B19_upper_pairs import blade,G

def main():
    single_core();check_stop();st=process_time();pr=65521
    bank=read(COST/'upper-polarization-factors.json')['rows'];by=defaultdict(list)
    for row in bank:by[tuple(row['center'])].append(row)
    centers={'old':read(ULTRA/'rank-three-axis-centers.json')['centers'],'new':read(COST/'extended-color-centers.json')['centers']}
    u=(-4,0,2,3);a=(Q(1,21),0,0,0);rows=[]
    for (name,i),cohorts in sorted(by.items()):
        check_stop();hs=[tuple(map(Q,h)) for h in centers[name][i]['centered_frequencies']]
        d=[[bool(det(transpose([v,u,w,a]))) for w in hs] for v in hs]
        ops=[]
        for h in hs:
            pair=[]
            for b in (u,a):
                flux=wedge(pad(h),hc.form(h+(0,),b+(0,)))
                mat=np.zeros((32,32),dtype=np.int64)
                for m,z in flux.items():mat+=(int(z.numerator)%pr*pow(int(z.denominator),-1,pr)%pr)*blade(m)
                pair.append(mat%pr)
            ops.append(pair)
        # Test all twelve pure direction/frequency combinations as well as the
        # largest primitive integer mixture at each singleton frequency.
        modes=[[(1,0),(0,1)] for _ in hs]
        for k in range(4):
            q=[tuple(map(int,v[k])) for t in cohorts for sc,v in t['factored'] if all(int(x) for x in v[k])]
            if q:modes[k+2].append(max(q,key=lambda v:max(abs(x).bit_length() for x in v)))
        waves=[]
        for h,vs in enumerate(modes):
            for x,y in vs:waves.append((h,x,y,(x%pr*ops[h][0]+y%pr*ops[h][1])%pr))
        stats=Counter()
        for h,x,y,R in waves:
            for k,s,t,L in waves:
                possible=d[h][k] and (x*t-y*s)%pr!=0
                core=(L@G[4]@R)%pr;nonzero=bool(np.any(core))
                # A nonzero rational determinant can have exceptional reduction at this prime.
                assert not nonzero or possible
                if nonzero:
                    pos=np.argwhere(core);a0,b0=pos[0]
                    assert np.array_equal(core*core[a0,b0]%pr,np.outer(core[:,b0],core[a0,:])%pr)
                stats['nonzero_rank_one']+=nonzero;stats['zero_pair']+=not nonzero
                for g in range(11):
                    if g!=4:assert not np.any((L@G[g]@R)%pr)
                stats['momentum_basis_products']+=11
        rows.append(dict(origin=name,center=i,polarizations=len(waves),stats=stats))
    tot=Counter()
    for r in rows:tot.update(r['stats'])
    assert len(rows)==16 and tot['nonzero_rank_one'] and tot['zero_pair']
    check_stop();(COST/'passive-ghost-clifford-controls.json').write_text(json.dumps(dict(prime=pr,rows=rows,totals=tot,cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
    print('centers',len(rows),'checks',tot,'CPU',round(process_time()-st,2),flush=True)
if __name__=='__main__':main()
