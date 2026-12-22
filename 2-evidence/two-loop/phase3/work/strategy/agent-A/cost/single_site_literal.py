"""Literal labelled comparisons for general three-dimensional quotient directions on the selected upper."""
from functools import cache
from itertools import combinations,permutations,product
from math import prod
from time import process_time
import argparse,json,sys
from single_site_tensor import FREQ,DIMS,PAT,angular,lift,np
from one_center_upper import COST,ULTRA,check_stop,read,centered,fmatrix,image,vertices,Q,primitive,pad,hc
from rank_three_quadratic_center import det,transpose
from two_color_label_check import upper_graphs,source_graphs
from bench_b21_join import single_core
def calc(A,forms,p):
    v=A.reshape(DIMS+(-1,))
    for i,b in enumerate(forms):
        w=np.array([int(x)%p for x in angular(i,b)],np.int64)
        v=(w@v.reshape(len(w),-1)%p).reshape(v.shape[1:])
    return v
def main():
    z=argparse.ArgumentParser();z.add_argument('version',type=int);z.add_argument('--mode',default='cheap');z=z.parse_args()
    check_stop();single_core();sys.set_int_max_str_digits(0);st=process_time()
    rule=read(COST/f'single-site-rule-{z.version}-{z.mode}.json');entry=rule['offers'][0]
    kernels=read(COST/'single-site-kernels.json')['frequencies'];cen=centered()[rule['site'][0]][rule['site'][1]];T=fmatrix(cen['center'])
    files=sorted((COST/'single-site-raw-grid').glob('raw-*.npy'));assert len(files)==54;raw=np.vstack([np.load(f) for f in files])
    SZ=[i for i,n in enumerate(PAT) for _ in range(n)];P=np.array(list(permutations(range(8))),np.int16)
    G=upper_graphs();S,W=source_graphs();ss=(0,1,3,4,5,6);results=[];nz=0
    for ix in sorted(set(np.linspace(0,len(entry['rows'])-1,9,dtype=int).tolist())):
        check_stop();r=entry['rows'][ix]
        ds=[kernels[i]['directions'][j] for i,j in enumerate(r['direction_ids'])]
        v=[lift(i,f['x']) for i,f in enumerate(ds)];hp=vertices(cen);hp8=[hp[i] for i in SZ]
        vv=[image(T,b) for b in v];h=[FREQ[i] for i in SZ];b=[v[i] for i in SZ];vb=[vv[i] for i in SZ]
        for i,row in enumerate(ds):
            sc=Q(row['scale']);assert vv[i]==tuple(sc*x for x in row['physical'])
            f0=hc.form(pad(hp[i])[:5],vv[i]+(0,));f1=hc.form(pad(hp[i])[:5],tuple(row['physical'])+(0,))
            assert f0=={k:sc*x for k,x in f1.items()} and f0
        tt={};dd={}
        @cache
        def determinant(a,b,c,d):return det(transpose((a,b,c,d)))
        for i,j,k in product(range(8),repeat=3):
            tt[i,j,k]=determinant(h[i],b[i],h[j],h[k]);assert tt[i,j,k]==determinant(hp8[i],vb[i],hp8[j],hp8[k])
            if not k:
                dd[i,j]=determinant(h[i],b[i],h[j],b[j]);assert dd[i,j]==determinant(hp8[i],vb[i],hp8[j],vb[j])
        for prime in (1009,65521):
            ex=calc(raw%prime,v,prime);tm=np.array([int(tt[j])%prime for j in product(range(8),repeat=3)],np.int64).reshape(8,8,8)
            DM=np.array([int(dd[j])%prime for j in product(range(8),repeat=2)],np.int64).reshape(8,8);total=0
            for g,w in zip(S,W):
                if not w:continue
                q=DM[P[:,2],P[:,7]].copy()
                for t,sx in enumerate(ss):q=q*tm[P[:,sx],P[:,g[2*t]],P[:,g[2*t+1]]]%prime
                total=(total+int(w)*int(q.sum()))%prime
            assert total==4*int(ex[-1])%prime;nz+=bool(total)
            cols=np.flatnonzero(ex[:-1]);pick=list({int(cols[j]) for j in (0,len(cols)//3,2*len(cols)//3,-1)}) if len(cols) else [0,184]
            sums={j:0 for j in pick}
            for i,j in combinations(range(8),2):
                if not DM[i,j]:continue
                q=np.array(list(permutations([u for u in range(8) if u not in (i,j)])),np.int16)
                mask=np.column_stack((q,np.full(len(q),8,np.int16)))
                for mode in (0,1,2):
                    tab=np.zeros((8,9,9),np.int64);tab[:,:8,:8]=tm
                    tab[:,8,:8]=tm[:,i]+tm[:,j] if not mode else tm[:,(i,j)[mode-1]]
                    tab[:,:8,8]=-tab[:,8,:8]
                    for pos in pick:
                        g=G[pos];w=np.ones(len(q),np.int64)
                        for s in range(6):w=w*tab[q[:,s],mask[:,g[s,0]],mask[:,g[s,1]]]%prime
                        sums[pos]=(sums[pos]+int(DM[i,j])*(1 if not mode else -1)*int(w.sum()))%prime
            assert all(val==4*int(ex[pos])%prime for pos,val in sums.items())
            results.append(dict(row=ix,prime=prime,source=total,binary=sums))
    assert nz>0;rec=dict(site=rule['site'],results=results,nonzero_sources=nz,factorial=4,cpu_s=process_time()-st)
    check_stop();(COST/f'single-site-literal-{z.version}-{z.mode}.json').write_text(json.dumps(rec,separators=(',',':'))+'\n','ascii')
    print('literal physical cases',len(results),'nonzero source',nz,'CPU',round(rec['cpu_s'],2),flush=True)
if __name__=='__main__':main()
