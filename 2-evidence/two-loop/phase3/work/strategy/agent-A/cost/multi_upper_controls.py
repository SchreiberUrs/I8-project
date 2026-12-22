"""Literal labelled source and binary graphs on the new centered physical occupations."""
from functools import cache
from itertools import permutations,combinations,product
from math import factorial,prod
from time import process_time
import json
from joint_upper_currents import COST,ULTRA,Q,check_stop,read
from two_color_label_check import d4,H,PAT,bases,upper_graphs,source_graphs,np
from rank_three_quadratic_center import det,transpose
from upper_color_orbit_screen import coeff

def main():
    tic=process_time();schedule=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0]
    data=np.load(ULTRA/'two-color-harmonic-integers.npz')['table'].astype(str)
    old=np.array([int(x) for x in data.flat],dtype=object).reshape(data.shape)
    allk=list(product(*(range(m+1) for m in PAT)));centers=read(COST/'extended-color-centers.json')['centers']
    S,W=source_graphs();G=upper_graphs();ss=(0,1,3,4,5,6);P=np.array(list(permutations(range(8))),np.int16)
    historic=read(ULTRA/'rank-three-axis-centers.json')['centers'];rows=[];planes=set();labels=set()
    for row in schedule['support']:
        ic=row['ic'];p0=row['plane'];t,s=row['shears'];c=row['counts']
        tag=(p0,sum(c))
        if tag in labels:continue
        action=np.array([prod(coeff(m,k,j,t,s) for m,k,j in zip(PAT,c,d)) for d in allk],dtype=object)
        expected=action@old[p0]
        if not any(expected[:-1]):continue
        planes.add(p0);labels.add(tag);cen=(centers if row['origin']=='new' else historic)[ic];hp=[tuple(map(Q,r)) for r in cen['centered_frequencies']]
        orig=bases(4)[p0];u,v=orig[0]+t*orig[1],s*orig[0]+orig[1];h=[];a=[];hz=[];az=[]
        for i,(m,k) in enumerate(zip(PAT,c)):
            h.extend([tuple(map(int,H[i]))]*m);hz.extend([hp[i]]*m)
            a.extend([tuple(map(int,u))]*(m-k)+[tuple(map(int,v))]*k)
            az.extend([(-4,0,2,3)]*(m-k)+[(Q(1,21),0,0,0)]*k)
        factor=prod(factorial(m-k)*factorial(k) for m,k in zip(PAT,c))
        ts=np.zeros((8,8,8),np.int64);ds=np.zeros((8,8),np.int64)
        for i,j,l in product(range(8),repeat=3):
            ts[i,j,l]=d4(h[i],a[i],h[j],h[l])
            assert ts[i,j,l]==det(transpose([hz[i],az[i],hz[j],hz[l]]))
            if not l:
                ds[i,j]=d4(h[i],a[i],h[j],a[j])
                assert ds[i,j]==det(transpose([hz[i],az[i],hz[j],az[j]]))
        ix=[int(i) for i in np.flatnonzero(expected[:-1])]
        probes=sorted({ix[0],ix[len(ix)//3],ix[2*len(ix)//3],ix[-1]})
        for prime in (1009,65521):
            check_stop();value=0
            for g,weight in zip(S,W):
                if not weight:continue
                z=ds[P[:,2],P[:,7]]%prime
                for k,sx in enumerate(ss):z=z*ts[P[:,sx],P[:,g[2*k]],P[:,g[2*k+1]]]%prime
                value=(value+int(weight)*int(z.sum()))%prime
            assert value==int(expected[-1])*factor%prime
            sums={ix:0 for ix in probes}
            for i,j in combinations(range(8),2):
                if not ds[i,j]:continue
                q=np.array(list(permutations([k for k in range(8) if k not in (i,j)])),np.int16)
                mask=np.column_stack((q,np.full(len(q),8,np.int16)))
                for mode in (0,1,2):
                    tab=np.zeros((8,9,9),np.int64);tab[:,:8,:8]=ts
                    tab[:,8,:8]=ts[:,i]+ts[:,j] if mode==0 else ts[:,(i,j)[mode-1]]
                    tab[:,:8,8]=-tab[:,8,:8]
                    for ix in probes:
                        g=G[ix];z=np.ones(len(q),np.int64)
                        for sx in range(6):z=z*tab[q[:,sx],mask[:,g[sx,0]],mask[:,g[sx,1]]]%prime
                        sums[ix]=(sums[ix]+int(ds[i,j])*(1 if not mode else -1)*int(z.sum()))%prime
            assert all(v==int(expected[ix])*factor%prime for ix,v in sums.items())
            rows.append(dict(center=ic,origin=row['origin'],plane=p0,counts=c,shears=[t,s],factor=factor,prime=prime,
                             labelled_source=value,binary=sums))
        print('center',ic,'two-prime graph checks','CPU',round(process_time()-tic,2),flush=True)
    assert len(planes)==4 and {k for p,k in labels}=={int(k) for k in schedule['minorities']}
    check_stop();(COST/'multi-upper-physical-controls.json').write_text(json.dumps(dict(rows=rows,cpu_s=process_time()-tic),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
