"""A rational annihilator for every unsplit repeated-frequency color assignment."""
from itertools import product
from math import prod
from time import process_time
import json
from upper_color_orbit_screen import (COST,ULTRA,canonical,coeff,check_stop,np,read)
from five_three_ordinary import pivots,flint_types

def main():
    start=process_time();P=1009;M,V=canonical()
    pat=tuple(read(ULTRA/'five-three-ordinary-exact.json')['pattern'])
    allcols=list(product(*(range(k+1) for k in pat)))
    easy=[k for k in allcols if sum(k)==3 and 1 not in k[:2]]
    receipt=read(COST/'uniform-repeat-orbit-screen.json');grid=receipt['grid']
    A=np.array([[prod(coeff(m,k,j,t,s) for m,k,j in zip(pat,c,d)) for d in allcols]
                  for t,s in grid for c in easy],dtype=object)
    Z,R=flint_types();check_stop()
    raw=np.vstack((V,*[A@plane for plane in M]));red=np.asarray(raw%P,np.int64)
    c=pivots(red[:,:-1],P)[0];rows=pivots(red[:,c].T,P)[0]
    square=Z(raw[np.ix_(rows,c)].tolist())
    z=R(square).solve(R(Z([[-int(raw[i,-1])] for i in rows])),algorithm='dixon')
    num,den=z.numer_denom();v=np.zeros(raw.shape[1],dtype=object)
    for i,n in zip(c,range(len(c))):v[int(i)]=int(num[n,0])
    v[-1]=int(den);assert v[-1] and not np.any(raw@v)
    # Also pair the annihilator directly on each untransformed polarization polynomial.
    contraction=M@v
    assert not np.any(V@v)
    for t,s in ((-9,4),(7,-5),(11,2),(-4,-3)):
        for k in easy:
            a=np.array([prod(coeff(m,n,j,t,s) for m,n,j in zip(pat,k,d)) for d in allcols],dtype=object)
            assert not np.any(contraction@a)
    check_stop();out=dict(test='excludes uniform choices at both repeated frequencies on the four harmonic planes',
        uniform=easy,grid=grid,max_degrees=[5,3],regular_pairs=24,rows=len(raw),columns=len(v),
        pivot_rows=[int(x) for x in rows],pivot_cols=[int(x) for x in c],rank_lower=len(c),
        annihilator=[str(x) for x in v],response_to_target=str(80*v[-1]),held_out_pairs=4,cpu_s=process_time()-start)
    (COST/'uniform-color-obstruction.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('matrix',raw.shape,'pivots',len(c),'annihilator nonzeros',np.count_nonzero(v),
          'den digits',len(str(v[-1])),'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
