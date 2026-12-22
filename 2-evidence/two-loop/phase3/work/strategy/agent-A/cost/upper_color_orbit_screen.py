"""Screen minority-three center choices while keeping repeated neutral waves identical."""
from collections import Counter
from functools import cache
from itertools import product
from math import comb,prod
from time import process_time
import json,sys
from price_root_profiles import COST,ULTRA,A,check_stop,read
sys.path[:0]=[str(A),str(ULTRA)]
import physical_gravitino_cut
from five_three_ordinary import system,np,transform
from flint import nmod_mat

def canonical():
    z=np.load(ULTRA/'two-color-harmonic-integers.npz')['table'].astype(str)
    z=np.array([int(x) for x in z.flat],dtype=object).reshape(z.shape)
    four,cols,raw=z.shape;m=z.reshape(four*cols,raw);T=system(m[:,:-1],m[:,-1])
    return T[:len(m)].reshape(four,cols,-1),T[len(m):]

@cache
def coeff(m,k,j,t,s):
    # Coefficient of y^k in (1+s*y)^(m-j) (t+y)^j.
    return sum(comb(m-j,a)*s**a*comb(j,k-a)*t**(j-k+a) for a in range(k+1)
               if a<=m-j and 0<=k-a<=j)
def actions(p,pats,orders):
    pat=tuple(read(ULTRA/'five-three-ordinary-exact.json')['pattern'])
    cols=list(product(*(range(m+1) for m in pat)))
    return np.array([[prod(coeff(m,k,j,t,s) for m,k,j in zip(pat,c,d))%p for d in cols]
                     for t,s in orders for c in pats],np.int64)

def zmat(a,p):return nmod_mat((a%p).tolist(),p)
def modrank(a,p):
    m=zmat(a,p);return m.rank(),zmat(a[:,:-1],p).rank()

def test(p,M,V,pats,ts):
    A=actions(p,pats,ts);X=np.vstack((V,*[A@z%p for z in M]))
    both,left=modrank(X,p)
    return dict(rows=len(pats)*len(ts)*len(M),rank=both,base=left,source=both>left)

def main():
    tic=process_time();M,V=canonical();pat=tuple(read(ULTRA/'five-three-ordinary-exact.json')['pattern'])
    pats=sorted(k for k in product(*(range(m+1) for m in pat)) if sum(k)==3)
    grid=[(t,s) for t,s in product((0,2,3,4,5,6),(-2,-1,0,1)) if t*s!=1]
    assert len(grid)==24;easy=[k for k in pats if 1 not in k[:2]]
    groups={'no split':easy,'both majority':[k for k in easy if k[:2]==(0,0)],
        'one uniform minority':[k for k in easy if 2 in k[:2]],'all':pats}
    for c in easy:groups['only '+','.join(map(str,c))]=[c]
    report=[]
    for p in (1009,65521):
        check_stop();m=np.asarray(M%p,np.int64);v=np.asarray(V%p,np.int64);res={}
        for g,hs in groups.items():
            check_stop();rec=test(p,m,v,hs,grid);res[g]=rec
            if rec['source'] and g in ('no split','both majority','one uniform minority','all'):
                per={}
                for n in (3,6,9,12,18):
                    ts=sorted(grid,key=lambda a:(sum(abs(x) for x in a),a))[:n]
                    per[n]=test(p,m,v,hs,ts)
                rec['smaller_grids']=per
            print(p,g,rec['rank'],rec['source'],flush=True)
        report.append(dict(prime=p,groups=res))
    check_stop();(COST/'uniform-repeat-orbit-screen.json').write_text(json.dumps(dict(
        primes=report,grid=grid,available=easy,cpu_s=process_time()-tic),separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
