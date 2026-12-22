"""Independent labelled eight-slot check of the two-color ordinary normalization."""
from two_color_harmonic import *
from itertools import permutations,combinations
from math import factorial,prod
from five_wave_ordinary import upper_graphs,source_graphs,determinant
from time import monotonic
def d4(a,b,c,d):return determinant(tuple(tuple(map(int,v)) for v in (a,b,c,d)))
def run():
    record=json.loads((hc.HERE/'two-color-harmonic-exact.json').read_bytes());ref=np.load(hc.HERE/'two-color-harmonic-integers.npz')['table'];keys=list(product(*(range(m+1) for m in PAT)))
    S,W=source_graphs();G=upper_graphs();ss=(0,1,3,4,5,6);cases=[]
    for p,k in record['support']:
        j=keys.index(tuple(k));minor=min(sum(k),8-sum(k))
        if int(ref[p,j,787]) and minor not in [x[0] for x in cases]:cases.append((minor,p,k,j))
    P=np.array(list(permutations(range(8))),np.int16)
    for minority,plane,k,index in cases:
        u,v=np.array(record['planes'][plane]);h=[];a=[];factor=1
        for i,(m,r) in enumerate(zip(PAT,k)):
            h += [H[i]]*m;a += [u]*(m-r)+[v]*r;factor*=factorial(m-r)*factorial(r)
        t=np.array([[[d4(h[s],a[s],h[i],h[j]) for j in range(8)] for i in range(8)] for s in range(8)],np.int64)
        d=np.array([[d4(h[i],a[i],h[j],a[j]) for j in range(8)] for i in range(8)],np.int64)
        y=0
        for g,w in zip(S,W):
            if not w:continue
            vv=d[P[:,2],P[:,7]].copy()
            for z,s in enumerate(ss):vv*=t[P[:,s],P[:,g[2*z]],P[:,g[2*z+1]]]
            y+=w*sum(map(int,vv))
        assert y==factor*int(ref[plane,index,787])
        for ix in (0,261,524,786):
            g=G[ix];vsum=0
            for i,j in combinations(range(8),2):
                if not d[i,j]:continue
                q=np.array(list(permutations([k for k in range(8) if k not in (i,j)])),np.int16)
                for mode in (0,1,2):
                    mask=np.column_stack((q,np.full(len(q),8,np.int16)));z=np.ones(len(q),np.int64)
                    hroot=h[i]+h[j] if mode==0 else h[(i,j)[mode-1]];hh=h+[hroot]
                    tab=np.array([[[d4(h[s],a[s],hh[b],hh[c]) for c in range(9)] for b in range(9)] for s in range(8)],np.int64)
                    for s in range(6):z*=tab[q[:,s],mask[:,g[s,0]],mask[:,g[s,1]]]
                    vsum+=d[i,j]*(1 if mode==0 else -1)*sum(map(int,z))
            assert vsum==factor*int(ref[plane,index,ix])
        print('minority',minority,'plane',plane,'factorial',factor,'fully labelled source80',y,'four binaries checked',flush=True)
if __name__=='__main__':run()

