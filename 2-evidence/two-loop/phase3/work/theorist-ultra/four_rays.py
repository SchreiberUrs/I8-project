"""Classical binary and independent sewn source on four projective momentum directions with arbitrary harmonics."""
from clebsch_jet_probe import np,inds,pairs,sgn,dual,hc
from proper_binary import proper
from clebsch_upper_projection import Projection,pivots
from clebsch_fourier_exact import system,flint_types
from clebsch_exact_detector import input_columns
from fractions import Fraction as Q
from math import gcd,lcm
from time import monotonic
import json,sys
def jets(n,first,nmodes):
    rng=np.random.default_rng(83273+151*first);out=[]
    if nmodes:
        p=rng.integers(1,4,(n,4,nmodes));a=rng.integers(-1,2,(n,4,nmodes,4))
    for d in range(7):
        T=np.zeros((n,len(inds(d)),6),dtype=np.int64);v=rng.integers(-1,2,(n,4,4)) if not nmodes else np.einsum('nit,nitj->nij',p**d,a)
        if d:
            for i in range(4):
                k=inds(d).index((i,)*d)
                for j,(a0,b) in enumerate(pairs):
                    if i in (a0,b):T[:,k,dual[j]]=int(sgn[j])*(v[:,i,b] if i==a0 else -v[:,i,a0])
        out.append(T)
    return out
def run(n,save):
    st=monotonic();arr=[proper(jets(min(16,n-i),i,0),0).astype(object) for i in range(0,n,16)];X=np.vstack(arr)
    pr=Projection(1009);a=np.asarray(X%1009,np.int64);b,u=pr.project(a[:,:-1]);k=pivots(np.column_stack((b,u,a[:,-1])),1009)[0]
    print('four independent rays with unrestricted harmonics','raw',len(pivots(a[:,:-1],1009)[0]),'including source',len(k),'source adds',430 in k,'seconds',round(monotonic()-st,1),flush=True)
    if not save:return
    T=system(X[:,:-1],X[:,-1]);M=np.asarray(T%1009,np.int64);cols=pivots(M,1009)[0];rows=pivots(M[:,cols].T,1009)[0];Z,R=flint_types();adds=375 in cols
    if adds:v=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in cols])),algorithm='dixon')
    else:v=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[j,-1])] for j in rows])),algorithm='dixon')
    ni,de=v.numer_denom();w=[int(ni[j,0]) for j in range(len(rows))];de=int(de)
    z=dict(samples=n,adds=adds,columns=cols,rows=rows,numerators=list(map(str,w)),denominator=str(de),pins={p.name:h for p,h in hc.PINS.items()})
    if adds:assert all(sum(c*T[r,j] for r,c in zip(rows,w))==80*de*int(j==375) for j in range(376))
    else:
        assert all(sum(c*r[j] for c,j in zip(w,cols))==de*r[-1] for r in T)
        J,ds=input_columns();U=[[Q(v) for v in r] for r in hc.archive(hc.DUAL,'d2-section-columns.json')['primitive_constraint_columns']]
        x=[0]*375
        for j,c in zip(cols,w):x[j]=c
        for j in range(11):x[364+j]*=lcm(ds[j],*(r[j].denominator for r in U))//ds[j]
        co=list(map(int,J[:,:-1]@np.array(x,dtype=object)));g=gcd(de,*co);co=[v//g for v in co];s=de//g;assert np.array_equal(X[:,:-1]@np.array(co,dtype=object),s*X[:,-1]);z.update(raw_binary_coefficients=list(map(str,co)),source80_factor=str(s))
    (hc.HERE/'four-ray-comparison.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact sample comparison',len(cols),'physical selected',sum(r<n for r in rows),'denominator digits',len(str(de)),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

