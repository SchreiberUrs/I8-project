"""Test strict separation with one or both scalar gradients in fixed two-planes."""
from clebsch_jet_probe import calc,randjets,hc,np
from clebsch_fourier_exact import system
from clebsch_upper_projection import pivots
from clebsch_exact_detector import flint_types
from hashlib import sha256
from time import monotonic
import json,sys
def build(n,kind):
    A=[];Y=[];st=monotonic()
    for s in range(0,n,12):
        f,g=randjets(min(12,n-s),s)
        for I in f:
            if any(j>=2 for j in I):f[I][:]=0
            if kind=='two_two' and any(j<2 for j in I):g[I][:]=0
        a,y=calc((f,g),0);A.append(a);Y.extend(y)
        if (s+12)%48==0:print(kind,'jets',s+12,round(monotonic()-st,2),flush=True)
    return np.vstack(A),np.asarray(Y)
def run(n,kind,save=False):
    a,y=build(n,kind);T=system(a,y);p=1009;m=np.asarray(T%p,np.int64)
    cols=pivots(m,p)[0];print(kind,'jet count',n,'rank and source',len(cols),cols[-1]==375,'nonzero sources',np.count_nonzero(y),flush=True)
    if save:np.savez_compressed(hc.HERE/('enhanced-'+kind+'-jets.npz'),local=a,source80=y)
    if cols[-1]!=375:return
    rows=pivots(m[:,cols].T,p)[0];Z,R=flint_types();w=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[int(i==375)*80] for i in cols])),algorithm='dixon')
    z,de=w.numer_denom();nums=[int(z[i,0]) for i in range(len(rows))];de=int(de)
    assert all(sum(c*T[r,j] for c,r in zip(nums,rows))==80*de*(j==375) for j in range(376))
    data=dict(kind=kind,jets=n,support=[r for r in rows if r<n],auxiliary=[r-n for r in rows if r>=n],
       numerators=[str(c) for c,r in zip(nums,rows) if r<n],auxiliary_numerators=[str(c) for c,r in zip(nums,rows) if r>=n],denominator=str(de),
       fields='f depends only on dimensions 0,1; for two_two, g depends only on 2,3; randjets with the indicated components zeroed')
    if save:(hc.HERE/('enhanced-'+kind+'-detector.json')).write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print('exact normalized separator on',len(data['support']),'jets, all 376 columns passed; denominator digits',len(str(de)),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],'--save' in sys.argv)

