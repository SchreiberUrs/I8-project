"""Translation-invariant neutral two-forms V=dF(y) wedge (dz+dG(y)), y three-dimensional."""
from clebsch_jet_probe import randjets,calc,np,hc
from clebsch_fourier_exact import system,flint_types
from clebsch_upper_projection import pivots,Projection
from time import monotonic
import json,sys
P=1009
def jets(n,i):
    f,g=randjets(n,i)
    for I in f:
        if 3 in I:
            f[I][:]=0;g[I][:]=int(I==(3,))
    return f,g
def run(n,save):
    st=monotonic();A=[];Y=[]
    for i in range(0,n,12):
        a,y=calc(jets(min(12,n-i),i),0);A.append(a);Y.extend(y)
    A=np.vstack(A);Y=np.asarray(Y);T=system(A,Y);M=np.asarray(T%P,np.int64)
    cols=pivots(M,P)[0];rows=pivots(M[:,cols].T,P)[0]
    b,u=Projection(P).project(A);print('rank-three samples',n,'raw binary rank',len(pivots(A,P)[0]),'physical comparison rank',len(pivots(np.column_stack((b,u,Y%P)),P)[0]),'combined rank',len(cols),'separates',375 in cols,'nonzero source',np.count_nonzero(Y),flush=True)
    if save:np.savez_compressed(hc.HERE/'rank-three-killing-jets.npz',binary=A,source80=Y)
    Z,R=flint_types()
    if 375 in cols:
        v=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in cols])),algorithm='dixon');num,de=v.numer_denom();de=int(de)
        w=[int(num[i,0]) for i in range(len(rows))];assert all(sum(c*T[r,j] for r,c in zip(rows,w))==80*de*int(j==375) for j in range(376))
        rec=dict(support=[r for r in rows if r<n],numerators=[str(c) for r,c in zip(rows,w) if r<n],auxiliary_rows=[r-n for r in rows if r>=n],auxiliary_numerators=[str(c) for r,c in zip(rows,w) if r>=n],denominator=str(de))
    else:
        v=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[r,-1])] for r in rows])),algorithm='dixon');num,de=v.numer_denom();de=int(de);w=[int(num[i,0]) for i in range(len(cols))]
        assert all(sum(c*row[j] for j,c in zip(cols,w))==de*row[-1] for row in T)
        rec=dict(columns=cols,numerators=list(map(str,w)),denominator=str(de))
    rec.update(samples=n,pinned={p.name:v for p,v in hc.PINS.items()},source_separates=375 in cols)
    if save:(hc.HERE/'rank-three-killing-comparison.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='utf-8')
    print('exact cross-check',len(T),'rows; denominator digits',len(str(de)),'elapsed',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

