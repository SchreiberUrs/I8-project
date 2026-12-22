"""All exact amplitude margins of the five-mode simple rectangle plus one transversal."""
from clebsch_jet_probe import np,hc,upper_graphs,source_graphs
from clebsch_fourier_exact import system,flint_types
from clebsch_upper_projection import Projection,pivots
from neutral_pair_space import determinant
from itertools import product
from time import monotonic
from hashlib import sha256
import json,sys
H=[tuple(int(r==i)+int(r==2+j) for r in range(4)) for i,j in product(range(2),repeat=2)]+[(2,3,0,0)]
U=[(tuple(int(r==i) for r in range(4)),tuple(int(r==2+j) for r in range(4))) for i,j in product(range(2),repeat=2)]+[((1,0,0,0),(0,1,0,0))]
T=np.array([[[determinant((a,b,h,k)) for k in H] for h in H] for a,b in U],np.int64)
D=np.array([[determinant((a,b,c,d)) for c,d in U] for a,b in U],np.int64)
# Every nonzero elementary t is one signed monomial in x,y (evaluated at x=2,y=3).
assert set(abs(T).flat)<={0,1,2,3} and set(abs(D).flat)=={0,1}
tags=[(l,a,b,x,y) for l in range(9) for a in range(9-l) for b in range(9-l) for x in range(7) for y in range(7-x)]
tag={q:i for i,q in enumerate(tags)}
def words(k):return np.array(list(product(range(5),repeat=k)),np.int8)
def margins(w,pair):
    return np.column_stack(((w==4).sum(axis=1),((w==2)|(w==3)).sum(axis=1)+pair,((w==1)|(w==3)).sum(axis=1)+pair))
def reads(v,marg,cols,M):
    nz=np.nonzero(v);co=v[nz];d=abs(co)
    f=np.array([look[i] for i in []])
    ix=code[d];r=addr[marg[nz[0]],ix];assert np.all(r>=0)
    if cols is None:np.add.at(M,r,np.sign(co))
    else:
        y=r*787+nz[1]
        np.add.at(M.ravel(),y,np.sign(co))
look={2**x*3**y:(x,y) for x in range(7) for y in range(7-x)}
keys=list(look);code=np.zeros(max(keys)+1,np.int64)
for i,k in enumerate(keys):code[k]=i
addr=np.full((9**3,len(keys)),-1,np.int64)
for (l,a,b,x,y),ix in tag.items():addr[(l*9+a)*9+b,code[2**x*3**y]]=ix
def mids(w,p):
    m=margins(w,p);return (m[:,0]*9+m[:,1])*9+m[:,2]
def build():
    st=monotonic();G=upper_graphs();M=np.zeros((len(tags),787),np.int64);Y=np.zeros(len(tags),np.int64)
    ww=words(6);mg=mids(ww,1)
    for j in range(0,len(ww),80):
        w=ww[j:j+80];m=mg[j:j+80]
        for h in range(4):
            pp=np.column_stack((w,np.full(len(w),h,np.int8)));v=np.ones((len(w),len(G)),np.int64)*(-D[h,3-h])
            for i in range(6):v*=T[pp[:,i,None],pp[:,G[:,i,0]],pp[:,G[:,i,1]]]
            reads(v,m,True,M)
    S,weights=source_graphs();ss=(0,1,3,4,5,6);ww=words(8);ww=ww[D[ww[:,2],ww[:,7]]!=0];m=mids(ww,0)
    for g,wt in zip(S,weights):
        if not wt:continue
        v=D[ww[:,2],ww[:,7]].copy()
        for i,s in enumerate(ss):v*=T[ww[:,s],ww[:,g[2*i]],ww[:,g[2*i+1]]]
        y=np.zeros_like(Y);reads(v,m,None,y);Y+=wt*y
    live=np.any(M,axis=1)|(Y!=0)
    print('exact five-wave monomial rows',sum(live),'seconds',round(monotonic()-st,1),flush=True)
    return np.array(tags,np.int16)[live],M[live],Y[live]
def run(save):
    tags,A,Y=build();T=system(A,Y);P=1009
    pr=Projection(P);b,u=pr.project(A);m=np.column_stack((b,u,Y%P))
    for l in list(range(7))+[None]:
        z=m[tags[:,0]==l] if l is not None else m;k=pivots(z,P)[0]
        print('transversal multiplicity',l,'rows',len(z),'raw',len(pivots(A[tags[:,0]==l] if l is not None else A,P)[0]),'with source',len(k),'independent',430 in k,flush=True)
    if save:np.savez_compressed(hc.HERE/'five-wave-protected-exact.npz',tags=tags,binary=A,source80=Y)
    t=np.asarray(T%P,np.int64);cols=pivots(t,P)[0];rows=pivots(t[:,cols].T,P)[0];Z,R=flint_types();adds=375 in cols
    if adds:
        V=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in cols])),algorithm='dixon')
    else:V=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[r,-1])] for r in rows])),algorithm='dixon')
    num,de=V.numer_denom();ns=[int(num[i,0]) for i in range(len(rows))];de=int(de)
    if adds:assert all(sum(w*T[r,j] for r,w in zip(rows,ns))==80*de*int(j==375) for j in range(376))
    else:assert all(sum(w*r[j] for j,w in zip(cols,ns))==de*r[-1] for r in T)
    obj=dict(normalizes=adds,columns=cols,rows=rows,numerators=list(map(str,ns)),denominator=str(de),public_inputs={p.name:h for p,h in hc.PINS.items()})
    if save:(hc.HERE/'five-wave-protected-comparison.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='ascii')
    print('exact full comparison',len(cols),'normalizes',adds,'denominator digits',len(str(de)),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

