"""Strict physical binary on closed mixed forms with constant nonzero shifted Pfaffian."""
from double_poisson_slice import VAR, sample_rows, program, add, expo, evaluate, exact, specs
from clebsch_jet_probe import np,hc,inds,cuts,pairs,dual,sgn
from clebsch_upper_projection import Projection,pivots,gz,pf
from clebsch_fourier_exact import system,flint_types
from hashlib import sha256
from time import monotonic
import json,sys

def raw(rows):
    n=len(rows);zero=np.zeros(n,dtype=object);one=np.ones(n,dtype=object)
    f={w:zero.copy() for w in VAR}
    for i,row in enumerate(rows):
        for j,c in row:f[VAR[j]][i]=c
    f.update({(1,1,0,0):one,(0,0,1,1):one,(1,0,0,1):zero,(0,1,1,0):zero})
    for w,terms in sorted(program(),key=lambda item:(sum(item[0]),item[0][2]+item[0][3])):
        a,b,c,d=w
        z=-f[a+1,b+1,c-1,d-1]
        for m,x,y in terms:z=z+m*f[x]*f[y]
        f[w]=z
    result=[]
    for d in range(7):
        z=np.zeros((n,len(inds(d)),6),dtype=object)
        for k,I in enumerate(inds(d)):
            for j,(a,b) in enumerate(pairs):
                if a%2!=b%2:z[:,k,dual[j]]=int(sgn[j])*(1 if a%2==0 else -1)*f[add(expo(I),a,b)]
        result.append(z)
    return result

def check(R):
    # Matrix at the origin is the identity.  Each entry is a derivative of the same mixed potential.
    for d in range(1,7):
        for k,I in enumerate(inds(d)):
            proper=np.zeros(len(R[0]),dtype=object)
            for X,Y,m in cuts(I):
                if not X or not Y:continue
                a=R[len(X)][:,inds(len(X)).index(X)];b=R[len(Y)][:,inds(len(Y)).index(Y)]
                proper+=m*(a*b[:,dual]*sgn).sum(axis=1)
            endpoint=-2*(R[d][:,k]*R[0][:,0,dual]*sgn).sum(axis=1)
            assert np.array_equal(proper,endpoint),(d,I)
    a,s,q=specs()
    assert all(min(ds)>=1 and r>=2 for ds,r in list(a)+[s]+list(q))

def run(n,cert,save):
    started=monotonic();P=1009;out=[];proj=Projection(P);rounds=[]
    for path,h in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==h
    star=np.array([pf(x,P) for x in gz('local-data')['particular']],np.int64)
    for j in range(0,n,12):
        r=raw(sample_rows(min(12,n-j),j))
        if not j:check(r)
        a=evaluate(r,P);assert np.array_equal(80*(a[:,:-1]@star%P)%P,a[:,-1])
        if cert:
            b,k=exact(r);assert np.array_equal(a,np.asarray(b%P,np.int64));out.append(b);rounds.append(k)
        else:out.append(a)
    table=np.vstack(out);a=np.asarray(table%P,np.int64);B,U=proj.project(a[:,:-1]);z=pivots(np.column_stack((B,U,a[:,-1])),P)[0]
    rel=json.loads((hc.HERE/'double-poisson-obstruction.json').read_bytes())
    score=(a[:,:-1]@np.array([int(x)%P for x in rel['raw_binary_coefficients']],np.int64)-int(rel['source80_factor'])%P*a[:,-1])%P
    print('constant determinant',n,'raw',len(pivots(a[:,:-1],P)[0]),'projected',len(z),'source adds',430 in z,'old relation failures',np.count_nonzero(score),'first residue',score[0],'seconds',round(monotonic()-started,1),flush=True)
    if not cert:return
    T=system(table[:,:-1],table[:,-1]);M=np.asarray(T%P,np.int64);cols=pivots(M,P)[0]
    if cols[-1]!=375:
        print('source dependent on sample; comparing a rational relation',flush=True)
        rows=pivots(M[:,cols].T,P)[0];Z,R=flint_types()
        v=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[r,-1])] for r in rows])),algorithm='dixon')
        num,de=v.numer_denom();nums=[int(num[i,0]) for i in range(len(cols))];de=int(de)
        assert all(sum(c*r[j] for j,c in zip(cols,nums))==de*r[-1] for r in T)
        obj=dict(kind='comparison column relation on listed constant determinant samples',columns=cols,numerators=list(map(str,nums)))
        name='heavenly-sample-relation.json'
    else:
        rows=pivots(M[:,cols].T,P)[0];Z,R=flint_types()
        v=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in cols])),algorithm='dixon')
        num,de=v.numer_denom();nums=[int(num[i,0]) for i in range(len(rows))];de=int(de)
        assert all(sum(c*T[r,j] for r,c in zip(rows,nums))==80*de*int(j==375) for j in range(376))
        obj=dict(kind='normalized comparison covector on shifted mixed determinant-one jets',support=[r for r in rows if r<n],numerators=[str(c) for r,c in zip(rows,nums) if r<n],auxiliary_rows=[r-n for r in rows if r>=n],auxiliary_numerators=[str(c) for r,c in zip(rows,nums) if r>=n])
        name='heavenly-exact-detector.json'
    obj.update(samples=n,denominator=str(de),checked_columns=376,CRT_rounds=rounds,table_sha256=sha256(('\n'.join(','.join(map(str,r)) for r in table)+'\n').encode('ascii')).hexdigest(),pinned={p.name:h for p,h in hc.PINS.items()})
    if save:(hc.HERE/name).write_text(json.dumps(obj,indent=2)+'\n',encoding='ascii')
    print(name,'selected',len(rows),'including',sum(r<n for r in rows),'physical rows','digits',len(str(de)),'seconds',round(monotonic()-started,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--exact' in sys.argv,'--save' in sys.argv)

