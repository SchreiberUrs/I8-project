"""Complete S2-equivariant first higher 3222 local quotient, with its longitudinal tests."""
from B7_middle_velocity import Exact,extra,check_legs,np,add,W,gram,null,projected,mod,centered,fmpz_mat,ROOT,sha256,json,Path
from B7_hard_flags import count,determining
from flint import fmpq_mat
from fractions import Fraction as Q
import sys
def compute(ks,dual):
    m=Exact(ks,7,dual);n,table=m.start();res={}
    for parity in (1,-1):
        src={d:x.copy() for d,x in table.items()}
        for d,x in table.items():
            e=(d[1],d[0],*d[2:]);u,_=m.indices(d,(0,0,0));_,ix=m.indices(e,(0,0,0))
            c=[ix[(j,i,k,l)] for i,j,k,l in u];src[e][c]+=parity*(-1)**(d[0]*d[1])*x
        r,den,rk=gram(src.values(),n).rref();sel=[next(j for j in range(n) if r[i,j]) for i in range(rk)]
        src={d:x[:,sel] for d,x in src.items()};U=src;a=(0,0,0)
        for o in (tuple(range(8)) if dual else (7,)):
            U=m.apply(a,U,o);a=add(a,W[o])
        V=null(gram(U.values(),len(sel)))
        res[parity]=dict(fields=len(sel),cycles=V.shape[1],data={d:x@V for d,x in src.items()})
        print(ks,dual,parity,len(sel),V.shape[1],flush=True)
    return m,res
def pair(m,x,t,y):
    S=fmpz_mat(next(iter(y.values())).shape[1],next(iter(x.values())).shape[1])
    for d,u in x.items():
        ids,_=m.indices(d,(0,0,0));_,ix=t.indices(d,(0,0,0));v=y[d][[ix[tuple(z)] for z in ids]]
        S+=fmpz_mat(v.tolist()).transpose()*fmpz_mat(u.tolist())
    return S
def run():
    old=('mid','mid','large','mid');new=old[:-1]+('extra',)
    extra();check_legs(Exact(old,7))
    m,X=compute(old,False)
    n,Z=compute(new,False);t,Y=compute(new,True);doc={}
    for eig in (1,-1):
        x=X[eig]['data'];y=Y[eig]['data'];z=Z[eig]['data']
        P=projected(m,x,t,y);A=pair(n,z,t,y);rank=A.rank()
        assert rank==Z[eig]['cycles']+Y[eig]['cycles']-Z[eig]['fields']
        assert rank>=P.rank()
        dets=[];chosen=[]
        for j in sorted(range(A.nrows()),key=lambda j:sum(np.count_nonzero(v[:,j]) for v in y.values())):
            test=fmpz_mat([A.tolist()[k] for k in chosen+[j]])
            if test.rank()>len(chosen):chosen.append(j)
        terms=[]
        for d,v in y.items():
            idx,_=t.indices(d,(0,0,0))
            for key,row in zip(idx,v[:,chosen]):
                if np.any(row):terms.append([d,key.tolist(),row.tolist()])
        deg=(2,1,1);lc=count(deg,eig)
        doc[str(eig)]=dict(labelled=rank,hard_flags=lc,old_image=P.rank(),primal_joint=Z[eig]['cycles'],dual_norm_kernel=Y[eig]['cycles'],
            scalar_dimension=Z[eig]['fields'],dual_terms=terms,witness_rows=[[str(q) for q in A.tolist()[j]] for j in chosen],
            flags=determining(deg,eig,lc) if lc else None)
    p=ROOT/'B7-3222-higher.json';p.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print([(k,s['labelled'],s['hard_flags'],s['old_image']) for k,s in doc.items()],sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
