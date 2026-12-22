"""All 2,400 Bose-symmetric nine-strength witnesses on the regular Clebsch ensembles."""
from clebsch_nine_form_boundary import *
from hard_covector import rank
from pathlib import Path
def matrix_row(d,i,p,prep):
    e,O=prep;g,_=d['support'][i];m,n=map(tuple,d['margins'][g]);m0,*v=shuffles(m,n)
    U=(0,1,4,5,6);J=(0,1,2,3,5,6);V=range(4)
    L=np.array([e[v[2],v[u],v[3]]*e[v[3],v[w],v[2]]%p for u,w in product(U,repeat=2)])
    R=np.array([e[v[5],v[a],v[6]]*e[v[6],v[b],v[5]]%p for a,b in product(V,repeat=2)])
    keep=np.any(L,axis=0)&np.any(R,axis=0);L=L[:,keep];R=R[:,keep].T.astype(np.float64)
    # Every summand after the modular reduction is a product of two residues. BLAS sums integers exactly under this explicit bound.
    assert R.shape[0]*(p-1)**2<2**53
    ans=[]
    for j in J:
        t=O[m0,v[0],v[1],v[4],v[j]][keep]
        live=t!=0
        ans.append((((L[:,live]*t[live])%p).astype(np.float64)@R[live,:]).astype(np.int64)%p)
    A=np.array(ans)*(-pow(4,-1,p))%p
    direct=evaluate(d,i,p,WITNESS,prep)
    assert A[J.index(3),U.index(6)*5+U.index(5),3]==direct
    return A.ravel()
def run(p=1009,cap=214,save=False):
    path=hc.HERE/'clebsch-regular-detector.json';assert sha256(path.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e'
    d=json.loads(path.read_bytes());st=monotonic();rows=[]
    for i in range(cap):
        rows.append(matrix_row(d,i,p,prepare(d,i,p,check=i==0)))
        if (i+1)%32==0:print('completed',i+1,'seconds',round(monotonic()-st,1),flush=True)
    M=np.array(rows);n=np.array([int(x)%p for x in d['numerators'][:cap]],np.int64)
    target=n@M%p*pow(int(d['denominator']),-1,p)%p
    r=rank(M,p);rd=dict(prime=p,shape=list(M.shape),rank=int(r),nonzero_rows=int(np.count_nonzero(np.any(M,axis=1))),nonzero_detector_columns=int(np.count_nonzero(target)),named_witness=int(target.reshape(6,25,16)[3,23,3]),seconds=round(monotonic()-st,2))
    assert rd['named_witness']==int(n@M[:,(3*25+23)*16+3]%p*pow(int(d['denominator']),-1,p)%p)
    print(rd,flush=True)
    if save:
        dest=hc.HERE/('clebsch-nine-form-'+str(p)+'.npz')
        np.savez_compressed(dest,rows=M.astype(np.uint32),detector=target.astype(np.uint32))
        rd['matrix_sha256']=sha256(dest.read_bytes()).hexdigest()
        dest.with_suffix('.json').write_text(json.dumps(rd,indent=2)+'\n')
    return M
if __name__=='__main__':
    import sys
    run(*map(int,[a for a in sys.argv[1:] if not a.startswith('--')]),save='--save' in sys.argv)

