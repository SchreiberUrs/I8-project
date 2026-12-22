"""Recover incoming coordinates and cross-check the evaluated complex exactly.
This is a consistency check; the universal complex identity is classical Q^2=0.
"""
import json
import numpy as np
import seven_quartic_probe as q
ROOT=q.ROOT;P=q.P
def matmul(A,B):
    out=np.zeros((A.shape[0],B.shape[1]),dtype=np.int64)
    for k in range(A.shape[1]):out=(out+np.outer(A[:,k]%P,B[k,:]%P))%P
    return out
def solve(A,B):
    a=np.array(A,dtype=np.int64)%P;b=np.array(B,dtype=np.int64)%P
    for j in range(len(a)):
        nz=np.flatnonzero(a[j:,j]);assert len(nz)
        k=j+int(nz[0]);a[[j,k]]=a[[k,j]];b[[j,k]]=b[[k,j]]
        inv=pow(int(a[j,j]),-1,P);a[j]=a[j]*inv%P;b[j]=b[j]*inv%P
        for k in range(len(a)):
            if k!=j and a[k,j]:
                v=int(a[k,j]);a[k]=(a[k]-v*a[j])%P;b[k]=(b[k]-v*b[j])%P
    assert np.array_equal(a,np.eye(len(a),dtype=np.int64))
    return b
def check(name,D,A,B):
    piv=[];basis=[]
    for j in range(D.shape[1]):assert q.insert(D[:,j],basis)
    piv=[i for i,_ in basis]
    C=solve(D[piv,:],A[piv,:])
    assert not np.any((matmul(D,C)-A)%P),(name,'incoming coordinates')
    residual=matmul(B,C)
    assert not np.any(residual),(name,'B A',np.count_nonzero(residual))
    np.savez_compressed(ROOT/('certificates/'+name+'-incoming-coordinates.npz'),coordinates=C)
    return {'name':name,'domain_rank':len(basis),'incoming_columns':A.shape[1],
            'coordinate_check':True,'evaluated_BA_zero':True,'prime':P}
def main():
    reports=[]
    p=ROOT/'certificates/seven-cubic-rank.json'
    if p.exists() and (ROOT/'certificates/seven-cubic-incoming.npz').exists():
        a=np.load(ROOT/'certificates/seven-cubic-evaluations.npz')
        D=a['domain'];A=np.load(ROOT/'certificates/seven-cubic-incoming.npz')['images']
        full=np.zeros((3*len(D),101),dtype=np.int64);off=0
        for j,dim in enumerate([11,28,62]):
            full[j*len(D):(j+1)*len(D),off:off+dim]=D[:,off:off+dim];off+=dim
        reports.append(check('seven-cubic',full,A,a['closure']))
    p=ROOT/'certificates/seven-quadratic-rank.json'
    if p.exists():
        a=np.load(ROOT/'certificates/seven-quadratic-evaluations.npz')
        reports.append(check('seven-quadratic',a['domain'],a['incoming'],a['outgoing']))
    assert reports,'No completed lower complex yet'
    (ROOT/'certificates/complex-coordinate-checks.json').write_text(json.dumps({'status':'PASS','checks':reports},indent=2)+'\n')
    print(reports,flush=True)
if __name__=='__main__':main()
