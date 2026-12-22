"""Joint double-soft symbols of the two formal hard-only sextic predecessors."""
from B5_soft_hard_section_replay import *
def vand(n):
    V=np.array([[pow(t,j,P) for j in range(n)] for t in range(n)],np.int64)
    return rr(np.column_stack((V,np.eye(n,dtype=np.int64))),P)[0][:,n:]
def calc(d4,d5):
    z=np.zeros((3,5),np.int64);z[:2,:3]=[[1,0,-1],[0,1,-1]]
    a=np.zeros_like(z);a[:2,3]=d4;a[:2,2]=-a[:2,3]
    b=np.zeros_like(z);b[:2,4]=d5;b[:2,2]=-b[:2,4]
    r=np.zeros_like(z);r[2,3]=1;r[2,2]=-1
    s=np.zeros_like(z);s[2,4]=1;s[2,2]=-1
    # Individual longitudinal degrees are bounded by 16. The auxiliary row has degree three.
    data=np.array([(z+u*a+v*b+r+w*s)%P for u in range(17) for v in range(17) for w in range(4)])
    val=merge(data,pred).reshape(17,17,4,2)
    def row(i,j,k):
        v=np.tensordot(vand(17)[i],val,1)%P
        v=np.tensordot(vand(17)[j],v,1)%P
        return vand(4)[k]@v%P
    # Higher orders of (3,0) and (2,1) in their respective normal-label weights.
    for da,db,k in [(0,3,0),(1,2,1)]:
        for i in range(da+1):
            for j in range(db+1):
                if (i,j)!=(da,db):assert not np.any(row(i,j,k))
    return row(0,3,0),row(1,2,1)
if __name__=='__main__':
    z=calc((1,0),(1,2));print('3330/3321 symmetric cubic',np.array(z).tolist(),'rank',cert(np.array(z)),flush=True)


