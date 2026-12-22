"""Complete linear dependence on the ninth constant spinor at a fixed off-target hard site."""
from lagrangian_killing_volume import test,rank,P,D,np,hc,RHO
from clebsch_jet_probe import pairs
from itertools import combinations,product
from time import monotonic
import json,sys
def generic():
    return np.stack([test([{(1<<i)+(1<<j):1}]) for i,j in pairs])
def pl(a,b):return [a[i]*b[j]-a[j]*b[i] for i,j in pairs]
def data(H,K):
    h=np.einsum('i,ijk->jk',np.array(K,np.int64),H)%P;rs=[rank(h[:16])[0],rank(h[16:])[0],rank(h)[0]]
    a=np.eye(4,dtype=np.int64).ravel();Y=[]
    for sign in (+1,-1):
        W=np.vstack((np.eye(16,dtype=np.int64),sign*256*np.eye(16,dtype=np.int64)));m=np.column_stack((h,W))
        z=np.r_[np.zeros(D,np.int64),a][None,:];Y.append((rank(m)[0],rank(np.vstack((m,z)))[0]))
    t0=(a@h[:16])%P;t1=(a@h[16:])%P
    return rs,Y,np.stack((t0,t1))
def run(save):
    st=monotonic();base=hc.HERE/'decomposable-hard-nine-charge-1013.npz'
    if base.exists():H=np.load(base)['actions'].astype(np.int64)
    else:
        H=generic()
        if save:np.savez_compressed(base,actions=H.astype(np.uint16),prime=P)
    A=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)];t=(4,2,2,3);r,s=RHO
    from fractions import Fraction as Q
    from charged_variable_lift import small_rref
    M,p=small_rref([list(map(Q,r)),list(map(Q,s))],4);ker=[]
    for i in range(4):
        if i in p:continue
        w=[Q(int(j==i)) for j in range(4)]
        for j,k in enumerate(p):w[k]=-M[j][i]
        k=__import__('math').lcm(*(v.denominator for v in w));ker.append(tuple(int(k*x) for x in w))
    cs=[('coordinate '+str(j),[int(i==j) for i in range(6)]) for j in range(6)]+[('contains H '+str(j),pl(t,b)) for j,b in enumerate(A)]+[('both recoil annihilators',pl(*ker))]
    for name,K in cs:
        rs,Y,T=data(H,K);print(name,K,'orientation, joint ranks',rs,'strict redistribution +/- ranks',Y,'trace first',T[:,0],flush=True)
    T=np.stack([data(H,K)[2] for _,K in cs[:6]])
    for v in (T[:,0],T[:,1],T[:,0]+pow(256,-1,P)*T[:,1]):print('linear rank of K -> selected trace',rank(v)[0],flush=True)
    print('elapsed',round(monotonic()-st,1))
if __name__=='__main__':run('--save' in sys.argv)
