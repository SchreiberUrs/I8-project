"""Soft-order conditions on the alternating five-hard scalar sections."""
from B5_soft_zero_hard_degree import *
def run():
    f,ws=base(5);rows=[[],[],[]]
    for j,b in enumerate(frames(4,24,931)):
        z=np.zeros((3,5),np.int64);z[:,:4]=b
        delta=np.zeros_like(z);delta[:2,4]=(j+1,2*j+7);delta[:2,3]=-delta[:2,4]
        V=np.array([[(t**k)%P for k in range(19)] for t in range(19)],np.int64)
        st=rr(np.column_stack((V,np.eye(19,dtype=np.int64))),P)[0][:,19:]
        cs=st@sections(5,np.array([(z+t*delta)%P for t in range(19)]))%P
        for i in range(3):rows[i].append(cs[i])
    print('soft orders 0..j',[cert(np.vstack([*rows[:j+1]])) for j in range(3)],flush=True)
if __name__=='__main__':run()

