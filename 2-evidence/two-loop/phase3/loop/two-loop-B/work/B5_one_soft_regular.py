"""Extra soft-order tests on the six hard-only predecessors of the one-origin [21] sector."""
from B5_soft_hook_sections import *
def run():
    f=Hook(5);t=f.raw(frames4(5,22,919));ws=[];cols=[];rng=random.Random(821)
    while len(ws)<6:
        w=(tuple(sorted(rng.choices(range(10),k=6))),rng.randrange(10),rng.randrange(5));v=f.col(t,w)
        if len(rr(np.array(cols+[v]).T,P)[1])>len(cols):ws.append(w);cols.append(v)
    def sec(z):
        t=f.raw(z);return np.column_stack([f.col(t,w) for w in ws])
    def invV(n):
        V=np.array([[pow(t,k,P) for k in range(n)] for t in range(n)],np.int64)
        return rr(np.column_stack((V,np.eye(n,dtype=np.int64))),P)[0][:,n:]
    st=invV(19);su=invV(4);rrs=[[],[],[]]
    for j,base in enumerate(frames4(5,12,419)):
        z=np.zeros((4,6),np.int64);z[:,:5]=base
        v=np.zeros_like(z);v[:2,5]=(j+1,2*j+3);v[:2,4]=-v[:2,5]
        u=np.zeros_like(z);u[2:,5]=(j+2,4*j-9);u[2:,4]=-u[2:,5]
        ar=np.array([(z+a*v+b*u)%P for a in range(19) for b in range(4)])
        V=merge(ar,sec).reshape(19,4,6)
        co=np.einsum('ij,jkm,lk->ilm',st,V,su)%P
        for d in range(3):
            for k in range(3-d):rrs[d].append(co[d,k])
    print('incoming six: soft-order partial ranks',[cert(np.vstack(rrs[:i+1])) for i in range(3)],flush=True)
if __name__=='__main__':run()

