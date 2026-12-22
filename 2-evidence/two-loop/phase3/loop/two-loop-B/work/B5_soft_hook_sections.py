"""Hard-only merger of the [21] multiplicity in the two-origin N=3 row."""
from B5_soft_hard_section_replay import *
import random
class Hook(Family):
    def __init__(self,n):
        super().__init__(n);self.four=list(combinations(range(n),4))
        self.i4=np.array([[self.four.index(tuple(sorted(p[i] for i in t))) for p in self.perms] for t in self.four])
        self.s4=np.array([[parity(tuple(p[i] for i in t)) for p in self.perms] for t in self.four])
    def raw(self,z):
        a,b=self.tabs(z[:,:3])
        det=[]
        for t in self.four:
            val=0
            for p in permutations(range(4)):
                v=1
                for i in range(4):v=v*z[:,i,t[p[i]]]%P
                val+=parity(p)*v
            det.append(val%P)
        dd=np.array(det);return a,b,dd[self.i4]*self.s4[:,:,None]
    def col(self,t,w):
        xs,y,h=t;ii,j,k=w;v=self.sg[:,None]*h[k]%P*y[j]%P
        for i in ii:v=v*xs[i]%P
        return v.sum(axis=0)%P
def frames4(n,k,seed):
    z=np.random.default_rng(seed).integers(0,P,(k,4,n));z[:,:,-1]=-z[:,:,:-1].sum(axis=2);return z%P
def run():
    dims=[0]+[mult(n,(n+3,n+3,2,1)) for n in (5,6)]
    f=Hook(5);t=f.raw(frames4(5,22,919));ws=[];cols=[];rng=random.Random(821)
    while len(cols)<dims[1]:
        w=(tuple(sorted(rng.choices(range(10),k=6))),rng.randrange(10),rng.randrange(5));v=f.col(t,w)
        if len(rr(np.array(cols+[v]).T,P)[1])>len(cols):ws.append(w);cols.append(v)
    def sect(z):
        t=f.raw(z);return np.column_stack([f.col(t,w) for w in ws])
    z=merge(frames4(6,24,718),sect);a=cert(np.array(cols).T);b=cert(z)
    assert dims==[0,6,96] and b[0]==6
    print('dimensions',dims,'basis',a,'hard-only merger',b,flush=True)
if __name__=='__main__':run()

