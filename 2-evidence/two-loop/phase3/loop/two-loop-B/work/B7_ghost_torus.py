"""Confluent D8 Weyl character restricted to the spin torus of Spin9."""
from B7_five_raw_sizes import *
class Torus:
    def __init__(self,L,p):
        self.L=L;self.p=p
        self.nodes=np.array(list(combinations(range(1,(L+1)//2),4)))
        r=next(v for j in range(2,p) if (v:=pow(j,(p-1)//L,p))!=1)
        self.root=np.array([pow(r,j,p) for j in range(L)],np.int64)
        u=(self.nodes@np.array(pos).T*pow(2,-1,L))%L
        # Change positive/negative angular representatives with their D8 sign.
        self.sgn=(-1)**np.sum(u>L//2,axis=1)
        t=np.sort(np.minimum(u,L-u),axis=1);self.theta=t
        self.orders=np.stack([np.sum(t[:,:j]==t[:,j,None],axis=1) for j in range(8)],axis=1)
        self.orders*=1+(t==0);self.nzero=np.any(t==0,axis=1)
        self.invcos=pw(self.det8(rho(8),False),p-2,p)
        assert np.all(self.invcos)
        rr=(7,5,3,1);d=self.det4(rr,1);self.weight=(d*d%p)*pow(pow(L,4,p),-1,p)%p
        assert int(self.weight.sum()%p)==1
    def det8(self,q,minus):
        p=self.p;ls=len(self.nodes);x=np.array(q,np.int64)
        mm=np.zeros((ls,8,8),np.int64);orders=self.orders
        tab=np.array([[pow(int(v),o,p) for v in q] for o in range(int(np.max(orders))+1)],np.int64)
        for i in range(8):
            v=self.theta[:,i,None]*x[None,:];o=orders[:,i]
            sign=(1-2*(o%2))[:,None]*(-1 if minus else 1)
            mm[:,i,:]=tab[o]*(self.root[v%self.L]+sign*self.root[(-v)%self.L])%p
        det=np.ones(ls,np.int64);ids=np.arange(ls)
        for j in range(8):
            ix=j+np.argmax(mm[:,j:,j]!=0,axis=1)
            left=mm[:,j].copy();mm[:,j]=mm[ids,ix];mm[ids,ix]=left
            piv=mm[:,j,j];det=det*np.where(ix==j,piv,-piv)%p
            if j<7:
                inv=pw(piv,p-2,p);fac=mm[:,j+1:,j]*inv[:,None]%p
                mm[:,j+1:,j+1:]=(mm[:,j+1:,j+1:]-fac[:,:,None]*mm[:,None,j,j+1:])%p
        return det
    @cache
    def d8(self,q):
        v=tuple(x+y for x,y in zip(q,rho(8)));num=self.det8(v,False)
        if v[-1] and np.any(~self.nzero):
            num=(num+self.sgn*(~self.nzero)*self.det8(v,True))%self.p
        return num*self.invcos%self.p
    @cache
    def det4(self,v,a):
        out=0
        for s,sg in perm4:
            b=1
            for j in range(4):
                t=self.nodes[:,j]*a*v[s[j]];b=b*(self.root[t%self.L]-self.root[(-t)%self.L])%self.p
            out=out+sg*b
        return out%self.p
    @cache
    def b4(self,q,a=1):
        rr=(7,5,3,1)
        return self.det4(tuple(x+y for x,y in zip(q,rr)),a)*pw(self.det4(rr,a),self.p-2,self.p)%self.p
    @cache
    def harmonic_sum(self,w,a):
        return sum(self.b4((2*h,0,0,0),a) for h in range(w,-1,-2))%self.p
    @cache
    def defect(self,w,n,a):
        t=w+n;out=0;rr=(9,7,5,3,1)
        for sc in ([(3,1,1,1)] if t%2 else [(2,2,2,0),(4,0,0,0)]):
            if t<sc[0]:out+=self.harmonic_sum(w,a)*self.b4(sc,a)%self.p;continue
            v=tuple(x+y for x,y in zip((t,*sc),rr))
            for i in range(5):
                for sign in (1,-1):
                    if i==0 and sign==1:continue
                    d=(v[0]-sign*v[i])//2
                    if d>w:continue
                    lam=tuple(x-y for x,y in zip(v[:i]+v[i+1:],rr[1:]))
                    out-=sign*(-1)**i*(self.harmonic_sum(w-d,a)*self.b4(lam,a)%self.p)
        return out%self.p
    def checks(self):
        b=self.b4((2,2,2,0))+self.b4((4,0,0,0));f=self.b4((3,1,1,1));s=self.b4((1,1,1,1))
        for l,x in [((0,)*8,1),((1,)*8,b),((1,)*7+(-1,),f),((2,)+(0,)*7,s)]:
            assert not np.any((self.d8(l)-x)%self.p),(l,np.count_nonzero((self.d8(l)-x)%self.p))
if __name__=='__main__':
    t=Torus(31,1000003) if False else Torus(31,311)
    t.checks();print('confluent characters agree at all nodes, including',sum(t.nzero),'with zero-angle blocks')
