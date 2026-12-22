"""Independent arithmetic controls for the 3210 modular rank calculation."""
from A0010_modstate import *
from A0010_six28 import calc,recv
from A0010_sew import M
def main():
    F.setring((0,));p=F.P;out=[]
    for seed in (137,142):
        l,t=M.m.frame(6,seed);G=M.hard(l,t);L,R=G[:4],G[4:]
        cf=covariants(L,R);H=actual(cf)[0].reshape(2,21,21)
        li,dl=V.integers(L);rr,dr=V.integers(R)
        for j,b in enumerate(AB):
            vec=V.vectors(li,rr,b)
            want=np.array([int(x)%p for x in vec['C']])*pow(dl**6*dr**2,-1,p)%p
            assert np.array_equal(want,cf['C'][0,:,j]),('C',seed,j)
        occ=[i>=2 for i in range(6)];c=recv(L,R,occ);d=recv(L,R,[i in (2,5) for i in range(6)])
        x=np.array(list(map(F.red,c)),dtype=np.int64);y=np.array(list(map(F.red,d)),dtype=np.int64)
        v=x[pa]*x[pb]%p;w=(x[pa]*y[pb]+x[pb]*y[pa])%p*pow(2,-1,p)%p
        actuals=calc(l,t)[1:3];probe=(v@H%p)@w%p
        assert list(map(F.red,actuals))==probe.tolist(),(actuals,probe)
        out.append(probe.tolist())
    return dict(prime=p,generic_six28=out,vector_checks=2*6*1296)
if __name__=='__main__':print(json.dumps(main(),indent=2))
