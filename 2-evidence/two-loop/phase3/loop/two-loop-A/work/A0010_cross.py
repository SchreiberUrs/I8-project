"""Cross-check two independent complete sextic evaluators on the same
five-dimensional rational geometry and on a one-direction Taylor ring."""
from A0010_totalcontact import *
from A0010_thin import weight4
from A0010_native import enable
import sys
def control():
    controls();enable()
    other=W.parents[1]/'two-loop-B/work';sys.path.append(str(other))
    from B6_fulltensor import evaluate as full
    from A0010_sew import arc
    src=arc/'seven-actual-order3-pair-428.json'
    import seven_six_dimensional_pair_map as B
    a=json.loads(src.read_bytes());G=B.S.frame(a['frame'])
    tests=[]
    for j in range(2):
        F.setring((j,));L=np.array(G[:4],dtype=object);R=np.array(G[4:],dtype=object)
        if L.shape!=(4,12) or R.shape!=(4,12):
            # A generic physical 5D cut frame has four spin rows followed by
            # four residual Darboux rows. Build those from the rational G.
            if L.shape!=(4,12):raise ValueError(L.shape)
            R,_=F.dar(L,JL)
        if j:
            # A determinant-one little rotation of leg 3 tests a nonconstant
            # exterior series on the same shell without changing its mass.
            L[:,6]=L[:,6]+L[:,7]*F.var(0);R[:,6]=R[:,6]+R[:,7]*F.var(0)
        H=full(L,R);rng=np.random.default_rng(914+j)
        Wts=[rng.integers(1,P,(F.N,n),dtype=np.int64) for n in (1,100,441)]
        a4,M4=weight4();_,_,M6=operators()
        ws=[Wts[0][:,:,None],const_gemm(Wts[1],M4.T)[:,a4],const_gemm(Wts[2],M6.T)[:,mats]]
        z=allcols(L,R,[((j,),ws)])[0,1:]
        want=sum(F.mul(T,w[:,None,:]).sum(-1) for T,w in zip(H,Wts))[j]%P
        assert np.array_equal(z,want),(z,want)
        tests.append(z.tolist())
    return dict(independent_scripts={f:sha256((other/f).read_bytes()).hexdigest() for f in ['B6_fulltensor.py','B6_allsextic.py']},frame=a['frame'],prime=P,all_eight=tests)
if __name__=='__main__':print(json.dumps(control(),indent=2))

