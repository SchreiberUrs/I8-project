"""Full first Gaussian contraction of one actual strict endpoint numerator at a proper-time point."""
from A0012_integer_jets import *
from A0012_endpoint_kernel import channels,static_fields
ZERO=(0,)*11
@cache
def raw_fields(den,row=0,ori=0,axis=0):
    hs,pol,ferm,_=inputs(row,ori,axis)
    return [scale(den,h) for h in hs],pol,ferm,[signed(v)*(1 if i in ferm else den) for i,v in enumerate(static_fields(row,ori,axis))]
@cache
def ends():
    return [(zm(signed(L)),zm(signed(R)),w) for L,R,w in channels()]
def evaluate(paths,mu,vel,den,r):
    hs,pol,ferm,S=raw_fields(den)
    p,q=mu;dp,dq=vel;l=scale(-1,add(p,q));dl=scale(-1,add(dp,dq))
    a,spin,A=jet_chain(paths[0],p,dp,False,jets(eye(165,dtype=np.int64,format='csr')),hs,pol,ferm,S,r)
    assert not spin
    b,spin,B=jet_chain(paths[2],l,dl,True,jets(rawN(l),rawN(dl)),hs,pol,ferm,S,r)
    assert not spin and add(a,q,b)==ZERO
    A=pT(poly(jets(dC(a),dC(dp)),A,r));B=poly(jets(dC(b),dC(dl)),B,r)
    val=0
    for L,R,w in ends():
        RB=poly((R,),B,r)
        # Only the coefficient of t^r enters. Contract the sparse left
        # tester after forming each contributing output product.
        for i,x in enumerate(A):
            if 0<=r-i<len(RB):val+=w*zpair(L,zmul(x,RB[r-i]))
    return val
def main():
    from random import Random
    rng=Random(11701);loop=[tuple(rng.randrange(-2,3) for _ in range(11)) for _ in range(2)]
    paths=((1,0,4,2,5),(),(3,6,8,7,9));weights=((1,2,3,2,1,2),(3,),(2,1,2,1,3,1))
    t0=perf_counter();exact=evaluate(paths,loop,(ZERO,ZERO),1,0);assert exact%P==10761
    U,mu,K=means(paths,weights,inputs()[0]);direction=list(directions(K))
    assert evaluate(paths,mu,(ZERO,ZERO),U,0)==0
    times=[];vals=[]
    for v,w in direction:
        st=perf_counter();z=evaluate(paths,mu,v,U,2);times.append(perf_counter()-st);vals.append(z)
    # At scales h'=U h, mu'=U mu the degree 21 numerator loses two
    # momentum factors under the Gaussian derivative. d_t^2=2[t^2].
    val=Q(sum(w*z for (_,w),z in zip(direction,vals)),4*U**20)
    print(json.dumps(dict(paths=paths,alphas=weights,U=U,mean_numerators=mu,gram=K,
        raw_integer=str(exact),signed_direction_count=len(vals),nonzero_directions=sum(bool(z) for z in vals),
        coefficient_Q=str(val),directional_integers=list(map(str,vals)),direction_times=times,
        elapsed_seconds=perf_counter()-t0,common_units='81 times each free RS numerator; both symmetric metric contractions, trace-reversed stress and source carry fixed integer units. Gaussian covariance = inv(2K) times the Witt metric; projective alpha integral and action units separate.'),indent=2))
if __name__=='__main__':main()

