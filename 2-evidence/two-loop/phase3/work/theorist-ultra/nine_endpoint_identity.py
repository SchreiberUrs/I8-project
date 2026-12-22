"""Independent Gate-A proof on generators of the residual charge, both shifted hard traces, and the neutral endpoint action."""
from nine_bottom_fusion import *
from hashlib import sha256
def scaled(X,T,m):
    return not sums((1,X),(-m,T))
def times(x,y):return {(i,j):v*w for i,v in x.items() for j,w in y.items()}
def thetaB(X):
    return sums(*((x,G['eps_biv'](a,b)) for (a,b),x in X.items()))
def oldstate(k,t,psi):
    if not psi:return 0,({},hc.form(k,tuple(t)+(0,)))
    return 1,{(i,m):x for (s,i,m),x in wave(k,t,1).items()}
def resid(k,t,psi,X):
    return flat(can(k,G['charge'](vec(k),X,oldstate(k,t,psi))))
def neutral(h,a,X):
    C=hc.form(h,a);raw=G['q_even'](vec(h),thetaB(X),{},C)
    hidx=next(j for j,c in enumerate(h) if c);p=vec(h);u={m:y/h[hidx] for (i,m),y in raw.items() if i==hidx}
    z=sums((1,raw),(-1,{(i,m):x*y for i,x in p.items() for m,y in u.items()}))
    nu=sums(*((x,G['formcontract']({31:1},j)) for j,x in enumerate(h) if x))
    det=ct.exterior({(1<<i)|(1<<j):x for (i,j),x in X.items()},ct.exterior({1<<j:x for j,x in enumerate(h) if x},{1<<j:x for j,x in enumerate(a) if x})).get(15,0)
    assert z==clean({(9,m):det*x/Q(2) for m,x in nu.items()})
    return bool(z)
def wardtrace(K,X):
    ab=thetaB(X);T={};Tm={};ref={};U=tuple(tuple(Q(i==j) for i in range(4)) for j in range(4))
    for e in U:
        for o in range(2):
            p=1-o
            a=flat(oldstate(K[0],e,p));b=flat(oldstate(K[1],e,1-p))
            c=resid(K[0],e,p,ab);d=resid(K[1],e,1-p,ab)
            Y=sums((1,times(c,b)),((-1)**p,times(a,d)))
            if o:Tm=sums((1,Tm),(1,Y))
            else:T=sums((1,T),(1,Y))
    for i,j in product(range(4),repeat=2):
        z=sum(x*G['sg']((1<<a)|(1<<b),(1<<i)|(1<<j))*(1 if i<j else -1) for (a,b),x in X.items() if len({a,b,i,j})==4)
        xx=X.get((i,j),0)-X.get((j,i),0)
        ref=sums((1,ref),(xx,times(wave(K[0],U[i],0),wave(K[1],U[j],0))),(Q(z,2),times(wave(K[0],U[i],1),wave(K[1],U[j],1))))
    assert scaled(T,ref,1) and scaled(Tm,ref,-1)
    return ref
def test_full(d,i,m):
    rr,th,V,U,_=chart(d);h,c=list(fields(d,i))[m];X=Biv(c);k=hc.geom()[8:]
    for leg in (8,9):
        K=list(k);K[leg-8]=tuple(a+b for a,b in zip(K[leg-8],h));T=wardtrace(K,X);D={};delta={}
        for o,j in product(range(2),range(4)):
            rho,theta=rr[j//2],th[j//2]
            w,live,fac=pairdata(h,c,o,U[j],V[j],theta,rho,leg);D=sums((1,D),(fac,w))
            exp=expected(h,c,o,U[j],V[j],leg)
            val={(0,8):-Q(1,32),(0,9):Q(1,64),(1,8):-Q(1,64),(1,9):Q(1,32)}[o,leg]
            assert scaled(sums((fac,w)),exp,val)
            z,_,_=pairdata(h,c,o,U[j],V[j],ann((4,2,2,3),V[j],rho),rho,leg)
            assert not z
        assert scaled(D,T,Q(1,32))
        print('ensemble',i,'neutral mode',m,'merged leg',leg,'complete six-charge coordinates',len(D),'signed trace and eight zero-volume identities verified',flush=True)
def main(samples):
    for p,dg in hc.PINS.items():assert sha256(p.read_bytes()).hexdigest()==dg
    f=hc.HERE/'clebsch-regular-detector.json';assert sha256(f.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e';d=json.loads(f.read_bytes())
    hit=0;U=tuple(tuple(Q(i==j) for i in range(5)) for j in range(4))
    for k in combinations(range(4),2):
        X={k:1}
        for h,a in product(U,repeat=2):hit+=neutral(h,a,X)
        for H in ((4,2,2,3),(-3,1,8,2)):
            wardtrace([(0,0,0,0,1),tuple(-q for q in H)+(-1,)],X)
    print('96 neutral generator checks with',hit,'nonzero, 12 complete hard-trace checks',flush=True)
    for i,m in samples:test_full(d,i,m)
if __name__=='__main__':
    import sys
    args=list(map(int,sys.argv[1:]));main(list(zip(args[::2],args[1::2])))
