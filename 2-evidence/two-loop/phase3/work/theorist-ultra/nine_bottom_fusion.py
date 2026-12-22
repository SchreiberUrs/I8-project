"""Identify the six-charge bottom return with horizontal bivector action on each of the two hard legs."""
from nine_ward_return import *
def Biv(C):
    vol={31:1};out={}
    for a,b in combinations(range(4),2):
        key,sg=next(iter(G['formcontract'](G['formcontract'](vol,a),b).items()))
        x=C.get(key<<5,0)
        if x:out[a,b]=sg*x
    return out
def modes(h,C,u,v):
    X=Biv(C);w=[Q(0)]*4;l=[Q(0)]*4
    for (a,b),x in X.items():
        w[b]+=u[a]*x;w[a]-=u[b]*x
        for j in range(4):
            for t in range(4):
                seq=(a,b,j,t)
                if len(set(seq))==4:l[t]+=x*v[j]*(-1)**sum(vv>ww for idx,vv in enumerate(seq) for ww in seq[idx+1:])
    return tuple(w),tuple(l)
def wave(k,j,par):
    if not par:return flat((0,({},hc.form(k,tuple(j)+(0,)))))
    s=G['spinadd'](*[(t,G['formcontract']({31:1},i)) for i,t in enumerate(k) if t])
    q=tuple(j)+(-sum(a*b for a,b in zip(j,k))/Q(k[4]),)
    return flat((1,{(i+5,m):x*y for i,x in enumerate(q) for m,y in s.items() if x*y}))
def expected(h,c,o,u,v,leg):
    kb,ks=hc.geom()[8+o],hc.geom()[9-o]
    w,l=modes(h,c,u,v)
    if leg==8+o:
        q=tuple(x+y for x,y in zip(kb,h));A=wave(q,w,0);B=wave(ks,v,0)
    else:
        q=tuple(x+y for x,y in zip(ks,h));A=wave(kb,u,1);B=wave(q,l,1)
    if o:A,B=B,A
    return {(i,j):x*y for i,x in A.items() for j,y in B.items()}
def test(i=37,m=2):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());rr,th,V,U,_=chart(d);h,c=list(fields(d,i))[m]
    for o,leg in product(range(2),(8,9)):
        vals=[]
        for j in range(4):
            rho,theta=rr[j//2],th[j//2];u,v=U[j],V[j]
            D,n,fac=pairdata(h,c,o,u,v,theta,rho,leg);D=sums((fac,D))
            T=expected(h,c,o,u,v,leg)
            if not T:assert not D;continue
            key=next(iter(T));rat=D.get(key,0)/T[key];rem=sums((1,D),(-rat,T))
            vals.append((str(rat),len(rem)))
        print('orientation',o,'merged',leg,'ratios and residuals',vals,flush=True)
if __name__=='__main__':
    import sys
    test(*map(int,sys.argv[1:]))

