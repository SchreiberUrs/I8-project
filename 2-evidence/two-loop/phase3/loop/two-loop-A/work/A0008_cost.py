"""Target-independent open single-Gram tensor at N=7,8,9 physical insertions.
Degree counts the scalar forests. No assumption that these orders or this chart
occur in a future detector. All returned path moments use rational input data.
"""
from A0007_shapes import cut_table,circuit
from A0007_horner import *
from A0006_seven_markings import PTS
from hashlib import sha256
from math import lcm,comb
def frame(n):
    pts=(PTS[:6]+[(23,-31),(-13,17)])[:n-1]
    pts=pts+[tuple(-sum(k) for k in zip(*pts))]
    assert all(x and y for x,y in pts)
    assert all(x*v-y*u for (x,y),(u,v) in combinations(pts,2));return tuple(pts)
def forms(shape,mode):
    n=sum(shape);pts=frame(n);xx,yy=zip(*pts);S=(0,1,4);ns=n+3
    ctx=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(ns)))
    def forest(mass):
        co={tuple(int(i in absent) for i in range(ns)):mass(ids) for absent,ids in cut_table(shape)}
        s=lcm(*(Q(v).denominator for v in co.values()))
        return ctx.from_dict({e:int(v*s) for e,v in co.items() if v}),s
    def scalar(S):
        h=circuit(pts,S)
        h=tuple(Q(i,h[S[-1]]) for i in h)
        return forest(lambda T:4*sum((-xx[i]*yy[j]+yy[i]*xx[j])*h[j] for i in T for j in T))
    U=[int(i==2)-int(i==n-1) for i in range(n)];V=[int(i==4)-int(i==n-1) for i in range(n)]
    H=[(Q(-u*v,2*x),0) for x,u,v in zip(xx,U,V)]
    a=-sum(x for x,y in H);b=-sum(y for x,y in H);d=xx[0]*yy[1]-yy[0]*xx[1]
    for j,t in enumerate((Q(xx[1]*a+yy[1]*b,d),-Q(xx[0]*a+yy[0]*b,d))):
        x,y=H[j];H[j]=(x-yy[j]*t,y+xx[j]*t)
    G,ds=forest(lambda T:4*sum(xx[i]*H[j][0]+yy[i]*H[j][1] for i in T for j in T)
                    +2*sum(U[i] for i in T)*sum(V[i] for i in T))
    X,dx=scalar(S)
    for j in range(mode):
        D,e=scalar((0,1,2+j));G*=D;ds*=e
    return X,G,dx,ds,S
def one(n,r,j):
    a=time.process_time_ns();b=time.perf_counter_ns()
    shape=tuple((n+2-k)//3 for k in range(3));assert sum(shape)==n
    idx=0;route=[]
    for i in shape:route.append(tuple(range(idx,idx+i)));idx+=i
    X,F,dx,ds,S=forms(shape,j);T,stage=solve(X,F,tuple(route),active=S,n=r-j)
    assert T
    D=dx**(r-j)*ds
    mult=fac(r)//fac(r-j)
    # Mixed directions are distinct and each occurs once. This is the ordinary
    # polynomial coefficient, including the multinomial, for a prescribed jet.
    vector=[(a,b,str(Q(t*mult,D))) for (a,b),t in sorted(T.items())]
    return dict(legs=n,shape=shape,degree=r,extra_scalar_directions=j,rows_bound=comb(r-j+n-3,n-3),
                contracted_rows=stage['universal_rows'],coefficients=len(T),
                open_terms=stage['open_polynomial_terms'],signature=sha256(repr(vector).encode()).hexdigest(),
                cpu_ns=time.process_time_ns()-a,wall_ns=time.perf_counter_ns()-b,peak_RSS_bytes=memory())
def main():
    rows=[]
    for n in (7,8,9):
        for r,j in ((4,0),(6,0),(8,0),(8,1),(8,2)):
            controls();rows.append(one(n,r,j))
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
