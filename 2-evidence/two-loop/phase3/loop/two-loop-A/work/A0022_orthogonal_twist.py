"""Second normalizer involution on the self-complement three-dimensional Schur fibres."""
from A0022_orthogonal import *
def sp_twined(a,s,p,x):
    r=s//2
    if not r:return 1
    # Pinned diagram involution of A_(2r). On the paired torus, orbit-C_r weights evaluate at x_i squared.
    l=tuple(v-2 for v in (a+(0,)*s)[:r]);assert min(l)>=0
    t=[v*v%p for v in x]
    def den(sh):
        return int(nmod_mat([[(pow(y,sh[i]+r-i,p)-pow(y,-sh[i]-r+i,p))%p for y in t] for i in range(r)],p).det())
    return den(l)*pow(den((0,)*r),-1,p)%p
def run(n,source):
    s=n-4;target=[];grp=source['orbits']
    def dual(a):return tuple(y for y in (4-v for v in reversed(a+(0,)*(s-len(a)))) if y)
    for i,(aa,bb,size,d,sym,z) in enumerate(grp):
        a,b=tuple(aa),tuple(bb)
        if a==dual(a) and b==dual(b):target.append((i,a,b))
    if not target:return source['swap_bound'],[]
    candidates=sorted(v for v in partitions_box(s,8) if sum(v)<=4*s and not sum(v)%2 and len(v)+sum(a>=2 for a in v)<=s)
    width=len(candidates)
    def one(p):
        rng=Random(429+n);M=[];rhs=[]
        while len(M)<3*width+10:
            x=[rng.randrange(2,p-1) for _ in range(s//2)]
            if len({y for a in x for y in (a*a%p,pow(a,-2,p))})!=2*len(x):continue
            eig=[1,*[v for a in x for v in (a,pow(a,-1,p))]]
            h=hroots(eig,8+s+1,p);M.append([schur(a,h,True,p) for a in candidates])
            rhs.append([sp_twined(a,s,p,x)*sp_twined(b,s,p,x)%p for i,a,b in target])
        A=nmod_mat(M,p);b=nmod_mat(rhs,p);rr,r=A.transpose().rref();assert r==width
        ix=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(r)]
        D=nmod_mat([M[i] for i in ix],p).solve(nmod_mat([rhs[i] for i in ix],p));assert A*D==b
        return [[((int(D[i,j])+p//2)%p)-p//2 for i in range(width)] for j in range(D.ncols())]
    p=1000000007;data=one(p);second=one(1000003)
    assert all(v%1000003==q%1000003 for row,other in zip(data,second) for v,q in zip(row,other))
    label=[crossed(n,(12,12)+a) for a in candidates]
    out=[];total=source['swap_bound']
    for (i,a,b),co in zip(target,data):
        bound=dimension(a,s)*dimension(b,s);assert 2*bound<p and max(map(abs,co))<=bound
        t=sum(z*c for z,c in zip(co,label));aa,bb,size,d,sym,old=grp[i];assert abs(t)<=d
        if a==b:
            tr=2*sym-d
            vals=[d+t+2*tr,d+t-2*tr,d-t,d-t]
            assert all(x>=0 and x%4==0 for x in vals),(n,a,t,d,sym,vals)
            pieces=[x//4 for x in vals]
        else:
            assert (d-t)%2==0
            pieces=[(d+t)//2,(d-t)//2]
        z=max(pieces);assert z<=old;total-=old-z;out.append(dict(a=a,b=b,unreduced=d,old=old,twisted_trace=t,eigenspaces=pieces,bound=z))
    return total,out
def main():
    st=perf_counter();controls();old=load('A0022-orthogonal-components');rows={}
    for n in (5,7,9):
        base=old['rows'][str(n)];v,z=run(n,base);rows[n]=dict(bound=v,previous=base['swap_bound'],sectors=z)
    print(json.dumps(dict(rows=rows,formula='Odd source dimension only. Folded A_(2r) -> C_r at squared paired torus weights, with both central involution signs admitted in each Schur sector.',seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

