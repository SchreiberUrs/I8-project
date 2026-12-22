"""Fix the relative chiral-body orientation of the 3330 pure-gravity
and 3210 middle-Cayley triple walls. Sew physical raw five-dimensional
exterior states on a four-plane and compare both with signed Hodge brackets
on the very same exact points."""
from A0010_wallshift import F,br,prod,evalrow,TYPES,tuplepol,node,controls,T,FLAGS,XI
from A0010_3210_row import cseed,sign_flav
from A0010_3210_transpose import specs
import numpy as np,json
from functools import cache
from itertools import product,combinations
from collections import Counter
def frame(side,fi,sc):
    rs=FLAGS[fi];sc=list(map(F,sc));j=side[-1]-3
    sc[j]=0;l,t,m=node(side,sc,XI,rs)
    sc[j]=1;l,t,n=node(side,sc,XI,rs)
    sc[j]=-m/(n-m);l,t,m=node(side,sc,XI,rs);assert not m
    mom=[[sum(l[i][a]*t[i][b] for i in side) for b in (0,1)] for a in (0,1)]
    u=next(k for k in (0,1) if mom[0][k])
    pl=[1,mom[1][u]/mom[0][u]];pr=mom[0]
    assert all(pl[a]*pr[b]==mom[a][b] for a,b in product((0,1),repeat=2))
    tail=[i for i in range(7) if i not in side]
    return (list(side)+[7],[l[i] for i in side]+[pl],[t[i] for i in side]+[[-v for v in pr]]),([7]+tail,[pl]+[l[i] for i in tail],[pr]+[t[i] for i in tail])
def raw_test_seeds(top):
    seeds={(1<<24)-1:1} if top else cseed()
    for s,co in seeds.items():
        c=sign_flav(s,None)
        co*=(-1)**sum(c[f][j]*c[g][k] for j in range(3) for k in range(j+1,3) for f in range(4) for g in range(f))
        words=[]
        for f in range(4):
            b=sum(((s>>(8*j+2*f))&3)<<(2*j) for j in range(3))
            q=specs(b,f).T[0]
            assert not any(q[2:])
            words.append(int(q[0]));co*=int(q[1])
        yield words,co
def legsbody(left,right):
    ll,ls,ts=left;rr,lr,tr=right
    rv=T.c4.residual_vector(lr,tr);u=next(w for w in T.c4.dual(lr,tr) if T.c4.dot(rv,w));u=T.m.scale(u,1/T.c4.dot(rv,u))
    R=np.zeros((2,10),dtype=object);R[0,::2]=rv;R[1,1::2]=u
    J=T.J2;assert np.array_equal(R@T.little(5)@R.T,J)
    AL=T.little(4)@T.four(ls,ts).T;AR=T.little(5)@np.vstack((T.four(lr,tr),J@R)).T
    M=np.zeros((16,10),dtype=object)
    for i,k in enumerate(ll):M[2*k:2*k+2,:4]=AL[2*i:2*i+2]
    for i,k in enumerate(rr):
        for a in (0,1):M[2*k+a,4:]=AR[2*i+a]*(-1 if k==7 and a==1 else 1)
    @cache
    def one(word):
        ids=[0,2,5]+[6+k for k in range(8) if word>>k&1]+[14,15]
        b=len(ids)-8
        if not 0<=b<=2:return b,[]
        return b,[T.S.N.det(M[np.ix_(ids,[*range(8),*I])]) for I in combinations((8,9),b)]
    @cache
    def component(keys):
        cs=[one(w) for w in keys];b=cs[0][0]
        if any(k!=b or not any(v) for k,v in cs):return (0,0)
        if b==1:coeff=1;sel=[[list(v)] for k,v in cs]
        else:
            coeff=prod(v[0] for k,v in cs)
            sel=[[] if b==0 else [[F(1),F(0)],[F(0),F(1)]] for k,v in cs]
        v=T.fivebody(lr,tr,sel)
        # The archived unreduced five-body slot uses unnormalized Clifford
        # creation/annihilation. Pass to the unit five-dimensional Fock frame.
        coeff*=F(4)**(b-1)
        return tuple(coeff*x for x in v[1:])
    out=[]
    for top in (False,True):
        z=[F(0),F(0)]
        for ws,c in raw_test_seeds(top):
            x=component(tuple(ws));z=[a+c*b for a,b in zip(z,x)]
        out.append(z)
    return out
def stripped(left,right):
    ll,ls,ts=left;rr,lr,tr=right;colors=[]
    for b in (0,1):
        d={}
        for w in TYPES[b]:
            occ=[0,0,1]+[int(w>>i&1) for i in range(4)]
            a=[occ[k] for k in ll[:-1]];q=2-sum(a)
            if q not in (0,1):continue
            g=[1-q]+[occ[k] for k in rr[1:]]
            if sum(g)!=2+b:continue
            sign=(-1)**sum(i>j for i in ll[:-1] if occ[i] for j in rr[1:] if occ[j])
            d[w]=sign*tuplepol((ll,ls,ts),a+[q],b)*tuplepol((rr,lr,tr),g,b)
        colors.append(d)
    cay=evalrow('low',*colors)/3
    occ=[0,0,1,0,1,1,1]
    a=[occ[k] for k in ll[:-1]];q=2-sum(a)
    g=[1-q]+[occ[k] for k in rr[1:]]
    assert q in (0,1) and sum(g)==3
    pure=(tuplepol((ll,ls,ts),a+[q],1)*tuplepol((rr,lr,tr),g,1))**8*T.m.f4(ts,ls,1)*T.m.f5(tr,lr,2)
    return cay,pure
def main():
    controls();records=[]
    for side,fi,sc in [((0,3,4),0,[2,3,4,7]),((2,3,4),1,[3,2,-2,5]),((1,3,6),0,[-2,4,5,7])]:
        lr=frame(side,fi,sc);raw=legsbody(*lr);a,b=stripped(*lr)
        assert a and b and raw[0][0] and raw[1][1],(side,a,b,raw)
        vals=[F(raw[0][0])/a,F(raw[1][1])/b]
        records.append(dict(side=side,flag=fi,raw_middle_over_stripped=str(vals[0]),
            raw_extreme_over_stripped=str(vals[1]),relative=str(vals[1]/vals[0])))
    assert len({r['relative'] for r in records})==1
    return records
if __name__=='__main__':print(json.dumps(main(),indent=2))

