"""Exact quartic polynomial evaluation of the 139-column mixed sextic and its Klein lift."""
from collections import defaultdict, Counter
from functools import cache
from itertools import combinations,combinations_with_replacement,product
from math import gcd,lcm,prod,factorial
import json,sys,time
import numpy as np
import seven_arbitrary_pair as A
Q=A.Q;P=A.P;CH=A.CH;V=A.V;J=V.J;C=J.C;E=J.E
js=tuple(map(int,J.A.js))

def integers(a):
    den=lcm(*(Q(x).denominator for x in a.flat))
    return np.array([int(x*den) for x in a.flat],dtype=object).reshape(a.shape),den

def vectors(L,R,ix):
    Z=np.vstack((L,R[list(ix)]));u=Z[:,::2].T;v=Z[:,1::2].T
    B=u[:,:,None]*v[:,None,:]-v[:,:,None]*u[:,None,:]
    h0=B[:,C.u6[0],C.u6[1]]
    H=(h0@C.hp.reshape(15,-1)).reshape(6,15,15)
    vh=h0@H
    form=np.zeros((6,6),dtype=int);form[:4,:4]=J.K.J4
    z=B[:,None]@form@B[None,:]
    v2=(z+z.swapaxes(0,1))[:,:,C.u6[0],C.u6[1]].reshape(36,15)
    zz=z[:,:,None]@form@B[None,None,:]
    v3=(zz+zz.transpose(2,1,0,3,4))[:,:,:,C.u6[0],C.u6[1]].reshape(216,15)
    return {k:a.flatten() for k,a in zip('TCDE',(vh@h0.T,vh@v2.T,vh@v3.T,v2@H@v2.T))}

def compile_sectors(G):
    L,dl=integers(G[:4]);R,dr=integers(G[4:])
    vb=[vectors(L,R,ix) for ix in E.pairs]
    dd={k:dl**n*dr**2 for k,n in zip('TCDE',(4,6,8,8))}
    moms=[A.D.pp(G[:4],i) for i in range(6)]
    ss=[A.S.pf(x+y) for x in moms for y in moms]
    feats={};reps=[]
    def intern(v):
        v=tuple(v)
        if not any(v):return Q(0),0
        den=lcm(*(Q(x).denominator for x in v));iv=[int(x*den) for x in v]
        n=gcd(*iv)*(1 if next(x for x in iv if x)>0 else -1)
        key=tuple(x//n for x in iv)
        if key not in feats:feats[key]=len(reps);reps.append(key)
        return Q(n,den),feats[key]
    trace=intern(js);sol,_=V.inputs();start=0;allsecs=[]
    @cache
    def lookup(k,i):
        if k=='s':return ss[i],None
        v=[Q(x['T' if k=='raw' else k][i],dd['T' if k=='raw' else k]) for x in vb]
        if k=='T':
            t=sum(x*h for x,h in zip(v,js))/2;v=[x-h*t for x,h in zip(v,js)]
        return intern(v)
    for b,sec in enumerate(J.tables()):
        weights=defaultdict(Q)
        for i,tab in sec:
            coef=-sol[start];start+=1
            if not coef:continue
            # Fuse equivalent labelled Bose terms before expensive scalar products.
            seq=[(k,C.pm(tag)) for k,tag in tab]
            for a in range(720):
                coeff=coef;ids=[]
                for k,vec in seq:
                    scale,j=lookup(k,int(vec[a]));coeff*=scale
                    if not coeff:break
                    if j is not None:ids.append(j)
                if not coeff:continue
                if b in (1,3):
                    pair=[]
                    for f,h in zip(ids[::2],ids[1::2]):
                        if f==h:coeff=0;break
                        if f>h:coeff=-coeff;f,h=h,f
                        pair.append((f,h))
                    key=tuple(sorted(pair))
                else:
                    if b==2:
                        ids.extend([trace[1]]*(4-i));coeff*=trace[0]**(4-i)
                    key=tuple(sorted(ids))
                weights[key]+=coeff
        if b==2:
            for side in J.tri[:10]:
                other=tuple(sorted(set(range(6))-set(side)))
                sides=[[ss[6*i+j] for i,j in combinations(z,2)] for z in (side,other)]
                m=sum(sides[0]);assert m and m==sum(sides[1])
                src=sum(2*prod(v)-m*sum(x*y for x,y in combinations(v,2)) for v in sides)
                for u in (side,other):
                    scale,j=lookup('raw',36*u[0]+6*u[1]+u[2])
                    weights[(j,)*4]-=src/(2*m)*scale**4
        weights={k:v for k,v in weights.items() if v}
        den=lcm(*(x.denominator for x in weights.values()))
        allsecs.append((den,[(k,int(x*den)) for k,x in weights.items()]))
    return reps,allsecs

def wd(x,b):
    c=np.array(x,dtype=np.int64)
    if b==3:c=c@J.K.JR
    mat=C.ext[:,None]@J.K.JR@C.ext[None,:];mat=mat-mat.transpose(1,0,2,3)
    w=c@mat@c;i,j=next((i,j) for i,j in E.pairs+list(combinations(range(6),2)) if w[i,j])
    return tuple(map(int,w[i])),tuple(map(int,w[j])),int(w[i,j])

def sector(b,reps,table):
    den,coeff=table
    if b in (0,4):return {0 if b==0 else 65535:Q(sum(c for k,c in coeff),den)}
    n=6 if b==2 else 4
    @cache
    def values(x):
        return tuple(sum(a*v for a,v in zip(x,r) if a) for r in reps)
    @cache
    def polynomial(point):
        if not any(point):return Q(0)
        g=gcd(*point)
        if g>1:return g**4*polynomial(tuple(h//g for h in point))
        if b==2:
            v=values(point)
            return Q(sum(c*v[i]*v[j]*v[k]*v[l] for (i,j,k,l),c in coeff),den)
        u,v,h=wd(point,b);u,v=values(u),values(v)
        @cache
        def pair(i,j):return u[i]*v[j]-u[j]*v[i]
        return Q(sum(c*pair(*a)*pair(*z) for (a,z),c in coeff),den*h*h)
    # Ordinary monomial coefficients from the fourth mixed forward difference.
    f={}
    for tup in combinations_with_replacement(range(n),4):
        exp=tuple(tup.count(i) for i in range(n));v=Q(0)
        for mask in range(1,16):
            pt=tuple(sum(1 for j in range(4) if mask>>j&1 and tup[j]==i) for i in range(n))
            v+=(-1)**mask.bit_count()*polynomial(pt)
        f[exp]=v/prod(factorial(i) for i in exp)
    if b==2:
        # Fischer lift modulo the decomposable two-form equation, Q=x0*x5-x1*x4+x2*x3.
        def shift(exp,i,j,step):
            z=list(exp);z[i]+=step;z[j]+=step;return tuple(z)
        def lap(poly):
            d=defaultdict(Q)
            for e,v in poly.items():
                for i,s in enumerate((1,-1,1)):
                    j=5-i
                    if e[i]*e[j]:d[shift(e,i,j,-1)]+=s*e[i]*e[j]*v
            return d
        def klein(poly):
            d=defaultdict(Q)
            for e,v in poly.items():
                for i,s in enumerate((1,-1,1)):d[shift(e,i,5-i,1)]+=s*v
            return d
        d=lap(f)
        for e,v in klein(d).items():f[e]-=v/5
        for e,v in klein(klein(lap(d))).items():f[e]+=v/40
        assert not any(lap(f).values())
    masks={1:[1<<i for i in range(4)],2:[(1<<i)|(1<<j) for i,j in E.pairs],3:[15^(1<<i) for i in range(4)]}[b]
    out={}
    for tup in product(range(n),repeat=4):
        exp=tuple(tup.count(i) for i in range(n));c=f[exp]*prod(factorial(i) for i in exp)/24
        if b==3:c*=(-1)**sum(tup)
        if c:out[sum(masks[j]<<(4*i) for i,j in enumerate(tup))]=c
    return out

def physical(G,verbose=False):
    now=time.time();reps,secs=compile_sectors(G);raw={}
    if verbose:print('compiled',len(reps),[len(t) for _,t in secs],round(time.time()-now,1),flush=True)
    for b,t in enumerate(secs):raw.update(sector(b,reps,t))
    physical={}
    for m,x in raw.items():
        k,s=A.A.F.star(m)
        for mk,v in ((m,x),(k,s*x)):
            for n,c in CH.rotation(4,mk).items():CH.add(physical,n,v*c/32)
    return physical

def run(start,stop):
    sys.set_int_max_str_digits(100000)
    p,m,g,h,a,c,d,seed,ms,sl,rng=A.W.line_fixture()
    rows=[A.M.tests(B,rng,3) for B in (p,p,m,m)]
    mod=json.loads((P.root/'seven-ward-line-central-pairs-30011.json').read_text())
    for i in range(start,stop):
        dest=P.root/f'seven-exact-pair-{i:02}.json'
        if dest.exists():continue
        z=-ms[i]/sl[i];l,t=p+z*p@g,m+z*m@h
        rr=[[row+z*row@k for row in us] for us,k in zip(rows,(g,g,h,h))]
        G,yy,scalar=A.prepare(l,t,rr,A.W.cuts[i]);f=physical(G,True)
        val=scalar*CH.read(f,yy,4);assert A.mod(val,30011)==mod['values'][i]
        dest.write_text(json.dumps(dict(index=i,cut=A.W.cuts[i],support=len(f),value=str(val),mod_30011=mod['values'][i])))
        print('exact pair root',i,len(str(val)),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='test':
        g=A.M.S.frame(428);z=json.loads((P.root/'seven-actual-order3-pair-428.json').read_text())['sextic']
        actual=physical(g,True);expected=CH.convert({int(k):Q(x) for k,x in z.items()},4)
        assert expected==actual;print('exact physical sextic checked',len(actual),flush=True)
    else:run(*map(int,sys.argv[1:3]))
