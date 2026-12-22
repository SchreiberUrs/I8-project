"""One ordinary pole-free realization in a fixed nine-plane of balanced strict local readings, including proportional longitudinal momenta."""
from charged_killing_born import fields
from hard_centre import HERE,PINS
from itertools import product,combinations
from fractions import Fraction as Q
from random import Random
from hashlib import sha256
from collections import Counter
from functools import cache
from time import monotonic
import numpy as np,json,sys
P=1000003
H=np.array([4,2,2,3],np.int64)
def residue(x):
    x=Q(x);return int(x.numerator)%P*pow(int(x.denominator),-1,P)%P
@cache
def partitions(n):
    # Exactly one representative of each unordered proper split. Both sides contain at least two external labels.
    return np.array([[(m>>j)&1 for j in range(n)] for m in range(1,1<<(n-1)) if 2<=m.bit_count()<=n-2],np.int64)
@cache
def zlist(n,attempt):
    rng=Random(375871+117*n+3721*attempt);first=rng.sample(range(-3048,3049),n-1)
    return tuple(first+[-sum(first)])
def image(A):
    # A sends a horizontal vector forward, leaving the fifth upper component fixed.
    return np.array(A,np.int64).T
def frames(d):
    for i,(g,j) in enumerate(d['support']):
        W=list(fields(d,i));ks=np.array([[residue(x) for x in h[:4]] for h,_ in W],np.int64)
        yield i,ks,d['occupation_tables'][str(g)]
def charts(d,A,only=None):
    T=image(A);e4=np.array([0,0,0,0,1],np.int64)
    for i,K,occ in frames(d):
        if only is not None and i>=only:break
        k=np.column_stack((K@T%P,np.zeros(9,np.int64)))
        for it,t in enumerate(occ):
            t=np.asarray(t,np.int64).ravel();ids=np.repeat(np.arange(9),t)
            for m in [-1]+list(np.flatnonzero(t)):
                sel=ids if m==-1 else np.delete(ids,np.flatnonzero(ids==m)[0])
                base=k[sel];p=np.vstack((base,e4,-e4-base.sum(axis=0)))%P
                yield (i,it,int(m)),p
def chooseA(d):
    # A simple common SL4 shear for the entire finite family.
    for t in range(19):
        a=np.eye(4,dtype=np.int64)
        for i,j,n in ((1,0,1),(2,0,2),(3,2,-1),(0,3,1),(2,1,-2)):
            a[i]+=n*t*a[j]
        ok=True
        for i,K,occ in frames(d):
            h=K@a.T%P;proj=(h*2)[:,1:]%P;s=h.sum(axis=0)
            if not np.all(np.any(proj,axis=1)):ok=False;break
            # Charged terminal to be used for every eligible merger as well as for the ten-wave tuple.
            for t0 in [np.asarray(occ[0]).ravel()]:
                total=t0@h%P
                L=(H-2*(total-h))[:,1:]%P
                if not np.all(np.any(L,axis=1)) or not np.any((H-2*total)[1:]%P):ok=False;break
        if ok:return a.tolist()
    raise ArithmeticError('change common shear')
def design(k):
    x=(2*k[:,:4]-k[:,4,None]*H)%P;v=x[:,1:]
    jj=np.argmax(v!=0,axis=1);inds=np.arange(len(k))
    assert np.all(v[inds,jj]);inv=np.array([pow(int(y),-1,P) for y in v[inds,jj]],np.int64)
    for a in range(len(k)):
        i=int(jj[a])
        for b in range(a+1,len(k)):
            for j in range(3):
                w=np.zeros(3,np.int64);w[j]+=v[a,i];w[i]-=v[a,j];w%=P
                r=int(v[b]@w)%P
                if r:return x,v,jj,inv,a,b,w,pow(r,-1,P)
    raise ArithmeticError('projected hard rank below two')
def realize(k,ref,attempt):
    n=len(k);x,v,jj,iv,a,b,w,ri=ref;z=np.array(zlist(n,attempt),np.int64)
    y=np.zeros((n,3),np.int64);y[np.arange(n),jj]=(-z*z-21*k[:,4]*x[:,0])%P*iv%P
    s=-y.sum(axis=0)%P;u=w*((int(v[b]@s)%P)*ri%P)%P;y[a]+=u;y[b]+=s-u;y%=P
    beta=np.column_stack((21*k[:,4]%P,y));beta=np.column_stack((beta,(-(beta@H)%P)*pow(2,-1,P)%P))
    assert not np.any(beta.sum(axis=0)%P) and not np.any((2*np.sum(k*beta,axis=1)+z*z)%P)
    assert not np.any((beta[:,0]-21*k[:,4])%P) and not np.any((2*beta[:,4]+beta[:,:4]@H)%P)
    cuts=partitions(n)
    return (2*np.sum((cuts@k%P)*(cuts@beta%P),axis=1)+(cuts@z)**2)%P
def exact_sample(k,attempt):
    # Confirm that the selected modular pivots prescribe rational plane-tangent waves.
    km=np.array([[residue(y) for y in row] for row in k],np.int64);_,_,jj,_,a,b,w,_=design(km)
    x=np.array([[2*t-k4*h for t,h in zip(row[:4],H)] for row in k for k4 in [row[4]]],dtype=object)
    v=x[:,1:];i=jj[a];j=next(t for t in range(3) if t!=i and w[t])
    m=len(k);z=np.array(zlist(m,attempt),dtype=object);y=np.full((m,3),Q(0),dtype=object)
    for l,J in enumerate(jj):y[l,J]=Q(-z[l]**2-21*k[l,4]*x[l,0],v[l,J])
    t=np.array([Q(0)]*3);t[j]=v[a,i];t[i]=-v[a,j];s=-y.sum(axis=0);u=t*Q(v[b]@s,v[b]@t);y[a]+=u;y[b]+=s-u
    beta=np.column_stack((21*k[:,4],y));beta=np.column_stack((beta,-(beta@H)/Q(2)))
    assert not np.any(beta.sum(axis=0)) and not np.any(2*np.sum(k*beta,axis=1)+z*z)
    cut=partitions(m);mass=2*np.sum((cut@k)*(cut@beta),axis=1)+(cut@z)**2
    assert np.all(mass!=0) and np.array_equal(np.array([residue(y) for y in mass]),realize(km,design(km),attempt))
    return str(min(map(abs,mass)))
def run(cap=None,save=False):
    f=HERE/'clebsch-regular-detector.json';dg=sha256(f.read_bytes()).hexdigest();assert dg=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e';d=json.loads(f.read_bytes())
    A=chooseA(d);st=monotonic();count=Counter();tries=Counter();exc=[];total=0;sm=None
    for key,k in charts(d,A,cap):
        ref=design(k);n=len(k)
        for attempt in range(48):
            mm=realize(k,ref,attempt)
            if np.all(mm):break
        else:raise ArithmeticError(key)
        count[n]+=1;tries[n,attempt]+=1;total+=len(mm)
        if attempt:exc.append([*key,attempt])
        if sm is None and n==9:
            i,t,m=key;g,_=d['support'][i];mult=np.asarray(d['occupation_tables'][str(g)][t]).ravel();mult[m]-=1
            waves=list(fields(d,i));h=np.array([list(np.array(h[:4],dtype=object)@image(A))+[Q(0)] for (h,c),num in zip(waves,mult) for _ in range(num)],dtype=object)
            e=np.array([Q(0)]*4+[Q(1)]);sm=exact_sample(np.vstack((h,e,-e-h.sum(axis=0))),attempt)
    rec=dict(source_sha256=dg,prime_for_unit_checks=P,common_horizontal_SL4=A,counts=dict(count),regular_proper_subset_masses=total,
        attempts={str(list(key)):v for key,v in sorted(tries.items())},exceptional_attempts=exc,first_nine_rational_min_abs_mass=sm,
        center='Seven or eight neutral strict momenta, upper e4 and -e4-total; apply common SL4 to all horizontals. Normals f4-e0/21 and e4+H/2. Rational pivot indices and nonzero pivots selected by the prime in design().',
        external_normal_z={str((n,a)):list(zlist(n,a)) for n,a in tries},all_masses_nonzero_mod_prime=True)
    if save:(HERE/'balanced-planar-recoil.json').write_text(json.dumps(rec,indent=2)+'\n')
    print('common SL4',A,'chart totals',count,'mass units',total,'attempts',tries,'first exact lower min abs mass',sm,'seconds',round(monotonic()-st,2),flush=True)
if __name__=='__main__':run(next((int(a) for a in sys.argv[1:] if not a.startswith('--')),None),'--save' in sys.argv)

