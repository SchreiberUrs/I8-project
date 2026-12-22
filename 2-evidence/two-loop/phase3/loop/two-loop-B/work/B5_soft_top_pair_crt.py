"""Lift the postulated two-hard primitive, then check exact covariance and polynomial equality."""
from B5_soft_top_pair_exact import *
from math import isqrt
@cache
def rational(z,M):
    r,s=M,0;u,v=z,1
    while abs(u)>isqrt(M//2):
        q=r//u;r,u=u,r-q*u;s,v=v,s-q*v
    return Fraction(u,v)
def setup_crt(ps=(1000003,1000033,1000037)):
    sets=[np.load(f'B5-soft-pair-coeff-{p}.npz') for p in ps]
    assert all(set(z.files)==set(sets[0].files) for z in sets)
    data=[];den=1
    for n,key in enumerate(families()):
        if f'arr_{n}_0' not in sets[0]:continue
        ob=Product(*key);cols=[]
        for j in range(28):
            k=f'arr_{n}_{j}'
            if k not in sets[0]:cols.append(None);continue
            y=sets[0][k].astype(np.int64);M=ps[0]
            for z,p in zip(sets[1:],ps[1:]):
                y+=M*((z[k].astype(np.int64)-(y%p))*pow(M,-1,p)%p);M*=p
            vals={int(i):rational(int(i),M) for i in np.unique(y)}
            den=lcm(den,*(v.denominator for v in vals.values()))
            cols.append((y,vals))
        data.append((ob,cols))
    print('denominator',den,flush=True)
    assert den<10**15
    out=[]
    for ob,cols in data:
        cc=[]
        for c in cols:
            if c is None:cc.append(None);continue
            y,vals=c;v=np.zeros_like(y)
            for k,s in vals.items():v[y==k]=int(den*s)
            cc.append(v)
        out.append((ob,cc))
    return den,out
def run():
    den,data=setup_crt();verify_tensors(data)
    print('exact equivariance and six-charge type verified',flush=True)
    for b in range(6):
        for c in range(6-b):check_flag(data,den,1,b,c)
    print('full rational identity verified on all 21 flags',flush=True)
if __name__=='__main__':run()
