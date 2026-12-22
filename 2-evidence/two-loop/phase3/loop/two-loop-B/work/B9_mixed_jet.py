"""Physical five-by-seven reduced binary on Taylor layers of a null four-plane in a null five-plane.
Reads the released graph words. Analytic degree predicts each exact fifth-direction scaling.
"""
from B8_nine_plane_d9 import W,PACK,ZipFile,Q,json,sha256,fmpz_mat
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from math import prod,gcd
from random import Random
import subprocess,struct,os

D=W/'B9-mixed-native'
U=tuple(tuple(int(i==j) for i in range(5)) for j in range(5));ez=U[-1]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def scale(a,k):return tuple(k*x for x in a)
def add(*x):return tuple(map(sum,zip(*x)))
@lru_cache(100000)
def det(a,b,c,d,e):return int(fmpz_mat([a,b,c,d,e]).det())
def primitive(a):
    d=gcd(*a)
    if not d:return (0,)*5,0
    return tuple(x//d for x in a),d
def open5(h,p,odd):
    N=tuple(det(*h,e) for e in U);a=[dot(N,x) for x in p]
    if odd<0:
        return tuple(sum(det(h[i],p[i],h[j],p[j],e)*prod(a[k] for k in range(4) if k not in (i,j)) for i,j in combinations(range(4),2)) for e in U)
    ev=[i for i in range(4) if i!=odd];x=p[odd]
    return tuple(sum((dot(h[j],e)*dot(p[j],x)-dot(h[j],x)*dot(p[j],e))*prod(a[v] for v in ev if v!=j) for j in ev) for e in U)
def channels(h,p,k):
    assert len(h)==10 and add(*h)==(0,)*5 and dot(h[k],p[k])==0
    for I in combinations(range(10),4):
        has=k in I;lead=open5(tuple(h[i] for i in I),tuple(p[i] for i in I),I.index(k) if has else -1)
        if not any(lead):continue
        mh=add(*(h[i] for i in I))
        odd=[] if has else [(mh,lead),(h[k],p[k])]
        even=([(mh,lead)] if has else [])+[(h[i],p[i]) for i in range(10) if i not in I and i!=k]
        sign=(1 if has else -1)*(-1)**((len(even)-1)//2)
        if len(odd)==2 and odd[0]==odd[1]:continue
        assert all(dot(a,b)==0 for a,b in odd)
        coeff=sign;rows=[]
        for v,a in odd+even:
            pol,d=primitive(a);coeff*=d;rows.append((v,pol))
        yield len(even),rows,coeff
def prepare():
    D.mkdir(exist_ok=True)
    with ZipFile(PACK) as z:
        for name in ('D9Eval.cs','d9-physical-words-5.bin','d9-physical-words-7.bin','d9-physical-coefficients-5.txt','d9-physical-coefficients-7.txt'):
            raw=z.read(name)
            if name.endswith('.cs'):raw=raw.replace(b'MaxDegreeOfParallelism=6',b'MaxDegreeOfParallelism=2')
            dest=D/name
            if not dest.exists() or dest.read_bytes()!=raw:dest.write_bytes(raw)
    exe=D/'D9Eval.exe';code=D/'D9Eval.cs'
    if not exe.is_file() or exe.stat().st_mtime<code.stat().st_mtime:
        csc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([csc,'/nologo','/optimize+','/r:System.Numerics.dll','/out:'+str(exe),str(code)],cwd=D,
                       env=dict(os.environ,TMP=str(D),TEMP=str(D)),check=True)
def evaluate(cases):
    prepare();frames={5:{},7:{}};coeff=[]
    for h,p,k in cases:
        c={}
        for n,row,w in channels(h,p,k):
            rr=tuple(row)
            if rr not in frames[n]:frames[n][rr]=len(frames[n])
            j=frames[n][rr];c[n,j]=c.get((n,j),0)+w
        coeff.append(c)
    values={}
    for n,fr in frames.items():
        if not fr:continue
        inp=D/f'inputs-{n}.bin';out=D/f'values-{n}.txt'
        with inp.open('wb') as f:
            f.write(struct.pack('<ii',len(fr),n))
            for rr,j in fr.items():
                flat=[v for h,p in rr for v in h]+[v for h,p in rr for v in p]
                f.write(struct.pack('<71i',j,*flat))
        cfile=D/f'd9-physical-coefficients-{n}.txt'
        subprocess.run([D/'D9Eval.exe',D/f'd9-physical-words-{n}.bin','-',cfile,inp,out,'0'],cwd=D,check=True,
                       env=dict(os.environ,TMP=str(D),TEMP=str(D)),stdout=subprocess.DEVNULL)
        den=int(cfile.read_bytes().splitlines()[0])
        for line in out.read_bytes().splitlines():
            j,w=map(int,line.split());values[n,j]=Q(w,den)
    return [sum((v*values[k] for k,v in c.items()),Q(0)) for c in coeff]
def center(data):
    _,h,a=data['fixtures'][0];h=[tuple(v)+(0,) for v in h];p=[tuple(v)+(0,) for v in a];K=add(*h)
    centers=[]
    for rev in (False,True):
        for j in range(4):
            pp=p+[U[j],add(U[j],scale(ez,-K[j])) if rev else U[j]]
            centers.append((h+[ez,scale(add(K,ez),-1)],pp,8+rev))
    return centers
def sample(seed):
    rng=Random(seed)
    while True:
        h=[tuple(rng.randrange(-1,2) for j in range(4)) for i in range(9)]
        h.append(scale(add(*h),-1))
        if len(set(h))==10 and all(any(x) for x in h) and fmpz_mat(h).rank()==4:break
    c=[rng.randint(-1,1) for i in range(9)];c.append(-sum(c))
    p=[tuple(rng.randint(-2,2) for _ in range(4))+(0,) for i in range(10)]
    j=next(i for i,x in enumerate(h[-1]) if x)
    a=list(scale(p[-1],h[-1][j]));a[j]-=dot(p[-1],h[-1]);p[-1]=tuple(a)
    return h,c,p
def make(h,c,p,r,alpha):
    return ([tuple(a)+(alpha*x,) for a,x in zip(h,c)],p[:r]+[ez]*(9-r)+[p[-1]],9)
def main():
    sep=PACK.parents[2]/'order3-centered-separation/order3-centered-separation.zip'
    with ZipFile(sep) as z:data=json.loads(z.read('compact-fixed-reference-tests.json'))
    c=center(data);x=evaluate(c)
    chk=sum(x[:4])-sum(x[4:])
    assert chk/8==Q(int(data['positive_numerators'][0]),int(data['positive_denominator']))
    print('independent calibration',chk/8,flush=True)
    result=[]
    for seed in [51,67,83]:
        h,t,p=sample(seed);cases=[];keys=[]
        for r in (1,2,3,4):
            for alpha in (0,1,2):
                cases.append(make(h,t,p,r,alpha));keys.append((r,alpha))
        y=dict(zip(keys,evaluate(cases)))
        for r in (1,2,3,4):
            if r<2:assert all(y[r,a]==0 for a in (0,1,2))
            else:
                assert y[r,2]==2**(r-2)*y[r,1]
                assert y[r,0]==(y[r,1] if r==2 else 0)
        result.append(dict(seed=seed,h=h,c=t,polarizations=p,values={str(r):str(y[r,1]) for r in (1,2,3,4)}))
        print(seed,[str(y[r,1]) for r in (1,2,3,4)],flush=True)
    assert any(Q(row['values']['3']) for row in result)
    dest=W/'B9-mixed-jet.json';dest.write_text(json.dumps(dict(rows=result,released_calibration=str(chk/8),
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),PACK,sep)}),separators=(',',':'))+'\n')
    print(sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
