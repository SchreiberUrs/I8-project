"""Build fixed primitive rational-detector covectors and verify the bounds at the frozen inputs."""
import gzip
import hashlib
import json
import math
import os
from fractions import Fraction as F
from pathlib import Path
import numpy as np

area = Path(__file__).resolve().parent
work = area.parent
assert not (area/'inbox/STOP').exists()
assert os.getpriority(os.PRIO_PROCESS,0)==19 and len(os.sched_getaffinity(0))==1
bdir = work/'strategy/agent-B'
package = bdir/'stages/package-v1.1'
ellpath = work.parent/'archive/Codex/I8-allorder/night-rank4/morning-affine-tests.json.gz'
upath = bdir/'checks/fixture-detector.json'
ppath = work/'audit-twisted/replay/d9/d9-mixed-result.json'
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def primitive(v):
    g = math.gcd(*v)
    assert g
    return [x//g for x in v]
def rank(mat,p):
    a = mat.copy()%p
    r=0
    for j in range(a.shape[1]):
        cand=np.flatnonzero(a[r:,j])
        if len(cand)==0:
            continue
        i=r+int(cand[0])
        a[[r,i]]=a[[i,r]]
        a[r]=a[r]*pow(int(a[r,j]),-1,p)%p
        a[r+1:]=(a[r+1:]-a[r+1:,j,None]*a[r])%p
        r+=1
        if r==len(a):
            break
    return r

ell = [[int(x) for x in r['coeff']] for r in json.loads(gzip.decompress(ellpath.read_bytes()))['rows']]
u = json.loads(upath.read_text())
pcol = list(map(F,json.loads(ppath.read_text())['physical_rows']))
p10 = [int(10*x) for x in pcol]
assert all(F(y,10)==x for x,y in zip(pcol,p10))
assert (len(ell),len(ell[0]),len(p10))==(42,262,262)
ellP = [dot(r,p10) for r in ell]
ns=[]
for ue,ui,want in zip(u['u_basis_exact'],u['u_basis_primitive'],u['values_on_P']):
    ur = list(map(F,ue))
    ui = list(map(int,ui))
    assert dot(ur,ellP)/10==F(want)
    j = next(i for i in range(42) if ur[i])
    assert all(x*ur[j]==y*ui[j] for x,y in zip(ui,ur))
    ns.append(primitive([dot(ui,c) for c in zip(*ell)]))
assert len(ns)==32
vs=[dot(n,p10) for n in ns]
lens=[sum(map(abs,n)) for n in ns]
assert all(vs)
for prime in (67108859,67108837,67108819):
    z=np.load(package/f'detector_{prime}.npz')
    n=np.array([[x%prime for x in row] for row in ns],dtype=np.int64)
    assert rank(n,prime)==32 and not (n@z['M'] % prime).any()
    assert np.array_equal(((n@z['P'])%prime)*10%prime, np.array([x%prime for x in vs]))
    print('frozen detector verified',prime)
D=124472673187223961600000
B=144720513391525141272098817599078400000
j=min(range(32),key=lambda i:max(B*lens[i],(D//10)*abs(vs[i])))
print('pivot zero-based',j)
print('max l1 N (bits)', max(lens).bit_length(),'pivot N bits',lens[j].bit_length())
print('NP10 max abs bits',max(map(abs,vs)).bit_length(),'pivot abs bits',abs(vs[j]).bit_length())
print('max scaled NA bits', (B*max(lens)).bit_length())
print('c numerator/denominator limits (bits)',(B*lens[j]).bit_length(),((D//10)*abs(vs[j])).bit_length())
conds=[]
for i in range(32):
    if i!=j:
        g=math.gcd(vs[j],vs[i])
        r=primitive([(vs[j]//g)*x-(vs[i]//g)*y for x,y in zip(ns[i],ns[j])])
        assert dot(r,p10)==0
        conds.append(B*sum(map(abs,r)))
print('condition max bits',max(conds).bit_length(), 'per-condition bits', [x.bit_length() for x in conds])
print('file digests',[(p.name,digest(p)) for p in (ellpath,upath,ppath,package/'released_tests.npy')])

# The following reads saved residues only, after the basis and bounds have been computed.
read_path=work/'s3-run/results/s3_result.json'
read=json.loads(read_path.read_text())
prime=read['prime']
assert read['complete'] and prime==67108859
shapes=['166','256','346','355','445']
assert set(read['per_shape'])==set(shapes)
arr=np.array([read['per_shape'][sh] for sh in shapes],dtype=np.int64)
assert arr.shape==(5,2,262) and not ((arr[:,0]+arr[:,1])%prime).any()
ar=(arr[:,1].sum(axis=0)-arr[:,0].sum(axis=0))%prime
nr=np.array([[x%prime for x in r] for r in ns],dtype=np.int64)
assert not (((nr@ar%prime)*640 - 9*np.array([x%prime for x in vs]))%prime).any()
print('p1 raw orientation cancellation by shape and registered projection: pass')
print('p1 raw unprojected entries matching the target',int(np.sum((ar*640-9*np.array(p10))%prime==0)))
source=json.loads((bdir/'stages/pi1/third-order-source-262.json').read_text())
cp=source['prime']
assert cp==2147483629 and sorted(row[0] for row in source['rows'])==list(range(262))
for idx,rel,one,two,t1,t2 in source['rows']:
    reduced=p10[idx]*pow(10,-1,cp)%cp
    assert rel==reduced and (one+4*rel)%cp==0 and (two-4*rel)%cp==0
    assert t1==t2==[-2*rel%cp,2*rel%cp]
print('classical one-prime record: 262/262 rows, both orientations and both terms')

def centered_read(rows, limit, common):
    """Recover one orientation's scaled raw integer rows from complete collections."""
    residues, modulus = [0]*262, 1
    for prime, values in sorted(rows.items()):
        step = pow(modulus, -1, prime)
        residues = [a + modulus*((common*b-a)*step % prime) for a,b in zip(residues,values)]
        modulus *= prime
    if modulus <= 2*limit:
        raise ValueError(f"insufficient prime product {modulus}, need greater than {2*limit}")
    ans = [v if 2*v <= modulus else v-modulus for v in residues]
    if max(map(abs,ans)) > limit:
        raise ValueError("centered row violates proved bound")
    return ans

def exact_read(mode, paths):
    """The controller must verify the input manifests and unit coverage separately."""
    common=15559084148402995200000
    limits=[91471356191601693609471889322803200000,53249157199923447662626928276275200000]
    by=[{},{}]
    for path in paths:
        doc=json.loads(Path(path).read_text())
        p=doc['prime']
        assert type(p) is int and 2**25<p<2**26 and all(p%x for x in range(2,math.isqrt(p)+1))
        assert doc['mode']=='s3' and doc['complete'] is True and set(doc['per_shape'])==set(shapes)
        version=doc['package_version']
        assert version in ('1.0','1.1')
        if version=='1.0':
            assert p==67108859 and doc.get('orientations',[1,2])==[1,2]
        ori=[1,2] if version=='1.0' else doc['orientations']
        assert ori in ([1],[2],[1,2])
        for sh in shapes:
            pair=doc['per_shape'][sh]
            assert len(pair)==2
            for i,z in enumerate(pair):
                assert len(z)==262 and all(type(x) is int and 0<=x<p for x in z)
                assert i+1 in ori or not any(z)
        for o in ori:
            v=[sum(t)%p for t in zip(*(doc['per_shape'][s][o-1] for s in shapes))]
            if p in by[o-1] and by[o-1][p]!=v:
                raise ValueError("conflicting duplicate orientation at a prime")
            by[o-1][p]=v
    needed=(0,1) if mode=='full' else (1,)
    errors=[]
    for o in needed:
        m=math.prod(by[o])
        if m<=2*limits[o]:
            errors.append(f"orientation {o+1}: {len(by[o])} distinct primes, product {m} <= {2*limits[o]}")
    if errors:
        raise ValueError("insufficient coverage: "+", ".join(errors))
    x2=centered_read(by[1],limits[1],common)
    if mode=='full':
        x1=centered_read(by[0],limits[0],common)
        a=[y-x for x,y in zip(x1,x2)]
        d=8*common
        print('exact projected even-orientation sum zero',all(dot(n,[x+y for x,y in zip(x1,x2)])==0 for n in ns))
    else:
        a=x2
        d=4*common
    na=[dot(n,a) for n in ns]
    c=F(10*na[j],d*vs[j])
    bad=[i for i in range(32) if vs[j]*na[i]!=vs[i]*na[j]]
    print('exact registered read',mode,'failing proportionality rows',bad)
    if not bad:
        print('exact coefficient',c,'matches 9/512',c==F(9,512))
    return not bad and c==F(9,512)

if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        if len(sys.argv)<3 or sys.argv[1] not in ('full','orientation2'):
            raise SystemExit('usage: check_projection.py [full|orientation2 collected.json ...]')
        try:
            answer=exact_read(sys.argv[1],sys.argv[2:])
        except ValueError as err:
            raise SystemExit(str(err))
        raise SystemExit(0 if answer else 1)
