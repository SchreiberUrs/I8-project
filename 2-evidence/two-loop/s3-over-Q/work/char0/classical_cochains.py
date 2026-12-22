"""Private seven-current archive, exact rational identification and packed orbit sums."""
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import hashlib,json,math,os,struct,zipfile
import numpy as np

AREA=Path(__file__).resolve().parent
WORK=AREA.parent
ARCH=WORK/'two-loop/chi9-seven/work/ward-655f635d69f44225b95832ae23ad9794/certificates/20261116T141606Z-seven-current.zip'
BASE='work/second-night/'
RUN=AREA/'classical-work'
def guard():
    assert os.getpriority(os.PRIO_PROCESS,0)==19 and len(os.sched_getaffinity(0))==1
    if (AREA/'inbox/STOP').exists():
        raise SystemExit('controller STOP')
def sha(b):return hashlib.sha256(b).hexdigest()
def load(z,n):return json.loads(z.read(BASE+n))
def save(path,obj):
    data=(json.dumps(obj,indent=1)+'\n').encode()
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_bytes(data);os.replace(tmp,path)
def minor(m,p=1009):
    a=np.array([[int(x)%p for x in row] for row in m],dtype=np.int64)
    labels=list(range(len(a)));det=1
    for j in range(a.shape[1]):
        nz=np.flatnonzero(a[j:,j]);assert len(nz)
        i=j+int(nz[0]);a[[i,j]]=a[[j,i]];labels[i],labels[j]=labels[j],labels[i]
        pivot=int(a[j,j]);det=det*pivot%p
        factor=a[j+1:,j:j+1]*pow(pivot,-1,p)%p
        a[j+1:,j+1:]=(a[j+1:,j+1:]-factor*a[j,j+1:])%p
    return det,labels[:a.shape[1]]
def certify():
    guard()
    from classical_five import certificate
    five=certificate()
    assert [five[b]['sign'] for b in (1,3,5)]==[1,1,1]
    with zipfile.ZipFile(ARCH) as z:
        manifest=z.read('SHA256SUMS').decode('utf-8-sig').splitlines()
        for ln in manifest:
            h,n=ln.split(maxsplit=1);assert sha(z.read(n.strip().lstrip('*')))==h
        table=load(z,'v2-coefficients.json')
        prev=None;results={}
        for b,rows,n,witness in [(1,97,67,917),(3,615,585,321),(5,527,497,500),(7,60,31,870)]:
            guard()
            q=table[str(b)];num=q['numerator'];den=q['denominator']
            assert den>0 and len(num)==n and q['graphs']==load(z,f'basis-7-{b}-29.json')['graphs']
            if b==1:
                block=load(z,'seven-binary-exact.json');a=block['matrix'];rhs=block['rhs'];prevden=1
            else:
                a=load(z,f'ward-upper-{b}-0-0-{rows}.json')
                lower=load(z,f'ward-lower-{b}-0-0-{rows}.json')
                rhs=[sum(c*y for c,y in zip(r,prev)) for r in lower]
            assert len(a)==len(rhs)==rows and all(len(r)==n for r in a)
            assert all(sum(c*y for c,y in zip(row,num))*prevden==den*rt for row,rt in zip(a,rhs))
            det,idx=minor(a);assert det==witness
            if b==1:assert idx==block['indices']
            entry=dict(equations=rows,coordinates=n,minor_prime=1009,minor=det,minor_rows=idx,
                       denominator=den,numerator=num,nonzero=sum(bool(x) for x in num),
                       graphs=q['graphs'],packed_word_sha256=sha(z.read(BASE+f'basis-7-{b}-29.bin')))
            if b in (5,7):
                d=WORK.parent/'loop/two-loop-B/work/B9-mixed-native'
                raw=list(map(int,(d/f'd9-physical-coefficients-{b}.txt').read_text().split()))
                phase=1 if b==5 else -1
                assert len(raw)==n+1 and all(x*raw[0]==phase*y*den for x,y in zip(num,raw[1:]))
                assert sha((d/f'd9-physical-words-{b}.bin').read_bytes())==entry['packed_word_sha256']
                entry['relative_to_D9']=phase
            results[b]=entry;prev=num;prevden=den
            print('Q seven-block',b,'rows',rows,'minor',det,flush=True)
    save(AREA/'outbox/CLASSICAL-COCHAINS.json',dict(archive_sha256=sha(ARCH.read_bytes()),quintic=five,
            seven=results,normalization='determinant quintic, delta_V c7 + B(c5,c5) = 0, adjacent twisted Ward upper = lower'))
if __name__=='__main__':certify()
