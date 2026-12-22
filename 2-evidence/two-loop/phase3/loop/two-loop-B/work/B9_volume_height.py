"""Positive SL5 ten-charge volumes carrying an explicit vanishing momentum five-minor."""
from B9_raw_jet import W,root,P,Frame,dettab,edges,environment,nm,pivot,np,fmpz_mat,sha256,json
from pathlib import Path
from itertools import permutations,combinations,product
from functools import cache
from random import Random
import struct,os,subprocess,sys,time

@cache
def graphs(b,size,seed):
    assert b in (3,5,7,9)
    m=9
    v=m-b
    pairs=list(zip(range(v,8,2),range(v+1,8,2)))
    rng=Random(seed)
    unique=set()
    result=[]
    while len(result)<size:
        B=tuple(sorted(rng.sample(range(m),5)))
        S=tuple(sorted([8]+rng.sample(range(8),3)))
        need=[2-int(i>=v)-int(i in B)-int(i in S and i!=8) for i in range(m)]
        # One explicit h at every form; the singleton h is already counted.
        n=v+len(pairs)
        pool=[i for i,q in enumerate(need) for _ in range(max(q,0))]
        if len(pool)>n:
            continue
        pool+=rng.choices(range(m),k=n-len(pool))
        rng.shuffle(pool)
        if any(pool[i]==i for i in range(v)) or any(k in ij for k,ij in zip(pool[v:],pairs)):
            continue
        rel={x:i for i,x in enumerate(B+tuple(i for i in range(9) if i not in B))}
        ed=[(rel[i],rel[pool[i]]) for i in range(v)]
        ds=[(rel[i],rel[j],rel[k]) for (i,j),k in zip(pairs,pool[v:])]
        row=tuple([len(ds),*sorted(rel[x] for x in S),*(x for e in ed for x in e),*(x for d in ds for x in d)])
        if row not in unique:
            unique.add(row);result.append(row)
    return result

def save(f,graphs):
    f.write_text(''.join(' '.join(map(str,row))+'\n' for row in graphs),encoding='ascii')

def frame(seed):
    f=Frame(9,seed)
    fn=root/f'B9-volume-height-{seed}.bin'
    h=np.asarray(f.H);E=list(combinations(range(9),2));B=list(combinations(range(4),2))
    v=np.array([[(h[i,a]*h[j,b]-h[i,b]*h[j,a])%P for a,b in B] for i,j in E],dtype=np.int64)
    # A common reorientation/permutation of all six pure charge parameters changes only overall sign.
    triples=list(combinations(range(36),3));t=v[np.array(triples)]
    C=list(combinations(range(6),3))
    A=[]
    for a,b,c in C:
        det=(t[:,0,a]*(t[:,1,b]*t[:,2,c]-t[:,1,c]*t[:,2,b])
           -t[:,0,b]*(t[:,1,a]*t[:,2,c]-t[:,1,c]*t[:,2,a])
           +t[:,0,c]*(t[:,1,a]*t[:,2,b]-t[:,1,b]*t[:,2,a]))
        A.append(det%P)
    A=np.array(A,dtype=np.int32).T
    dual=np.array([(-1)**sum(x-i for i,x in enumerate(s))*A[:,C.index(tuple(x for x in range(6) if x not in s))] for s in C],dtype=np.int32)
    # Signed exact products of at most twenty residues are within int32.
    with fn.open('wb') as out:
        out.write(f.b.read_bytes())
        for i in range(0,len(triples),96):
            block=(A[i:i+96]@dual)%P
            out.write(np.where(block>P//2,block-P,block).astype('<i2').tobytes())
    return f,fn

def binary():
    src=W/'B9VolumeHeight.cs';dst=root/'B9VolumeHeight.exe'
    if not dst.exists() or dst.stat().st_mtime<src.stat().st_mtime:
        csc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([csc,'/nologo','/optimize+','/out:'+str(dst),str(src)],cwd=root,env=environment(),check=True)
    return dst

def run(seed,size,b,offset):
    sl=graphs(b,size,451109+offset)
    fn=root/f'B9-volume-height-{seed}.bin'
    if fn.exists() and fn.stat().st_size>102000000:
        f=Frame(9,seed)
    else:
        f,fn=frame(seed)
    tag=f'B9-volume-{seed}-{b}-{size}-{offset}'
    gf=root/(tag+'.txt');save(gf,sl)
    vf=root/(tag+'.bin')
    now=time.monotonic()
    subprocess.run([binary(),fn,gf,vf],check=True,cwd=root,env=environment())
    raw=vf.read_bytes();assert struct.unpack('<2i',raw[:8])==(len(sl),253)
    Y=np.frombuffer(raw[8:],dtype='<u2').astype(np.int64).reshape(len(sl),253)
    hard,shear=f.constraints(Y)
    print('rank',len(pivot(nm(Y.T))[1]),'hard',int((hard%P!=0).sum()),'shear',int((shear%P!=0).sum()),'seconds',round(time.monotonic()-now,2),flush=True)
    assert not (hard%P).any() and not (shear%P).any()
    return Y

if __name__=='__main__':
    run(*map(int,sys.argv[1:]))

