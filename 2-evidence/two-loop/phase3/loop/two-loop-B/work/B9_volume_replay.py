"""Rebuild the full-volume rank minor with an independent compound-matrix recursion."""
from B9_volume_height import W,root,P,Frame,nm,np,environment,json,sha256,save
from pathlib import Path
from random import Random
from itertools import combinations,permutations
from fractions import Fraction as Q
import struct,os,subprocess,sys


def wedge(a,b):
    if a&b:return 0
    return (-1)**sum((b&((1<<i)-1)).bit_count() for i in range(8) if a&(1<<i))


def det(rows):
    from B9_raw_jet import fmpz_mat
    return int(fmpz_mat(rows).det())


def clifford(seed):
    rng=Random(seed)
    h=[tuple(rng.randrange(-3,4) for _ in range(4))+(0,) for _ in range(8)]
    h.append(tuple(-sum(v) for v in zip(*h)))
    unit=[tuple(int(i==j) for i in range(5)) for j in range(5)]
    pairs=tuple(combinations(range(4),2))
    pure=[tuple(int(j==i) for j in range(6)) for i in range(6)]
    fields=[]
    def vector(i,b,p):
        return tuple(sum(d*det([unit[a],unit[c],h[i],p,r]) for d,(a,c) in zip(b,pairs) if d) for r in unit)
    def potential(i,b,x):
        out=[0]*5
        for d,(a,c) in zip(b,pairs):
            out[a]+=d*x[c];out[c]-=d*x[a]
        return tuple(out)
    for i in range(9):
        B=pure+[tuple(rng.randrange(-3,4) for _ in range(6)) for _ in range(2)]
        fields.append(({1<<a:vector(i,b,unit[-1]) for a,b in enumerate(B)},{}))
        X,A=fields[-1]
        for a,b in combinations(range(8),2):
            xx=potential(i,B[a],X[1<<b]);A[(1<<a)|(1<<b)]=xx
            yy=potential(i,B[b],X[1<<a])
            # The individual Clifford anticommutator is a multiple of the pure gauge h.
            zz=[u+v for u,v in zip(xx,yy)]
            assert all(zz[r]*h[i][s]==zz[s]*h[i][r] for r,s in combinations(range(5),2))
    def dot(i,j):return {k:sum(a*b for a,b in zip(x,h[j])) for k,x in fields[i][0].items()}
    def prod(a,b):
        out={}
        for i,x in a.items():
            for j,y in b.items():
                sg=wedge(i,j)
                if sg:out[i|j]=out.get(i|j,0)+sg*x*y
        return out
    ratios=set();checks=0
    for i,j,k in combinations(range(9),3):
        lhs={m:det([h[i],v,h[j],unit[4],h[k]])+det([h[i],unit[4],h[j],fields[j][1][m],h[k]])
             for m,v in fields[i][1].items()}
        a=prod(dot(i,j),dot(i,k));b=prod(dot(j,i),dot(j,k))
        rhs={m:a.get(m,0)+b.get(m,0) for m in lhs}
        for m in lhs:
            if rhs[m]:ratios.add(Q(lhs[m],rhs[m]))
            else:assert lhs[m]==0
        checks+=len(lhs)
    assert len(ratios)==1 and abs(next(iter(ratios)))==1
    return dict(seed=seed,components=checks,whole_double_sign=str(next(iter(ratios))))


def run(limit):
    src=W/'B9VolumeReplay.cs';exe=root/'B9VolumeReplay.exe'
    if not exe.exists() or exe.stat().st_mtime<src.stat().st_mtime:
        c=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([c,'/nologo','/optimize+','/out:'+str(exe),str(src)],env=environment(),cwd=root,check=True)
    cert=W/'B9-volume-height-certificate.json';z=json.loads(cert.read_bytes());f=Frame(9,z['evaluation_seed'])
    ff=root/'B9-volume-replay-frame.bin';gg=root/f'B9-volume-replay-{limit}-words.txt';oo=root/f'B9-volume-replay-{limit}-out.bin'
    save(gg,z['selected_seeds'][:limit])
    X=np.einsum('ijk,lj->ilk',f.k.reshape(9,4,23),np.asarray(f.H))%P
    with ff.open('wb') as p:
        for a in (f.H,f.c,[f.n],X):p.write(np.asarray(a,dtype='<i4').tobytes())
    checks=clifford(879003);print('Clifford and exterior',checks,flush=True)
    subprocess.run([exe,ff,gg,oo],env=environment(),cwd=root,check=True)
    raw=oo.read_bytes();assert struct.unpack('<2i',raw[:8])==(limit,253)
    Y=np.frombuffer(raw[8:],dtype='<u2').astype(np.int64).reshape(limit,253)
    A=Y[:,z['cols']];assert A.tolist()==z['minor'][:limit]
    if limit!=116:return
    assert int(nm(A).det())==807
    out=W/'B9-volume-height-recheck.json';out.write_text(json.dumps(dict(
        minor_mod1009=807,independently_rebuilt_entries=int(A.size),full_selected_fibres=sha256(raw).hexdigest(),
        ordered_clifford=checks,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
          (src,Path(__file__),cert,ff,gg)}),separators=(',',':'))+'\n',encoding='utf-8')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)


if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 116)

