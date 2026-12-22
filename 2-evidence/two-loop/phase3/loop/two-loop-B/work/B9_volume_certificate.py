"""Exact-rank lower certificate for the restriction of genuine nine-leg ten-charge volumes."""
from B9_volume_height import W,root,P,graphs,Frame,nm,pivot,np,json,sha256
from pathlib import Path
import struct


def run():
    seed=19173
    fam=[(3,165),(5,80),(7,165)]
    Y=[];G=[];inputs=[]
    f=Frame(9,seed);ranks=[]
    for b,n in fam:
        tag=f'B9-volume-{seed}-{b}-{n}-0'
        fp=root/(tag+'.bin');gp=root/(tag+'.txt');raw=fp.read_bytes()
        assert struct.unpack('<2i',raw[:8])==(n,253)
        a=np.frombuffer(raw[8:],dtype='<u2').astype(np.int64).reshape(n,253)
        rows=[tuple(map(int,s.split())) for s in gp.read_text().splitlines()]
        assert rows==graphs(b,n,451109)
        for g in rows:
            p=g[0];v=8-2*p
            # Check both copies of every marked form momentum (one implicit in F)
            # and every explicit momentum in the single/double volume or vector pairing.
            gauge=list(g[5+2*v:])
            factors=[0,1,2,3,4]+list(g[1:5])+list(g[6:5+2*v:2])+gauge
            # The four-bracket counts its marked form once, each double lists its two marked forms.
            assert min(factors.count(i) for i in range(9))>=2
            assert len(factors)==(33+b)//2
        h,s=f.constraints(a);assert not h.any() and not s.any()
        ranks.append(len(pivot(nm(a.T))[1]))
        Y.extend(a.tolist());G.extend(rows);inputs.extend((fp,gp))
    A=np.asarray(Y,dtype=np.int64);_,pick=pivot(nm(A.T));_,at=pivot(nm(A[pick]))
    det=int(nm(A[pick][:,at]).det())
    assert len(pick)==116 and det==807
    files=inputs+[Path(__file__),W/'B9VolumeHeight.cs',W/'B9_volume_height.py',
                  W/'B9-hard-jet-ceiling.json',W/'B9-ten-universal-recheck.json']
    out=W/'B9-volume-height-certificate.json';out.write_text(json.dumps(dict(
        characteristic_zero_rank=116,minor_mod1009=det,evaluation_seed=seed,families=fam,
        individual_lower_ranks=ranks,rows=pick,cols=at,selected_seeds=[G[j] for j in pick],
        minor=A[pick][:,at].tolist(),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in files}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(ranks,len(pick),det,sha256(out.read_bytes()).hexdigest(),flush=True)


if __name__=='__main__':
    run()

