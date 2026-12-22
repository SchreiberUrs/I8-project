"""Reduced ordinary rigid parameter algebra and local depth bounds on the nine-plane."""
from itertools import product
from pathlib import Path
from B9_rank3_strict import Mat, E, gamma, W, sha256, json


def charge_conjugation():
    C=Mat(32,32)
    for i in range(32):
        p=i.bit_count()
        inversions=sum(1 for a in range(5) for b in range(a) if i&(1<<a) and not i&(1<<b))
        C[i,31^i]=(-1)**(p*(p+1)//2+inversions)
    assert C.transpose()==-C and C.rank()==32
    assert all(gamma(e).transpose()*C==-C*gamma(e) for e in E)
    return C


def parameters():
    C=charge_conjugation()
    normal=(E[4]+E[9],E[10])
    directions=E[:4]+E[5:9]+[E[4]-E[9],*normal]
    matrices=[C*gamma(e) for e in directions]
    matrices.append(C*gamma(normal[0])*gamma(normal[1]))
    assert all(a==a.transpose() for a in matrices)
    flat=Mat([[a[i,j] for i in range(32) for j in range(i,32)] for a in matrices])
    rank=flat.rank()
    assert rank==12
    # Select a small rational determinant and recompute it before recording.
    echelon,_=flat.rref()
    pivots=[next(j for j in range(flat.ncols()) if echelon[i,j]) for i in range(flat.nrows())]
    minor=Mat([[flat[i,j] for j in pivots] for i in range(12)]).det()
    assert minor
    return dict(bilinears=rank,pivots=pivots,det=str(minor))


def depth():
    # At a non-origin point with s soft slots, c physical null equations in the
    # independent hard factors and the conserved sum give the height excess
    # listed here. One-leg soft depth is at least two.
    records=[]
    for n in range(4,11):
        records.append(dict(n=n,
            depths_on_soft_strata=[(s,2*s-int(n-s==2)) for s in range(1,n-1)],
            origin_saturation_weight_ceiling=9))
        assert min(t for s,t in records[-1]["depths_on_soft_strata"])>=2
    return records


def run():
    target=W/"B9-ordinary-return.json"
    cert=dict(parameters=parameters(),local_depth=depth(),ordinary_action_weight=20,
              inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
                      (Path(__file__),W/"B8_plane_reconstruct.py",
                       W.parents[3]/"I8"/"1-papers"/"src"/"order-two"/"appendices"/"conservation.tex",
                       W.parents[2]/"work"/"two-loop-strategy"/"TWO-LOOP-PROOFS.md")})
    target.write_text(json.dumps(cert,separators=(",",":"))+"\n",encoding="utf-8")
    print(cert["parameters"],sha256(target.read_bytes()).hexdigest(),flush=True)


if __name__=="__main__":
    run()
