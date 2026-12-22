"""Compare the three middle-slot hardening kernels on the known minimal 3222 quotient."""
from B5_soft_stable_bose import setup,null,np,rr,mod,Path,P,K0,receipt
from fractions import Fraction as Q
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
def run():
    assert P==1009
    m,sl,H,n=setup(False);X=null(m,sl,H,n,[7])
    swaps=np.load(receipt.with_name('B5-soft-3222-swap.npz'));S,T=swaps['T'],swaps['U']
    saved=json.loads((W/'B7-3222-higher.json').read_bytes())
    L=np.zeros(n,np.int64)
    for d,I,values in saved['-1']['dual_terms']:
        # New slot order [middle0,middle1,high,raised]; older cache order
        # [high,middle0,middle1,raised]. Move the high past the two middles.
        d=tuple(d);u=(d[2],d[0],d[1],d[3])
        if u not in H:continue
        c=values[0]*(-1)**(d[2]*(d[0]+d[1]))
        old=mod('mid',d[3]);new=mod('extra',d[3]);F=old.extract(new.C[-len(old.C):])
        # A dual coordinate in Q_new* projects to Q_old* by F.
        _,ix=m.indices(u,(0,0,0))
        for j in np.flatnonzero(F[:,I[3]]):
            row=ix[(I[2],I[0],I[1],j)]
            L[sl[u]]=(L[sl[u]]+(int(c)%P)*int(F[j,I[3]])*H[u][row])%P
    orbit=np.stack([L@X%P,L@T%P@X%P,L@T%P@S%P@X%P])
    assert np.array_equal(L@S%P@X%P,-orbit[0]%P)
    _,cols,rows=rr(orbit,P);rank=len(cols)
    from flint import nmod_mat
    small=orbit[np.ix_(rows,cols)];det=int(nmod_mat(small.tolist(),P).det());assert rank>=1 and det
    out=dict(prime=P,orbit=orbit.tolist(),rank_lower_bound=rank,pivots=[rows,cols],minor=det,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B7-3222-higher.json',receipt.with_name('B5-soft-3222-swap.npz'),W/'B5_soft_stable_bose.py',W/'B5_soft_stable_swap.py')})
    dest=W/'B7-3222-overlap.json';dest.write_text(json.dumps(out,indent=1)+'\n')
    print('three single hardening rows on minimal 3222',rank,small,flush=True)
if __name__=='__main__':run()
