"""Longitudinal localization of the first four-soft jet. Independent exact ranks."""
import os,subprocess,sys
from pathlib import Path
def case(n):
    from B5_soft_tate_rational import output,configs,multiplicity,weightlist
    dims=[sum(multiplicity(d,a) for d in configs(g) for a in weightlist[g]) for g in (1,2,3)]
    r=[output(i).rank() for i in (1,2)]
    assert (dims,r)==[([40,184,410],[34,149]),([40,188,436],[34,153]),([40,192,462],[34,157])][n]
    print('extra slots',n,'dims',dims,'Q ranks',r,'H',dims[1]-sum(r),flush=True)
def maps():
    from B5_soft_tate_rational import mod,diff,centered,P,msolve,np,nmod_mat
    for d in range(4):
        a,b=mod('extra',d),mod('mid',d)
        L=centered(b.extract(a.C[-len(b.C):]))
        assert np.array_equal(b.C@L,a.C[-len(b.C):])
        assert nmod_mat((L%P).tolist(),P).rank()==L.shape[0]
        if d:
            for f,g in zip(diff('extra',d-1),diff('mid',d-1)):assert np.array_equal(L@centered(f),centered(g)@old)
        old=L
    # Opposite two free tails agree for small k=1. For a fixed nonisotropic
    # test spinor the first contraction on Omega(V) has full seven-dimensional rank.
    f=diff('small',0);A=(f[0]+f[7])%P
    assert nmod_mat(A.tolist(),P).rank()==7
    print('projected quotient kernels d=0,1,2,3: 0,0,7,0; other small-leg generic rank 7',flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:case(int(sys.argv[1]))
    else:
        maps()
        for n in range(3):
            env=os.environ.copy();env['I8_TATE_LEGS']=','.join(['extra']*n+['mid']*(2-n)+['small']*2)
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),str(n)],env=env,check=True)
