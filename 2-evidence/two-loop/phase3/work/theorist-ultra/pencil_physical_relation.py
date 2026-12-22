"""Recover one comparison column relation on unrestricted mixed and rank-three closed physical jets."""
from proper_binary import generic,proper
from clebsch_fourier_exact import system,flint_types
from clebsch_exact_detector import input_columns
from clebsch_upper_projection import np,pivots,hc
from clebsch_jet_probe import source_graphs
from fractions import Fraction as Q
from math import lcm,gcd
from hashlib import sha256
from time import monotonic
import json,sys
FIVE='--five' in sys.argv
OUT=hc.HERE/('pencil-and-five-physical-relation.json' if FIVE else 'pencil-physical-relation.json')
def run(n,save):
    out=[];st=monotonic()
    for kind,N in (('mixed',n),('rank3',72)):
        for i in range(0,N,16):
            R=generic(min(16,N-i),i,kind);m=max(int(abs(z).max()) for z in R)
            # In these ensembles m<=4. Sharper contraction bound uses skew tensors, but the naive count suffices.
            assert 6*31*4**12*m**8<2**53 and 6*sum(map(abs,source_graphs()[1]))*4**12*m**8<2**53
            a=proper(R,0);z=proper(R,1009) if not i else None
            if z is not None:assert np.array_equal(a%1009,z)
            out.append(a.astype(object))
    if FIVE:
        other=np.load(hc.HERE/'five-wave-protected-exact.npz')
        out.append(np.column_stack((other['binary'],other['source80'])).astype(object))
    A=np.vstack(out);T=system(A[:,:-1],A[:,-1]);M=np.asarray(T%1009,np.int64);cols=pivots(M[:,:-1],1009)[0];rows=pivots(M[:,cols].T,1009)[0]
    Z,R=flint_types();v=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[r,-1])] for r in rows])),algorithm='dixon')
    num,de=v.numer_denom();w=[int(num[i,0]) for i in range(len(cols))];de=int(de)
    assert all(sum(x*r[j] for j,x in zip(cols,w))==de*r[-1] for r in T)
    x=[0]*375
    for j,c in zip(cols,w):x[j]=c
    J,ds=input_columns();U=[[Q(t) for t in row] for row in hc.archive(hc.DUAL,'d2-section-columns.json')['primitive_constraint_columns']]
    for j in range(11):x[364+j]*=lcm(ds[j],*(r[j].denominator for r in U))//ds[j]
    co=list(map(int,J[:,:-1]@np.array(x,dtype=object)));g=gcd(de,*co)
    co=[v//g for v in co];src=de//g
    assert np.array_equal(A[:,:-1]@np.array(co,dtype=object),src*A[:,-1])
    obj=dict(five_mode_coefficients=160 if FIVE else 0,mixed_samples=n,rank_three_samples=72,rank_mod_1009=len(rows),columns=cols,coefficients=list(map(str,w)),denominator=str(de),raw_binary_coefficients=list(map(str,co)),source80_factor=str(src),auxiliary_verified=42,pinned={p.name:v for p,v in hc.PINS.items()})
    if save:OUT.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')
    print('pencil physical relation',len(rows),sum(bool(v) for v in co),'raw nonzeros','largest digits',max(len(str(abs(v))) for v in co),'source80 factor',src,'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)
