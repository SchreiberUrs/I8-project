"""Physical, on-shell CJS equal-time energy residues on two time slicings.

The spatial spin-3/2 projector is built from the canonical one-particle
Hamiltonian, not from a null axial reference. Vertices are the existing
stripped on-shell Pauli matrix elements. No loop integral is evaluated.
"""
from fractions import Fraction as Q
from math import prod
from time import process_time
from pathlib import Path
import json
import numpy as np
import physical_gravitino_cut as f
from flint import fmpz_mat

I=f.EYE
G=f.G
eta=f.SIG


def edge(k,clock):
    assert eta[clock]==-1
    E=k[clock];D=E*E
    assert E and f.dot(k,k)==0
    spatial=tuple(x if i!=clock else 0 for i,x in enumerate(k))
    assert f.dot(spatial,spatial)==D
    L=f.slash(spatial)
    H=-G[clock]@L
    assert np.array_equal(H@H,D*I)
    # Spin pole projector (E+H)/(2E), including the sign of the pole energy.
    phase=E*I+H
    assert np.array_equal(phase@phase,2*E*phase) and np.trace(phase)==32*E
    canonical_spin=-phase@G[clock]
    assert np.array_equal(canonical_spin,f.slash(k))
    gamma=[D*G[a]-spatial[a]*L if a!=clock else np.zeros_like(I) for a in range(11)]
    for ga in gamma:assert np.array_equal(ga@H,H@ga)
    TT=[]
    for a in range(11):
        row=[]
        for b in range(11):
            h=D*eta[a]*int(a==b and a!=clock)-spatial[a]*spatial[b]
            row.append(9*D*h*I-gamma[a]@gamma[b])
        TT.append(row)
    # Spatial TT identities. With spin and mixed vector indices this is an
    # honest projector on the Darboux one-particle phase space at this pole.
    norm=9*D**2
    mixed=f.encode([[eta[b]*TT[a][b]@phase for b in range(11)] for a in range(11)])
    dn=2*E*norm
    assert mixed*mixed==dn*mixed and sum(int(mixed[i,i]) for i in range(352))==128*dn
    # Reattach the ordinary spin conjugation and lower both vector indices.
    n=f.encode([[eta[a]*eta[b]*TT[a][b]@canonical_spin for b in range(11)] for a in range(11)])
    return n,norm,2*E


def run():
    start=process_time()
    ps,ks=f.momenta(f.vector({2:3,7:5}))
    vertices=[f.pauli(p,pol) for p,pol in zip(ps,f.POLS)]
    reference=json.loads((Path(__file__).resolve().parent/'A0003-pentagon.json').read_bytes())
    results=[]
    for clock in (7,5):
        ans=None;den=1;energy=[]
        for k,V in zip(ks,vertices):
            n,norm,twoE=edge(k,clock)
            term=n*V
            ans=term if ans is None else ans*term
            den*=norm;energy.append(twoE)
        invariant=Q(sum(int(ans[i,i]) for i in range(352)),den)
        energy_read=invariant/prod(energy)
        assert str(invariant)==reference['reference_invariance'][0]=='16307453952'
        results.append(dict(clock=clock,signed_twice_energies=energy,
                            raw_energy_pole_trace=str(energy_read),invariant_cut_trace=str(invariant)))
    assert [r['raw_energy_pole_trace'] for r in results]==['509607936/3125','-2097152']
    return dict(rank_on_each_pole=128,projector_idempotences=10,clocks=results,
                common_factors='Pauli vertices, closed Majorana and common measure factors as A3',
                cpu_seconds=round(process_time()-start,3),
                scope='One actual maximal one-loop cut in the matched data, not an equal-time anomaly or a complete one-loop match.')


if __name__=='__main__':print(json.dumps(run(),indent=2))
