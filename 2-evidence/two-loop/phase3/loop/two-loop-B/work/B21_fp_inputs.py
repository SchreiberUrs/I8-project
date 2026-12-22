"""Dressed directed SUSY-FP C-ghost-ghost endpoint inputs, including the solved two-spinor metric."""
import argparse
from fractions import Fraction as F
from io import BytesIO
from types import SimpleNamespace
from math import gcd,lcm
import numpy as np
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_frame import base,geometry,ETA,Z
from B21_hessian import HS,dual,subsets,dualform
from B21_mixed_inputs import matrix,formdata,fixed,integer,INT
from B21_spin_inputs import rows
from B21_kernels import save,M4
from B21_pair_solve import OUT as T
from B21_cartesian_check import read_chosen
from B21_fp_periods import keys,tensors
from B21_three_periods import dot
from A0012_unmarked_sunset import gamma4
from A0012_physical_kernels import free
from flint import fmpq_mat,fmpq

OUT=WORK/'B21-fp-cubic-inputs.bin.gz'

def geometry_pair(bg,fr):
    currents=read_chosen(T,[1]*256,{2*m for m in range(128)})
    H={}
    for m in range(128):
        den,row=currents[2*m];h=Z+Z
        for i,(a,b) in enumerate(HS):
            z=fmpq(row[0].get(i,0),den);h[a,b]=z;h[b,a]=z
        H[m]=h
    U=bg.inv;B=fr.B;E=fr.E;Uh={};dB={};X={};dE={}
    for m in range(128):
        ss=subsets(m);Uh[m]=sum((U[s]*H[m^s] for s in ss if U[s] and H[m^s]),start=Z)
        dU=-sum((Uh[s]*U[m^s] for s in ss if Uh[s] and U[m^s]),start=Z)
        off=sum((B[s]*dB[m^s]+dB[m^s]*B[s] for s in ss if s and B[s] and dB[m^s]),start=Z)
        dB[m]=(dU*ETA-off)/2
        assert sum((dB[s]*ETA*B[m^s].transpose()+B[s]*ETA*dB[m^s].transpose() for s in ss),start=Z)==dU
        X[m]=sum((E[s]*dB[m^s] for s in ss if E[s] and dB[m^s]),start=Z)
        dE[m]=-sum((X[s]*E[m^s] for s in ss if X[s] and E[m^s]),start=Z)
        assert not sum((dB[s]*E[m^s]+B[s]*dE[m^s] for s in ss),start=Z)
    return X,dB,dE

def write_templates(f):
    gs=[g.toarray().astype(np.int64) for g in free()[1]]
    maps=[np.array([(int(row.nonzero()[0][0]),int(row[row.nonzero()[0][0]])) if row.any() else (0,0) for row in g]) for g in gs]
    def left(v,A):
        ix=maps[v];return ix[:,1,None]*A[ix[:,0],:]
    assert all((np.count_nonzero(g,axis=1)<=1).all() and (np.count_nonzero(g,axis=0)<=1).all() for g in gs)
    count=0
    for m in M4:
        if count%20==0:controls()
        gf=gamma4(m).toarray().astype(np.int64);A=[]
        for a in range(11):
            q=-left(dual[a],gf)
            if m&(1<<a):q+=3*(-1)**((m%(1<<a)).bit_count())*gamma4(m^(1<<a)).toarray()
            A.append(q)
        assert np.array_equal(sum(left(a,A[a]) for a in range(11)),gf)
        for v in range(11):
            for a in range(11):
                z=left(v,A[a]).ravel();i=z.nonzero()[0];f.write(INT.pack(len(i)))
                if len(i):f.write(np.stack([i,z[i]],axis=1).astype('<i4').tobytes())
                count+=len(i)
    for g in free()[1]:fixed(f,g)
    return count

def main(verify):
    tic=perf_counter();controls();bg=base();fr=geometry(bg)
    X,dB,dE=geometry_pair(bg,fr);t0=perf_counter();buf=BytesIO()
    unit=SimpleNamespace(V={m:fmpq(m==0) for m in range(128)})
    Q=formdata(unit,fr)
    sizes=[]
    for m in range(128):
        a=matrix(buf,Q[m]);b=matrix(buf,rows(fr.E[m]));c=matrix(buf,rows(X[m]));d=matrix(buf,rows(dE[m]))
        sizes.append([m,a,b,c,d])
    t1=perf_counter();elements=write_templates(buf);basis=keys();buf.write(INT.pack(len(basis)))
    for ax in basis:
        for i in ax:buf.write(INT.pack(i))
    mom=json.loads((WORK/'B21-site.json').read_bytes())['momenta'];counts=[]
    for m in range(128):
        controls();p=[mom[7][i]+mom[8][i]+sum(mom[j][i] for j in range(7) if m>>j&1) for i in range(11)]
        mass=dot(p,p)
        # The eighth- and ninth-label blocks have vanishing integrated tensors at these transfers.
        assert (mass==0)==(m.bit_count()>=6)
        w=[(a+mass*b)*mass**9 for a,b in (tensors(ax,p) for ax in basis)]
        den=lcm(*(v.denominator for v in w));nums=[int(v*den) for v in w];integer(buf,den)
        for z in nums:integer(buf,z)
        counts.append([m,mass,sum(bool(z) for z in w)])
    raw=buf.getvalue();save(OUT,raw,verify)
    res=dict(raw_SHA256=sha256(raw).hexdigest(),raw_bytes=len(raw),spin_template_nonzero_entries=elements,
        pure_wedge_E_and_paired_X_deltaE_nonzeros=sizes,period_keys=[list(ax) for ax in basis],mass_and_nonzero_weights=counts,
        definition='The paired metric current varies both the exterior fourth power of the inverse vielbein and the conversion at the gamma-trace ghost output. X=E delta B and delta E=-X E are checked against the differentiated inverse metric and B E=1, on all masks. No volume density enters the flat gamma gauge. Endpoint matrices strip the common 1/12. The unit-frame sum of the 121 generator templates equals the rank-four Clifford blade for all 330 input four-forms.')
    print(record('fp-cubic-inputs',res,verify),elements,flush=True)
    timing('fp-cubic-inputs',dict(geometry_seconds=t0-tic,frame_and_wedge_seconds=t1-t0,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

