"""All 66 symmetric-metric directional derivatives of the Pauli frame and an independent trace direction."""
import argparse
from io import BytesIO
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_frame import base,geometry,ETA
from B21_hessian import HS,subsets,metric_column,Z
from B21_fermion import ZERO
from B21_spin_inputs import rows
from B21_mixed_inputs import matrix
from B21_kernels import save
from A0022_boson_tree import trace
from flint import fmpq,fmpq_mat

OUT=WORK/'B21-cubic-frames.bin.gz'


def coordinate_waves():
    result=[]
    for c in json.loads((WORK/'B21-fermion-trees.json').read_bytes())['cases']:
        ws=[]
        for m in range(128):
            z=[0]*352
            for i,v in c['currents'].get(str(m),[]):z[i]=fmpq(v)
            ws.append(fmpq_mat(11,32,z))
        result.append(ws)
    return result


def differential(bg,fr,W,H):
    U=bg.inv;B=fr.B;E=fr.E;dB={};X={};T=[{},{}]
    # External metric variation H is independent of the seven stationary source labels.
    UH=[U[m]*H for m in range(128)]
    for m in range(128):
        ss=subsets(m)
        up=-sum((UH[s]*U[m^s] for s in ss if UH[s] and U[m^s]),start=Z)*ETA
        off=sum((B[s]*dB[m^s]+dB[m^s]*B[s] for s in ss if s and B[s] and dB[m^s]),start=Z)
        dB[m]=(up-off)/2
        X[m]=sum((E[s]*dB[m^s] for s in ss if E[s] and dB[m^s]),start=Z)
        assert trace(X[m])==-trace(UH[m])/2
        assert sum((B[s]*X[m^s] for s in ss if B[s] and X[m^s]),start=Z)==dB[m]
        for j in (0,1):
            T[j][m]=sum((dB[s]*W[j][m^s] for s in ss if dB[s] and W[j][m^s]),start=ZERO)
    return X,T


def main(verify):
    controls();tic=perf_counter();bg=base();fr=geometry(bg);W=coordinate_waves();t0=perf_counter();buf=BytesIO();stats=[]
    for i in range(67):
        controls();H=metric_column(i) if i<66 else ETA
        xx,tt=differential(bg,fr,W,H)
        entries=[matrix(buf,rows(xx[m])) for m in range(128)]
        for j in (0,1):
            for m in range(128):
                wave=tt[j][m]
                matrix(buf,[[(a,z) for a,z in enumerate(wave.entries()) if z]])
        stats.append(sum(entries))
        if i%16==15:print('metric probe',i,'elapsed',round(perf_counter()-t0,2),flush=True)
    raw=buf.getvalue();save(OUT,raw,verify)
    result=dict(payload_SHA256=sha256(raw).hexdigest(),complete_coordinate_generators_nonzeros=stats,
        metric_probe_order=[list(z) for z in HS]+['flat Witt metric'],proper_external_reduction='The coordinate field at mask 127 has no external-leg inverse; lower stationary corrections in its transformed spinor remain.',
        definition='X=B^-1 delta B on every boson subset for each independent symmetric lower metric variation, plus the flat trace direction for the graviton projector. The archive also supplies delta B times both coordinate stationary external spinors. The differentiated square-root metric, reconstructed delta B and independent volume trace agree on all 67 x 128 masks.')
    print(record('cubic-frames',result,verify),flush=True)
    timing('cubic-frames',dict(background_seconds=t0-tic,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
