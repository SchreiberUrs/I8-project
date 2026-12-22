"""Open frame, four-form and Pauli inputs for every dressed form/gravitino switch."""
import argparse
from io import BytesIO
from math import lcm
from struct import Struct
from types import SimpleNamespace
import gzip
from B21_common import WORK,controls,record,timing,sha256,perf_counter,process_time,json
from B21_frame import base,geometry
from B21_hessian import subsets,dual,dualform
from B21_kernels import M4,IDX,EYE,save,dC,free
from B21_fermion import flat,ZERO
from A0022_compiled_maxwell import all_sources
from A0012_physical_kernels import pauli_templates
from flint import fmpq,fmpq_mat
import numpy as np

INT=Struct('<i');TRIPLE=Struct('<iii');IN=WORK/'B21-mixed-inputs.bin.gz'


def integer(out,x):
    x=int(x)
    z=x.to_bytes((x.bit_length()+8)//8,'little',signed=True)
    out.write(INT.pack(len(z)));out.write(z)


def matrix(out,rows):
    den=lcm(*(int(v.q) for row in rows for j,v in row))
    integer(out,den)
    for row in rows:
        out.write(INT.pack(len(row)))
        for j,v in sorted(row):
            assert v
            out.write(INT.pack(j));integer(out,int(v*den))
    return sum(map(len,rows))


def vec(rows):
    return {i:fmpq(v) for i,v in rows}


def formdata(bg,frame):
    pack=SimpleNamespace(V=bg.V,X=frame.X)
    O=[[[] for _ in range(330)] for m in range(128)]
    for j,b in enumerate(M4):
        if j%32==0:controls()
        # all_sources begins by applying the flat metric to its supplied lower indices.
        # Here the incoming virtual field-strength convention already has raised indices.
        vals=all_sources(pack,dualform({b:fmpq(1)}),127)
        for m,row in vals.items():
            O[m][j]=[(IDX[k],v) for k,v in row.items() if v]
    return O


def framed(curr,frame):
    T=[vec(curr['frame_currents'][str(m)]) for m in range(127)]
    val=ZERO+ZERO
    for s in subsets(127):
        if s and frame.B[s]:
            dat=[0]*352
            for i,v in curr['currents'][str(127^s)]:dat[i]=fmpq(v)
            val+=frame.B[s]*fmpq_mat(11,32,dat)
    T.append({i:v for i,v in enumerate(val.entries()) if v})
    return T


def fixed(out,A):
    A=A.tocsr();A.eliminate_zeros()
    out.write(INT.pack(A.shape[0]))
    for i in range(A.shape[0]):
        a,b=A.indptr[i:i+2];out.write(INT.pack(b-a))
        for j,v in zip(A.indices[a:b],A.data[a:b]):out.write(Struct('<ii').pack(int(j),int(v)))


def main(verify):
    controls();tic=perf_counter();buf=BytesIO()
    doc=json.loads((WORK/'B21-site.json').read_bytes())
    currents=json.loads((WORK/'B21-fermion-trees.json').read_bytes())['cases']
    bg=base();frame=geometry(bg);t1=perf_counter()
    O=formdata(bg,frame);t2=perf_counter()
    Bs=[matrix(buf,[[(j,A[i,j]) for j in range(11) if A[i,j]] for i in range(11)]) for A in (frame.B[m] for m in range(128))]
    Os=[matrix(buf,r) for r in O]
    for source in currents:
        for d in framed(source,frame):matrix(buf,[list(d.items())])
    _,fs,aa,bb,vals=pauli_templates()
    order=np.argsort(aa,kind='stable');cfg=np.stack((fs[order],bb[order],vals[order]),axis=1).astype('<i4')
    counts=np.bincount(aa,minlength=352)
    off=0
    for n in counts:
        buf.write(INT.pack(n));buf.write(cfg[off:off+n].tobytes());off+=n
    for i in range(11):fixed(buf,dC(EYE[i]).T)
    for v in flat()[1]:fixed(buf,v)
    fixed(buf,free()[0])
    for m in range(128):
        p=[int(doc['momenta'][7][i])+bg.P[m][dual[i]] for i in range(11)]
        buf.write(Struct('<11i').pack(*p))
    data=buf.getvalue();save(IN,data,verify)
    result=dict(B_nonzeros=Bs,density_times_four_frame_nonzeros=Os,Pauli_template_entries=len(fs),input_payload_SHA256=sha256(data).hexdigest(),
                conventions='Q is the fourth exterior power of the symmetric inverse vielbein; O is (V Q)^t. Two stationary spinor fields T are transformed to tangent index. At mask 127 we set the unamputated resonant coordinate wave to zero and keep its proper subcurrent frame corrections. Data also store the exact real RS numerator, three-form metric, eleven exterior derivatives and all channel momenta.')
    print(record('mixed-inputs',result,verify),flush=True)
    timing('mixed-inputs',dict(background_and_frame_seconds=t1-tic,all_four_form_frames_seconds=t2-t1,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
