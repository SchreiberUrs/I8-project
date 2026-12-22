"""Complete principal and zeroth-order ingredients for the physical RS Hessian on all 128 bosonic masks."""
import argparse
from collections import defaultdict
from io import BytesIO
from itertools import combinations
from struct import Struct
from types import SimpleNamespace
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_frame import base,geometry
from B21_hessian import subsets,dual,dualform
from B21_kernels import save
from B21_mixed_inputs import integer,matrix,fixed,INT
from A0022_compiled_maxwell import all_sources
from A0012_physical_kernels import C3,M3,IX3,IX4,pauli_templates,Bblade,csr
from flint import fmpq,fmpq_mat

OUT=WORK/'B21-spin-inputs.bin.gz'


def rows(A):
    return [[(j,A[i,j]) for j in range(A.ncols()) if A[i,j]] for i in range(A.nrows())]


def main(verify):
    controls();tic=perf_counter();bg=base();fr=geometry(bg);frm=perf_counter();buf=BytesIO()
    pack=SimpleNamespace(V=bg.V,X=fr.X);O=[[[] for _ in range(165)] for m in range(128)]
    for i,b in enumerate(M3):
        if i%22==0:controls()
        for m,w in all_sources(pack,dualform({b:fmpq(1)}),127).items():
            O[m][i]=[(IX3[j],v) for j,v in w.items() if v]
    oc=[matrix(buf,x) for x in O];basis=perf_counter()
    for m in range(128):
        left=sum((bg.V[s]*fr.B[m^s].transpose() for s in subsets(m)),start=fmpq_mat(11,11))
        matrix(buf,rows(left))
    D=pauli_templates()[0].tocsr()
    for m in range(128):
        controls();d={}
        for blade,z in fr.flux[m].items():
            fi=IX4[blade];a,b=D.indptr[fi:fi+2]
            for i,w in zip(D.indices[a:b],D.data[a:b]):
                ix=int(i);d[ix]=d.get(ix,0)-int(w)*z/4
        r=[[] for i in range(352)]
        for i,v in d.items():
            if v:r[i//352].append((i%352,v))
        matrix(buf,r)
    nz=[]
    for m in range(128):
        rr=[]
        for j in range(11):
            mat=fr.spin.get((m,dual[j]))
            rr.append(matrix(buf,rows(mat) if mat is not None else [[] for i in range(32)]))
        nz.append(rr)
    for b in M3:
        i,j,z=Bblade(b);fixed(buf,csr(i,j,z,(32,32)))
    doc=json.loads((WORK/'B21-site.json').read_bytes());cw=json.loads((WORK/'B21-fermion-trees.json').read_bytes())
    for m in range(128):
        buf.write(Struct('<11i').pack(*(bg.P[m][dual[i]] for i in range(11))))
    for j in range(2):
        buf.write(Struct('<11i').pack(*doc['momenta'][7+j]))
        for m in range(128):
            d=cw['cases'][j]['currents'].get(str(m),[])
            matrix(buf,[[(i,fmpq(x)) for i,x in d]])
        d=cw['cases'][j]['amputated_eight_label_current'];matrix(buf,[[(i,fmpq(x)) for i,x in d]])
    raw=buf.getvalue();save(OUT,raw,verify)
    result=dict(densitized_third_exterior_power_entries=oc,spin_connection_nonzeros=nz,raw_payload_SHA256=sha256(raw).hexdigest(),
        convention='O3[world blade,flat blade] is the third exterior power of the symmetric inverse vielbein times its volume. Every coefficient of all eleven routed principal matrices is obtained by applying the original Cartesian antisymmetric C-Gamma3 template. Other ingredients are V B-transpose, the canonical -P(F)/4, the eleven flat-raised-coordinate spin connections, all background transfers and the two independently solved stationary wave series.')
    print(record('spin-inputs',result,verify),flush=True)
    timing('spin-inputs',dict(background_and_frame_seconds=frm-tic,three_frame_seconds=basis-frm,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
