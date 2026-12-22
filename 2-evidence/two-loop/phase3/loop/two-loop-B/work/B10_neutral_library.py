"""Direction-independent matrix library for every adapted neutral CJS propagator, with an exact exterior-coordinate inverse."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
from struct import pack,unpack,calcsize
from time import perf_counter
import gzip,json
import numpy as np
from B10_neutral_inverse import W,columns,boson,ff,rawN,pmat,slash,fm,fmpq_mat
from B10_canonical_fp import U,V
from B10_flag_packet import ENTRY
from scipy.sparse import csr_matrix
HEADER='<BBBBHHI'
def directions():
    return [V,U]+[tuple(int(i==j) for i in range(11)) for j in range(4)]
def write_op(fam,i,j,k,M,out):
    M=M.tocsr();M.eliminate_zeros();M.sort_indices()
    co=M.tocoo();sw=np.empty(co.nnz,dtype=ENTRY);sw['row']=co.row;sw['col']=co.col;sw['value']=co.data
    out.write(pack(HEADER,fam,i,j,k,M.shape[0],M.shape[1],co.nnz));out.write(sw.tobytes())
    return M.nnz
def receipt():return json.loads((W/'B10-neutral-library.json').read_bytes())
def load_library():
    dp=receipt();tab={};file=W/dp['packet']
    with gzip.open(file,'rb') as f:
        assert f.read(8)==b'B10NEUT1'
        while header:=f.read(calcsize(HEADER)):
            fam,i,j,k,rd,cd,n=unpack(HEADER,header)
            a=np.frombuffer(f.read(n*12),dtype=ENTRY)
            tab[fam,i,j,k]=csr_matrix((a['value'],(a['row'],a['col'])),shape=(rd,cd))
    return dp,tab
def coefficients(dp,F):
    v=[F.get(i,0) for i in dp['blade_pivots']]
    return [sum(Q(a)*z for a,z in zip(r,v)) for r in dp['basis_from_pivots']]
def combination(tab,fam,k,first,second=None):
    n={0:231,1:352,2:32,3:231}[fam]
    if second is None:terms=[(v,tab[fam,i,255,k]) for i,v in enumerate(first) if v]
    else:
        terms=[]
        for i in range(len(first)):
            for j in range(i,len(first)):
                t=first[i]*second[j]+(first[j]*second[i] if i!=j else 0)
                if t:terms.append((t,tab[fam,i,j,255]))
    den=lcm(*(Q(t).denominator for t,z in terms))
    out=csr_matrix((n,n),dtype=np.int64)
    for t,z in terms:
        k=int(den*t)
        assert abs(k)*int(np.max(abs(z.data),initial=0))+int(np.max(abs(out.data),initial=0))<2**62
        out+=k*z
    out.eliminate_zeros()
    return out,den
def main():
    tic=perf_counter();basis=columns();blades=sorted(set().union(*(f.keys() for f in basis)))
    mat=fmpq_mat([[f.get(k,0) for f in basis] for k in blades])
    R,r=mat.transpose().rref();pivs=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(r)];assert r==20
    piv=[blades[i] for i in pivs];square=fmpq_mat([[f.get(k,0) for f in basis] for k in piv])
    vec=directions();K=[rawN(v) for v in vec];S=[slash(v) for v in vec]
    dst=W/'B10-neutral-operator-library.bin.gz';entries=[0]*4;counts=[0]*4
    with dst.open('wb') as raw,gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0,compresslevel=8) as sw:
        sw.write(b'B10NEUT1')
        for i,f in enumerate(basis):
            P=pmat(f);phi=fm(f)
            for k,v in enumerate(vec):
                for family,M in enumerate((boson(f,v),K[k]@P,S[k]@phi)):
                    z=write_op(family,i,255,k,M,sw);entries[family]+=z;counts[family]+=int(bool(z))
        for i,j in combinations_with_replacement(range(20),2):
            z=write_op(3,i,j,255,ff(basis[i],basis[j]),sw);entries[3]+=z;counts[3]+=int(bool(z))
    rec=W/'B10-neutral-library.json';src=(Path(__file__),W/'B10-moving-frame.json',W/'B10_neutral_inverse.py',W/'B10_neutral_transport.py',W/'B10_flag_packet.py')
    rec.write_text(json.dumps(dict(packet=dst.name,packet_sha256=sha256(dst.read_bytes()).hexdigest(),packet_compressed_bytes=dst.stat().st_size,
      basis=[{str(k):int(x) for k,x in f.items()} for f in basis],blade_pivots=piv,
      pivot_determinant=str(square.det()),basis_from_pivots=[[str(x) for x in row] for row in square.inv().tolist()],
      linear_directions=['v','u','e1','e2','e3','e4'],families=['boson_B','RS_N_times_Pauli','FP_slash_p_slash_F','boson_FF'],
      nonzero_matrices=counts,sparse_integer_entries=entries,potential_matrix_slots=[120,120,120,210],
      inputs={s.name:sha256(s.read_bytes()).hexdigest() for s in src}),indent=2)+'\n',encoding='utf-8')
    print(counts,entries,dst.stat().st_size,round(perf_counter()-tic,2),sha256(rec.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

