"""Separate centered nine-leg geometries by degree-zero symmetric Plucker invariants.
The binary is recomputed on each distinguished orbit, using the ordinary cubic
spin contractions and exactly the same 787 graph polynomials as the release.
"""
from A0012_graph_adjoint import *
from A0012_nine_plane import hdata,add,scale,dot
from itertools import combinations
from collections import Counter
from math import gcd
import struct
ARCH=Path(__file__).resolve().parents[3]/'vendor/Codex/I8-allorder'
def classify():
    h,_,_=hdata();sets=[];indices=[];lab=[]
    for i,j in combinations(range(8),2):
        rest=[tuple(h[k]) for k in range(8) if k not in (i,j)]
        for k,v in enumerate((add(h[i],h[j]),tuple(h[i]),tuple(h[j]))):
            # The last charged pair can be sheared to +e5 and -K-e5.
            hs=rest+[v,(0,0,0,0,1)];hs.append(scale(-1,add(*hs)))
            minors=tuple(sorted(int(fmpz_mat([hs[a] for a in I]).det())**2 for I in combinations(range(9),5)))
            g=gcd(*minors);assert g
            tag=tuple(d//g for d in minors)
            if tag not in sets:sets.append(tag)
            indices.append(sets.index(tag));lab.append((i,j,k))
    for d in range(2,20):
        w=[Fraction(sum(t**d for t in r),sum(r)**d) for r in sets]
        if len(set(w))==len(w):break
    else:raise ArithmeticError('choose several symmetric moments')
    return sets,indices,lab,d,w
def prepare():
    sets,ids,lab,d,w=classify();raw=TRACK/'work/A0012-orbit-ids.bin'
    raw.write_bytes(struct.pack('<'+'i'*(1+len(ids)),len(sets),*ids))
    p=CERT/'order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip'
    with ZipFile(p) as z:s=z.read('D9Upper.cs').decode()
    s=s.replace('public class D9Upper','public class A0012OrbitUpper').replace('static int[][] graphs;','static int[][] graphs; static int[] ids; static int groups;')
    s=s.replace('var ans=new[]{new long[graphs.Length],new long[graphs.Length]};',
        'var ans=Enumerable.Range(0,groups).Select(u=>new long[graphs.Length]).ToArray(); int pos=0;')
    s=s.replace('int nn=f.nn[p,q],cm=f.cm[p,q];','int nx=ids[pos++],ny=ids[pos++],nz=ids[pos++]; int nn=f.nn[p,q],cm=f.cm[p,q];')
    s=s.replace('ans[0][g]+=x*nn;ans[1][g]-=(y+z)*cm;','ans[nx][g]+=x*nn;ans[ny][g]-=y*cm;ans[nz][g]-=z*cm;')
    s=s.replace('Permute(new int[6],0,0);','using(var ix=new BinaryReader(File.OpenRead(args[4]))){groups=ix.ReadInt32();ids=Enumerable.Range(0,84).Select(a=>ix.ReadInt32()).ToArray();} Permute(new int[6],0,0);')
    s=s.replace('MaxDegreeOfParallelism=6','MaxDegreeOfParallelism=1')
    assert 'ans[ny][g]' in s and 'groups=ix.ReadInt32()' in s
    (TRACK/'work/A0012OrbitUpper.cs').write_text(s,encoding='utf-8')
    print(json.dumps(dict(groups=len(sets),labels=lab,classes=ids,counts=dict(Counter(ids)),invariant_power=d,invariant_values=list(map(str,w)),cubic_archive=digest(p)),indent=2))
def contract():
    from flint import nmod_mat
    from A0012_nine_plane import qmatrix
    p=65537
    root=ARCH/'night-rank4';z=ARCH/'work/second-night/order3-separation'
    sets,ids,lab,d,w=classify()
    source=TRACK/'work/A0012-orbit-attachments.bin'
    with source.open('rb') as f:
        n,c=struct.unpack('<ii',f.read(8));assert (n,c)==(262,787)
        A=np.fromfile(f,dtype='<i8').reshape((n,len(sets),c))
    true,L=verify_detector_support.primary()
    G=fmpz_mat(A.sum(axis=1).tolist());assert G==fmpz_mat(true['binary_matrix'])
    read=lambda f:json.loads(gzip.decompress(f.read_bytes())) if f.suffix=='.gz' else json.loads(f.read_bytes())
    cert=read(z/'gram-affine-matrix-cert.json');K=fmpz_mat(787,364)
    for i,(idx,(ds,terms)) in enumerate(zip(cert['rem'],cert['rhs'])):
        K[idx,i]=ds
        for j,a in terms:K[cert['cols'][j],i]=-a
    y=read(root/'morning-parent-matrix.json.gz');oe=read(root/'morning-local-separators.json.gz')['parent']
    # Use a prime solely to select a rational full-column detection minor.
    def fmod(T):return nmod_mat([[int(t)%p for t in row] for row in T.tolist()],p)
    oe=nmod_mat([[int(a)%p for a in row] for row in oe],p)
    Y=nmod_mat([[int(a)%p for a in row] for row in y['n']],p)
    comps=fmod(K)*oe.solve(Y)
    expected=read(z/'morning-fixed-matrix.json.gz')
    base=fmod(G)*comps
    tar=nmod_mat([[int(a)%p for a in row] for row in expected['n']],p)*pow(int(expected['den']),-1,p)
    assert base==tar
    def recover(j):
        return nmod_mat((A[:,j,:]%p).tolist(),p)*comps
    groups=[recover(i) for i in range(len(sets))]
    # Exact joint space is the input constraint on the restriction. Different
    # regular rank-five values of the invariant can be independently weighted.
    h=base;selection=[];rk=h.rank()
    for i,T in enumerate(groups):
        before=rk
        if rk==262:break
        h=nmod_mat(np.column_stack((h.tolist(),T.tolist())).tolist(),p);rk=h.rank()
        if rk>before:selection.append([i,before,rk])
    rref,rank=h.rref()
    piv=[next(i for i in range(rref.ncols()) if rref[j,i]) for j in range(rank)]
    if rank==262:
        mat=nmod_mat([[int(h[i,j]) for j in piv] for i in range(262)],p);det=int(mat.det());assert det
    else:det=None
    # Rational single-row test on the published joint reference separately.
    row=fmpz_mat([[int(q) for q in true['raw_integer_covector']]])
    ref=fmpq_mat([[str(q)] for q in true['reference_coordinates']])
    val=[(fmpq_mat(row)*fmpq_mat(fmpz_mat(A[:,j,:].tolist()))*ref)[0,0] for j in range(len(sets))]
    assert not sum(val)
    wr=sum(Fraction(str(v))*u for v,u in zip(val,w))
    print(json.dumps(dict(geometries=len(sets),base_rank=base.rank(),rank_lower=rank,minor_in_p=det,p=p,pivot_column_indices=piv,added_orbit_ranks=selection,
        invariant_power=d,reference_orbit_reads=list(map(str,val)),published_row_on_invariant_times_reference=str(wr),
        data_sha256=digest(source),interpretation='A nonzero full minor rules out every top-row separator on these 262 tests if arbitrary scalar degree-zero, orbit-local regular multipliers of joint tensors are allowed. Polynomial extension remains a separate hypothesis.'),indent=2))
if __name__=='__main__':
    if '--contract' in sys.argv:contract()
    else:prepare()

