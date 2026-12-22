"""Choose a source-normalized upper read supported on archived parent word traces.

Recover its exact action on the 1,394 published nine-leg near-positive volume
preimages through the true 1,383 marked affine observations and eleven
global scalar/section reads. All pivot selections are multiplied back over Q.
"""
from array import array
from functools import reduce
from math import gcd,lcm
from time import perf_counter
from A0012_graph_adjoint import *
from flint import nmod_mat

P=65537
def primitive(v):
    f=[Fraction(q) for q in v]
    den=lcm(*(q.denominator for q in f))
    row=[int(q*den) for q in f]
    g=gcd(*row) or 1
    return [x//g for x in row]
def mod(q):
    v=Fraction(q);return v.numerator%P*pow(v.denominator,-1,P)%P
def rank(rows):
    return nmod_mat([[x%P for x in r] for r in rows],P).rank() if rows else 0
def build(d,L,t,traces):
    words={int(f.name.split('-')[1]):f for f in traces.glob('t-*.txt')}
    missing=set(range(364))-set(words)
    assert all(len(w.read_text().split())==1394 for w in words.values())
    source=[sum(int(x)*int(y) for x,y in zip(r,d["mixed_numerators"])) for r in L]
    section=[primitive([r[j] for r in d['primitive_upper_columns']]) for j in range(11)]
    parents=[primitive([r[j] for r in t['num']]) for j in range(364)]
    zeros=[];keys=[]
    for i,row in enumerate(section):
        if rank(zeros+[row])>len(zeros):
            zeros.append(row);keys.append(('upper',i))
    for j in sorted(range(364),key=lambda i:(i in missing,i),reverse=True):
        row=parents[j]
        if rank(zeros+[row])==len(zeros):continue
        if rank(zeros+[row,source])==len(zeros)+2:
            zeros.append(row);keys.append(('parent',j))
        elif j in missing:raise ArithmeticError('needed unmeasured trace')
    assert len(zeros)==41 and rank(zeros+[source])==42
    mat=fmpq_mat(zeros+[source])
    right=fmpq_mat([[0]]*41+[[d["mixed_denominator"]]])
    u=mat.solve(right,algorithm="dixon").transpose()
    assert u*fmpq_mat([[v] for v in source])==fmpq_mat([[d["mixed_denominator"]]])
    assert not any((u*fmpq_mat(d['primitive_upper_columns'])).entries())
    a=u*fmpq_mat(fmpz_mat(L))
    assert not any((a*fmpq_mat(fmpz_mat(d["relative_columns_numerator"]))).entries())
    w=u*fmpq_mat(fmpz_mat(t['num']))/t['den']
    assert all(w[0,j]==0 for j in missing)
    assert (a*fmpq_mat([[v] for v in d["mixed_numerators"]]))[0,0]==d['mixed_denominator']
    assert (a*fmpq_mat([[v] for v in d["raw_D_reference"]]))[0,0]==0
    return u,a,w,words,keys,len(missing)
def write_coeff(name,obj):
    raw=json.dumps(obj,separators=(',',':')).encode('ascii')
    (TRACK/'work'/name).write_bytes(gzip.compress(raw,mtime=0))
    return hashlib.sha256(raw).hexdigest()
def main():
    start=perf_counter()
    r=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]/'vendor/Codex/I8-allorder'
    traces=r/'work/second-night/cheap-traces'
    d,L=verify_detector_support.primary()
    archive=CERT/'order3-centered-separation/order3-centered-separation.zip'
    nine=CERT/'nine-leg-reference'
    with ZipFile(archive) as z:
        t=loadzip(z,'cheap-parent-covectors.json.gz');local=loadzip(z,'local-data.json.gz')
        cert=loadzip(z,'gram-affine-matrix-cert.json')
    u,a,w,words,keys,missing=build(d,L,t,traces)
    support=[j for j,_ in packed(w)]
    with np.load(r/'night-rank4/gram-common-factor-6.npz') as f:cm=f['mat']
    with np.load(r/'night-rank4/gram-affine-ward-6.npz') as f:wm=f['mat']
    idx=cert['rows'];H=np.vstack((cm,wm))[idx,:]
    delta=a*fmpq_mat(local['binary'])-w*fmpq_mat(local['parent'])
    pivot=cert['cols'];mp=fmpq_mat(H[:,pivot].T.tolist())
    y=mp.solve(fmpq_mat([[delta[0,j]] for j in pivot]),algorithm='dixon').transpose()
    assert y*fmpq_mat(H.tolist())==delta
    meta=json.loads((nine/'selected-system.json').read_bytes())
    current=json.loads((nine/'current.json').read_bytes())
    # Native traces count both suspended spin orientations; -1/8 is the
    # physical, charged-parent trace convention before summing the words.
    T=fmpz_mat([list(map(int,words[j].read_text().split())) for j in support])
    current_n=fmpz_mat([[int(x)] for x in current['nums']])
    check=T*current_n
    for i,j in enumerate(support):
        assert Fraction(-int(check[i,0]),8*int(current['den']))==Fraction(words[j].with_suffix('.q').read_text())
    objective=-fmpq_mat([[w[0,j] for j in support]])*fmpq_mat(T)/8
    mk=nine/'selected-primitive-matrix.i64.gz'
    with gzip.open(mk,'rb') as f:mat=array('q');mat.frombytes(f.read())
    if sys.byteorder!='little':mat.byteswap()
    n=1394
    assert meta['shape']==[n,n] and meta['low']==1383
    Z=fmpz_mat(n,n,list(mat))
    q=ztime=perf_counter()
    # Integer solve with a common RHS denominator avoids growing the
    # rational entries in the 1394-square coefficient matrix.
    on,od=objective.numer_denom()
    dual=fmpq_mat(Z.transpose()).solve(fmpq_mat(on.transpose()),algorithm='dixon').transpose()/od
    ztime=perf_counter()-q
    assert dual*fmpq_mat(Z)==objective
    assert (dual*fmpq_mat([[v] for v in meta['rhs']]))[0,0]==(objective*fmpq_mat(current_n)/int(current['den']))[0,0]
    alpha=[(j,c) for j,c in packed(dual) if j<1383]
    beta=[(j,c) for j,c in packed(dual) if j>=1383]
    coeff=dict(primitive=packed(u),raw_binary=packed(a),parent=packed(w),
        common_or_affine=[(idx[i],c) for i,c in packed(y)],
        affine_preimage=alpha,section_preimage=beta,
        definition="w times physical parent traces = alpha times the 1383 primitive marked rows + beta times 11 primitive scalar/strict-flux rows")
    sha=write_coeff('A0012-soft-adjoint-coefficients.json.gz',coeff)
    print(json.dumps(dict(source_normalized='1',reference='0',relative_and_upper=430,all_local_graph_checks=787,all_preimage_checks=1394,
        raw_support=len(packed(a)),primitive_support=len(packed(u)),parent_support=len(support),unmeasured_parents_killed=missing,
        common_support=sum(idx[i]<len(cm) for i,c in packed(y)),affine_graph_support=sum(idx[i]>=len(cm) for i,c in packed(y)),
        low_soft_support=len(alpha),section_support=len(beta),max_parent=max(support),trace_word_checks=len(support),
        selected_solve_seconds=ztime,total_seconds=perf_counter()-start,pivot_prime=P,
        coefficient_sha256=sha,matrix_hash=digest(mk),design_hash=digest(nine/'selected-system.json'),
        parent_hash=hashlib.sha256(''.join(digest(words[i]) for i in support).encode()).hexdigest(),
        trace_indices=support,selected_constraints=keys,
        scope='pure exact correction to the parent read on this near-positive volume preimage; remaining Ward-gluing and lower tree transfer are separate'),indent=2))
if __name__=="__main__":main()

