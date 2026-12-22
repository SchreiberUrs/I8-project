"""Subset counts, finite calibration ranks and exact integer tensor throughput for a reference execution."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
from time import process_time_ns
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parent
AROOT=ROOT.parents[1]/'two-loop-A'/'work'
LOCAL=ROOT.parents[2]/'work'/'order2-explicit'/'runtime-local'
if LOCAL.is_dir():sys.path.insert(0,str(LOCAL))
try:
    from flint import fmpz_mat
except ImportError:
    fmpz_mat=None


def joins(m,a):
    return sum(comb(m,j)*(2**j-1) for j in range(1,m-a+1))


def closes(m,a):
    return sum(comb(m,j) for j in range(0,m-a+1))


def subset_product(m,a):
    # Solve an exactly factorized inverse in the commuting square-zero external-label algebra.
    allmask=(1<<m)-1
    h=[1]*(allmask+1)
    g=[0]*(allmask+1);g[0]=1
    for s in range(1,allmask+1):
        bit=s&-s
        h[s]=h[s^bit]*(bit.bit_length()+1)
    count=0
    start=process_time_ns()
    for s in range(1,allmask+1):
        if s.bit_count()>m-a:continue
        t=s;v=0
        while t:
            v-=h[t]*g[s^t]
            count+=1
            t=(t-1)&s
        g[s]=v
        assert v==(-1)**s.bit_count()*h[s]
    out=sum(h[allmask^s]*g[s] for s in range(allmask+1) if s.bit_count()<=m-a)
    cpu=process_time_ns()-start
    assert count==joins(m,a)
    assert out==h[allmask]*sum((-1)**j*comb(m,j) for j in range(m-a+1))
    return {'m':m,'minimum_mark_labels':a,'unmarked_subset_joins':count,
            'marked_terminal_contractions':closes(m,a),'verified_integer_terminal':out,'CPU_ns':cpu}


def determinant_mod(mat,p):
    # Row operations at a good prime are used only to certify rational rank lower bounds.
    A=np.asarray(mat,dtype=np.int64).copy()%p
    res=1
    for k in range(len(A)):
        piv=next(i for i in range(k,len(A)) if A[i,k])
        if piv!=k:
            A[[piv,k]]=A[[k,piv]]
            res=-res
        val=int(A[k,k])
        res=(res*val)%p
        c=(A[k+1:,k]*pow(val,-1,p))%p
        A[k+1:,k:]=(A[k+1:,k:]-c[:,None]*A[k,k:])%p
    return res


def rank_receipts():
    ret=[]
    for p in (1009,65537):
        for family in ('curvature-span','forms-extend'):
            name='A0019-'+family+'-'+str(p)
            data=AROOT/(name+'.npz')
            note=json.loads((AROOT/(name+'.json')).read_bytes())
            with np.load(data,allow_pickle=False) as z:
                A=z['matrix'][z['pivot_rows']]
                if 'pivot_columns' in z.files:A=A[:,z['pivot_columns']]
                assert A.shape==(262,262)
                det=determinant_mod(A,p)
            assert det==note['minor'] and det
            ret.append({'family':family,'prime':p,'minor':det,'rational_rank_lower_bound':262,
                        'input_SHA256':sha256(data.read_bytes()).hexdigest()})
    return ret


def dense_payload(n,repeat):
    # Dense bounded integer fixture. 64-bit comparison is certified by n*31^2, before GL lifts.
    rng=np.random.default_rng(9973+n)
    A=rng.integers(-31,32,(n,n),dtype=np.int64); B=rng.integers(-31,32,(n,n),dtype=np.int64)
    want=A@B
    assert n*31**2<2**63
    if fmpz_mat:
        x,y=fmpz_mat(A.tolist()),fmpz_mat(B.tolist())
        backend='FLINT exact fmpz_mat'
    else:
        x,y=A,B
        backend='NumPy int64 with proved no-overflow bound'
    while True:
        start=process_time_ns()
        for _ in range(repeat):z=x*y if fmpz_mat else x@y
        cpu=process_time_ns()-start
        if cpu>=250_000_000:break
        repeat*=max(2,min(32,300_000_000//max(1,cpu)))
    got=np.asarray(z.tolist(),dtype=np.int64)
    assert np.array_equal(got,want)
    return {'dimension':n,'products':repeat,'backend':backend,'CPU_ns_total':cpu,
            'CPU_ns_per_product':cpu//repeat,'stride_contiguous_output_bytes_as_int64':got.nbytes,
            'output_SHA256':sha256(got.astype('<i8').tobytes()).hexdigest()}


def certificate():
    return {'rational_rank_controls':rank_receipts(),
            'subset_kernels':[subset_product(11,3),subset_product(12,3),subset_product(14,0)],
            'additional_join_counts':{'eleven_minimum_two_mark_slots':joins(11,2),
                                     'twelve_unrestricted':joins(12,0),'fourteen_unrestricted':joins(14,0)},
            'tensor_payload_benchmarks':[dense_payload(n,r) for n,r in ((32,200),(66,70),(165,12),(352,3),(583,2))],
            'classical_dense_fourteen_point_KLT':{'basis':factorial(11),'entries':factorial(11)**2,
                                                 'one_8_byte_word_per_entry':8*factorial(11)**2}}


def forecast(spin,bench):
    rows=spin['by_ordinary_valence'][:10]
    weighted=sum(r['all_primary']*(joins(r['ordinary_inputs']+1,3)+joins(r['ordinary_inputs']+2,3)) for r in rows)
    benchmap={z['dimension']:z for z in bench['tensor_payload_benchmarks']}
    def day(joins_total,dim):
        return str(Q(joins_total*benchmap[dim]['CPU_ns_per_product'],86400*10**9))
    return {'reference_primary_readings':sum(r['all_primary'] for r in rows),
            'reference_lower_readings':sum(r['all_primary'] for r in rows[:9]),
            'dense_read_array_bytes_one_8_byte_word_per_primary':8*sum(r['all_primary'] for r in rows),
            'ordinary_plus_extra_soft_reference_subset_joins_all_reads_without_sharing':weighted,
            'one_12_label_165_matrix_payload_CPU_days_at_observed_rate':day(joins(12,3),165),
            'one_12_label_352_matrix_payload_CPU_days_at_observed_rate':day(joins(12,3),352),
            'one_12_label_583_matrix_payload_CPU_days_at_observed_rate':day(joins(12,3),583),
            'reference_all_reads_165_matrix_payload_CPU_days_at_observed_rate':day(weighted,165),
            'reference_all_reads_352_matrix_payload_CPU_days_at_observed_rate':day(weighted,352),
            'reference_all_reads_583_matrix_payload_CPU_days_at_observed_rate':day(weighted,583),
            'complete_dense_583_blocks_for_12_labels_one_8_byte_word_per_entry':closes(12,3)*583**2*8,
            'complete_dense_352_blocks_for_12_labels_one_8_byte_word_per_entry':closes(12,3)*352**2*8,
            'scope':'engineering forecasts for an explicit no-sharing dense implementation, neither universal lower bounds nor priced sparse production budgets'}


if __name__=='__main__':
    if '--forecast' in sys.argv:
        z=forecast(json.loads((ROOT/'B14-primary-spin.json').read_bytes()),json.loads((ROOT/'B14-price.json').read_bytes()))
    else:z=certificate()
    print(json.dumps(z,indent=2))
