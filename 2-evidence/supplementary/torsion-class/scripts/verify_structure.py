"""Independent structural checks for the torsion-class calculation."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import json, math, hashlib
import spinorial_counts as b
ROOT=Path(__file__).resolve().parents[1]
PUBLIC=ROOT.parents[2]  # release edit: I8 root relative to 2-evidence/supplementary/

def rank(rows):
    a=[[Fraction(v) for v in r] for r in rows]; i=0
    for j in range(len(a[0])):
        k=next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None: continue
        a[i],a[k]=a[k],a[i]; pivot=a[i][j]; a[i]=[v/pivot for v in a[i]]
        for k in range(i+1,len(a)):
            if a[k][j]:
                c=a[k][j];a[k]=[v-c*w for v,w in zip(a[k],a[i])]
        i+=1
        if i==len(a): break
    return i

def check_koszul_characters():
    S=b.highest((0,0,0,0,1)); sym=[{b.ZERO:1}]
    for n in range(1,10):
        out=Counter()
        for m in range(1,n+1):
            for l,a in sym[n-m].items():
                for k,c in b.times_adams(l,S,m).items():out[k]+=a*c
        result={}
        for k,c in out.items():
            q,r=divmod(c,n);assert not r and q>=0
            if q:result[k]=q
        sym.append(result)
        assert sum(a*b.dim(k) for k,a in result.items())==math.comb(n+31,31)
    checks=[]
    def R(n):return [] if n<0 else [b.highest((0,j,0,0,n-2*j)) for j in range(n//2+1)]
    for q in range(2,8):
        n=q+2; euler=Counter()
        for p in range(min(11,n//2)+1):
            k=min(p,11-p); ext=(2,)*k+(0,)*(5-k)
            for l,a in sym[n-2*p].items():
                for r,c in b.times_adams(l,ext,1).items():euler[r]+=(-1)**p*a*c
        h1=Counter(R(n))+Counter(R(n-6))
        h1.subtract(euler)
        actual={k:v for k,v in h1.items() if v}
        expected={b.highest((1,j,0,0,q-2-2*j)):1 for j in range((q-2)//2+1)}
        assert actual==expected,(q,actual,expected)
        checks.append({'q':q,'Htau_1_dimension':sum(b.dim(r) for r in actual),'character_Euler_identity':True})
    return checks

def creation(i):
    out=[[0]*32 for _ in range(32)]
    for mask in range(32):
        if not mask&(1<<i):out[mask|(1<<i)][mask]=(-1)**((mask&((1<<i)-1)).bit_count())
    return out

def annihilation(i):return [list(x) for x in zip(*creation(i))]

def traces(permutation):
    mats=[]
    for i,j in enumerate(permutation):
        a=[[0]*8 for _ in range(8)];a[i][j]=1;a[4+j][4+i]=-1;mats.append(a)
    def mul(a,c):return [[sum(a[i][k]*c[k][j] for k in range(8)) for j in range(8)] for i in range(8)]
    def tr(a):return sum(a[i][i] for i in range(8))
    tr4=0;tr22=0
    for p in permutations(range(4)):
        x=mul(mats[p[0]],mats[p[1]]);y=mul(mats[p[2]],mats[p[3]])
        tr4+=tr(mul(x,y));tr22+=tr(x)*tr(y)
    return [tr4,tr22]

def main():
    koszul=check_koszul_characters()
    cubic_rank=rank(creation(0)+creation(1));quartic_rank=rank(creation(0)+annihilation(0))
    assert (cubic_rank,quartic_rank)==(24,32)
    u=traces((1,2,3,0));v=traces((1,0,3,2));assert (u,v)==([8,0],[0,32])
    ref=PUBLIC/'2-evidence/order-two-code/lower_descent/k07_exact_replay.json'
    old=json.loads(ref.read_text());M=old['cubic_injective_minor']
    det=sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*math.prod(M[i][p[i]] for i in range(3)) for p in permutations(range(3)))
    assert det==550906865123328==int(old['cubic_injective_minor_determinant'])
    data=json.loads((ROOT/'certificates/spinorial-counts.json').read_text())
    assert [r['dimension'] for r in data['four_form_complex']]==[2,7,49,422,2247,9256]
    assert [r['dimension'] for r in data['seven_form_complexes']]==[0,4,11,45,144,415,49,422,2247]
    summary={'status':'PASS','koszul_character_checks':koszul,
             'three_point_diagonal_charge_rank':cubic_rank,'four_point_diagonal_charge_rank':quartic_rank,
             'source_fixture_matrix':[u,v],'source_fixture_determinant':256,'standard_source_vector':[8,-8],
             'all_spinor_seven_form_minor_determinant':det,
             'all_spinor_seven_form_minor_input_sha256':hashlib.sha256(ref.read_bytes()).hexdigest(),
             'matrix_sizes':{'D3':[2247,422],'D4':[9256,2247],'seven_in':[144,45],'seven_out':[415,144]},
             'dense_entries':2247*422+9256*2247,
             'limits':'No spinorial derivative matrix D3/D4 or natural lifting map has been constructed. The published k07 minor is rechecked, not its full contraction engine.'}
    (ROOT/'certificates/structural-checks.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
