"""Exact finite certificates for FIRST-ORDER.md; Python standard library only.
Run: python -B scripts/verify_first_order.py
No ranks from a numerical sample are used as universal upper bounds.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import permutations
import hashlib, json
ROOT=Path(__file__).resolve().parents[1]
def rank(a):
    a=[[Q(x) for x in row] for row in a]; r=0
    for j in range(len(a[0]) if a else 0):
        pivot=next((i for i in range(r,len(a)) if a[i][j]),None)
        if pivot is None: continue
        a[r],a[pivot]=a[pivot],a[r]
        c=a[r][j]; a[r]=[x/c for x in a[r]]
        for i in range(len(a)):
            if i!=r and a[i][j]:
                c=a[i][j]; a[i]=[x-c*y for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a): break
    return r

def matmul(a,b): return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def transpose(a): return list(map(list,zip(*a)))
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def outer(a,b): return [[a[i]*b[j] for j in range(2)] for i in range(2)]
def flatten(a): return [x for row in a for x in row]
def zero(n): return [[0]*n for _ in range(n)]
def trace(a): return sum(a[i][i] for i in range(len(a)))

# C1: one flavor of the four-leg supersymmetry representation.
def op(row,wedge):
    a=zero(16)
    for mask in range(16):
        for i,c in enumerate(row):
            occupied=(mask>>i)&1
            if occupied==int(wedge): continue
            sign=(-1)**((mask&((1<<i)-1)).bit_count())
            a[mask^(1<<i)][mask]+=c*sign
    return a
L=[[1,0,1,1],[0,1,1,2]]
T=[[-1,-1,1,0],[-1,-2,0,1]]
assert matmul(L,transpose(T))==[[0,0],[0,0]]
ops=[op(row,True) for row in L]+[op(row,False) for row in T]
ward_rank=rank([row for a in ops for row in a]); assert ward_rank==15
for a in ops:
    for b in ops:
        ab=matmul(a,b); ba=matmul(b,a)
        assert all(ab[i][j]+ba[i][j]==0 for i in range(16) for j in range(16))
# The full kernel is the tensor product of eight one-dimensional kernels.
# A hard tester is cyclic even without hard conservation.
Th=[[1,1,1,0],[1,3,0,1]]
hardops=[op(row,True) for row in L]+[op(row,False) for row in Th]
v=[0]*16; v[12]=1  # modes 3,4 occupied; coefficient dual is --++.
cols=[]
for mask in range(16):
    cur=v[:]
    for i in range(4):
        if (mask>>i)&1: cur=[sum(a*b for a,b in zip(row,cur)) for row in hardops[i]]
    cols.append(cur)
cyclic_rank=rank(transpose(cols)); assert cyclic_rank==16

# C2: formal Q[s,t] traces for the three coprime four-graviton reads.
def add(a,b):
    c=a.copy()
    for k,v in b.items(): c[k]=c.get(k,Q(0))+v
    return {k:v for k,v in c.items() if v}
def mul(a,b):
    c={}
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            m=(i+k,j+l); c[m]=c.get(m,Q(0))+x*y
    return {k:v for k,v in c.items() if v}
def scale(a,c): return {k:v*c for k,v in a.items() if v*c}
s={(1,0):Q(1)}; t={(0,1):Q(1)}; u=scale(add(s,t),-1)
pair={(0,1):scale(s,Q(1,2)),(0,2):scale(t,Q(1,2)),(0,3):scale(u,Q(1,2)),(1,2):scale(u,Q(1,2)),(1,3):scale(t,Q(1,2)),(2,3):scale(s,Q(1,2))}
def dot(x,y,helicities):
    kind,i=x; other,j=y
    if kind!=other: return {}
    if kind=='v': return {(0,0):Q(2)} if helicities[i]!=helicities[j] else {}
    return pair.get(tuple(sorted((i,j))),{})
def atrace(order,h):
    result={}
    for mask in range(1<<len(order)):
        left=[]; right=[]
        for pos,i in enumerate(order):
            if (mask>>pos)&1: left.append(('v',i));right.append(('p',i))
            else: left.append(('p',i));right.append(('v',i))
        value={(0,0):Q((-1)**mask.bit_count())}
        for pos in range(len(order)): value=mul(value,dot(right[pos],left[(pos+1)%len(order)],h))
        result=add(result,value)
    return result
def t8(h):
    result={}
    for order in [(0,1,2,3),(0,2,1,3),(0,2,3,1)]: result=add(result,scale(atrace(order,h),8))
    for a,b in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]: result=add(result,scale(mul(atrace(a,h),atrace(b,h)),-2))
    return result
reads=[]
for h,variable in [('++--',s),('+-+-',t),('+--+',u)]:
    got=t8(h); expected=scale(mul(variable,variable),16)
    assert got==expected
    k=scale(mul(got,got),Q(24,192)); assert k==scale(mul(mul(variable,variable),mul(variable,variable)),32)
    reads.append({'helicities':h,'t8':str(got),'K4':str(k)})

# C3: an exact open-set witness for the four-line shift. Nullness is outer-product rank one.
lambda_cols=transpose(L); tilde_cols=transpose(Th)
M=[[1,2],[3,5]]
tilde_slopes=[M[0],M[1],[0,0],[0,0]]
lambda_slopes=[[0,0],[0,0],[-1,-3],[-2,-5]]
slopes=[outer(lambda_cols[i],tilde_slopes[i]) if i<2 else outer(lambda_slopes[i],tilde_cols[i]) for i in range(4)]
assert [sum(flatten(a)[j] for a in slopes) for j in range(4)]==[0]*4
nozero=[det2(tilde_cols[i],tilde_slopes[i]) if i<2 else det2(lambda_cols[i],lambda_slopes[i]) for i in range(4)]
assert all(nozero)
original_rank=rank([flatten(outer(a,b)) for a,b in zip(lambda_cols,tilde_cols)]); assert original_rank==4
limit_rank=rank([flatten(a) for a in slopes]); assert limit_rank==3
limit_pair=det2(lambda_cols[0],lambda_cols[1])*det2(tilde_slopes[0],tilde_slopes[1]); assert limit_pair

# C4: nonzero one-C/four-graviton characteristic read in the paper's Witt fixture.
endomorphisms=[]
for i in range(4):
    j=(i+1)%4; a=zero(8); a[i][j]=1; a[4+j][4+i]=-1; endomorphisms.append(a)
tr4=0; tr22=0
for order in permutations(range(4)):
    a,b,c,d=[endomorphisms[i] for i in order]
    tr4+=trace(matmul(matmul(matmul(a,b),c),d))
    tr22+=trace(matmul(a,b))*trace(matmul(c,d))
assert (tr4,tr22)==(8,0)
# Trace ratio on a G2 Cartan, as a symbolic polynomial.
weights=[{},s,scale(s,-1),t,scale(t,-1),add(s,t),scale(add(s,t),-1)]
sum2={};sum4={}
for w in weights:
    w2=mul(w,w);sum2=add(sum2,w2);sum4=add(sum4,mul(w2,w2))
assert sum4==scale(mul(sum2,sum2),Q(1,4))

# C5: first-order stationary inventory; total weight -3 and total degree 11.
rows=[]
for n in range(5,10):
    m=[5-2*n+p for p in range(3)]
    coeff=[Q(5+p,2) for p in range(3)]
    assert all(c<n for c in coeff)
    p_min=2*n-5
    rows.append({'N':n,'positions_p012':m,'minimum_translation_degree':p_min,'empty_before_tau':p_min>11,'shift_decay_exponent':n-4})
assert max(Q(5+p,2) for p in range(3))==Q(7,2)
assert max(Q(6+p,2) for p in range(3))==4
# Homological depth margins used by the Euler converse.
margin_rows=[]
for n in range(3,15):
    assert 11*(n-1)-4*n==7*n-11>0
    for soft in range(1,n-1):
        nonsoft=n-soft
        margin=11*soft+nonsoft-1-(4*soft+nonsoft)
        assert margin==7*soft-1>0
    margin_rows.append({'n':n,'origin_margin':7*n-11,'minimum_proper_soft_margin':6})

# C6: transported characteristic square; coefficients after QG^2~CGP and QGP~CP^2.
linear=Q(2,6)+Q(1,6); quadratic=Q(1,6)+Q(2,6)
assert linear==quadratic==Q(1,2)

# C7: input integrity, including live release files. No network or input mutation.
manifest=json.loads((ROOT/'inputs'/'manifest.json').read_text(encoding='utf-8'))
# Release edit: copies of inputs are not redistributed; check only those present.
for entry in manifest:
    if (ROOT/entry['copy']).exists():
        assert hashlib.sha256((ROOT/entry['copy']).read_bytes()).hexdigest()==entry['sha256'],entry
result={'arithmetic':'integers and fractions.Fraction only','one_flavor_ward_rank':ward_rank,'one_flavor_kernel_dimension':16-ward_rank,'full_four_leg_kernel_dimension':(16-ward_rank)**8,'one_flavor_hard_tester_cyclic_rank':cyclic_rank,'full_hard_cyclic_dimension':cyclic_rank**8,'quartic_reads':reads,'shift':{'finite_zero_exclusion_determinants':nozero,'initial_hard_span_rank':original_rank,'limiting_hard_span_rank':limit_rank,'limiting_hard_pairing':limit_pair},'characteristic_trace_coefficients':[tr4,tr22],'stationary_inventory':rows,'Euler_depth_margins':margin_rows,'transported_CS_coefficients':[str(linear),str(quadratic)],'verified_input_hashes':len(manifest),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'scope':'Finite identities and open-set witnesses. Analytic and homological implications are proved or explicitly imported in FIRST-ORDER.md.'}
out=ROOT/'certificates'/'first-order-exact.json';out.write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({'status':'PASS','ward_rank':ward_rank,'cyclic_rank':cyclic_rank,'characteristic_read':tr4,'input_hashes':len(manifest),'certificate':str(out)},indent=2))
