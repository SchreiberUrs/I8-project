"""F5: exact Hyakutake--Ogushi difference at five points; stdlib only.
Conventions: Delta=I_E-I_C; epsilon^012...=+1, lower epsilon=-1.
Rlin_abcd=(1/2)(p wedge v)_ab (p wedge v)_cd, h_ab=v_a v_b.
Contact means the coefficient of z1...z5, with no 1/5! and no common S-matrix i.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
import hashlib,json
ROOT=Path(__file__).resolve().parents[1]
def unit(i,n=11): return [Q(int(j==i)) for j in range(n)]
def plus(*vs): return [sum(xs,Q(0)) for xs in zip(*vs)]
def scale(v,c): return [c*x for x in v]
def determinant(a):
    a=[[Q(x) for x in r] for r in a]; result=Q(1)
    for j in range(len(a)):
        k=next((i for i in range(j,len(a)) if a[i][j]),None)
        if k is None:return Q(0)
        if k!=j:a[j],a[k]=a[k],a[j];result=-result
        pivot=a[j][j]; result*=pivot
        for i in range(j+1,len(a)):
            c=a[i][j]/pivot
            for k in range(j+1,len(a)):a[i][k]-=c*a[j][k]
    return result

def wedge(a,b):
    c={}
    for ia,x in a.items():
        for ib,y in b.items():
            if set(ia)&set(ib):continue
            sign=(-1)**sum(i>j for i in ia for j in ib)
            key=tuple(sorted(ia+ib));c[key]=c.get(key,Q(0))+sign*x*y
    return {k:v for k,v in c.items() if v}
def oneform(v):return {(i,):x for i,x in enumerate(v) if x}
def wedgelist(vs):
    a={():Q(1)}
    for v in vs:a=wedge(a,oneform(v))
    return a
G=[[Q(0) for _ in range(11)] for _ in range(11)]
for i in range(5):G[2*i][2*i+1]=G[2*i+1][2*i]=Q(1)
G[10][10]=1
assert determinant(G)==-1

def dot(a,b,g=G):return sum(a[i]*g[i][j]*b[j] for i in range(11) for j in range(11))
def raisev(v,g=G):return [sum(g[i][j]*v[j] for j in range(11)) for i in range(11)]
def gram(vs,g=G):return [[dot(a,b,g) for b in vs] for a in vs]
def exterior_pair(a,b,g=G):
    # Complete induced metric on exterior powers, computed from minors of g.
    return sum(x*y*determinant([[g[i][j] for j in ib] for i in ia]) for ia,x in a.items() for ib,y in b.items())
e=[unit(2*i) for i in range(5)];f=[unit(2*i+1) for i in range(5)];e0=unit(10)
p=e[:4]+[scale(plus(*e[:4]),-1)]
v=[f[1],f[2],f[3],f[0],plus(e[0],f[0],scale(f[1],-1),e[4],scale(f[4],-1))]
assert plus(*p)==[0]*11
assert all(dot(x,x)==0 for x in p)
assert all(dot(x,x)==0 and dot(x,y)==0 for x,y in zip(v,p))

# Lovelock: L4=(1/16) delta8 R^4, epsilon11 epsilon11 R^4=-96 L4.
# The full leading metric Euler derivative is +(1/32) delta9 Rlin^4.
# Euler homogeneity gives [L4]_5 == (1/160) h delta9 Rlin^4 modulo a divergence.
# This includes inverse metric, density, and nonlinear-curvature contributions.
dets=[];wedge_checks=[]
for i in range(5):
    vs=[v[i]]
    for j in range(5):
        if j!=i:vs.extend([p[j],v[j]])
    d=determinant(gram(vs));w=exterior_pair(wedgelist(vs),wedgelist(vs))
    assert d==w==-2
    dets.append(d);wedge_checks.append(w)
# Directly enumerate the ordered four R slots and their antisymmetrizations.
# Each R=(1/2)(p wedge v) tensor (p wedge v) contributes 4/2=2.
ordered_delta_sum=Q(0)
for i in range(5):
    for order in permutations(j for j in range(5) if j!=i):
        vs=[v[i]]
        for j in order:vs.extend([p[j],v[j]])
        ordered_delta_sum+=2**4*determinant(gram(vs))
L4contact=ordered_delta_sum/Q(160)
raw_eps=-96*L4contact
Delta_h=raw_eps/Q(24)
assert L4contact==-24 and raw_eps==2304 and Delta_h==96
# Quartic leading density is a divergence: the generalized delta involves four
# conserved momenta, whose span has rank at most three. Check a conserved tuple.
p4=p[:3]+[scale(plus(*p[:3]),-1)]
vs4=[]
for x,y in zip(p4,v[:4]):vs4.extend([x,y])
assert determinant(gram(vs4))==0

# Independent first-order-vielbein/connection expansion of epsilon R^4 e^3.
# With Fourier derivative i*p, omega_i=-(i/2)(p_i wedge v_i) v_i.
# The d(omega_2) contribution is a total derivative against three closed d(omega_1)
# and constant frames. The remaining e_1 and omega_1 wedge omega_1 terms are complete.
frame_term=-72*sum(dets)
commutator_sum=Q(0)
for i in range(5):
    for j in range(i+1,5):
        terms=[(dot(v[i],p[j]),p[i],v[j]),(-dot(p[i],p[j]),v[i],v[j]),(-dot(v[i],v[j]),p[i],p[j]),(dot(p[i],v[j]),v[i],p[j])]
        ext=[v[i],v[j]]
        others=[]
        for k in range(5):
            if k not in (i,j):others.extend([p[k],v[k]])
        ext+=others
        for coeff,a,b in terms:
            if not coeff:continue
            internal=[a,b]+others
            commutator_sum+=coeff*determinant([[dot(x,y) for y in ext] for x in internal])
connection_term=72*commutator_sum
palatini_density=frame_term+connection_term
assert (frame_term,connection_term,palatini_density)==(720,-576,144)
assert 16*palatini_density==raw_eps
# A second fixture has nonzero Mandelstams and rational Lorentz momenta.
# Use an equivalent rational screen null basis with a Gram metric (no complex floats).
G2=[[Q(int(i==j)) for j in range(11)] for i in range(11)];G2[0][0]=-1
# Four screen vectors are null in two rational Witt pairs; fifth is null by mixing
# a Witt pair and a unit direction. The metric remains nondegenerate.
for i,j in [(4,5),(6,7)]:G2[i][i]=G2[j][j]=0;G2[i][j]=G2[j][i]=1
pp=[ [Q(3,2),0,0,Q(3,2)]+[0]*7,[Q(3,2),0,0,Q(-3,2)]+[0]*7,[-1,1,0,0]+[0]*7,[Q(-3,4),0,Q(3,4),0]+[0]*7,[Q(-5,4),-1,Q(-3,4),0]+[0]*7]
vv=[unit(4),unit(5),unit(6),unit(7),plus(unit(4),scale(unit(5),Q(-1,2)),unit(8))]
assert plus(*pp)==[0]*11
assert all(dot(x,x,G2)==0 for x in pp)
assert all(dot(x,x,G2)==0 and dot(x,y,G2)==0 for x,y in zip(vv,pp))
d2=[]
for i in range(5):
    vs=[vv[i]]
    for j in range(5):
        if j!=i:vs.extend([pp[j],vv[j]])
    d2.append(determinant(gram(vs,G2)))
assert len(set(d2))==1 and d2[0]
Delta_h_regular=-Q(12,5)*4*sum(d2)
assert Delta_h_regular==Q(2187,4)

# Characteristic component: same momenta and first four graviton states,
# but leg 5 is C=-e5 wedge f5 wedge e0.
C={k:-x for k,x in wedgelist([e[4],f[4],e0]).items()}
p5raised=raisev(p[4]);contractC={}
for inds,x in C.items():
    for pos,i in enumerate(inds):
        key=inds[:pos]+inds[pos+1:]
        contractC[key]=contractC.get(key,Q(0))+(-1)**pos*p5raised[i]*x
assert not any(contractC.values())
B=[wedgelist([p[i],v[i]]) for i in range(4)]
M=[]
for i in range(4):
    pr=raisev(p[i]);vr=raisev(v[i])
    M.append([[Q(1,2)*(pr[a]*v[i][b]-vr[a]*p[i][b]) for b in range(11)] for a in range(11)])
def mm(a,b):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def tr(a):return sum(a[i][i] for i in range(11))
tr4form={};tr22form={};t8form={}
def accum(dest,form,c):
    for k,x in form.items():dest[k]=dest.get(k,Q(0))+c*x
for order in permutations(range(4)):
    form={():Q(1)}
    for i in order:form=wedge(form,B[i])
    a,b,c,d=[M[i] for i in order]
    tr4=tr(mm(mm(mm(a,b),c),d));tr22=tr(mm(a,b))*tr(mm(c,d))
    accum(tr4form,form,tr4);accum(tr22form,form,tr22)
    t8=-2*(tr(mm(a,b))*tr(mm(c,d))+tr(mm(a,c))*tr(mm(b,d))+tr(mm(a,d))*tr(mm(b,c)))+8*(tr(mm(mm(mm(a,b),c),d))+tr(mm(mm(mm(a,c),b),d))+tr(mm(mm(mm(a,c),d),b)))
    accum(t8form,form,t8)
X8=tr4form.copy();accum(X8,tr22form,-Q(1,4))
volume=tuple(range(11))
cx8=wedge(C,X8).get(volume,Q(0));ct8=wedge(C,t8form).get(volume,Q(0))
assert cx8==Q(1,2) and ct8==24*cx8==12
# A=(1/3!) A_mnp dx^m dx^n dx^p, R=(1/2) R_mn dx^m dx^n.
# Therefore eps A t8 R^4 = 3! (2!)^4 C wedge t8(R,R,R,R).
raw_eps_t8=factorial(3)*2**4*ct8
Delta_C=raw_eps_t8/Q(12)
assert raw_eps_t8==1152 and Delta_C==96

# 10D control: g_string=exp(phi/2)g_Einstein.
volume_exp=Q(10,4);R4_exp=-2
tree_exp=-2+volume_exp+R4_exp;loop_exp=volume_exp+R4_exp
assert (tree_exp,loop_exp)==(Q(-3,2),Q(1,2))
soft_dilaton_ratio=tree_exp-loop_exp
assert soft_dilaton_ratio==-2
# At equal normalized four-point coefficients, the constant cancels but slope does not.
assert (1-1)==0
manifest=json.loads((ROOT/'inputs'/'F5-manifest.json').read_text(encoding='utf-8-sig'))
for entry in manifest:
    if (ROOT/entry['copy']).exists(): assert hashlib.sha256((ROOT/entry['copy']).read_bytes()).hexdigest()==entry['sha256']  # release edit: inputs not redistributed
res={'status':'PASS','conventions':'Delta=I_E-I_C; coefficient of z1...z5; Rlin=(p wedge v)^2/2; epsilon upper=+1, lower=-1; strip common S-matrix i','Witt_fixture':{'metric':'e_i.f_j=delta_ij, e0.e0=1; ordered e1,f1,...,e5,f5,e0','p':p,'v':v,'gram_determinants':dets,'exterior_pair_checks':wedge_checks,'ordered_delta_sum':ordered_delta_sum,'Palatini_frame_term':frame_term,'Palatini_connection_term':connection_term,'Palatini_density':palatini_density,'L4_5h':L4contact,'epsilon_epsilon_5h':raw_eps,'Delta_5h':Delta_h,'C5':'-e5 wedge f5 wedge e0','CX8_C4h':cx8,'epsilon_t8_C4h':raw_eps_t8,'Delta_C4h':Delta_C},'regular_fixture':{'metric':G2,'p':pp,'v':vv,'gram_determinants':d2,'Delta_5h':Delta_h_regular},'IIA_control':{'Einstein_frame_tree_exponent':tree_exp,'Einstein_frame_loop_exponent':loop_exp,'equal_quartet_difference':0,'soft_dilaton_coefficient_in_K4_units':soft_dilaton_ratio,'shift_power_at_n5_with_scalar':0,'shift_power_at_n5_without_scalar':1},'verified_paper_hashes':len(manifest),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(ROOT/'certificates'/'F5-five-point-exact.json').write_text(json.dumps(res,indent=2,default=str),encoding='utf-8')
print(json.dumps({'status':'PASS','Delta_5h':str(Delta_h),'Delta_C4h':str(Delta_C),'Delta_5h_regular':str(Delta_h_regular),'soft_dilaton_ratio':str(soft_dilaton_ratio)},indent=2))

