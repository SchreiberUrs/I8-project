"""G1.3 (supplement): invariant angular mean of the physical pentagon cut (A-0003: -17179869184/7 in its units).
Float64 evaluation of the same trace as g13_pentagon.py on the real cut quadric (transverse v, sum eta v^2=-16),
check of evenness in each transverse coordinate, least-squares fit of the shell polynomial in the squares
(degree <=5 in 6 independent squares, 462 coefficients), and the analytically continued sphere-mean formula.
Convention-free comparison: mean / (value at the A-0003 base point) must equal (-2^34/7)/16307453952 = -256/1701."""
import numpy as np, itertools, json, math, sys
from fractions import Fraction as Fr
src=open(__file__.replace('g13_pentagon_angular.py','g13_pentagon.py')).read().split("if __name__=='__main__':")[0]
exec(src)
Gm,vol=build(1)
def gprod(idx):
    out=np.eye(32)
    for i in idx: out=out@Gm[i]
    return out
def slash(k): return sum(etad[a]*k[a]*Gm[a] for a in range(11))
def vec(plane,comp=None):
    v=np.zeros(11)
    for ax,c in zip((0,1,5,6),plane): v[ax]=c
    if comp:
        for ax,c in comp.items(): v[ax]+=c
    return v
P=[2*vec(x) for x in [(-4,0,0,-4),(5,0,-3,4),(2,0,0,-2),(0,1,0,1),(-3,-1,3,1)]]
blades=[(2,8,9),(4,8,9),(2,4,10),(2,7,8),(3,4,9)]
dot=lambda a,b: float(np.sum(etad*a*b))
def Fform(p,bl):
    pl=etad*p; F={}
    for a in range(11):
        if pl[a]==0 or a in bl: continue
        seq=(a,)+bl; F[tuple(sorted(seq))]=F.get(tuple(sorted(seq)),0)+perm_sign(seq)*pl[a]
    return F
def vertex(F):
    K=np.zeros((11,11,32,32))
    for I,c in F.items():
        for mu in range(11):
            for nu in range(11):
                if mu==nu: continue
                if mu not in I and nu not in I: K[mu,nu]+=24*c*gprod((mu,nu)+I)
                if mu in I and nu in I:
                    a,b=[x for x in I if x not in (mu,nu)]
                    K[mu,nu]+=24*c*perm_sign((a,b,mu,nu))*etad[mu]*etad[nu]*gprod((a,b))
    return K.transpose(0,2,1,3).reshape(352,352)
Ks=[vertex(Fform(P[i],blades[i])) for i in range(5)]
plane=vec((-1,-5,3,-1))
cands=[(1,0,1,0),(1,0,-1,0),(1,0,0,1),(1,0,0,-1),(0,1,1,0),(0,1,-1,0),(0,1,0,1),(0,1,0,-1)]
Lpl=[plane.copy()]
for p in P[:-1]: Lpl.append(Lpl[-1]+p)
qs=[vec([c for c in cands if dot(l,vec(c))!=0][0]) for l in Lpl]
comp_axes=[2,3,4,7,8,9,10]
def N_lower(k,q):
    d=dot(k,q); ks=slash(k); qs_=slash(q)
    H=[Gm[a]-(k[a]*qs_+q[a]*ks)/d for a in range(11)]
    N=np.zeros((11,11,32,32))
    for a in range(11):
        for b in range(11):
            T=(a==b)*etad[a]-(k[a]*q[b]+q[a]*k[b])/d
            N[a,b]=etad[a]*etad[b]*(T*ks-(H[a]@H[b])@ks/9)
    return N.transpose(0,2,1,3).reshape(352,352)
def f(vt):
    v=np.zeros(11); v[comp_axes]=vt
    ells=[l+v for l in Lpl]
    for l in ells: assert abs(dot(l,l))<1e-9
    Ns=[N_lower(ells[i],qs[i]) for i in range(5)]
    W=Ks[0]@Ns[1]@Ks[1]@Ns[2]@Ks[2]@Ns[3]@Ks[3]@Ns[4]@Ks[4]@Ns[0]
    return np.trace(W)
sgn=np.array([etad[a] for a in comp_axes],float)    # (+,+,+,-,-,-,+)
v0=np.zeros(7); v0[comp_axes.index(2)]=3; v0[comp_axes.index(7)]=5
f0=f(v0); res={'f_base':f0,'f_base_over_24^5':f0/24**5}
# evenness test
rng=np.random.default_rng(3)
def random_shell_point():
    y=np.zeros(7); plus=np.where(sgn>0)[0]; minus=np.where(sgn<0)[0]
    y[plus]=rng.uniform(0,3,len(plus))*16/4
    tot=16+np.sum(y[plus]); w=rng.dirichlet(np.ones(len(minus))); y[minus]=tot*w
    return np.sqrt(y)*rng.choice([-1,1],7)
ev=[]
for _ in range(3):
    v=random_shell_point(); base=f(v)
    for i in range(7):
        w=v.copy(); w[i]=-w[i]; ev.append(abs(f(w)-base)/abs(base))
res['max_rel_evenness_violation']=max(ev)
# fit polynomial in squares: eliminate y6 (last minus axis index) via shell: sum s_i y_i = -16
free=[0,1,2,3,4,6]; elim=5   # comp index 5 = axis 9 (minus)
mons=[e for e in itertools.product(range(6),repeat=6) if sum(e)<=5]
assert len(mons)==462
npts=1400; Y=[];Fv=[]
for _ in range(npts):
    v=random_shell_point(); y=v**2/16.0
    Y.append(y[free]); Fv.append(f(v))
Y=np.array(Y); Fv=np.array(Fv)
A=np.array([[np.prod(row**np.array(e)) for e in mons] for row in Y])
coef,resid,rk,sv=np.linalg.lstsq(A,Fv,rcond=None)
fitres=np.abs(A@coef-Fv).max()/np.abs(Fv).max()
# mean: y_i = v_i^2/16 ; formula <prod v^{2e}> = (-16)^m prod s_i^{e_i}(2e_i-1)!! / prod_{k<m}(7+2k)
def dfact(n): return 1 if n<=0 else n*dfact(n-2)
def mean_mon(e7):
    m=sum(e7); num=(-16)**m
    for s_,e in zip(sgn,e7): num*= (s_**e)*dfact(2*e-1)
    den=1
    for k in range(m): den*=(7+2*k)
    return num/den/16**m      # because monomial is in y=v^2/16
mean=0.0
for c,e in zip(coef,mons):
    e7=[0]*7
    for idx,ex in zip(free,e): e7[idx]=ex
    mean+=c*mean_mon(e7)
res.update({'fit_rank':int(rk),'fit_max_rel_residual':float(fitres),'mean':float(mean),
            'mean_over_fbase':float(mean/f0),'target_-256/1701':-256/1701,
            'rel_dev':float(abs(mean/f0-(-256/1701))/(256/1701))})
print(json.dumps(res,indent=1)); json.dump(res,open('out/g13_pentagon_angular.json','w'),indent=1)
