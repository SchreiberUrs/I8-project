"""First component-CJS auxiliary determinant in an explicitly cyclic polarization.

All rows of C and G refer to the scaled physical units in cjs_aux.py. X, Y
and H are the images of adjoints/operators, not merely coordinate pivots.
"""
from fractions import Fraction as F
from itertools import permutations
from math import gcd
from time import process_time
import numpy as np
from cjs_aux import (AX,B,DUAL,G,HERE,I32,PAIRS,TRIPLES,Rat,check_stop,
                     flat,names,open_matrix,pivots,sign,word,write_result)

def primitive_cols(m):
    out=m.copy()
    for j in range(out.shape[1]):
        common=0
        for a in out[:,j]:
            common=gcd(common,int(a))
        if common>1: out[:,j]//=common
    return out

def qmat(m): return Rat(m.tolist())
def trlog(inverse, dm):
    rows,cols=np.nonzero(dm)
    return sum((F(int(dm[i,j]))*F(str(inverse[int(j),int(i)])) for i,j in zip(rows,cols)), F(0))

def logarithm(blocks):
    """Log of normalized Gaussian: odd cross +1, even cross -1, even square -1/2."""
    terms=[F(k)*trlog(inv,dm) for k,inv,dm in blocks]
    return sum(terms),terms

def null_columns(m):
    r,n=qmat(m).rref()
    p=[next(j for j in range(r.ncols()) if r[i,j]) for i in range(n)]
    basis=[]
    for f in range(r.ncols()):
        if f in p: continue
        v=[F(0)]*r.ncols()
        v[f]=F(1)
        for i,k in enumerate(p): v[k]=-F(str(r[i,f]))
        den=int(np.lcm.reduce([x.denominator for x in v]))
        basis.append([int(den*x) for x in v])
    return basis

class Fiber:
    def __init__(self):
        gh,c=flat()
        e=open_matrix()
        self.gh,self.c,self.e=gh,c,e
        self.x=primitive_cols(c.T[:,pivots(c.T)]) # auxiliary (Lorentz,psi)
        self.y=primitive_cols(c[:,pivots(c)])     # auxiliary K_e,K_A,dual of 2w
        self.h=primitive_cols(e[:,pivots(e)])     # auxiliary K_psi
        self.u=pivots(gh)                         # positive spin masks 3,4,5
        self.v=list(range(5))+[10]+[11+j for j,p in enumerate(PAIRS) if min(p)>=5 and max(p)<10]
        assert len(self.v)==len(self.u)==16
        assert not np.any(self.x[55:].T@self.h)
        assert not np.any(self.y[286+np.array(self.u),:])
        m=self.y.T@c@self.x
        n=gh[np.ix_(self.v,self.u)]
        t=self.h.T@e@self.h
        self.inv_m,self.inv_n,self.inv_t=(qmat(a).inv() for a in (m,n,t))
        self.blocks=(m,n,t)

    def derivative(self,frame,A3,scale_w):
        """Derivative at e=I, w=Q along e=I+t frame, A=t A3, w=(1+t scale_w)Q."""
        c,gh,e=self.c,self.gh,self.e
        dc=np.zeros_like(c)
        dg=np.zeros_like(gh)
        for j in range(55):
            dc[:121,j]=(frame@c[:121,j].reshape(11,11)).ravel()
            dc[286:,j]=scale_w*c[286:,j]
        dc[:121,55:]=scale_w*c[:121,55:]
        dc[121:286,55:]=scale_w*c[121:286,55:]
        for j,indices in enumerate(TRIPLES):
            for k,x in enumerate(indices):
                m,n=indices[:k]+indices[k+1:]
                vec=np.zeros(32,dtype=np.int64)
                for a in AX:
                    if frame[m,a]: vec+=frame[m,a]*(B[0]@word((a,n)))
                    if frame[n,a]: vec+=frame[n,a]*(B[0]@word((m,a)))
                dc[121+j,55+32*x:55+32*(x+1)]-=sign(k)*vec
        dg[:11,:]=scale_w*gh[:11,:]-frame.T@gh[:11,:]
        for j,(m,n) in enumerate(PAIRS):
            dg[11+j,:]=scale_w*gh[11+j,:]
            for a in AX:
                if frame[m,a]: dg[11+j,:]+=frame[m,a]*(B[0]@word((a,n)))
                if frame[n,a]: dg[11+j,:]+=frame[n,a]*(B[0]@word((m,a)))
                if A3[a,m,n]: dg[11+j,:]+=A3[a,m,n]*gh[a,:]
        operator=np.kron(frame,I32)
        de=(2*scale_w-int(np.trace(frame)))*e+operator@e+e@operator.T
        return self.y.T@dc@self.x,dg[np.ix_(self.v,self.u)],self.h.T@de@self.h

    def eval(self,frame,A3,scale_w):
        m,n,t=self.derivative(frame,A3,scale_w)
        full,parts=logarithm([(1,self.inv_m,m),(-1,self.inv_n,n),(F(-1,2),self.inv_t,t)])
        return dict(odd_logdet=str(parts[0]),even_constraint_logdet=str(parts[1]),
                    even_square_logdet=str(parts[2]),total_log_J=str(full),
                    nonzero_H_entries=[int(np.count_nonzero(a)) for a in (m,n,t)])

def set3(A,i,j,k,v):
    base=(i,j,k)
    for p in permutations(range(3)):
        s=sign(sum(x>y for l,x in enumerate(p) for y in p[l+1:]))
        A[tuple(base[x] for x in p)]=s*v

def singlet(vals):
    a,b,t,c,w=vals
    f=np.diag([a]*5+[b]*5+[t]).astype(np.int64)
    A=np.zeros((11,11,11),dtype=np.int64)
    for i in range(5): set3(A,i,i+5,10,c)
    return f,A,w

def target(f,A,w):
    ans=np.zeros(318,dtype=np.int64)
    ans[:121]=f.ravel()
    ans[121:286]=[A[p] for p in TRIPLES]
    ans[286]=2*w # C target coordinate is 2w
    return ans

def pauli(Findices):
    """Return Pauli coefficient, common -i/192 and dC conventions omitted."""
    a=np.zeros((352,352),dtype=np.int64)
    ups=lambda s: tuple(DUAL[i] for i in s)
    for m in AX:
        for n in AX:
            w=24*word(ups((m,)+Findices+(n,))) # (2.1), rank-six term
            for p in permutations(range(4)):
                i,j,k,l=[Findices[q] for q in p]
                if DUAL[i]!=m or DUAL[l]!=n: continue
                s=sign(sum(x>y for h,x in enumerate(p) for y in p[h+1:]))
                w=w+12*s*word(ups((j,k)))
            a[32*m:32*(m+1),32*n:32*(n+1)]=B@w
    assert np.array_equal(a,-a.T)
    return a

def main():
    tic=process_time()
    fiber=Fiber()
    ident=np.eye(5,dtype=np.int64)
    scalar_space=np.column_stack([target(*singlet(row)) for row in ident])
    vectors=null_columns(fiber.c.T@scalar_space)
    singles=[]
    for v in vectors:
        f,A,w=singlet(v)
        assert not np.any(fiber.c.T@target(f,A,w))
        singles.append(dict(vector=v,**fiber.eval(f,A,w)))
    # h_bar1,bar1 metric shear; gamma represented by C_bar1,bar2,z3.
    f,A,w=singlet([0]*5)
    f[0,5]=1
    assert not np.any(fiber.c.T@target(f,A,w))
    shear=fiber.eval(f,A,0)
    f[:]=0
    set3(A,0,1,7,1)
    assert not np.any(fiber.c.T@target(f,A,w))
    form=fiber.eval(f,A,0)
    # Take holomorphic derivative in z4, use F_bar1,bar2,z3,z4=+1 (up to wave sign).
    pa=pauli((0,1,7,8))
    px=fiber.x[55:,:]
    pp=px.T@pa@px
    ids=np.argwhere(pp)
    example=([int(k) for k in ids[0]]+[int(pp[tuple(ids[0])])]) if len(ids) else None
    form.update(projected_pauli_nonzero_entries=len(ids),one_entry=example)
    # Shared trace calculator: the 10D doublet has constant mixed block and the finite toy
    # contributes exactly -a'/(2a) to the induced one-loop functional.
    toy,_=logarithm([(F(-1,2),Rat([[1]]),np.array([[1]]))])
    sym,_=logarithm([(1,Rat([[1]]),np.array([[0]]))])
    assert toy==F(-1,2) and sym==0
    data=dict(singlet_coordinate_order=["e_bar^bar","e_z^z","e_t^t","C_bar_i,z_i,t","w_scalar"],
              harmonic_singlets=singles,one_mu_shear=shear,one_gamma_wave=form,
              control_toy=str(toy),control_10D=str(sym),cpu_seconds=process_time()-tic)
    write_result("linear-determinant.json",data)
    print(data)

if __name__=="__main__":
    main()
