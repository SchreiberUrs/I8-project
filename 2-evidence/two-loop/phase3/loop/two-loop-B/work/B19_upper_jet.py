"""Fix the singular-chart normal and all eight passive waves, and evaluate the principal jet in Q[x]."""
from ast import literal_eval
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import prod
from zipfile import ZipFile
from pathlib import Path
import argparse
import json
import sys
from B18_flags import WORK,publish
from B18_upper import D9,SEP,neutral
from B8_nine_plane_d9 import fmpz_mat
from flint import fmpq,fmpq_poly as P
A=WORK.parents[1]/'two-loop-A/work'
sys.path.insert(0,str(A))
from A0019_eleven_volume import wedge,iv,dual,blade,clean
from A0012_boson_response import stress,trh,inner,lower
from A0019_upper_tensor import evaluate,sd
from A0021_pole_upper import val_factor

def read(n):return json.loads((A/(n+'.json')).read_bytes())
X=(-1,-2,-3,-5,-1)
U=tuple(fmpq(v,22) for v in (-5,6,-5,6,0))
W=(-5,1,0,6,0)
T=P([0,1]);Z=T*T;ONE=P([1]);ZERO=P()
def poly(x):return x if isinstance(x,P) else P([fmpq(str(x))])
def vv(v):return {i:poly(q) for i,q in enumerate(v) if q}
def ell(c,x):return 2*x[4]*sum(i*j for i,j in zip(c,x))
def pencil():
    y=tuple(fmpq(v) for v in read('A0021-pole-upper-short')['second_normal'])
    a,b,c,d=ell(U,X),ell(W,X),ell(U,y),ell(W,y);D=a*d-b*c
    s=2*(Z*d-b)/D;t=2*(a-c*Z)/D
    ray=tuple(s*i+t*j for i,j in zip(U,W))
    assert ell(ray,X)==2*Z and ell(ray,y)==2
    return s,t,ray
def shift(v,n):
    v=poly(v)
    if n>=0:return v*T**n
    q,r=divmod(v,T**-n);assert not r
    return q
def wgt(k):return int(k==4)-int(k==9)
def exmap(z,M):
    out={}
    for m,c in z.items():
        f={0:c}
        for k in range(11):
            if m>>k&1:f=wedge(f,blade(M[k]))
        for k,v in f.items():out[k]=out.get(k,0)+v
    return clean(out)
@cache
def common():
    with ZipFile(D9) as z:h=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    return h,fx,read('A0012-onepoint-contact')['charged']
def frame():
    J=[{i:ONE} for i in range(11)]
    J[4].update({i:poly(v) for i,v in enumerate(X[:4])})
    for i in range(4):J[5+i][9]=poly(-X[i])
    return J
def transform(v,J):
    out={}
    for k,x in v.items():
        for j,c in J[k].items():out[j]=out.get(j,0)+c*x
    return clean(out)
def site(fix,axis):
    h,fixtures,charged=common();J=frame();s,t,ray=pencil();rs=charged[axis];strong=8+rs['orientation'];weak=17-strong
    ps=[];forms=[];H={};n={4:-ONE,9:ONE}
    for i,k in enumerate(h):
        old=vv(list(k)+[k[4]*v for v in ray]+[0]);pp=transform(old,J)
        p={j:shift(v,wgt(j)) for j,v in pp.items()}
        assert sd(p,p)==sd(p,n)==0
        ps.append(p)
        v=k[4];a=next(j for j,x in enumerate(k) if x);m=[fmpq(int(a==x),k[a]) for x in range(5)]
        D=[t*v*q for q in W]
        M=[{j:ONE} for j in range(11)]
        for j in range(5):
            for l in range(5):
                val=m[j]*D[l]-D[j]*m[l]
                if val:M[j][5+l]=val
        M=[transform(q,J) for q in M]
        if i<8:
            pot={sum(1<<x for x in inds):poly(c) for inds,c in neutral(k,tuple(fixtures[fix][2][i])+(0,)).items()}
        else:
            raw=rs['charged_C'] if i==strong else rs['physical']['C']
            pot={}
            for b,c in raw:
                b=int(b);grade=(b&31).bit_count()-((b>>5)&31).bit_count()
                power=(3-grade)//2 if i==strong else (1-grade)//2-1
                assert power>=0
                pot[b]=fmpq(c)*s**power
        f=exmap(pot,M)
        f={m0:shift(v0,1+int(bool(m0&16))-int(bool(m0&512))) for m0,v0 in f.items()}
        assert not iv(f,p)
        if i<8:
            assert f==pot and all(v.degree()==0 for v in p.values())
        forms.append(f)
        if i==weak:
            for label,c in rs['physical']['H']:
                a,b=literal_eval(label)
                g=sum(1 if j<5 else -1 if j<10 else 0 for j in (a,b));q=fmpq(c)*s**((1-g)//2-1)
                for x,vx in M[a].items():
                    for y,vy in M[b].items():
                        z=shift(q*vx*vy,1+wgt(x)+wgt(y))
                        H[x,y]=H.get((x,y),0)+z
                        if a!=b:H[y,x]=H.get((y,x),0)+z
            H=clean(H)
    assert all(sum(p.get(i,0) for p in ps)==0 for i in range(11))
    return ps,forms,H,n,strong,weak
def principal(n,den,target,scale):
    # n/den = x^10 times the unregularized tensor. Only x^0 through x^8 enter.
    n,den=poly(n),poly(den);assert den[0]
    ys=[]
    for i in range(10):ys.append((n[i]-sum(den[j]*ys[i-j] for j in range(1,i+1)))/den[0])
    assert not any(ys[1::2])
    result=scale*sum(v*target**(i//2-5) for i,v in enumerate(ys) if i%2==0)
    return str(result),list(map(str,ys[::2]))
def tests():
    base=read('A0021-principal-upper');root=read('A0021-pole-upper-short')
    target=fmpq(base['target']);scale=fmpq(base['scale']);ref=read('A0019-upper-tensor')
    sites=[site(0,j) for j in range(8)]
    values=[]
    for i,z in enumerate(sites):
        ps,F,H,n,b,m=z
        nonzero=lambda v:min(j for q in v.values() for j in range(q.degree()+1) if q[j])
        def degrees(x):return [nonzero(x),max(q.degree() for q in x.values())]
        values.append(dict(axis=i,charged_three_form_degrees=[degrees(F[b]),degrees(F[m])],charged_metric_degrees=degrees(H),
                           charged_momentum_degrees=[degrees(ps[b]),degrees(ps[m])]))
    z=site(ref['fixture'],ref['orientation_axis']);ps,fs,H,n,b,m=z
    num=evaluate((ps,fs,None,b,m),n,ref['ordered_operator'])
    top,co=principal(num,ONE,target,scale)
    assert top==ref['original']=='3/1408'
    checks=[]
    for row,want in zip(root['actual_nine_field_controls'],base['actual_nine_field_controls']):
        z=site(row['fixture'],row['charged_orientation_axis']);ps,fs,H,n,b,m=z;j=row['merged']
        # Both input fields of the physical Einstein current have already received their factor x.
        bf=wedge(blade(ps[b]),fs[b]);ff=wedge(blade(ps[j]),fs[j])
        raw=stress(bf,ff);tr=poly(trh(raw))/9
        B=clean({(i,k):-raw.get((i,k),0)+int(i==dual(k))*tr for i in range(11) for k in range(11)})
        pm=clean({v:ps[b].get(v,0)+ps[j].get(v,0) for v in range(11)})
        p={i:v for i,v in enumerate(ps) if i not in (j,b)};p[b]=pm
        legs={i:fs[i] for i in p if i!=b};pack=p,legs,B,n
        body=prod(val_factor(pack,k,t) for k,t in row['ordered_nine_field_tensor'])/sd(n,n)**3
        den=sd(pm,pm)
        got,y=principal(body,den,target,scale)
        assert got==want['exact_two_value_result'],(got,want)
        checks.append(dict(merged=j,fixture=row['fixture'],orientation=row['charged_orientation_axis'],mass_coefficients=list(map(str,den.coeffs())),
                           numerator_over_mass_even_coefficients=y,principal_read=got))
    masses=[]
    for m in range(1,255):
        k=sites[0][0][8].copy()
        for i in range(8):
            if m>>i&1:k=clean({v:k.get(v,0)+sites[0][0][i].get(v,0) for v in range(11)})
        den=sd(k,k);assert den[0] and den.degree()<=2 and not den[1];masses.append(str(den[0]))
    return dict(plane_normal={4:-1,9:1},common_neutral_fields=8,all_orientations=values,
                one_charge_unit_masses_at_zero=len(masses),smallest_absolute_mass=str(min(abs(fmpq(v)) for v in masses)),
                top_even_coefficients=co,principal_top=top,physical_nine_field_checks=checks,
                universal_maximum_pole_order_in_z=5,required_regular_x_degrees=[0,2,4,6,8],
                target=str(target),scale=str(scale),method='polynomial first-chart boost to fixed n and exact Taylor division over Q')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=tests();publish('B19-upper-jet.json',z,v.verify)
    print(z['principal_top'],z['top_even_coefficients'],[r['principal_read'] for r in z['physical_nine_field_checks']],z['all_orientations'][:2])
