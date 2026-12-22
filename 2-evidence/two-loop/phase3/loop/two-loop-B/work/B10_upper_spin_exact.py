"""Independent integer anchor contractions and octahedrally symmetric exact integration of Haar spin zero."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import lcm
from pathlib import Path
from hashlib import sha256
from time import perf_counter
from zipfile import ZipFile
import json
import numpy as np
from B10_contact_exact import W,PACK,SEP,D2,A,neutral,as_dict,strength,inn,normal_pair,inner_forms,matchings
from B10_normal_trace import fmpq_mat,fmpq

def orbit_moment(d):
    v=tuple(Q(x*x,sum(t*t for t in d)) for x in d)
    a,b,c=v
    e2=a*b+a*c+b*c;e3=a*b*c
    return (Q(1),e2,e3,e2**2)

def matrix(a):
    return fmpq_mat([[fmpq(v.numerator,v.denominator) for v in r] for r in a])

def cubature(basis,vals):
    # Sphere coordinate squares are Dirichlet(1/2,1/2,1/2).
    # <e2>=1/5, <e3>=1/105; <e2^2>=3< X^4 Y^4 >+6< X^4 Y^2 Z^2 >=1/21.
    dirs=[(0,0,1),(0,1,1),(1,1,1),(0,1,2)]
    tar=matrix([[Q(1),Q(1,5),Q(1,105),Q(1,21)]])
    ow=tar*matrix([orbit_moment(d) for d in dirs]).inv()
    weights=[Q(str(ow[0,i])) for i in range(4)]
    assert sum(weights)==1
    z=Q()
    for d,w in zip(dirs,weights):
        perm=set(permutations(d));r=sum(v*v for v in d)
        for x,y,_ in perm:
            # Integrating both signs kills odd powers of the imaginary mixed component.
            sa=Q(r-x*x,2*r);nb=Q(y*y-r,2*r);cr=Q(x*y,2*r)
            z+=w/len(perm)*sum(c*sa**i*nb**j*cr**k*(-1)**(k//2)
                 for (i,j,k),c in zip(basis,vals) if not k%2)
    return z,weights

def operator():
    with ZipFile(PACK) as z:hard=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    with ZipFile(SEP) as z:fixtures=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    data=json.loads((A/'A0012-onepoint-contact.json').read_bytes())['charged']
    rows=[(j,r) for j,v in enumerate(weights) if v for r in range(len(data))]
    p=[tuple([22*b for b in h]+[(int(i==8)-int(i==9))*x for x in (-5,6,-5,6,0)]) for i,h in enumerate(hard)]
    n=[-1,-2,-3,-5,-1,0,0,0,0,1];s=n.copy();s[4]=1
    assert all(inn(h,n)==inn(h,s)==0 for h in p)
    ds=[1]*10;F=[];ev=[]
    for i in range(10):
        if i<8:
            pot=[neutral(hard[i],k) for k in range(4)]
            test=[[int(t) for t in fixtures[j][2][i]] for j,r in rows]
        else:
            raw=[z['charged_C'] if 8+z['orientation']==i else z['physical']['C'] for z in data]
            ds[i]=lcm(*(Q(v).denominator for z in raw for k,v in z)); pot=[as_dict(z,ds[i]) for z in raw]
            test=[[int(a==r) for a in range(8)] for _,r in rows]
        F.append([strength(p[i],v) for v in pot]);ev.append(np.asarray(test,dtype=object))
    cw=[Q(weights[j])*Q(data[r]['trace_over_lift_volume']) for j,r in rows]
    den=lcm(*(z.denominator for z in cw))
    ww=np.asarray([int(z*den) for z in cw],dtype=object)
    def pair(i,j,d,e):
        m=np.asarray([[inner_forms(f,g) for g in e] for f in d],dtype=object)
        return ((ev[i]@m)*ev[j]).sum(axis=1)
    # Independent unisolvent nodes with C=1 and triangular A,B. Literal 105 matchings.
    xy=[(a,b) for a in range(5) for b in range(5-a)]
    total=[0]*15
    for a in range(10):
        extra=[[[normal_pair(f,v,p[a]) for f in fs] for fs in F] for v in (s,n)]
        edges={}
        for i,j in combinations((v for v in range(10) if v!=a),2):
            xl,yl=extra
            edges[i,j]=(pair(i,j,xl[i],xl[j]),pair(i,j,yl[i],yl[j]),
                        pair(i,j,xl[i],yl[j])+pair(i,j,yl[i],xl[j]))
        for b in range(10):
            if a==b or not inn(p[a],p[b]):continue
            ab=pair(a,b,F[a],F[b])
            ix=np.flatnonzero(ab)
            if not len(ix):continue
            leave=tuple(i for i in range(10) if i not in (a,b))
            mat=list(matchings(leave));coef=ww[ix]*ab[ix]
            active={key:tuple(v[ix] for v in vecs) for key,vecs in edges.items() if b not in key}
            for k,(x,y) in enumerate(xy):
                E={key:x*xx+y*yy+zz for key,(xx,yy,zz) in active.items()}
                hz=sum(E[u]*E[v]*E[w]*E[z] for u,v,w,z in mat)
                total[k]+=int(coef@hz)*inn(p[a],p[b])
    # Four metrics are kept as coordinates in H.
    den*=22**20*ds[8]*ds[9]
    basis=[(4-j-k,j,k) for j in range(5) for k in range(5-j)]
    m=matrix([[Q(x**i*y**j) for i,j,k in basis] for x,y in xy])
    v=m.solve(matrix([[Q(t,den)] for t in total]))
    return basis,[Q(str(v[k,0])) for k in range(15)]

def main():
    t=perf_counter();basis,co=operator()
    value=lambda A,B,C:sum(u*A**i*B**j*C**k for (i,j,k),u in zip(basis,co))
    original=value(0,Q(-1,2),0);three=value(Q(1,2),Q(-1,2),0)
    singlet,ow=cubature(basis,co)
    assert original==Q(json.loads((W/'B10-contact-exact.json').read_bytes())['raw_upper'])
    j=json.loads((W/'B10-upper-spin.json').read_bytes())
    vals=[original,three,singlet,original-singlet]
    for ps,r in j['results'].items():
        p=int(ps)
        assert [v.numerator*pow(v.denominator,-1,p)%p for v in vals]==[r[k] for k in
              ('original','full_three_metric','Haar_of_regular_contact','positive_spin')]
    dest=W/'B10-upper-spin-exact.json'
    src=(Path(__file__),W/'B10-upper-spin.json',W/'B10_contact_exact.py',W/'B10-contact-exact.json',PACK,SEP,D2,A/'A0012-onepoint-contact.json')
    dest.write_text(json.dumps(dict(original=str(original),full_three_metric=str(three),Haar=str(singlet),
        positive=str(original-singlet),nonzero_H_coefficients=sum(bool(x) for x in co),basis=basis,
        H=list(map(str,co)),orbit_weights=list(map(str,ow)),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('rational denominators',[v.denominator for v in vals],'orbit weights',ow,'seconds',round(perf_counter()-t,3),
      'sha',sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

