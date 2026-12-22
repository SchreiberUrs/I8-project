"""Evaluate the 31-site Cayley control entirely over Q, including all proper masses.

The program uses the released D9 centre, actual neutral polarization fixture and the
charged CJS coefficient input. Contractions use three-by-three Gram determinants.
No track-A recoil, tensor, interpolation or chart implementation is called.
"""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import lcm,prod
from zipfile import ZipFile
import argparse
import json
import numpy as np

from B18_flags import WORK,publish

A=WORK.parents[1]/'two-loop-A'/'work'
CERT=WORK.parents[3]/'I8'/'2-evidence'/'provenance'/'collab'/'certificates'
D9=CERT/'order3-diagnostics'/'ordinary-transfer'/'D9-ordinary-ten-wave.zip'
SEP=CERT/'order3-centered-separation'/'order3-centered-separation.zip'
DUAL=[5,6,7,8,9,0,1,2,3,4,10]
CUTS=np.array([[int(mask>>k&1) for k in range(10)] for mask in range(1<<9)
               if 2<=mask.bit_count()<=8],dtype=object)
I11=np.eye(11,dtype=object)


def data(file):
    return json.loads((A/file).read_bytes())


def det3(m):
    (a,b,c),(d,e,f),(g,h,i)=m
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def sign(t):
    return (-1)**sum(a>b for i,a in enumerate(t) for b in t[i+1:])


def neutral(h,pol):
    result={}
    for tri in combinations(range(5),3):
        a,b=sorted(set(range(5))-set(tri))
        c=sign((a,b)+tri)*(h[a]*pol[b]-h[b]*pol[a])
        if c:
            result[tuple(i+5 for i in tri)]=Q(c)
    return result


def integral(a):
    arr=np.array(a,dtype=object)
    den=lcm(*(Q(x).denominator for x in arr.flat))
    return np.array([int(Q(x)*den) for x in arr.flat],dtype=object).reshape(arr.shape),den


def tensors(h,pol,charged,axis,s,t,G1,norms):
    # Column identifiers in a single list carry their physical rotation groups.
    ray=np.array([Q(v,22) for v in (-5,6,-5,6,0)],dtype=object)
    e5=np.eye(5,dtype=object)[:,4]
    M=t*G1/2+s*np.outer(ray,e5)
    # Both operations here use exact rational entries.
    H=np.asarray(h,dtype=object)
    P=np.concatenate((H,H@M.T,np.zeros((10,1),dtype=object)),axis=1)
    assert not any(P.sum(axis=0)) and all(row@row[DUAL]==0 for row in P)
    vectors=list(P);legs=list(range(10));labels=[]
    for i,hh in enumerate(H):
        a=next(j for j,q in enumerate(hh) if q)
        n=np.eye(5,dtype=object)[:,a]*Q(1,hh[a])
        d=t*(G1@hh)/2
        trans=I11.copy()
        trans[5:10,:5]=np.outer(d,n)-np.outer(n,d)
        assert np.array_equal(trans.T@I11[DUAL,:]@trans,I11[DUAL,:])
        if i<8:
            body=neutral(hh,list(pol[i])+[0])
        else:
            bare=i==8+axis//4
            entries=charged['charged_C'] if bare else charged['physical']['C']
            body={}
            for mask,value in entries:
                tri=tuple(k for k in range(11) if int(mask)>>k&1)
                w=sum(1 if k<5 else -1 if k<10 else 0 for k in tri)
                power=(3-w)//2 if bare else (1-w)//2-1
                body[tri]=Q(value)*s**power
        used={k for tri,coef in body.items() if coef for k in tri}
        columns={}
        for k in sorted(used):
            columns[k]=len(vectors)
            vectors.append(trans[:,k]);legs.append(i)
        den=lcm(*(c.denominator for c in body.values()))
        labels.append(([(tuple(columns[k] for k in tri),int(c*den)) for tri,c in body.items() if c],den))
    normal_ids=[]
    for x in norms:
        normal_ids.append(len(vectors))
        v=np.concatenate((x,-M.T@x,[0]))
        assert not any(P@v[DUAL])
        vectors.append(v);legs.append(-1)
    full,scale=integral(vectors)
    return full,scale,np.array(legs),labels,normal_ids,P


def prepare(x,labels,normals,op,charged_index):
    i,j,pa,pb,rest,triples,pairs=op
    fields=[z[0] for z in labels]
    b=charged_index;m=17-b
    # A wedge inner product is a determinant of its individual cross inner products.
    fixed_inner=sum(a*d*det3([[x[t,u] for u in I] for t in J])
                    for J,a in fields[b] for I,d in fields[i])
    def contracted(terms,p,q):
        z={}
        for (a,b,c),coef in terms:
            for u,v,k in ((a,b,c),(b,c,a),(c,a,b)):
                z[k]=z.get(k,0)+coef*(x[p,u]*x[q,v]-x[p,v]*x[q,u])
        return z
    def triple(form,p,q,r):
        return sum(val*x[k,r] for k,val in contracted(form,p,q).items())
    u=contracted(fields[m],*pa)
    v=contracted(fields[j],*pb)
    constant=fixed_inner*sum(a*d*x[r,k] for r,a in u.items() for k,d in v.items())
    for k,p in zip(rest[:4],triples):
        constant*=triple(fields[k],*p)
    result=[]
    for normal in normals:
        value=constant*prod(triple(fields[k],normal,*p) for k,p in zip(rest[4:],pairs))
        result.append(Q(value,x[normal,normal]))
    return result


def barycentric(nodes,point=0):
    return [prod(Q(point-t,s-t) for t in nodes if s!=t) for s in nodes]


def outer_weights(roots,ratio,scale):
    # Polynomial interpolation after multiplying the Laurent input by z^6.
    ans=[]
    for r in roots:
        poly=[Q(1)]
        for t in roots:
            if t==r:continue
            cur=[Q(0)]*(len(poly)+1)
            for i,c in enumerate(poly):
                cur[i]-=c*t/(r-t);cur[i+1]+=c/(r-t)
            poly=cur
        ans.append(scale*r**6*sum(poly[k]*ratio**(k-6) for k in range(6)))
    return ans


def run():
    with ZipFile(D9) as z:
        H=np.array(json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'],dtype=object)
    stored=data('A0019-upper-tensor.json')
    axis=stored['orientation_axis'];operator=stored['ordered_operator']
    with ZipFile(SEP) as z:
        pol=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures'][stored['fixture']][2]
    charge=data('A0012-onepoint-contact.json')['charged'][axis]
    g=data('A0019-normal-vacua.json')['rank_five_chart']
    g0=np.array([[Q(v) for v in line] for line in g['screened_Gram']],dtype=object)
    g1=np.array([[Q(v) for v in line] for line in g['example_Gram']],dtype=object)
    x1=np.array([-1,-2,-3,-5,-1],dtype=object);x2=np.array([1,0,0,0,1],dtype=object)
    s1=x1@g0@x1;s2=x2@g0@x2
    sites=data('A0020-cayley.json')['rows'];roots=[Q(q['root']**2) for q in sites]
    outer=outer_weights(roots,s1/s2,Q(2)/s2)
    assert len(CUTS)==501
    rows=[];answer=Q()
    def scaled_value(raw,D,forms,ns):
        gram=raw@raw[:,DUAL].T
        return [v/(D**50*prod(q[1] for q in forms)) for v in
                prepare(gram,forms,ns,operator,8+axis//4)]
    def center(s,t):
        return tensors(H,pol,charge,axis,s,t,g1,(x1,x2))
    raw,D,legs,forms,ns,p0=center(Q(1),Q(0))
    original=scaled_value(raw,D,forms,ns)[0]
    assert original==Q(3,1408)
    for site,r,lam in zip(sites,roots,outer):
        s,t=Q(site['s']),Q(site['t'])
        G=s*g0+t*g1
        assert x1@G@x1==2*r and x2@G@x2==2 and Q(site['outer_weight'])==lam
        raw,D,legs,forms,ns,pp=center(s,t)
        assert np.array_equal(pp@pp[:,DUAL].T,H@G@H.T)
        a=np.array(site['a'],dtype=object);b=np.array(site['b'],dtype=object)
        frame=np.asarray([pp[k] for k in (0,2,4,5,8)],dtype=object)
        assert np.array_equal(H@frame,pp)
        aa=a@frame;bb=b@frame
        K=np.outer(aa,bb[DUAL])-np.outer(bb,aa[DUAL])
        Kint,kden=integral(K)
        delta=(aa@aa[DUAL])*(bb@bb[DUAL])-(aa@bb[DUAL])**2
        assert delta==Q(site['delta'])
        d2=delta*kden*kden
        assert d2.denominator==1
        split=site['split']
        assert not any(Kint@raw[split].sum(axis=0))
        assert all(not any(Kint@raw[i]) for i in ns)
        selected=np.isin(legs,split)
        Ksq=Kint@Kint
        nodes=site['nodes'];weights=barycentric(nodes)
        assert all(sum(c*t**k for c,t in zip(weights,nodes))==int(k==0) for k in range(31))
        expected=scaled_value(raw,D,forms,ns)
        recovered=[Q(),Q()];history=sha256();nonzero=0
        for w,l in zip(nodes,weights):
            denom=kden*kden+w*w*int(d2)
            assert denom
            rot=denom*I11+2*w*kden*Kint+2*w*w*Ksq
            assert np.array_equal((kden*I11-w*Kint)@rot,denom*(kden*I11+w*Kint))
            v=raw*denom
            v[selected]=raw[selected]@rot.T
            p=v[:10]
            assert not any(p.sum(axis=0)) and not any((p*p[:,DUAL]).sum(axis=1))
            channel=CUTS@p
            masses=(channel*channel[:,DUAL]).sum(axis=1)
            assert all(masses)
            nonzero+=len(masses)
            val=scaled_value(v,D*denom,forms,ns)
            history.update(('/'.join(map(str,val))+'\n').encode())
            for i,u in enumerate(val):
                recovered[i]+=l*(1+delta*w*w)**15*u
        assert len(nodes)==31 and recovered==expected
        answer+=lam*(recovered[0]-recovered[1])
        rows.append({'root':site['root'],'exact_channel_tests':nonzero,'rational_centres':list(map(str,expected)),
                     'site_values_sha256':history.hexdigest()})
    assert answer==original
    return {'original':str(original),'rational_reconstructed':str(answer),'slopes':rows,
            'rational_regular_products':len(rows)*31*2,'proper_channels_proved_nonzero_over_Q':sum(r['exact_channel_tests'] for r in rows),
            'price':len(rows)*31*2*231*8*2,'method':'public wave inputs, integer Gram determinants and exact rational Cayley interpolation'}


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--verify',action='store_true');check=cli.parse_args().verify
    result=run()
    publish('B18-upper.json',result,check)
    print(result['rational_reconstructed'],result['proper_channels_proved_nonzero_over_Q'],result['price'],flush=True)
