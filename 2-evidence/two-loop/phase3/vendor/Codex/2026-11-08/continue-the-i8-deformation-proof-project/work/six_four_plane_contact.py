"""Physical Spin8 interface of the reconstructed six-point four-plane wave."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb,prod
from pathlib import Path
import json,numpy as np
import six_octic_reconstruction as O
import six_lower_contact_control as C
B=C.M.B;F=C.F;H=C.M.H;c4=O.c4;m=O.m;ROOT=Path(__file__).resolve().parent

def frame(f):
    A=np.array(f['A'],dtype=object);h,a,b,c=f['v'];z=h*h+a*a+b*b+c*c
    mat=np.array([[h*h+a*a-b*b-c*c,2*(a*b-h*c),2*(a*c+h*b)],
        [2*(a*b+h*c),h*h-a*a+b*b-c*c,2*(b*c-h*a)],
        [2*(a*c-h*b),2*(b*c+h*a),h*h-a*a-b*b+c*c]],dtype=object)
    ls=list(map(tuple,(np.column_stack((A,(A@mat)*Q(1,z)))).T));signs=list(map(int,H.sgn))
    ts=[m.scale(z,d) for z,d in zip(ls,signs)];ls=[tuple(map(Q,z)) for z in ls]
    t3=[]
    for a,b,c in H.tri:
        v=[Q(0)]*6;v[a]=m.br(ts[b],ts[c]);v[b]=m.br(ts[c],ts[a]);v[c]=m.br(ts[a],ts[b]);t3.append(v)
    la,lb=t3[0],t3[-1];z=sum(a*a*sg for a,sg in zip(la,signs))
    u=[sg*(a-b)/(2*z) for a,b,sg in zip(la,lb,signs)];v=[sg*(a+b) for a,b,sg in zip(la,lb,signs)]
    assert sum(a*b*sg for a,b,sg in zip(u,v,signs))==1
    x=[c4.dot(u,a) for a in t3];y=[c4.dot(v,a) for a in t3]
    u2=[m.br(ts[i],ts[j]) for i,j in F.minors[2]]
    u4=[]
    for ix in F.minors[4]:
        i,j=sorted(set(range(6))-set(ix));u4.append(H.parity(ix+(i,j))*m.br(ls[i],ls[j]))
    return ls,ts,u,v,np.array(x,dtype=object),np.array(y,dtype=object),np.array(u2,dtype=object),np.array(u4,dtype=object)
def iv(ts):
    vs=[]
    for i,t in enumerate(ts):
        poly=[Q(1)]
        for j,z in enumerate(ts):
            if i!=j:
                s=Q(1,t-z);out=[Q(0)]*(len(poly)+1)
                for k,x in enumerate(poly):out[k]-=z*s*x;out[k+1]+=s*x
                poly=out
        vs.append(poly)
    return np.array(vs,dtype=object).T
def star(v):
    out={}
    for mask,x in v.items():
        inds=[(i+8)%16 for i in range(16) if mask>>i&1];other=sorted(set(range(16))-set(inds))
        out[sum(1<<i for i in other)]=x*H.parity(tuple(inds+other))
    return out
def cartan(l,t,u,v):
    mh=m.safe(l,t,2,m.f5,178);samples=[];ts=[];n=0
    for j in range(11,78):
        try:
            w=c4.lincomb((1,j),(u,v))
            values=O.evaluate(l,t,w,118)
            y=c4.evaluate(l,t,w,713)
        except ValueError:continue
        samples.append([y,values[2]-2*values[5],-2*values[6]]);ts.append(j)
        if len(ts)==9:break
    if len(ts)!=9:raise ValueError('bad frame')
    co=iv(ts)@np.array(samples,dtype=object);assert not any(co[5:,0])
    def wave(n,col):
        forms=B.basis(n,0,0)
        return B.summed((Q(co[j,col],comb(n,j)),z) for j,z in enumerate(forms))
    a={0:mh};b=wave(4,0);c=wave(8,1);d=wave(8,2)
    return (a,b,c,d,star(a),star(b))
def columns(rows,x,y,U2,U4):
    cols=[]
    for r in rows:
        a,b=r['a'],r['b'];k=a-b
        ts=list(range(k+1));ws={2:U2[None,:],3:x[None,:]+np.array(ts)[:,None]*y[None,:],4:U4[None,:]}
        for h in range(r['mult']):
            base=B.basis(a,b,h)
            for tab in r['tables']:
                z=C.phase(tuple(map(tuple,tab)),r['sign'])[None,:].astype(object)
                for raw in tab:
                    g=tuple(raw);z=z*ws[len(g)][:,F.maps[g]]
                vs=z.sum(axis=1)
                if len(vs)==1 and k:vs=np.repeat(vs,k+1)
                co=iv(ts)@vs
                cols.append(B.summed((Q(vv,comb(k,j)),w) for j,(vv,w) in enumerate(zip(co,base))))
    assert len(cols)==7;return cols
def allwaves(f,rows):
    l,t,u,v,x,y,u2,u4=frame(f)
    return columns(rows,x,y,u2,u4),cartan(l,t,u,v)
def residue(a,p):
    q=Q(a);return q.numerator*pow(q.denominator,-1,p)%p
def write_cache():
    rows=json.loads((ROOT/'six-lower-contact-14.json').read_text())['shapes']
    fs=json.loads((ROOT/'radial-flag-injection.json').read_text())['frames']
    saved=[];p=1009
    for ii,f in enumerate(fs):
        try:ct,ca=allwaves(f,rows)
        except (ValueError,ZeroDivisionError):continue
        ds=[B.broken(w) for w in (*ct,*ca)];ids=sorted(set().union(*ds));S=[[str(w.get(j,0)) for w in ds] for j in ids]
        saved.append(dict(frame=f,component=ids,mat=S))
        A=np.array([[residue(x,p) for x in r0] for frame0 in saved for r0 in frame0['mat']],dtype=np.int64)
        _,pivs,_=C.M.rr(A,p)
        print(ii,'all 7 contact + 6 Cartan defect columns pivots',pivs,flush=True)
        if len(saved)==6:break
    (ROOT/'six-four-plane-spin8.json').write_text(json.dumps(saved,separators=(',',':')))
if __name__=='__main__':write_cache()
