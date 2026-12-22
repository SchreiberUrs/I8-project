"""Rank-two Gram pencil preserving all eight original B10 waves; projected mixed Euler residual."""
from fractions import Fraction as Q
from itertools import combinations,product
from random import Random
from ast import literal_eval
from functools import cache
from collections import Counter
from time import perf_counter
import json
from A0019_upper_pencil import ROOT,chart,add,sc,ip,controls,compact
from A0019_nine_forms import vp,form,weight
from A0019_upper_tensor import transformed,evaluate,sd
from A0019_eleven_volume import vec,blade,wedge,clean,iv
from A0012_boson_response import stress,cs_source,divergence,hact,trh
from flint import fmpq_mat
H,V,P=chart()
U=tuple(V[8]);X1=(-1,-2,-3,-5,-1);X2=(1,0,0,0,1)
@cache
def charges():return json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
@cache
def fixture(i):return vp.load_public()[0][i][2]
def gram(c):return [[int(j==4)*c[i]+int(i==4)*c[j] for j in range(5)] for i in range(5)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def dirs():
    rng=Random(282);tot=add(*H[:8]);g=gram(U)
    for _ in range(100):
        a,b,c=[rng.randint(-9,9) for j in range(3)];base=(a,b,c,-Q(a*tot[0]+b*tot[1]+c*tot[2],tot[3]),0);h=gram(base)
        (aa,bb),(cc,dd)=[(ip(x,x,g),ip(x,x,h)) for x in (X1,X2)]
        det=aa*dd-bb*cc
        if not det:continue
        rows=[]
        for i in range(2,80):
            s=(2*i*i*dd-2*bb)/det;t=(2*aa-2*cc*i*i)/det
            if not s or not t:continue
            sh=add(sc(s,U),sc(t,base))
            z=[dot(sh,add(*(H[j] for j in I))) for n in range(1,8) for I in combinations(range(8),n)]
            if min(map(abs,z)):
                rows.append((i,s,t,tuple(sh),min(map(abs,z))))
            if len(rows)==12:break
        if len(rows)<12:continue
        roots=[Q(i*i) for i,s,t,c,_ in rows];target=aa/cc
        Vv=fmpq_mat([[str(z**l) for z in roots] for l in range(-6,6)])
        want=[2/cc*target**l if l<0 else 0 for l in range(-6,6)];sol=Vv.solve(fmpq_mat([[str(x)] for x in want]))
        w=[Q(str(sol[j,0])) for j in range(12)];return base,rows,w
    raise ArithmeticError('no regular one-charge pencil')
def tensor2(f,maps):
    res=Counter()
    for (a,b),v in f.items():
        for i,x in maps[a].items():
            for j,y in maps[b].items():res[i,j]+=v*x*y
    return clean(dict(res))
def site(f,oa,s,t,base):
    c=add(sc(s,U),sc(t,base));m=9-oa//4;b=8+oa//4
    pos=charges()[oa];forms=[form(H[i],tuple(fixture(f)[i])+(0,))[1][1] for i in range(8)]+[{},{}]
    forms[b]={int(k):Q(v)*s**((3-weight(int(k)))//2) for k,v in pos['charged_C']}
    forms[m]={int(k):Q(v)*s**((1-weight(int(k)))//2-1) for k,v in pos['physical']['C']}
    hh={}
    for k,z in pos['physical']['H']:
        i,j=literal_eval(k)
        w=sum(1 if v<5 else -1 if v<10 else 0 for v in (i,j));a=Q(z)*s**((1-w)//2-1);hh[i,j]=hh[j,i]=a
    fields=[];mom=[]
    for i,p in enumerate(H):
        d=sc(t*p[4],base);first=next(j for j,v in enumerate(p) if v)
        n=[Q(int(j==first),p[first]) for j in range(5)]
        maps=[{j:1} if j>=5 else clean({j:1,**{5+l:n[j]*d[l]-d[j]*n[l] for l in range(5)}}) for j in range(11)]
        mom.append(vec(list(p)+sc(p[4],c)+[0]));fields.append(transformed(forms[i],maps))
        assert not iv(fields[-1],mom[-1])
        if i==m:hh=tensor2(hh,maps)
    def normal(x):return vec(list(x)+[0,0,0,0,-dot(x,c),0])
    return (mom,fields,normal,b,m),hh
def mixed(z,Hm,x):
    mom,fs,nn,b,m=z;h=sc(Q(1,x[4]),x[:4])
    maps=[{i:1} for i in range(11)]
    maps[4]=clean({4:1,**{i:-v for i,v in enumerate(h)}})
    for i,v in enumerate(h):maps[5+i]=clean({5+i:1,9:v})
    def lin(p):return clean({j:sum(v*maps[i].get(j,0) for i,v in p.items()) for j in range(11)})
    pp=lin(mom[b]);qq=lin(mom[m]);nn=lin(nn(x));assert all(k in (4,9) for k in nn)
    p=[pp.get(i,0)+qq.get(i,0) for i in range(11)];assert all(not x for x in p[4:])
    bf=wedge(blade(pp),transformed(fs[b],maps));mf=wedge(blade(qq),transformed(fs[m],maps));hm=tensor2(Hm,maps)
    output=[stress(bf,mf),cs_source(bf,mf),divergence(p,hact(hm,bf))]
    # The physical metric is traceless, so the volume trace term in Maxwell vanishes.
    assert not trh(hm)
    def wt(i):return 1 if i<4 else -1 if i in range(5,9) else 0
    return [{k:v for k,v in q.items() if sum(wt(i) for i in (k if j==0 else tuple(i for i in range(11) if k>>i&1)))==-2} for j,q in enumerate(output)]
def main():
    st=perf_counter();controls();base,rows,w=dirs();ref=json.loads((ROOT/'A0019-upper-tensor.json').read_bytes());op=ref['ordered_operator']
    r=[];ex=None
    for (i,s,t,c,mi),lam in zip(rows,w):
        controls();a=[]
        for x in (X1,X2):
            sums=[Counter() for k in range(3)];sizes=[];vals=[]
            for o in range(8):
                z,h=site(ref['fixture'],o,s,t,base);qs=mixed(z,h,x)
                if o==ref['orientation_axis']:v=evaluate(z,z[2](x),op)
                weight=Q(charges()[o]['trace_over_lift_volume']);sizes.append(list(map(len,qs)))
                for bag,d in zip(sums,qs):
                    for k,q in d.items():bag[k]+=weight*q
            assert not any(any(q) for q in sizes),sizes
            if ex is None:ex=[{str(k):str(v) for k,v in sorted(z.items()) if v} for z in sums]
            a.append(dict(individual_support=sizes,signed_support=[sum(bool(v) for v in z.values()) for z in sums],tensor=str(v)))
        G=gram(c);Ngram=ip(X1,X1,G)*ip(X2,X2,G)-ip(X1,X2,G)**2
        assert Ngram<0 and ip(X1,X1,G)==2*i*i and ip(X2,X2,G)==2
        r.append(dict(common_normal_Gram_determinant=str(Ngram),root=i,s=str(s),t=str(t),shear=list(map(str,c)),minimum_one_charge_pairing=str(mi),weight=str(lam),charts=a))
    val=sum(z*(Q(row['charts'][0]['tensor'])-Q(row['charts'][1]['tensor'])) for z,row in zip(w,r))
    assert val==Q(ref['original'])
    print(json.dumps(dict(pencil_direction=list(map(str,base)),rows=r,original=ref['original'],reconstructed=str(val),
        signed_sources_at_first_chart=ex,all_single_charge_tests=12*508,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

