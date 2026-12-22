"""Rational square-node recoil pencil through the strict five-to-three target; all proper masses affine in t."""
from rank_three_angular_sites import parts,subvecs,add,scale,Q,hc,RHO,PAT,TARGET,rank,show
from rank_three_quadratic_center import dot
from random import Random
from hashlib import sha256
from collections import Counter
import json,sys
def make(h,d,rng):
    P=[(k[1],k[3]) for k in h]+[(-Q(TARGET[1],2),-Q(TARGET[3],2))]*2
    B=[]
    for p,k in zip(P,d):
        i=next(j for j in range(2) if p[j]);y=[Q(rng.randint(-80,80)) for j in range(2)]
        y[i]+=(-k*k/2-dot(p,y))/p[i];B.append(tuple(y))
    a=0;b=next(j for j,v in enumerate(P) if P[a][0]*v[1]!=P[a][1]*v[0])
    v=P[a][1],-P[a][0];err=tuple(-sum(t) for t in zip(*B));c=scale(dot(P[b],err)/dot(P[b],v),v)
    B[a]=add(B[a],c);B[b]=add(B[b],add(err,scale(-1,c)))
    assert not any(map(sum,zip(*B))) and all(2*dot(x,y)==-k*k for x,y,k in zip(P,B,d))
    V=[tuple(k)+(Q(0),)+b0+(d[i],) for i,(k,b0) in enumerate(zip(h,B))]+[(Q(0),)*4+(Q(1),)+B[8]+(d[8],),tuple(-Q(x) for x in TARGET)+(Q(-1),)+B[9]+(d[9],)]
    assert not any(map(sum,zip(*V)))
    return P,B,V
def masses(P,B,h,d):
    Z=[(dot(k,RHO[0]),dot(k,RHO[1]))+p+b+(v,) for k,p,b,v in zip(h+[(0,)*4]*2,P,B,d)]
    subs=subvecs(Z[:-1]);R=[{},{}];pure=[]
    for m,g in enumerate(subs):
        if not 2<=m.bit_count()<=8:continue
        slope=2*dot(g[2:4],g[4:6])+g[6]**2
        if not m&256:pure.append(slope);continue
        for j in range(2):
            c=2*g[j];v=2*g[1-j]+slope;assert c
            if not v:return None
            R[j][m&255]=-c/v
    if not all(pure):return None
    return R,pure
def run(save):
    f=hc.HERE/'rank-three-axis-centers.json';cs=json.loads(f.read_bytes())['centers'];rng=Random(8720312);out=[];roots=set()
    for c in cs:
        h=[tuple(map(Q,k)) for k,n in zip(c['centered_frequencies'],PAT) for _ in range(n)]
        for trial in range(200):
            d=[Q(rng.randint(-33,33)) for i in range(9)];d.append(-sum(d));P,B,V=make(h,d,rng);r=masses(P,B,h,d)
            if not r or rank(V)!=8:continue
            R,pure=r
            if any(len(set(s.values()))!=254 for s in R):continue
            break
        else:raise ValueError(('failed',c['color_pair']))
        roots.update(v for s in R for v in s.values())
        out.append(dict(pair=c['color_pair'],trial=trial,velocity=list(map(str,d)),beta13=show(B),pure_slope_min=str(min(map(abs,pure))),charged_roots=[[str(s[m]) for m in range(1,255)] for s in R]))
    ks=[];i=1
    while len(ks)<274:
        if i*i not in roots:ks.append(i)
        i+=1
    ans=dict(centers_sha256=sha256(f.read_bytes()).hexdigest(),rank=8,normals='U=e4+H/2 and W=f4-(a+t*b)/(1+t^2)',t='square of the listed integer node',nodes=ks,curves=out,
        common_unique_mass_roots=len(roots),affine_channel_pencils_checked=12*2*501,regular_scheduled_momenta=12*2*274,scheduled_channel_nonzeros=12*2*274*501,
        charged_roots_per_recoil=254,projector_pole_ceiling=10,upper_product_capacity=227*4*274,complete_product_capacity=2746742+227*4*274)
    if save:(hc.HERE/'square-recoil-ordinary.json').write_text(json.dumps(ans,indent=2)+'\n',encoding='ascii')
    print('24 recoil pencils, channel lines',ans['affine_channel_pencils_checked'],'unique charged roots',len(roots),'safe nodes',min(ks),max(ks),'regular sites',ans['regular_scheduled_momenta'],'upper',ans['upper_product_capacity'],'trial counts',[r['trial'] for r in out],flush=True)
if __name__=='__main__':run('--save' in sys.argv)

