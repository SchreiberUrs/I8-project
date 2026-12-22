"""Regular sites in the two orthogonal nine-plane charts for the quadratic strict detector."""
from rank_three_ordinary_curves import Q,dot,add,scale,tangent,subvecs,rank,hc,PAT,RHO,TARGET,show
from hashlib import sha256
from random import Random
import json,sys
def beta2(P,z,rng):
    X=[v[1:] for v in P];out=[]
    for x,k in zip(X,z):
        i=next(j for j in range(2) if x[j]);y=[Q(rng.randint(-18,18)),Q(0)];y[i]+=(-k*k/2-dot(x,y))/x[i];out.append(tuple(y))
    a=0;b=next(i for i,v in enumerate(X) if X[a][0]*v[1]-X[a][1]*v[0]);v=(X[a][1],-X[a][0])
    err=tuple(-sum(t) for t in zip(*out));c=scale(dot(X[b],err)/dot(X[b],v),v);out[a]=add(out[a],c);out[b]=add(out[b],add(err,scale(-1,c)))
    assert not any(map(sum,zip(*out))) and all(2*dot(x,y)==-k*k for x,y,k in zip(X,out,z))
    return [(0,)+y for y in out]
def parts(c):
    P=[tangent(tuple(map(Q,p))) for p,m in zip(c['rank_three_frequencies'],PAT) for _ in range(m)]+[scale(-Q(1,2),tangent(TARGET))]*2
    z=[Q(v) for v,m in zip(c['normal_components'],PAT) for _ in range(m)]+[Q(0)]*2
    return P,z
def masslines(P,z,B,rho):
    g=(rho[0],rho[2],rho[3]+Q(2,3)*rho[1]);K=[v+b+(k,) for v,b,k in zip(P,B,z)]
    sub=subvecs(K[:9]);out=[]
    for i,s in enumerate(sub):
        if not 2<=i.bit_count()<=8:continue
        top=s[:3];beta=s[3:6];k=s[6];base=2*dot(top,g)*int(bool(i&256));slope=2*dot(top,beta)+k*k
        out.append((base,slope))
    return out
def coords(P,z,B,rho,s):
    g=(rho[0],rho[2],rho[3]+Q(2,3)*rho[1]);return [x+add(scale(2*s,b),scale(int(i==8)-int(i==9),g))+(k,) for i,(x,k,b) in enumerate(zip(P,z,B))]
def run(save):
    f=hc.HERE/('rank-three-axis-centers.json' if '--adapted' in sys.argv else 'rank-three-aligned-centers.json');cens=json.loads(f.read_bytes());rng=Random(572034);out=[];bad=set();num=0;local=[]
    for c in cens['centers']:
        P,z=parts(c)
        for trial in range(300):
            slope=[Q(rng.randint(-23,23)) for i in range(9)];slope.append(-sum(slope));schedules=[];lines=[]
            for x in (1,2,3):
                zz=(add(z,scale(1 if x==1 else -1,slope)) if x!=3 else tuple(slope)) if '--balanced' in sys.argv else add(z,scale(x,slope));B=beta2(P,zz,rng);mass=[masslines(P,zz,B,r) for r in RHO]
                if any(not a and not b for rr in mass for a,b in rr):break
                if any(rank(coords(P,zz,B,r,Q(1,2)))!=7 for r in RHO):break
                schedules.append(dict(x=x,beta=show(B)));lines.extend(mass)
            if len(schedules)==3:break
        else:raise RuntimeError(('no regular schedule',c['color_pair']))
        bad.update(-a/b for rr in lines for a,b in rr if b)
        out.append(dict(color_pair=c['color_pair'],split_velocities=list(map(str,slope)),regulator=schedules,trial=trial));local.append(lines)
    nodes=[];j=1
    while len(nodes)<12:
        s=Q(j*j,2);j+=1
        if 2*s not in bad:nodes.append(s)
    mins=[]
    for L in local:
        for s in nodes:
            for rr in L:
                arr=[abs(a+2*s*b) for a,b in rr];assert all(arr);mins.append(min(arr));num+=len(arr)
    z=dict(centers_sha256=sha256(f.read_bytes()).hexdigest(),normal='u0+s*ell0',paired_normal='u0-s*ell0',square_volumes=list(map(str,[2*s for s in nodes])),s_nodes=list(map(str,nodes)),regularity_verified_mass_count=num,independent_channels=501,minimum_squared_mass_abs=str(min(mins)),minimum_rank_at_first_node=7,curves=out)
    if save:(hc.HERE/('rank-three-balanced-sites.json' if '--balanced' in sys.argv else 'rank-three-axis-sites.json' if '--adapted' in sys.argv else 'rank-three-angular-sites.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('12 color pairs, 3 splits, 2 hard momenta, square slopes',z['s_nodes'],'mass checks',num,'least',min(mins),'trials',[q['trial'] for q in out],flush=True)
if __name__=='__main__':run('--save' in sys.argv)



