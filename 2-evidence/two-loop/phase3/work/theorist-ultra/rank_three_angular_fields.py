"""Transverse three-forms and their normal weight components on both angular charts."""
from rank_three_angular_sites import parts,add,scale,Q,hc,show,PAT,TARGET,RHO,dot as coorddot
from clebsch_pencil_physical import at,ct,wedge,sums,ivec,ev,pad
from charged_killing_born import dot,stress,cs
from itertools import combinations
import json,sys
E=[ev(j) for j in range(11)];u=pad((4,1));ell=(0,)*5+(0,1,0,-Q(2,3),0,0);a=scale(Q(1,21),E[0]);H=pad(TARGET)
U=add(E[4],scale(Q(1,2),H));W=add(E[9],scale(-1,a));n=E[10]
load=lambda name:json.loads((hc.HERE/name).read_bytes())
ADAPTED='--adapted' in sys.argv
if ADAPTED:u=pad((-4,0,2,3));ell=scale(-Q(1,2),ell)
CENS=load('rank-three-axis-centers.json' if ADAPTED else 'rank-three-aligned-centers.json')['centers'];CUR=load('rank-three-balanced-sites.json' if '--balanced' in sys.argv else 'rank-three-axis-sites.json' if ADAPTED else 'rank-three-angular-sites.json')['curves'];RULE=load('five-three-ordinary-exact.json')
def raised(x):return pad((x[0],Q(2,3)*x[2],x[1],x[2]))
def lowered(x):
    x0,x1,x2=x;xi=(x0,-4*x0,x1,x2+Q(8,3)*x0)
    if ADAPTED:xi=add(xi,scale(-coorddot(xi,u[:4]),ell[5:9]))
    return (0,)*5+xi+(-coorddot(xi,TARGET)/Q(2),0)
def project(d,k,c):
    assert dot(d,k)==1
    return sums((1,c),(-1,wedge(d,ivec(k,c))))
def charge(c):
    def D(c):return sums((1,wedge(u,ivec(ell,c))),(-1,wedge(ell,ivec(u,c))))
    d=D(c);dd=D(d);return sums((1,c),(-1,dd)),sums((Q(1,2),dd),(Q(1,2),d))
def geom(row,j,x,s,t=Q(1),split=0,o=0):
    L,K=RULE['support'][row];idx=next(i for i,c in enumerate(CENS) if c['color_pair']==L);C=CENS[idx];R=CUR[idx];p,z=parts(C)
    split=x if not split else split
    cfg=next(y for y in R['regulator'] if y['x']==split);B=[tuple(map(Q,b)) for b in cfg['beta']]
    delta=tuple(map(Q,R['split_velocities']));zz=((add(z,scale(1 if x==1 else -1,delta)) if x!=3 else delta) if '--balanced' in sys.argv and x else add(z,scale(x,delta)));mn=[k for count,m in zip(K,PAT) for k in [0]*(m-count)+[1]*count]
    kb,ks,cb,cy,_,_=at(Q(0),j,o);hard=(kb,ks) if o==0 else (ks,kb);seeds=(cb,cy) if o==0 else (cy,cb)
    K=[];forms=[];d0=add(u,scale(s,ell))
    for i,(px,y,v) in enumerate(zip(p,B,zz)):
        base=raised(px) if i<8 else hard[i-8];kv=add(add(base,scale(t*v,d0)),scale(2*s*t*t,lowered(y)));K.append(kv)
        g=next(l for l in (1,2) if px[l]);ds=tuple(Q(h==g)/px[g] for h in range(3));d=lowered(ds)
        if s:
            assert dot(kv,kv)==0 and dot(kv,U)==dot(kv,W)==dot(kv,n)==dot(kv,add(u,scale(-s,ell)))==0
        if i<8:
            strict=add(raised(px),scale(t*v,u));rep=a if mn[i] else u;C0=hc.form(strict[:5],rep[:5]);ci=project(d,kv,C0)
            assert not ivec(kv,ci) and all(m&~(31<<5)==0 for m in ci)
            if not mn[i]:assert not ivec(u,ci)
            else:assert not ivec(a,ci)
            forms.append(ci)
        else:
            fs=[project(d,kv,h) for h in charge(seeds[i-8])];assert all(not ivec(kv,f) for f in fs);forms.append(fs)
    assert not any(map(sum,zip(*K)))
    return K,forms
def main():
    ct0=0;mx=0
    for row,j,x in [(0,0,1),(31,2,2),(112,3,3)]:
        K,F=geom(row,j,x,Q(2));ff=[wedge(p,c) for p,c in zip(K[:8],F[:8])]
        for i,k in combinations(range(8),2):
            assert not stress(ff[i],ff[k]) and not cs(ff[i],ff[k]);ct0+=1
        mx+=sum(bool(stress(wedge(K[8],f),q)) for f in F[8] for q in ff)
    print('ordinary physical pair stresses and CS vanish',ct0,'nonzero charged stress controls',mx)
if __name__=='__main__':main()



