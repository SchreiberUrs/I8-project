"""Align the minority polarization with the main-plane recoil chart, for all 12 five-to-three bases."""
from rank_three_quadratic_center import *
def run(save):
    ref=hc.HERE/'five-three-ordinary-exact.json';rec=json.loads(ref.read_bytes());U=[tuple(Q(j==i) for i in range(4)) for j in range(4)]
    h=[tuple(map(int,z)) for z in H];total=tuple(sum(m*v[i] for m,v in zip(PAT,h)) for i in range(4));T=tuple(map(Q,TARGET));a=scale(Q(1,21),U[0]);u0=(4,1,0,0);ell=(0,1,0,-Q(2,3))
    if '--adapted' in sys.argv:u0=(-4,0,2,3);ell=scale(-Q(1,2),ell)
    w=next(x for x in U if det(transpose([T,u0,a,x])));bt=transpose([T,u0,a,w]);parts=[tuple(sum(n*v[i] for n,v in zip(c,h)) for i in range(4)) for c in product(*(range(v+1) for v in PAT)) if any(c) and c!=PAT]
    out=[];mins=[];rng=Random(872387);bs=bases(4);pairs=sorted(set(tuple(k) for k,L in rec['support']))
    for i,mode,t in pairs:
        u,v=bs[i];u,v=(u+t*v,v) if mode=='upper' else (u,v+t*u);u=tuple(map(int,u));v=tuple(map(int,v))
        q=next(x for x in U if det(transpose([total,u,v,x])));B=transpose([total,u,v,q]);bi=inverse(B);d=Q(det(B),det(bt))
        for attempt in range(500):
            b=scale(d,w)
            for x in [T,u0,a]:b=add(b,scale(rng.randint(-20,20),x))
            C=mat(transpose([T,u0,a,b]),bi);hs=[image(C,y) for y in h];zs=[dot(ell,y) for y in hs];ps=[add(y,scale(-z,u0)) for y,z in zip(hs,zs)]
            masses=[dot(r,image(C,x)) for x in parts for r in RHO]
            if all(masses) and all(any(y[2:]) for y in ps):break
        else:raise ValueError(('no aligned center',i,mode,t))
        assert det(C)==1 and image(C,u)==u0 and image(C,v)==a and image(C,total)==T
        out.append(dict(color_pair=[i,mode,t],center=show(C),centered_frequencies=show(hs),rank_three_frequencies=show(ps),normal_components=list(map(str,zs)),minority_at_center=list(map(str,a)),trial=attempt,minimum_absolute_pairing=str(min(map(abs,masses)))))
        mins.extend(masses)
    z=dict(input_sha256=sha256(ref.read_bytes()).hexdigest(),common_normal_vector=u0,common_normal_covector=list(map(str,ell)),minority=list(map(str,a)),centers=out,least_pairing=str(min(map(abs,mins))))
    if save:(hc.HERE/('rank-three-axis-centers.json' if '--adapted' in sys.argv else 'rank-three-aligned-centers.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('aligned centers',len(out),'minimum',z['least_pairing'],'attempts',[x['trial'] for x in out],flush=True)
def show(x):return [list(map(str,r)) for r in x]
if __name__=='__main__':run('--save' in sys.argv)


