"""Pole inventory of the complete stationary upper on the balanced rank-seven ten-wave sites."""
from rank_three_angular_sites import *
from collections import Counter
def tree(P,z,B,rho):
    g=(rho[0],rho[2],rho[3]+Q(2,3)*rho[1]);v=[x+b+(zz,) for x,b,zz in zip(P,B,z)];sub=subvecs(v[:9]);rs={}
    for mask,w in enumerate(sub):
        if not 2<=mask.bit_count()<=8:continue
        a=2*dot(w[:3],g)*int(bool(mask&256));mu=2*dot(w[:3],w[3:6])+w[6]**2
        assert mu
        s=-a/(2*mu)
        if mask&256:assert s;rs[mask&255]=s
        else:assert not s
    assert len(rs)==254
    return rs
def run(save):
    f=hc.HERE/'rank-three-balanced-sites.json';r=json.loads(f.read_bytes())['curves'];c=json.loads((hc.HERE/'rank-three-axis-centers.json').read_bytes())['centers']
    out=[];hist=Counter();same=Counter();cross=Counter();rank1=Counter();rmin=None
    for a,b in zip(c,r):
        P,z=parts(a);d=tuple(map(Q,b['split_velocities']));L=(add(z,d),add(z,scale(-1,d)),d)
        for zz,s in zip(L,b['regulator']):
            B=[tuple(map(Q,v)) for v in s['beta']]
            for tag,rho in enumerate(RHO):
                rs=tree(P,zz,B,rho);by={}
                for m,v in rs.items():by.setdefault(v,[]).append(m)
                for v,sets in by.items():
                    hist[len(sets)]+=1
                    if len(sets)>1:
                        for i,m in enumerate(sets):
                            for n in sets[i+1:]:
                                same[int((m&n) in (m,n))]+=1;cross[int(not(m&n) or (m|n)==255)]+=1
                rank1.update([len(set(rs[m] for m in rs if m.bit_count() in (1,7)))])
                mn=min(map(abs,by));rmin=mn if rmin is None else min(rmin,mn)
                out.append(dict(pair=b['color_pair'],split=s['x'],recoil=tag,distinct=len(by),roots=[str(rs[m]) for m in range(1,255)]))
    zz=dict(sites_sha256=sha256(f.read_bytes()).hexdigest(),centers_splits_recoils=len(out),slopes_checked=len(out)*501,distinct_nonzero_roots_histogram=dict(hist),nested_pair_counts=dict(same),disjoint_or_complement_disjoint_pair_counts=dict(cross),distinct_one_merger_root_counts=dict(rank1),least_absolute_nonzero_root=str(rmin),table=out)
    if save:(hc.HERE/'rank-seven-tree-poles.json').write_text(json.dumps(zz,indent=2)+'\n',encoding='ascii')
    print('nonzero squared-mass slopes',zz['slopes_checked'],'nonzero roots per site',min(x['distinct'] for x in out),max(x['distinct'] for x in out),'root multiplicities',dict(hist),'nested flags',dict(same),'one-merger roots',dict(rank1),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

