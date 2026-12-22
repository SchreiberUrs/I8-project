"""Killing-spinor and Euler tests on the eight neutral closed three-forms."""
from A0012_charged_lift import *
from A0012_rigid_compensation import compensated
from A0012_cut_bridge import lspin,rspin
from itertools import combinations
def test(h,forms):
    ds=[];ps=[]
    for i,(p,F) in enumerate(zip(h,forms)):
        p11=tuple(p)+(0,)*6
        K=compensated(p11,F);ds.append(K.get('susy',{}));ps.append(sparse(p))
    ls=[];cs=[]
    for i,j in combinations(range(len(h)),2):
        a=G['charge'](ps[i],ds[j],forms[i])[1]
        b=G['charge'](ps[j],ds[i],forms[j])[1]
        z=combine((1,a),(1,b))
        ls.append((sum(bool(v) for v in a.values()),sum(bool(v) for v in b.values()),len(z)))
        q=combine((1,ps[i]),(1,ps[j]))
        n=next((k for k in q if q[k]),None)
        if n is None:cs.append(int(bool(z)));continue
        n={G['dual'](n):Q(1,q[n])}
        cs.append(len(combine((1,z),(-1,lspin(q,rspin(n,z))))))
    return dict(single_parameter_degrees=[sorted({int(k).bit_count() for k in z}) for z in ds],
                ordered_nonzeros=sum(a+b for a,b,c in ls),summed_nonzero_pairs=sum(bool(c) for a,b,c in ls),
                pairs_nonzero_mod_gauge=sum(bool(z) for z in cs),pairs=len(ls))
def main():
    hs=center();fun,w=vp.load_public();out=[]
    for row in [i for i,v in enumerate(w) if v][:3]:
        out.append(test(hs[:8],[form(h,tuple(a)+(0,)) for h,a in zip(hs,fun[row][2])]))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
