"""Raw compensated SUSY boundary on two neutral form waves, before action counterterm evaluation."""
from A0012_neutral_background import *
from A0012_nine_plane import qmatrix
from hashlib import sha256
from time import perf_counter
def testpair(k1,k2,V):
    h,a=k1;g,b=k2;hs,g1=V[k1];gs,g2=V[k2]
    l=G['charge'](sparse(h),g2,hs)[1]
    r=G['charge'](sparse(g),g1,gs)[1]
    y=combine((1,l),(1,r));q=add(h,g)
    d=Q(str(qmatrix([h[:4],a[:4],g[:4],b[:4]]).det()))
    ref=odd(q,unit(5,4))[1]
    factor=0
    if d:
        i=next(iter(ref));factor=Q(y.get(i,0),ref[i]*d)
    assert y=={k:factor*d*w for k,w in ref.items() if factor*d*w},(q,d,y,ref)
    return d,factor
def main():
    st=perf_counter();h=center();fun,ww=vp.load_public();V={};seen={};factors=set();tot=nz=0
    for row,z in enumerate(ww):
        if not z:continue
        keys=tuple((tuple(p),tuple(a)+(0,)) for p,a in zip(h,fun[row][2]))
        for k in keys:
            if k not in V:
                p,a=k;t=form(p,a);V[k]=t,compensated(tuple(p)+(0,)*6,t)['susy']
        for i,j in combinations(range(8),2):
            pair=(keys[i],keys[j])
            if pair not in seen:seen[pair]=testpair(*pair,V)
            d,x=seen[pair];tot+=1;nz+=bool(d)
            if d:factors.add(x)
    assert len(factors)==1 and 0 not in factors
    print(json.dumps(dict(rows=231,all_pairs=tot,nonzero=nz,unique_pairs=len(seen),unique_waves=len(V),raw_ordered_sum_factor=str(factors.pop()),time=perf_counter()-st)))
if __name__=='__main__':main()

