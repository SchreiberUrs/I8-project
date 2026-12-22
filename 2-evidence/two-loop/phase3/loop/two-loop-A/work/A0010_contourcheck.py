"""Repeat only the k1-marked GX cuts with the k3,k2 order exchanged.
The common k1-outer prescription is fixed. Only the three two-hard/low
walls change dominant variable. Their independently evaluated rational
difference calibrates the stationary pole normalization and sign."""
import A0010_gxexchange as G
import A0010_ordered as OrderedRing
from A0010_wallshift import leading,interp,br
from A0010_gxwall import F as Rat
from A0010_flags import *
from math import comb
def expected(fi):
    right=FLAGS[fi];hard=[(1,0),(0,1),(-1,-1)]
    old=[Rat(0),Rat(0)];new=old.copy();d=3
    for h in range(3):
        c=[br(r,hard[h]) for r in right];side=tuple([g for g in range(3) if g!=h]+[3]);xs=[0,1,2,3,4]
        for e,u,out in [(2,1,old),(1,2,new)]:
            vals=[]
            for x in xs:
                sc=[1]*4;sc[u]=x
                vals.append(leading(side,right,sc,d))
            au=[3,0,1,2][u]
            for b in range(au+1):
                n=2+au-b
                fac=-Rat((-1)**n*comb(n,2)*c[d]**2*c[u]**(au-b),c[e]**(n+1))
                for k in range(2):out[k]+=fac*interp(xs,[v[k] for v in vals],b)
    return [a-b for a,b in zip(old,new)]
def project(fi):
    controls();perm=(0,1,3,2);set0=OrderedRing.setregion;var0=F.var;quo0=G.quotient
    def set_(shape):
        set0(tuple(shape[i] for i in perm));OrderedRing.box=tuple(shape)
    OrderedRing.setregion=set_;F.var=lambda i:var0(perm.index(i))
    G.quotient=lambda n,d,k:quo0(n,d,tuple(k[i] for i in perm))
    try:
        hits=[];parts={}
        for th in (1,2):
            # shortlist uses a constant ring. map equal zero caps in the
            # original order before applying the permuted marked geometry.
            direct=shortlist(6,th,fi);assert direct
            vs=[]
            for i in range(6):
                controls();v,_,N=G.pick(6,i,th,fi,direct)
                vs.append(v);parts[f'{th}-{i}']=v
            hits.append((np.array(vs).sum(0)%P*pow(th,-1,P)%P).tolist())
        v=coefficient([1,4],hits,1)
    finally:OrderedRing.setregion=set0;F.var=var0;G.quotient=quo0
    base=json.loads((W/f'A0010-3210-GX-exchange-{fi}.json').read_bytes())['summary']['6']
    diff=(np.array(v)-np.array(base))%P;exp=expected(fi);want=[F.red(x) for x in exp]
    return dict(flag=fi,original=base,alternate=v,observed=diff.tolist(),
                expected_rational=list(map(str,exp)),expected_mod=want,matches=diff.tolist()==want,parts=parts)
if __name__=='__main__':print(json.dumps(project(int(sys.argv[1]) if len(sys.argv)>1 else 0),indent=2))

