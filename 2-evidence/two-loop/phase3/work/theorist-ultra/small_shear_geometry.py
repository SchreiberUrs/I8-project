"""Exact symplectic centers and regular rational normal pencils for the practical ninth-Killing detector."""
from small_shear_margins import frame,MARG,tables,W,np,hc
from clebsch_principal_pencil import RHO,H,K,plus,maxjoin
from fractions import Fraction as Q
from itertools import product
from functools import cache
from collections import Counter
from hashlib import sha256
from math import gcd,lcm
from random import Random
from time import monotonic
import json,sys
J=np.array([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]],dtype=object)
HH=np.array(H,dtype=object)
def shear(v,c):
    v=np.array(v,dtype=object)
    return np.eye(4,dtype=object)+c*np.outer(v,J@v)
def move(x,y):
    v=y-x;z=x@J@v
    return shear(v,Q(1,int(z))) if z else None
def summed(m,n,T):
    # An overcomplete set of proper subsets, including all true ones.
    out=set();total=sum(a*b for a,b in zip(m+n,T[0]+T[1]))
    for a in product(*(range(v+1) for v in m)):
        d=sum(a)
        if not 0<d<8:continue
        for b in product(*(range(v+1) for v in n)):
            if sum(b)!=d:continue
            q=sum(x*y for x,y in zip(a+b,T[0]+T[1]))
            for r in range(max(0,2-total+q),min(2,q)+1):out.add(a+b+(r,))
    return np.array(sorted(out),np.int64)
def center(m,n,K0,T,seed):
    G=np.array(K0[0]+K0[1]+[W],np.int64);z=np.array(m+n+(2,),np.int64)@G
    x=np.array(z,dtype=object);rng=Random(29341+seed);base=move(x,HH)
    if base is None:
        while True:
            a=np.array([rng.randint(-3,3) for _ in H],dtype=object);v,u=move(x,a),move(a,HH)
            if v is not None and u is not None:base=u@v;break
    cut=summed(m,n,T);D=cut@G
    for attempt in range(100):
        A=base.copy()
        if attempt:
            for t in range(2):
                w=np.array([rng.randint(-4,4) for j in range(4)],dtype=object)
                # Project into the symplectic perpendicular of H using its nonzero 0 component.
                w[2]-=Q(int(HH@J@w),int(HH[0]))
                assert not HH@J@w
                A=shear(w,Q(rng.choice([-2,-1,1,2])))@A
        assert np.array_equal(A@x,HH) and np.array_equal(A.T@J@A,J)
        rr=np.array(RHO,dtype=object)@A;den=lcm(*(Q(v).denominator for v in rr.flat))
        cov=np.array(rr*den,dtype=object);C=D.astype(object)@cov.T
        if np.all(C!=0):return A,cov,den,len(D),attempt,min(abs(v) for v in C.flat)
    raise ValueError('could not regularize',seed)
def occupied(m,n,T):
    out=[]
    for table in tables(m,n):
        t=[x for row in table for x in row];live=[3*i+j for i in range(2) for j in range(3) if t[3*i+j] and T[0][i]+T[1][j]]
        def once(p,q):
            outt=Counter({(j,0):int(a) for j,a in enumerate(t) if a})
            if q is None:
                outt[p,0]-=1;outt[p,2]+=1
            else:
                for x in (p,q):outt[x,0]-=1;outt[x,1]+=1
            return tuple(sorted((key,a) for key,a in outt.items() if a))
        for i,p in enumerate(live):
            if T[0][p//3]+T[1][p%3]==2:out.append(once(p,None))
            for q in live[i:]:
                if p!=q or t[p]>=2:out.append(once(p,q))
    return out
def profiles(occ,K0,cov):
    # Labelled subsets within each repeated-wave product; cache by momentum coordinates.
    @cache
    def moments(j,r):
        return tuple(map(int,cov@(np.array(K0[0][j//3]+K0[1][j%3]+r*W,dtype=object))))
    out=[]
    for table in occ:
        mom=[moments(j,r) for (j,r),n in table];maxi=tuple(n for jr,n in table);empty=(0,)*len(maxi)
        chain={empty:{}};press={};small=[]
        for a in sorted(product(*(range(k+1) for k in maxi)),key=sum):
            d=sum(a)
            if not 1<=d<=4:continue
            x=sum(k*v[0] for k,v in zip(a,mom));y=sum(k*v[1] for k,v in zip(a,mom));g=gcd(x,y)*(1 if y>0 else -1);assert x*y
            root=(-x//g,y//g);z=maxjoin([chain[a[:j]+(k-1,)+a[j+1:]] for j,k in enumerate(a) if k])
            z[root]=z.get(root,0)+1;chain[a]=z
            if d<=2:small.append(a)
        for a,da in chain.items():
            for b in [empty]+small:
                if any(s+t>u for s,t,u in zip(a,b,maxi)):continue
                for v,k in plus(da,chain[b]).items():press[v]=max(press.get(v,0),k)
        out.append(press)
    return out
def run(file,save):
    path=hc.HERE/file;src=json.loads(path.read_bytes());sel=src.get('support',src.get('nonzero_modular'));allroots=set();recs=[];dist=Counter();census=0;full=0;st=monotonic();mn=None
    for j,(tag,fid,mid,price) in enumerate(sel):
        m,n=MARG[mid];f,T=frame(fid,tuple(map(int,tag)));A,cov,den,cnt,at,least=center(m,n,f,T,10000*int(tag)+405*fid+mid)
        occ=occupied(m,n,T);assert len(occ)==price;pf=profiles(occ,f,cov);deg=[sum(v.values()) for v in pf]
        for d in deg:dist[d]+=1
        for z in pf:allroots.update(z)
        census+=cnt;full+=price;v=Q(least,den);mn=v if mn is None else min(mn,v)
        recs.append(dict(pattern=tag,frame=fid,margin=mid,f_multiplicities=m,g_multiplicities=n,center=[[str(c) for c in row] for row in A],attempt=at,
                         constituent_count=price,ordered_table_real_denominator_degrees=deg))
    allroots|={(b*(1 if a>0 else -1),abs(a)) for a,b in allroots};times=[];j=0
    while len(times)<2*K+max(dist):
        if (j,1) not in allroots:times.append(j)
        j+=1
    up=4*sum((2*K+d)*v for d,v in dist.items());rec=dict(rule_sha256=sha256(path.read_bytes()).hexdigest(),coefficient_count=len(recs),constituents=full,
         simultaneous_proper_subset_tests=census,smallest_abs_single_charge_pairing=str(mn),denominator_histogram=dict(sorted(dist.items())),centers=recs,
         normal_pencil_order=K,common_regular_nodes=times,distinct_mass_roots_both_directions=len(allroots),sufficient_upper_products=up,
         lower_support_ceiling=2746742,complete_product_ceiling=up+2746742)
    if save:(hc.HERE/'small-shear-nine-killing-geometry.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='utf-8')
    print('symplectic centerings',len(recs),'table constituents',full,'subset tests',census,'degree range',min(dist),max(dist),'upper ordinary products',up,'minimum pairing',mn,'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(sys.argv[1],'--save' in sys.argv)

