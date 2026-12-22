"""Intrinsic first three-plane symbol resolved by its extreme fourth-direction charge and seven-normal harmonic."""
from collections import defaultdict
from complete_spin_nine import *
def horizontal(a,b):
    x=tuple(a)+(0,)*(5-len(a));y=tuple(b)+(0,)*(5-len(b))
    return all(x[i]>=y[i]>=x[i+1] for i in range(4))
@cache
def lr(rho,u,v):
    k=sum(rho)-u-v-1
    if k<0:return []
    sh=(u,v);symm=int(horizontal(rho,sh))
    via=0
    for i in range(4):
        if rho[i]>(rho[i+1] if i<3 else 0):
            a=list(rho);a[i]-=1;via+=horizontal(a,sh)
    anti=via-symm
    assert anti>=0 and (not anti or k>=1)
    return [(h,m) for h,m in ((k+1,symm),(k-1,anti)) if m]
def solve(save):
    src=ROOT/'complete-spin-nine.json';full=json.loads(src.read_bytes())['rows']
    ref1=ROOT/'horizontal-label-intervals.json';ho={a['n']:{tuple(b):U for nu,b,L,U,r in a['rows'] if nu==[1]} for a in json.loads(ref1.read_bytes())['rows']}
    ref2=ROOT/'three-plane-jet-fibres.json';cc={a['n']:{tuple(b):d for nu,b,L,d,ang in a['rows'] if nu==[1]} for a in json.loads(ref2.read_bytes())['rows']}
    out=[]
    for ar in full:
        n=ar['n'];beta=[tuple(b) for b in ar['beta']];L=[ho.get(n,{}).get(b,0) for b in beta]
        c0=np.zeros(len(beta),np.int64);mag=Counter();datum=defaultdict(lambda:np.zeros(len(beta),np.int64))
        for rho,mp in ar['rows']:
            R=np.array(mp,np.int64);a,b,c,d=rho
            for u in range(a+1):
                for v in range(u%2,min(u,b)+1,2):
                    for h,m in lr(tuple(rho),u,v):
                        c0+=m*R
                        if u%2 or h%2:continue
                        datum[u,v,h]+=m*R;mag[h]+=int(np.array(L)@(m*R))
        for b,m in zip(beta,c0):
            if b in cc.get(n,{}):assert m==cc[n][b],(n,b,m,cc[n][b])
        dest=[[u,v,h,z.tolist()] for (u,v,h),z in sorted(datum.items()) if any(z)]
        print(n,'connected',int(c0@np.array(L)),'mag',sorted(mag.items()),flush=True)
        out.append(dict(n=n,beta=beta,labels=L,connected=c0.tolist(),charge=sorted(mag.items()),rows=dest))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ref1,ref2)},rows=out)
    if save:(ROOT/'first-axial-symbol.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':solve('--save' in sys.argv)
