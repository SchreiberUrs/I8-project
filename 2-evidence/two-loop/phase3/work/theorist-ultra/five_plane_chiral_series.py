"""All single-direction four-plane Taylor labels for the intrinsic five-plane module, including polarizations absent in ambient scalar tables."""
from four_plane_pencil_labels import *
from A0020_gale_terms import all_cases,decomposition,safe
from A0020_fourdim import read
from A0020_defect_terms import side
from A0020_gale_price_rank import hs
from five_plane_four_branches import branching,partitions
def run(save):
    atlas={(n,m,tuple(sh)):z for n,m,sh,z in load(TRACK/'A0020-gale-characters.json')['shapes']}
    flag=load(ROOT/'four-plane-pencil-labels.json')['rows'];prior={(n,j,m,tuple(mu),tuple(nu)):u for n,j,m,mu,nu,old,lo,u,checks in flag}
    _,table=read()
    @cache
    def cost(n,m,sh,sg,th,a):
        vals=atlas[n,m,sh];z=sum(factorial(n)//zc(c)*t*skew(th,a,c)*(-1)**(sg*(n-len(c))) for cy,t in vals.items() for c in [tuple(map(int,cy))]);assert z>=0 and not z%factorial(n);return z//factorial(n)
    arr=[];out=[]
    for n,j,m,mu,nu in all_cases():
        if n<6 or not j or nu!=(j,):continue
        k=(n,j,m,mu,nu)
        if k in prior:u=prior[k]
        else:
            q=table[n,j,m,mu];f=factorial(n);raw=sum(f//zc(c)*h*(-1)**(m*(n-len(c)))*skew(nu,(),c) for c,h in q.items());assert not raw%f;u=raw//f
            if u:
                if not safe(n,nu):assert not side(n,j,m,mu,nu,False) and not side(n,j,m,mu,nu,True)
                d=decomposition(n,j,m,mu,nu);u=min(u,sum(z*cost(n,mm,sh,sg,th,a) for mm,sh,sg,th,a,z in d))
        if u:arr.append([n,j,m,mu,u])
    for n in range(6,10):
        d=Counter()
        for nn,j,m,mu,u in arr:
            if n==nn:d[j]+=u
        print(n,sorted(d.items()),flush=True)
        caps=[]
        for beta in partitions(n-4,4):
            if sum(beta)%2:continue
            z=Counter()
            for nn,j,m,mu,u in arr:
                if nn==n:z[j]+=u*branching(beta,mu)
            caps.append([beta,sorted(z.items())])
        out.append(dict(n=n,by_order=sorted(d.items()),labels=caps))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),TRACK/'A0020-gale-characters.json',TRACK/'A0020-crossing-table.txt',TRACK/'A0020_defect_terms.py',ROOT/'four-plane-pencil-labels.json',ROOT/'five_plane_four_branches.py')},positive=arr,arities=out)
    if save:(ROOT/'five-plane-chiral-series.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
