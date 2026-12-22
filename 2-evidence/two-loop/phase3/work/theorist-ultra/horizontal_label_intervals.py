"""Two-sided crossed Taylor-label dimensions from shared global sections and their first outgoing Bott groups."""
from horizontal_schur_subfactors import *
@cache
def interval(n,b,nu,met):
    # Retain total degree one as well; relative Bott terms of degree i+1 are now relevant.
    h=max(nu,default=0);k=3 if met=='all' else int(met[-1]);r=n-1-k;d=12-sum(nu)
    th=tuple(h-x for x in reversed(nu+(0,)*(r-len(nu))) if x<h);e=Counter();emin=Counter();emax=Counter()
    for al in product(*(range(min(v,k)+1) for v in th)):
        if any(x<y for x,y in zip(al,al[1:])):continue
        a=tuple(v for v in al if v);i=sum(a)
        if met.startswith('pencil'):
            ret=relative(k,h,a)
            if ret is None or ret[0]>i+1:continue
            terms=[(ret[0],p,q,m) for p,q,m in plethysm(ret[1])]
        elif met=='all':terms=[(0,p+3*h,q+3*h,m) for p,q,m in sym2steps(a)]
        elif k==1:terms=[(0,0,2*h+2*i,1)]
        else:terms=[(0,h+i-j,3*h+i+j,1) for j in range(sum(v==2 for v in a),len(a)+1)]
        for shift,p,q,m in terms:
            z=bott(n,d,b,p,q) if n%2 else even_bott(n,d,b,p,q)
            if not z:continue
            t=z[0]+shift-i
            if t>1:continue
            if n%2:val=low=high=cross(n,z[1],th,a,h%2)
            else:
                val=low=high=sum(cross(n,g,th,a,h%2) for g in z[1])
                if z[1]!=z[2]:
                    choices=[cross(n,g,th,a,h%2) for g in z[2]];low=min(choices);high=max(choices)
            e[t]+=m*val;emin[t]+=m*low;emax[t]+=m*high
    def remainder(e):
        inc=0
        for q in range(min([0,*e.keys()]),0):inc=e[q]-inc;assert inc>=0
        return e[0]-inc
    M=remainder(e);assert M>=0
    low=max(0,M-e[1]);lo=max(0,sum((emin[q] if q%2==0 else -emax[q]) for q in range(min([0,*emin.keys()]),1))-emax[1])
    hi=sum((emax[q] if q%2==0 else -emin[q]) for q in range(min([0,*emin.keys()]),1));assert lo<=low<=M<=hi
    return low,M,lo,hi
def solve(save):
    src=ROOT/'horizontal-schur-subfactors.json';raw=json.loads(src.read_bytes())['rows'];out=[]
    for ar in raw:
        n=ar['n'];rows=[];largest=Counter();least=Counter()
        for nu,b,old,U,w in ar['rows']:
            if not U:continue
            nu=tuple(nu);b=tuple(b);ints={m:interval(n,b,nu,m) for m in ('all','flag1','flag2','pencil1','pencil2')};L=max(v[0] for v in ints.values())
            assert L<=U,(n,b,nu,L,U,ints)
            rows.append([nu,b,L,U,ints]);least[sum(nu)]+=L;largest[sum(nu)]+=U
        # A single common subfactor constrains several independent Young shapes simultaneously.
        # The explicit integral minor certificate realizes the fourth-row diagram at degree five.
        if n in (8,9):
            wit=next(z for z in json.loads((ROOT/'fifth-jet-contractions.json').read_bytes())['rows'] if z['n']==n and z['normal']==[2,1,1,1]);assert all(wit['direct_samples'])
            for row in rows:
                if row[0]==(2,1,1,1) and row[1]==(4,):row[2]=max(row[2],1)
        idx={(a,b):i for i,(a,b,*_) in enumerate(rows)};cuts={}
        for (a,b),i in idx.items():
            for l,r in decompositions(a):
                key=(sum(a),b,l,r);cuts.setdefault(key,{})[i]=1
        def lr(u,v,g):
            return int(sum(F(character(g,tuple(sorted(a+b)))*character(u,a)*character(v,b),zc(a)*zc(b)) for a in parts(sum(u)) for b in parts(sum(v))))
        for (j,b,l,r),members in cuts.items():
            cap=min(bound(n,b,12-j,l,r,met) for met in ('all','flag1','flag2','pencil1','pencil2'))
            mult={i:lr(l,r,rows[i][0]) for i in members};used=sum(rows[i][2]*m for i,m in mult.items());assert used<=cap,(n,j,b,l,r,used,cap)
            for i,m in mult.items():rows[i][3]=min(rows[i][3],rows[i][2]+(cap-used)//m)
        postl=Counter();postu=Counter();unc=0
        for nu,b,L,U,z in rows:
            assert L<=U;postl[sum(nu)]+=L;postu[sum(nu)]+=U;unc+=L!=U
        out.append(dict(n=n,rows=rows,lower=postl,upper=postu,unresolved_sectors=unc))
        print(n,dict(postl),dict(postu),'open',unc,flush=True)
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'horizontal_schur_subfactors.py',ROOT/'fifth-jet-contractions.json')},rows=out)
    if save:(ROOT/'horizontal-label-intervals.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':solve('--save' in sys.argv)
