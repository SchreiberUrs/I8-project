"""Single marked hardening, with the exact stabilizer of the other soft labels and the original anchor representation."""
from B7_relative_normal_cones import *
def evaluate(types,marked,include_hard=True):
    k,w=types[marked];others=tuple(types[:marked]+types[marked+1:])
    by=Counter(others);gs=list(by.items());fac=prod(factorial(n) for kw,n in gs)
    result=[]
    for kind in ('new','old'):
        table=Counter();h=int(kind=='old')
        choice=cok(k,w) if kind=='new' else tuple(v for v in bars(k,w) if v[0] in ('X','Y'))
        for cl in product(*(cys(m) for kw,m in gs)):
            slots=tuple((*kw,j) for (kw,m),cy in zip(gs,cl) for j in cy)+((k,w,1),)
            amp=hardphase(types,slots) if include_hard else 1
            weight=amp*(fac//prod(nzcyc(cy) for cy in cl))
            if not weight:continue
            top=20+2*sum(ww for kk,ww in types)+2*int(kind=='new')-2*sum(kk for kk,ww in types)//3+h-1
            for wd in product(*(bars(kk,ww) for kk,ww,j in slots[:-1]),choice):
                bt=sum(j*s[1] for (kk,ww,j),s in zip(slots,wd))
                x=sum(j for (kk,ww,j),s in zip(slots,wd) if s[0]=='X')
                y=sum(j for (kk,ww,j),s in zip(slots,wd) if s[0]=='Y')
                nb=tuple(sorted(j for (kk,ww,j),s in zip(slots,wd) if s[-1]))
                cs=tuple(sorted((s[2],j) for (kk,ww,j),s in zip(slots,wd)))
                sg=(-1)**sum((j-1)*s[1] for (kk,ww,j),s in zip(slots,wd))
                for p,v in enumerate(exterior_standard(nb)):
                    i=top-bt-p
                    if not 0<=i<=6 or not v:continue
                    for ii,de,mu in bott_table():
                        if ii!=i:continue
                        e=de+x+2*y-9-3*(h-1)
                        if e<0 or e%3 or e and nb:continue
                        tw=h-i+1+2*(e//3)+p
                        req=tuple(a-z-tw for a,z in zip(mu,(5,3,1)))
                        table[i,e//3]+=weight*v*sg*prod(s[3] for s in wd)*highest(cs,(),0,req)
        assert all(c%fac==0 and c>=0 for c in table.values())
        result.append([[i,b,c//fac] for (i,b),c in sorted(table.items()) if c])
    return result
def main():
    src=R/'B7-relative-normal-cones.json';z=json.loads(src.read_bytes());U={key(r['k'],r['w']):r['normal'] for r in z['rows']};rr=[]
    for row in z['rows']:
        if len(row['remaining'])!=4 or not row['normal']:continue
        s=key(row['k'],row['w']);r=[]
        for j,kw in enumerate(s):
            if j and s[j-1]==kw:continue
            t=tuple(sorted(s[:j]+((kw[0],kw[1]+1),)+s[j+1:]))
            v=evaluate(s,j);raw=evaluate(s,j,False)
            upper=sum(c for xs in v for i,b,c in xs)
            r.append(dict(j=j,t=t,target=U.get(t,0),kernel_cap=upper,rows=v,stabilizer_only=raw))
        print(s,[(v['j'],v['target'],v['kernel_cap']) for v in r],flush=True)
        rr.append(dict(s=s,edges=r))
    out=R/'B7-symmetric-normal-edges.json';out.write_text(json.dumps(dict(data=rr,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,R/'B7_relative_normal_cones.py')}),separators=(',',':'))+'\n')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
