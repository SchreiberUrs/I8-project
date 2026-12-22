"""Cokernel filtration for any product of equal or distinct first hardenings, preserving its Bose stabilizer."""
from B7_symmetric_normal_edges import *
def filtop(k,w,tag):
    if tag!='R':return tuple((v,0) for v in bars(k,w))
    return (tuple(((n,t-2,wt,c,b),0) for n,t,wt,c,b in cok(k,w))+
            tuple((v,1) for v in bars(k,w) if v[0] in ('X','Y')))
@cache
def piece(types,groups):
    fac=prod(factorial(n) for k,w,tag,n in groups);res=Counter()
    for cycle in product(*(cys(n) for k,w,tag,n in groups)):
        slots=tuple((k,w,tag,j) for (k,w,tag,n),cy in zip(groups,cycle) for j in cy)
        coeff=hardphase(types,tuple((k,w,j) for k,w,tag,j in slots))*(fac//prod(nzcyc(t) for t in cycle))
        if not coeff:continue
        for wd in product(*(filtop(k,w,tag) for k,w,tag,j in slots)):
            h=sum(j*susp for (k,w,tag,j),(v,susp) in zip(slots,wd))
            eng=sum(j*v[1] for (k,w,tag,j),(v,susp) in zip(slots,wd))
            top=20+2*sum(w for k,w in types)-2*sum(k for k,w in types)//3+h-1
            x=sum(j for (k,w,tag,j),(v,susp) in zip(slots,wd) if v[0]=='X')
            y=sum(j for (k,w,tag,j),(v,susp) in zip(slots,wd) if v[0]=='Y')
            nb=tuple(sorted(j for (k,w,tag,j),(v,susp) in zip(slots,wd) if v[-1]))
            cs=tuple(sorted((v[2],j) for (k,w,tag,j),(v,susp) in zip(slots,wd)))
            phase=(-1)**sum((j-1)*(v[1]+susp) for (k,w,tag,j),(v,susp) in zip(slots,wd))
            for p,mul in enumerate(exterior_standard(nb)):
                i=top-eng-p
                if not 0<=i<=6 or not mul:continue
                for ii,de,mu in bott_table():
                    if i!=ii:continue
                    u=de+x+2*y-9-3*(h-1)
                    if u<0 or u%3 or u and nb:continue
                    tw=h-i+1+2*(u//3)+p
                    req=tuple(a-b-tw for a,b in zip(mu,(5,3,1)))
                    res[h,i,p]+=coeff*phase*mul*prod(v[3] for v,susp in wd)*highest(cs,(),0,req)
    assert all(c>=0 and c%fac==0 for c in res.values()),(types,groups,res,fac)
    return tuple((h,i,p,c//fac) for (h,i,p),c in sorted(res.items()) if c)
def bound(types,sel):
    cnt=Counter(types);ms=tuple(cnt);summ=0;pcs=[]
    for selected_rel in product(*(range(n+1) for n in sel)):
        if not any(selected_rel):continue
        g=[]
        for kw,n,q in zip(ms,sel,selected_rel):
            for sz,tag in ((cnt[kw]-n,'U'),(n-q,'O'),(q,'R')):
                if sz:g.append((*kw,tag,sz))
        rr=piece(types,tuple(g));summ+=sum(z[-1] for z in rr);pcs.append((selected_rel,rr))
    return summ,pcs
def main():
    src=R/'B7-relative-normal-cones.json';z=json.loads(src.read_bytes());U={key(r['k'],r['w']):r['normal'] for r in z['rows']}
    singledata=json.loads((R/'B7-symmetric-normal-edges.json').read_bytes());results=[]
    for doc in singledata['data']:
        s=tuple(map(tuple,doc['s']));cnt=Counter(s);ms=tuple(cnt);r=[]
        for sel in product(*(range(cnt[kw]+1) for kw in ms)):
            if not any(sel):continue
            t=tuple(sorted([x for kw,n in zip(ms,sel) for x in [kw]*(cnt[kw]-n)+[(kw[0],kw[1]+1)]*n]))
            cap,e=bound(s,sel)
            if sum(sel)==1:
                j=s.index(ms[sel.index(1)]);assert cap==next(v['kernel_cap'] for v in doc['edges'] if v['j']==j)
            r.append(dict(selected=sel,t=t,target=U.get(t,0),kernel=cap,graded=e))
        print(s,sorted([(v['kernel'],v['target'],v['selected']) for v in r])[:5],flush=True)
        results.append(dict(s=s,rows=r))
    out=R/'B7-group-normal-edges.json';out.write_text(json.dumps(dict(data=results,inputs={x.name:sha256(x.read_bytes()).hexdigest() for x in (Path(__file__),src,R/'B7_symmetric_normal_edges.py')}),separators=(',',':'))+'\n')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
