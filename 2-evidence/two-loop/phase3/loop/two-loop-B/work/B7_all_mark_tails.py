"""Relative pages after allowing a specified positive-boost slot to be hard."""
from B7_five_incidence_bounds import *
def scan(st):
    ws=tuple(map(int,st));start=ws[0];ug=Counter(ws[1:]);un=[(Leg(w,w,False),m) for w,m in sorted(ug.items())]
    results=[]
    for t in range(start+2,27,2):
        g=Leg(28,t,True);terms=un+[(g,1)]
        first=next(n for n in range(t+7) if actual(g,n));assert first>=max(0,t-4)
        # Degree-zero ordinary contacts have total n=20, so vanish above this limit.
        if first+sum(max(0,2-ww) for ww in ws[1:])>20:break
        c={a:(3 if a.w==0 else 2) for a,m in un};data=[]
        for off in (0,1,2):
            c[g]=first+off
            rs,L,ps=window(terms,c);ds=concise(rs)
            data.append(dict(mark=c[g],rows=rs,period=L,primes=ps,dims=ds))
            if ds[0]==ds[1]==0:break
        results.append(dict(t=t,first=first,unmarked=[(a.w,c[a]) for a,m in un],data=data))
        print(st,t,first,min(a['dims'][0] for a in data),min(a['dims'][1] for a in data),flush=True)
    p=R/f'B7-mark-tail-{st}.json';p.write_text(json.dumps(dict(pattern=st,results=results,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_relative_windows.py')}),separators=(',',':'))+'\n')
    print('DONE',st,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    import sys
    for st in sys.argv[1:]:scan(st)
