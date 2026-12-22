"""Replay every independent first-normal cubic trace on both physical mixed flags, with an extra pure tilt and pivot change."""
from B9_trace_upper import *
def main():
    mixed=W/'B9-trace-mixed.json';data=json.loads(mixed.read_bytes());out=[];start=monotonic()
    for s in data['tables']:
        h=geometry(s['seed']);theta=tuple(s['hard']);labels=s['transverse_labels'];rows=[]
        for ix,c,choice in [(j,c,0) for j,c in enumerate(labels)]+[(0,labels[0],1)]:
            base,first=pairs(h,c,theta,choice=choice)
            target=F(Q(s['alternate_first_pivot'] if choice else s['raw_trace'][ix]))
            val=sum(d for v,d in first)/10
            assert all(not v for v,d in first) and val==target,(s['seed'],ix,choice,val,target)
            rows.append(dict(label=ix,pivot_choice=choice,mixed=str(target),adjustment=str(val),
                individual_cubic=[str(d/10) for v,d in first],individual_mixed=None if choice else s['terms'][ix]))
            print('checked',s['seed'],ix,choice,str(val),round(monotonic()-start,1),flush=True)
        out.append(dict(seed=s['seed'],data=rows))
    f=W/'B9-trace-all.json';f.write_text(json.dumps(dict(tables=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),mixed,W/'B9_trace_upper.py',W/'B9_upper_firstjet.py',W/'B9_four_scalar_jet.py',W/'B9-trace-upper.json')}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
