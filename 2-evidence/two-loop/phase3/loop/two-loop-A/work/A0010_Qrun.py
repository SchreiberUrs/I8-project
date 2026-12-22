"""Checkpoint all 3330 regular contact roots over Q, checking every value
against its modular counterpart. Includes the fixed polynomial and h0..h7."""
from A0010_Qcontact import *
from A0010_resume import robust
from A0010_wallshift import interp
def run(fi=0):
    src=W/f'A0010-3330-reference-{fi}.json';ref=json.loads(src.read_bytes())
    fp=W/f'A0010-3330-rational-contacts-{fi}.json'
    inputs=[W/(q+'.py') for q in ('A0010_Qgeom','A0010_Qtest','A0010_Qcontact','A0010_Qrun')]
    sig=sha256(b''.join(p.read_bytes() for p in [*inputs,src])).hexdigest()
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(source=sig,values={},summary={})
    assert sig==z['source']
    def save():
        t=fp.with_suffix('.partial');t.write_text(json.dumps(z,separators=(',',':')));robust(t,fp)
    for j in (4,5,6,3):
        if str(j) in z['summary']:continue
        ths=sorted({int(k.split('-')[1]) for k in ref['values'] if k.startswith(str(j)+'-')})
        ys=[]
        for th in ths:
            rows=[]
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    v=runone(j,i,th,fi);z['values'][key]=v;save()
                    print(key,v['seconds'],len(v['rational_orbits']),flush=True)
                rows.append(list(map(Q,z['values'][key]['values'])))
            ys.append([sum(vs)/int(th if j!=3 else 1) for vs in zip(*rows)])
        cs=[interp([x*x for x in ths],c,2 if j==3 else 0) for c in zip(*ys)]
        z['summary'][str(j)]=list(map(str,cs));save()
        print(j,z['summary'][str(j)],flush=True)
    a,b=ref['flag'][0];unit=(-b)*a*(b-a)
    z['normalized']=[str(sum(map(Q,c))/unit) for c in zip(*z['summary'].values())]
    save();return z['normalized']
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]) if len(sys.argv)>1 else 0)))

