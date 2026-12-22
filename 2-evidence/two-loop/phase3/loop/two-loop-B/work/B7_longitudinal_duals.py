"""Integral formal higher rows, all flags and every polarization in one interchange file."""
from B6_higher_3111_complete import exact_table,Hook,frame
from B6_two_origin_higher import rays,symbol
from flint import fmpz_mat
from pathlib import Path
from hashlib import sha256
import json,numpy as np
W=Path(__file__).resolve().parent
def read(name):return json.loads((W/name).read_bytes())
def grids(dirs,aux):
    n=len(dirs[0]);z=np.zeros((2+len(aux),3+n),np.int64);v=np.zeros_like(z)
    z[:2,:3]=[[3,0,-3],[0,3,-3]]
    for j,row in enumerate([*dirs,*aux]):
        a=v if j<2 else z;a[j,:3]=-sum(row);a[j,3:]=3*np.asarray(row)
    assert not np.any(z.sum(axis=1)) and not np.any(v.sum(axis=1))
    return z,v
def rec(family,shape,seed,degree,ambient,kernel,terms):
    return dict(family=family,shape=shape,seed=seed,degree=degree,coefficient='ordinary Taylor coefficient without factorial',terms=terms,
        tableau_dual=[str(x) for x in ambient],kernel_dual=[str(x) for x in (fmpz_mat([list(ambient)])*kernel).tolist()[0]])
def term(q,z,v):return dict(multiplier=q,constant=z.tolist(),linear=v.tolist())
def run():
    rows=[];bases={};sh='9921';r=read('B6-one-origin-exact-orders.json')
    ker=fmpz_mat(r['kernel']).transpose();ws=read('B5-one-soft-hook.json')['words'];f=Hook(6)
    bases[sh]=dict(words=ws,kernel_columns=[[str(x) for x in y] for y in ker.tolist()])
    saved=read('B6-one-origin-higher.json');extra=read('B6-higher-3111-determining.json')
    for family,chosen in [('one origin',saved['additional']),('3111',extra['seeds'])]:
        for j,entry in enumerate(chosen):
            s=entry['seed'] if isinstance(entry,dict) else entry
            data=np.random.default_rng(130023+s).integers(-3,4,(4,3));dire=data[:2];assert np.array_equal(dire,frame(s))
            pol=[(1,data[2:])] if family=='one origin' else [(1,((1,1,0),(0,0,1))),(-1,((1,0,0),(0,0,1))),(-1,((0,1,0),(0,0,1)))]
            terms=[];a=[0]*len(ws)
            for q,aux in pol:
                z,v=grids(dire,aux);terms.append(term(q,z,v));h=exact_table(f,ws,s,aux)
                a=[x+q*y for x,y in zip(a,h)]
            item=rec(family,sh,s,7,a,ker,terms);row=list(map(int,item['kernel_dual']))
            if family=='3111':assert row==list(map(int,extra['values'][j]))
            else:assert [x%1009 for x in row]==entry['row']
            rows.append(item)
    for sh in ('883','8821'):
        r=read(f'B6-two-origin-orders-{sh}.json');ws=r['basis_words'];labels=r['shape'];hs=[sum(h>i for h in labels) for i in range(labels[0])]
        ker=fmpz_mat([[int(v) for v in row] for row in r['kernel']])
        bases[sh]=dict(words=ws,kernel_columns=[[str(x) for x in y] for y in ker.tolist()])
        for family,file in [('two origins',f'B6-two-origin-higher-{sh}.json'),('3321',f'B6-higher-3321-localizer-{sh}.json')]:
            for entry in read(file)['additional']:
                s=entry['seed'];base,vel=rays(s,len(labels));direction=vel[:2,3:]//3
                if family=='two origins':pol=[(1,base[2:,3:]//3)]
                elif sh=='883':pol=[(q,[(1,t)]) for q,t in [(-3,0),(6,1),(-2,-1),(-1,2)]]
                else:pol=[(1,[(1,0),(0,1)])]
                terms=[];a=[0]*len(ws)
                for q,aux in pol:
                    z,v=grids(direction,aux);assert np.array_equal(v,vel)
                    if family=='two origins':assert np.array_equal(z,base)
                    terms.append(term(q,z,v));h=symbol(z,v,hs,ws,4).tolist()[4];a=[x+q*y for x,y in zip(a,h)]
                item=rec(family,sh,s,4,a,ker,terms);assert item['kernel_dual']==list(map(str,entry['values']));rows.append(item)
    files=[p for p in W.glob('B6*') if p.name in ('B6_higher_3111_complete.py','B6_two_origin_higher.py','B6_higher_localizer.py','B6_one_origin_higher.py','B6-one-origin-exact-orders.json','B6-one-origin-higher.json','B6-higher-3111-determining.json') or (p.suffix=='.json' and p.stem.endswith(('883','8821')))]
    files.extend([W/'B5-one-soft-hook.json',Path(__file__)])
    doc=dict(convention='Rows 0,1 are plane momenta; subsequent rows are Schur auxiliary evaluations. Columns list three original hard labels, then the newly hardened labels. Z(t)=constant+t*linear.',bases=bases,tests=rows,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in files})
    out=W/'B7-longitudinal-duals.json';out.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('Exact higher rows',len(rows),'SHA256',sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
