"""Quadratic natural seven-form complex: exact rank witnesses."""
import json,time
import numpy as np
import seven_quartic_probe as q
from seven_cubic_probe import graphs,grow,project
from quadratic_fixtures import fixtures
ROOT=q.ROOT
TARGET={'FF2':2,'DFDF':2,'FDW':2,'DFW':2,'rDr':9}

def candidates(kind):
    if kind=='rDr':
        for p,r,t in [(2,0,0),(5,1,0),(2,1,1),(2,2,0),(5,2,1),(6,0,0),(2,3,1),(5,3,0)]:
            for labs in graphs([p,r,2,1,t,2],{(1,2),(4,5),(3,4),(3,5)}):
                yield {'kind':kind,'ranks':[p,r,t],'labels':labs}
        return
    degrees,forbid,odd={
        'FF2':([4,1,1,4],{(3,4),(3,5),(4,5)},True),
        'DFDF':([1,4,1,4],{(2,3),(4,5)},True),
        'FDW':([4,1,2,2],{(4,5),(3,4),(3,5)},False),
        'DFW':([1,4,2,2],{(2,3),(4,5)},False)}[kind]
    for p,r in ([(2,5),(5,6)] if odd else [(2,2),(5,5),(2,6),(6,6)]):
        for labs in graphs([p,r]+degrees,forbid):
            yield {'kind':kind,'ranks':[p,r],'labels':labs}
def boson(it,d,which=None):
    kind=it['kind'];b,c,a,e,f,g=it['labels'];p,r=it['ranks']
    bs=[q.B[p],q.B[r]]
    if kind=='FF2':
        labels=[b,c,'Z'+a,'Z'+e,'Z'+f,'Z'+g]
        arr=bs+[d['DF_r'] if which==0 else d['F']]
        arr+=([d['kr'],d['kr'],d['QF2']] if which==1 else [d['kf'],d['kf'],d['F2']])
    elif kind=='DFDF':
        labels=[b,c,'Z'+a+e,'Z'+f+g]
        arr=bs+[d['DDF_r'] if which==0 else d['DF'],d['DDF_r'] if which==1 else d['DF']]
    elif kind=='FDW':
        labels=[b,c,'Z'+a,'Z'+e,'Z'+f+g]
        arr=bs+[d['DF_r'] if which==0 else d['F']]
        arr+=([d['kr'],d['QW1']] if which==1 else [d['kw'],d['W1']])
    else:
        labels=[b,c,'Z'+a+e,'Z'+f+g]
        arr=bs+[d['DDF_r'] if which==0 else d['DF'],d['DW_r'] if which==1 else d['W']]
    return q.contract(labels,arr)
def fermion(it,d,R=None,T=None):
    p,r,t=it['ranks'];b,a,e,f,g,h=it['labels']
    return q.contract([b,a+'M','Z'+e+'M',g+'N','Z'+f+h+'N'],
                      [q.B[p],grow(r),d['r'] if R is None else R,grow(t),d['Dr'] if T is None else T])
def domain(it,d):return project(fermion(it,d) if it['kind']=='rDr' else boson(it,d)).reshape(-1)
def derivative(it,d):
    if it['kind']=='rDr':v=fermion(it,d,R=d['Er'])-fermion(it,d,T=d['DDr'])
    else:v=boson(it,d,0)+boson(it,d,1)
    return project(v).reshape(-1)
def incoming_candidates():
    for kind in ['FDr','DFr','Wr']:
        pairs=[(2,1),(5,0),(2,3),(5,2),(6,1)] if kind=='Wr' else [(2,0),(5,1),(2,2),(6,0),(5,3),(2,4)]
        for p,r in pairs:
            degrees={'FDr':[p,r,4,1,2],'DFr':[p,r,1,4,2],'Wr':[p,r,2,2,2]}[kind]
            forbid={'FDr':{(1,4),(1,3),(3,4)},'DFr':{(2,3),(1,4)},'Wr':{(2,3),(1,4)}}[kind]
            for labs in graphs(degrees,forbid):
                yield {'kind':kind,'ranks':[p,r],'labels':labs}
def incoming_raw(it,d,variation=None):
    p,r=it['ranks'];b,a,e,f,g=it['labels'];kind=it['kind']
    if kind=='FDr':
        labels=[b,a+'M','Z'+e,'Z'+f+g+'M']
        arr=[q.B[p],grow(r),d['DF_r'] if variation==0 else d['F'],d['DDr'] if variation==1 else d['Dr']]
    else:
        labels=[b,a+'M','Z'+e+f,'Z'+g+'M']
        if kind=='DFr':X=d['DDF_r'] if variation==0 else d['DF']
        else:X=d['DW_r'] if variation==0 else d['W']
        arr=[q.B[p],grow(r),X,d['Er'] if variation==1 else d['r']]
    return q.contract(labels,arr)
def incoming_image(it,d):
    a=incoming_raw(it,d,0)
    if it['kind']!='FDr':a=-a
    return project(a+incoming_raw(it,d,1)).reshape(-1)
def main():
    start=time.time();d,info=fixtures()
    saved=ROOT/'certificates/seven-quadratic-basis.json'
    old=json.loads(saved.read_text())['patterns'] if saved.exists() else []
    patterns=[];domain_values=[];sector_rows=[]
    for kind,target in TARGET.items():
        basis=[];ps=[];vs=[];seen=set()
        for it in old:
            if it['kind']==kind:
                v=domain(it,d);assert q.insert(v,basis);ps.append(it);vs.append(v)
                seen.add(tuple(it['ranks'])+tuple(it['labels']))
        for trial,it in enumerate(candidates(kind)):
            if len(basis)==target:break
            key=tuple(it['ranks'])+tuple(it['labels'])
            if key in seen:continue
            seen.add(key)
            try:v=domain(it,d)
            except ValueError:continue
            if q.insert(v,basis):
                ps.append(it);vs.append(v)
                saved.write_text(json.dumps({'patterns':patterns+ps+[x for x in old if x['kind'] not in [z['kind'] for z in patterns+ps]],'fixture':info,'complete':False},indent=2)+'\n')
                print(kind,len(basis),'trial',trial,'sec',round(time.time()-start,1),flush=True)
        patterns+=ps;domain_values+=vs;sector_rows.append([i for i,_ in basis])
        assert len(basis)==target,('incomplete',kind,len(basis))
    saved.write_text(json.dumps({'patterns':patterns,'fixture':info,'sector_rows':sector_rows,'complete':True},indent=2)+'\n')
    basis=[];values=[];cols=[]
    for j,it in enumerate(patterns):
        v=derivative(it,d);values.append(v)
        if q.insert(v,basis):cols.append(j)
    B=np.array(values).T;rows=[i for i,_ in basis]
    report={'outgoing_rank_lower_bound':len(basis),'outgoing_minor_rows':rows,'outgoing_minor_columns':cols,
            'outgoing_determinant_mod_prime':q.detmod(B[np.ix_(rows,cols)]),'prime':q.P}
    print('quadratic outgoing rank',len(basis),flush=True)
    incoming=ROOT/'certificates/seven-quadratic-incoming.json'
    olds=json.loads(incoming.read_text()).get('patterns',[]) if incoming.exists() else []
    ib=[];ips=[];ivs=[];seen=set()
    for it in olds:
        v=incoming_image(it,d);assert q.insert(v,ib);ips.append(it);ivs.append(v);seen.add(tuple(it['ranks'])+tuple(it['labels'])+(it['kind'],))
    for trial,it in enumerate(incoming_candidates()):
        if len(ib)+len(basis)>=17:break
        key=tuple(it['ranks'])+tuple(it['labels'])+(it['kind'],)
        if key in seen:continue
        seen.add(key)
        try:v=incoming_image(it,d)
        except ValueError:continue
        if q.insert(v,ib):
            ips.append(it);ivs.append(v)
            incoming.write_text(json.dumps({'patterns':ips,'fixture':info,'rank_lower_bound':len(ib)},indent=2)+'\n')
            print('quadratic incoming',len(ib),'trial',trial,'sec',round(time.time()-start,1),flush=True)
    A=np.array(ivs).T;ir=[i for i,_ in ib]
    report.update({'incoming_rank_lower_bound':len(ib),'incoming_minor_rows':ir,'incoming_determinant_mod_prime':q.detmod(A[ir,:]),
                   'max_integer_bound':q.MAX_BOUND,'seconds':time.time()-start,'middle_dimension':17})
    (ROOT/'certificates/seven-quadratic-rank.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savez_compressed(ROOT/'certificates/seven-quadratic-evaluations.npz',domain=np.array(domain_values).T,incoming=A,outgoing=B)
    print(report,flush=True)
if __name__=='__main__':main()
