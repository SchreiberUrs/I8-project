"""Incoming cubic natural-redefinition rank in H_tau^(1,5) -> H_tau^(1,6)."""
from itertools import permutations
import numpy as np,json,time
import seven_quartic_probe as q
from seven_cubic_probe import graphs,grow,project
from free_tensor_fixtures import fixtures
ROOT=q.ROOT
def candidates():
    for p,r in [(2,1),(5,0),(2,3),(5,2),(6,1),(2,5),(5,4),(6,3)]:
        for labs in graphs([p,r,2,4,4],{(1,2)}):
            yield {'ranks':[p,r],'labels':labs}
def raw(it,data,R=None,Fs=None):
    p,r=it['ranks'];b,g,rho,f1,f2=it['labels']
    return q.contract([b,g+'M','Z'+rho+'M','Z'+f1,'Z'+f2],
                      [q.B[p],grow(r),data['r'] if R is None else R]+([data['F']]*2 if Fs is None else Fs))
def image(it,data):
    w=project(raw(it,data,R=data['Dr_W'])).reshape(-1)
    d=project(raw(it,data,R=data['Dr_DF'])).reshape(-1)
    rr=np.zeros((len(data['F']),11),dtype=np.int64)
    for j in range(2):
        for a,b,z in [('r','s',1),('s','r',-1)]:
            fs=[data['F']]*2;fs[j]=data['DF_'+a]
            rr+=z*raw(it,data,R=data[b],Fs=fs)
    return np.concatenate([w,d,project(rr).reshape(-1)])
def main():
    start=time.time();data,info=fixtures(40)
    saved=ROOT/'certificates/seven-cubic-incoming.json'
    old=json.loads(saved.read_text()).get('patterns',[]) if saved.exists() else []
    basis=[];patterns=[];values=[];seen=set()
    for it in old:
        v=image(it,data);assert q.insert(v,basis);patterns.append(it);values.append(v)
        seen.add(tuple(it['ranks'])+tuple(it['labels']))
    report={'rank_lower_bound':len(basis),'target':27,'patterns':patterns,'fixture':info,'prime':q.P,'seconds':time.time()-start}
    for trial,it in enumerate(candidates()):
        if len(basis)>=27:break
        key=tuple(it['ranks'])+tuple(it['labels'])
        if key in seen:continue
        seen.add(key)
        try:v=image(it,data)
        except ValueError:continue
        if q.insert(v,basis):
            patterns.append(it);values.append(v)
            report={'rank_lower_bound':len(basis),'target':27,'patterns':patterns,'fixture':info,'prime':q.P,'seconds':time.time()-start}
            saved.write_text(json.dumps(report,indent=2)+'\n')
            print('incoming cubic',len(basis),'trial',trial,'sec',round(time.time()-start,1),flush=True)
    A=np.array(values).T;rows=[i for i,_ in basis]
    report.update({'rank_lower_bound':len(basis),'minor_rows':rows,'determinant_mod_prime':q.detmod(A[rows,:]),'max_integer_bound':q.MAX_BOUND,'seconds':time.time()-start})
    saved.write_text(json.dumps(report,indent=2)+'\n')
    np.savez_compressed(ROOT/'certificates/seven-cubic-incoming.npz',images=A)
    print(report['rank_lower_bound'],report['determinant_mod_prime'],flush=True)
if __name__=='__main__':main()
