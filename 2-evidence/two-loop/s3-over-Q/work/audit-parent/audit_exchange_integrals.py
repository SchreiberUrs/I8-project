"""Evaluate actual frozen modular integrals on independently paired, seeded placement samples."""
from collections import Counter
from pathlib import Path
import json,os,time,resource
import numpy as np
from audit_exchange_orbits import mod,root,work,guard,tau,images,swap_paths,actions,mapped_coloring,wick

def num(shape,p,label,pol):
    pos,=[(a,i) for a,path in enumerate(p) for i,key in enumerate(path) if key==label]
    pats=mod.patterns(shape)[pos]
    vv=mod.values_safe(shape,p,[(h,k,v,pol) for h,k,v,s in pats],{})
    out={}
    for (h,k,v,s),line in zip(pats,vv):
        t=(h,k,v)
        assert s==wick(t)[0]
        out[t]=[int(val) for val in line]
    return out

def main():
    guard(); start=time.process_time()
    plan=json.loads((work/'orbit-census.json').read_bytes())
    pols={o:mod.s3_pols(o).reshape(262,4,10,5) for o in (1,2)}
    prime=mod.P; evidence=[]; totals=Counter()
    for spec in plan:
        shape=tuple(spec['shape'])
        results=[]
        for item in spec['sample']:
            guard()
            p=tuple(tuple(row) for row in item['p'])
            raw=tau(p)
            dest=tuple(tuple(row) for row in item['partner'])
            action=item['action']
            rows=item['rows']
            pol={o:np.ascontiguousarray(v[rows].reshape(-1,10,5)) for o,v in pols.items()}
            a=num(shape,p,8,pol[1]); b=num(shape,raw,9,pol[2])
            c=b if raw==dest else num(shape,dest,9,pol[2])
            assert a.keys()==b.keys() and {mapped_coloring(t,shape,action) for t in a}==c.keys()
            D,Dr,Dc=[mod.jacobian(z) for z in (p,raw,dest)]
            assert D and D==Dr
            sign=next(x['jacobian_sign'] for x in spec['signs'] if x['action']==action)
            assert (sign*D-Dc)%prime==0
            chart=(-1)**(shape[1]-1)
            s1=[0]*(4*len(rows));s2=s1.copy()
            nonzero_patterns=0
            for t,v in a.items():
                target=mapped_coloring(t,shape,action)
                sig=wick(t)[0];csig=wick(target)[0]
                for i,(u,y,z) in enumerate(zip(v,b[t],c[target],strict=True)):
                    assert (u+y)%prime==0
                    w=(chart*D*sig*u)%prime
                    wc=(chart*Dc*csig*z)%prime
                    assert (w+wc)%prime==0,(shape,p,action,rows[i//4],i%4,prime)
                    nonzero_patterns+=bool(w)
                    s1[i]=(s1[i]+w)%prime
                    s2[i]=(s2[i]+wc)%prime
            assert all((y+z)%prime==0 for y,z in zip(s1,s2))
            nz=sum(bool(v) for v in s1)
            totals['placements']+=1
            totals['changed']+=action!='I'
            totals['pattern_coordinates']+=len(a)*len(s1)
            totals['nonzero_pattern_coordinates']+=nonzero_patterns
            totals['orbit_coordinates']+=len(s1)
            totals['nonzero_orbit_coordinates']+=nz
            totals['nonzero_changed_orbit_coordinates']+=nz if action!='I' else 0
            results.append(dict(action=action,rows=rows,p=p,partner=dest,pattern_coordinates=len(a)*len(s1),
                                nonzero_pattern_coordinates=nonzero_patterns,S1=s1,S2=s2))
        evidence.append(dict(shape=shape,records=results))
        print('prime',prime,'shape',shape,'placements',len(results),'cumulative',dict(totals),flush=True)
    assert totals['nonzero_changed_orbit_coordinates']>0 and totals['nonzero_orbit_coordinates']>0
    out=dict(prime=prime,seed=202611270645,totals=dict(totals),shapes=evidence,process_cpu_seconds=time.process_time()-start)
    (work/f'sample-{prime}.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
