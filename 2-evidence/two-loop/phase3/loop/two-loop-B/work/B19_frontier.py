"""Transfer the B19 fixed-hard charge to the frozen A22 lower frontier, including one-merger subcurrents."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import isclose
from pathlib import Path
from B19_scratch import scratch
from time import perf_counter
import argparse
import os
import subprocess

import numpy as np
from B18_flags import WORK,publish
from B18_replay import check_controls
from B19_a22_inputs import frozen
from B19_form_trees import key,parent
from B19_price import a
from B19_mergers import permitted,separate
from B19_torus_price import archive
from B19_torus_trees import hard


def axis_key(word,rows):
    return tuple(tuple(sorted(tuple(map(int,r)) for k,r in zip(word,rows) if k==s)) for s in 'HCS')


def case(d,legs):
    # A fully hard current is homogeneous in all three axes, including off shell.
    # A soft current is supplied only on the axes that fix its full momentum.
    new=[]
    for s,w,known,off in legs:
        v=list(w)+[0]*(3-len(w))
        if not known:v[d:]=[0]*(3-d)
        new.append((s,*v,int(known or d==3),int(off)))
    return d,tuple(sorted(new))


def present(node):
    d,legs=node;word=''.join(v[0] for v in legs)
    hardmask=sum(1<<i for i,v in enumerate(legs) if v[4])
    off=sum(1<<i for i,v in enumerate(legs) if v[5])
    cols=[','.join(str(v[j]) for v in legs) for j in (1,2,3)]
    return f"{word} ward tight {off} {d} {hardmask} "+' '.join(cols)


def local(node):
    d,legs=node;word=''.join(v[0] for v in legs)
    return key(word),tuple(x for s in 'HCS' for x in sorted(v[1] for v in legs if v[0]==s))


def children(legs,d):
    for i,j in combinations(range(len(legs)),2):
        sa,wa,ha,oa=legs[i];sb,wb,hb,ob=legs[j]
        w=tuple(u+v for u,v in zip(wa,wb));known=ha and hb
        keep=[r for k,r in enumerate(legs) if k not in (i,j)]
        for t in 'HCS':
            if not parent(sa+sb+t):continue
            if not permitted(t,np.asarray(w[:3 if known else d])):continue
            yield case(d,keep+[(t,w,known,True)])


def from_chart(chart,d,k,ws):
    w=separate(k,chart);fixed=hard(chart,3)[1]
    legs=[]
    for n,(s,row) in enumerate(zip(w,ws)):
        z=tuple(row)
        if n<4:
            assert z==fixed[n][:d]
            z=fixed[n]
        else:z=z+(0,)*(3-d)
        legs.append((s,z,n<4,False))
    return case(d,legs),list(children(legs,d)) if len(w)>=7 else []


def compile_native(tmp):
    exe=tmp/'B19HardJoint.exe';src=WORK/'B19HardJoint.cs'
    csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    env=dict(os.environ,TEMP=str(tmp),TMP=str(tmp))
    subprocess.run([str(csc),'/nologo','/checked+','/optimize+','/out:'+str(exe),str(src)],
                   cwd=WORK,env=env,check=True,capture_output=True)
    return exe


def fetch(exe,nodes,known):
    todo=sorted(set(nodes)-known.keys())
    if len(todo)>1024:print('scheduled native word censuses',len(todo),flush=True)
    for n in range(0,len(todo),64):
        if n and n%2048==0:print('completed native word censuses',n,'of',len(todo),flush=True)
        check_controls();seq=todo[n:n+64]
        inp=''.join(str(i)+' '+present(k)+'\n' for i,k in enumerate(seq))
        r=subprocess.run([str(exe)],input=inp,text=True,cwd=WORK.parent,capture_output=True)
        if r.returncode:raise RuntimeError(r.stderr,r.stdout)
        lines=r.stdout.splitlines();assert len(seq)==len(lines)
        for i,(node,line) in enumerate(zip(seq,lines)):
            j,*q=map(int,line.split());assert i==j and len(q)==3 and min(q)>=0
            known[node]=q
    return len(todo)


def prepare():
    ref=frozen('A0022-price-joint1');model=ref['models']['angular'];selected={z['rank']:z for z in model['ranks']}
    base=a('A0021-price-pooled');old=a('A0021-complete-price');units=base['units'];keys=list(units)
    pos={k:i for i,k in enumerate(keys)};group=a('A0012-grouped-price')['grouped_rate']
    phases=[ref['rank_phase_data'],a('A0021-rank4-price')['paired_rank_four_phases'],
            old['rank_five_phases'],base['phases'],base['phases']]
    plan=model['fit']
    norm=[{(k,tuple(w)):u for k,w,u in frozen('A0022-all-normal-'+s)['rows']} for s in ('outer','merge')]
    joint={}
    for file in ref['multiaxis_receipts']:
        for k,z,o in frozen(file.removesuffix('.json'))['entries']:
            w=''.join(s*f for s,f in zip('HCS',map(int,k.split(','))))
            joint[k,axis_key(w,z)]=o
    @cache
    def unit(r,k,o):
        n=sum(map(int,k.split(',')));v=str(max(4,n+n%2));ph=phases[r-3][v]
        return o[0]*ph['physical']+o[1]*ph['FP']+o[2]*group[v]
    def rate(r,k,o):return unit(r,k,tuple(o))
    cases_by={};tail={}
    for r,chart,rows in ref['run_candidate_sets']:
        if chart!=selected[r]['chart']:continue
        d=(3,3,2,2,1)[r-3];counts,outer,labels,allkeys=archive(chart,d);assert keys==allkeys
        costs={k:min(v['seconds'],rate(r,k,v['orbits'])) for k,v in units.items()}
        table=[];tail[r]=rows[-1][2]
        for i,k,v,ws in rows:
            bare,merges=from_chart(chart,d,k,ws);tk=local(bare);assert k==tk[0]
            assert labels[i,:len(ws),:d].tolist()==ws and allkeys[outer[i]]==k and counts[i,pos[k]]==1
            q=norm[0][tk];barecost=min(costs[k],rate(r,k,q))
            prioraxis=joint.get((k,axis_key(separate(k,chart),ws)))
            if prioraxis is not None:barecost=min(barecost,rate(r,k,prioraxis))
            merger=[]
            for node in merges:
                h,w=local(node);oldrate=min(costs[h],rate(r,h,norm[1][h,w]))
                merger.append((node,h,oldrate))
            col={key0:float(counts[i,j])*costs[key0] for j,key0 in enumerate(keys) if counts[i,j]}
            col[k]=barecost
            for _,h,oldrate in merger:col[h]-=costs[h]-oldrate
            start=sum(y for z,y in col.items() if z not in plan)
            assert isclose(v,start,rel_tol=2e-13,abs_tol=1.e-4),(r,i,v,start)
            table.append(dict(index=i,outer=k,weights=ws,bare=bare,bare_before=barecost,mergers=merger,
                              start_columns=col,baseline=v,expanded=False))
        assert len(table)==100 and isclose(table[0]['baseline'],selected[r]['per_row'],rel_tol=1.e-13)
        cases_by[r]=table
    return ref,selected,plan,rate,cases_by,tail


def compute():
    t=perf_counter()
    ref,selected,plan,rate,sets,tails=prepare()
    known={};rounds=[]
    def score(r,x):
        col=x['start_columns'].copy();k=x['outer']
        if x['bare'] in known:col[k]=min(col[k],rate(r,k,known[x['bare']]))
        if x['expanded']:
            for node,h,oldrate in x['mergers']:
                col[h]-=max(0.,oldrate-rate(r,h,known[node]))
        return sum(v for k,v in col.items() if k not in plan),col
    with scratch('check-hard-') as tmp:
        exe=compile_native(Path(tmp))
        bare=fetch(exe,(x['bare'] for rows in sets.values() for x in rows),known)
        print('bare cases',bare,'seconds',round(perf_counter()-t,2),flush=True)
        for budget in (8,12,16,20):
            chosen=[]
            for r,rows in sets.items():
                have=max([tails[r]]+[score(r,x)[0] for x in rows if x['expanded']])
                eligible=[x for x in rows if not x['expanded'] and score(r,x)[0]>have*(1+1e-13)]
                chosen.extend(sorted(eligible,key=lambda x:score(r,x)[0],reverse=True)[:budget])
            if not chosen:break
            jobs=fetch(exe,(node for x in chosen for node,h,p in x['mergers'] if h not in plan),known)
            # Fitted columns do not enter this model. Fill their unneeded rates with the old tariff.
            for x in chosen:
                x['mergers']=[z for z in x['mergers'] if z[1] not in plan]
                x['expanded']=True
            rounds.append([len(chosen),jobs]);print('refinement',rounds[-1],'seconds',round(perf_counter()-t,2),flush=True)
    details=[];oldmodel=ref['models']['angular']
    for r,rows in sorted(sets.items()):
        vals=[score(r,x)[0] for x in rows];i=int(np.argmax(vals));x=rows[i];v,col=score(r,x)
        assert v>=tails[r] and all(val<=q['baseline']+1.e-3 for val,q in zip(vals,rows))
        biggest=max((z for z in col if z not in plan),key=col.get)
        details.append(dict(rank=r,chart=selected[r]['chart'],index=x['index'],outer=x['outer'],weights=x['weights'],
                 whole_per_row=v,bare_per_row=col[x['outer']],largest_inserted=biggest,insertion_per_row=col[biggest],
                 old_rank_maximum=selected[r]['per_row'],old_tail_ceiling=tails[r],expanded_one_merger_sets=sum(q['expanded'] for q in rows)))
    cap=ref['weighted_rank_bins'];used=[0]*5
    for i,v in enumerate(cap):used[max(range(i+1),key=lambda j:details[j]['whole_per_row'])]+=v
    for x,n in zip(details,used):x.update(rows=n,cell=n*x['insertion_per_row'])
    lower=sum(x['rows']*x['whole_per_row'] for x in details)
    total=lower+oldmodel['upper']+oldmodel['tomography']+sum(ref['period_setup'])
    assert total<=oldmodel['seconds']
    # Exact one-axis control for the all-form endpoint. The simultaneous three-axis
    # calculation can only remove words admitted by the independent interval proof.
    from B19_price import b
    controls=0
    for z in b('B19-hard-flow-form-090')['rows']:
        label=from_chart('form',1,z['hist'],[[w] for w in z['weights']])[0]
        if label in known:
            assert all(x<=y for x,y in zip(known[label],z['orbits']));controls+=1
    assert controls==2
    # The full three-charge tensor census at fixed rank agrees with every common n-vertex input.
    initial={};checks=0
    for r,rows in sets.items():
        if r not in (3,4):continue
        for x in rows:
            k=x['outer'];s=separate(k,selected[r]['chart']);initial[k,axis_key(s,x['weights'])]=known[x['bare']]
    for fn in ref['multiaxis_receipts']:
        for k,z,q in frozen(fn.removesuffix('.json'))['entries']:
            s=''.join(t*n for t,n in zip('HCS',map(int,k.split(','))))
            pred=initial.get((k,axis_key(s,z)))
            if pred is not None:assert pred==q;checks+=1
    assert checks
    return dict(frozen_A22_prices=oldmodel['seconds'],support=sum(cap),rank_budgets=cap,
                supplied_angular_graph_price=total,lower=lower,upper=oldmodel['upper'],tomography=oldmodel['tomography'],
                shared_periods=sum(ref['period_setup']),rank_details=details,old_frontier_rows_reconstructed=500,
                bare_case_count=bare,refinement_rounds=rounds,exact_native_cases=len(known),
                matched_three_axis_controls=checks,one_axis_hard_run_controls=controls,
                census=[[present(node),v] for node,v in sorted(known.items())])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=compute();publish('B19-hard-frontier.json',z,v.verify)
    print(z['supplied_angular_graph_price'],z['rank_details'])
