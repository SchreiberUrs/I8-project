"""Carry the simultaneous charge of the fixed hard quartet through every uninterrupted hard segment."""
import argparse
from collections import Counter
from functools import cache
from itertools import product
from math import factorial,prod
from time import perf_counter

from B19_flux_flow import counter,read_hist,check_controls,internal_derivatives,ordinary,FP,insert
from B19_torus_trees import hard
from B19_price import a
from B18_flags import publish


@cache
def compile_flow():
    import inspect
    source=inspect.getsource(read_hist)
    def replace(s,old,new):
        assert s.count(old)==1,old
        return s.replace(old,new)
    source=replace(source,'def read_hist(word,weights,tight=False):','def read_hist(word,weights,hardq,tight=True):')
    source=replace(source,'cnt=Counter(zip(word,weights));','cnt=Counter(zip(word,weights,hardq));')
    source=source.replace('for q,(s,w) in zip(u,typ)','for q,(s,w,hq) in zip(u,typ)')
    source=replace(source,'BASE**sum(u)//prod(map(factorial,u)))',"""BASE**sum(u)//prod(map(factorial,u)),
        None if any(k and hq is None for k,(sp,w,hq) in zip(u,typ))
        else sum(k*(hq or 0) for k,(sp,w,hq) in zip(u,typ)))""")
    source=replace(source,'typ=tuple(sorted(cnt))','typ=tuple(sorted(cnt,key=lambda v:(v[0],v[1],-100 if v[2] is None else v[2])))')
    source=replace(source,'for u,z,charge,num in allv:','for u,z,charge,num,hq in allv:')
    source=replace(source,'            if abs(charge)>sum(W[i] for i in s)+2*d:continue',"""            d=internal_derivatives(s,z,fam,d)
            if hq is not None and abs(hq)>sum(HW[i] for i in s)+2*d:continue
            if abs(charge)>sum(W[i] for i in s)+2*d:continue""")
    source=replace(source,'sector[charge,d]','sector[charge,d,hq]')
    source=replace(source,'stage={(s,-W[s],W[s]):I}','stage={(s,-W[s],W[s],-HW[s],HW[s]):I}')
    source=replace(source,'for (a,lo,hi),z in stage.items():','for (a,lo,hi,hl,hh),z in stage.items():')
    source=replace(source,'for (charge,d),part in detailed(a+b,fam).items():','for (charge,d,hq),part in detailed(a+b,fam).items():')
    source=replace(source,'                            x=(b,kl,kh);',"""                            if hq is None:
                                left,right=-HW[b],HW[b]
                            else:
                                v0=max(-HW[b],-hq-2*d-hh);v1=min(HW[b],-hq+2*d-hl)
                                if v0>v1:continue
                                left=max(-HW[b],-v1-extra);right=min(HW[b],-v0+extra)
                            x=(b,kl,kh,left,right);""")
    ctx=dict(read_hist.__globals__,HW={'H':4,'C':6,'S':5,'v':2,'w':3},
             internal_derivatives=internal_derivatives,controls=check_controls)
    exec(compile(source,__file__,'exec'),ctx)
    return ctx['read_hist']


def run(ch,tag,comparison):
    from B19_torus_trees import cases
    from B19_form_trees import key
    fields,w0=hard(ch,3);hardq=tuple(map(sum,w0));out=[]
    seen=set();st=perf_counter()
    for word,charges in cases(ch,1):
        if key(word)!=tag:continue
        w=tuple(x[0] for x in charges)
        order=sorted(range(len(word)),key=lambda i:(word[i],w[i],-100 if i>=4 else hardq[i]))
        ident=tuple((word[i],w[i],None if i>=4 else hardq[i]) for i in order)
        if ident in seen:continue
        seen.add(ident);check_controls()
        sh=hardq+(None,)*(len(word)-4)
        row=compile_flow()(word,w,sh)
        if comparison:
            prev=counter()(word,w,True)
            assert all(x<=y for x,y in zip(row['orbits'],prev['orbits']))
            row['normal_flux_screen']=prev['orbits']
        row['hard_charge']=sh
        print(ch,tag,w,row['orbits'],round(perf_counter()-st,2),flush=True)
        out.append(dict(hist=tag,**row))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('chart');p.add_argument('tag',nargs='+')
    p.add_argument('--comparison',action='store_true');p.add_argument('--verify',action='store_true');v=p.parse_args()
    rows=[]
    for tag in v.tag:rows+=run(v.chart,tag,v.comparison)
    stem='-'.join(t.replace(',','') for t in v.tag)
    publish('B19-hard-flow-'+v.chart+'-'+stem+'.json',dict(chart=v.chart,rows=rows),v.verify)
