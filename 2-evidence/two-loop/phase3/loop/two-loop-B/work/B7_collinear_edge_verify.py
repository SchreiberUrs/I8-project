"""Check the eight rank-two branch components and the new WZ collinear bounds."""
from B7_collinear_census import ARC,W,dim,rank,load,inputs
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
def run():
    c=load(W/'B7-collinear-census.json');prev=c['graded_multiplicities'];out=[]
    for j in range(1,9):
        if j==8:
            p=ARC/'seven-exact-81-functional.json';v=list(map(F,load(p)['normalized_target_reads']));assert any(v)
        else:
            p=W/f'B7-collinear-edge-{j}-1.json';v=list(map(F,load(p)['rank2_coordinates']));assert len(v)==6 and any(v)
        row=next(x for x in prev if x['type']==[j,1]);m2,m4,m6,m7,m9=row['m5']
        inc=max(row['q4_primary_lower'],row['joint_lower']);o=row['q7_outgoing_lower']
        p1=W/f'B7-collinear-joint-{j}-1.json'
        if p1.exists():inc=max(inc,rank(p1,1009))
        bound=m6+m7-1-inc-o;assert bound>=0
        out.append(dict(type=[j,1],dim=dim((j,1)),m6=m6,m7=m7,incoming_lower=inc,outgoing_lower=o,consistent_upper=bound))
    p0=W/'B7-collinear-joint-7-0.json';r=rank(p0,1009);assert r==9
    assert sum(k['dim'] for k in out)==2376
    assert out[-1]['consistent_upper']==out[-2]['consistent_upper']==0
    doc=dict(collinear_edge=out,universal_extra_zero=[7,0],inputs=inputs)
    p=W/'B7-collinear-edge-ledger.json';p.write_text(json.dumps(doc,indent=1)+'\n')
    print([(x['type'],x['consistent_upper']) for x in out],sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
