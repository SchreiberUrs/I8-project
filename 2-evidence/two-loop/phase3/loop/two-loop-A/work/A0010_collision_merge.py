"""Merge independently checkpointed rational marked-leg blocks.

The default action only inspects progress. With --record, after all sixty
physical roots are present this writes a separate immutable full receipt.
"""
from A0010_collision_pole_sum import project,read,W,Q,controls,json
from A0010_resume import robust
from A0010_collision import BASE
from hashlib import sha256
import sys
def main(record=False,snapshot=False):
    controls();values={};summaries={};roots={};overlap=0
    src=['A0010_collision_run.py','A0010_collision.py','A0010_Qcompact.py','A0010_Qpruned.py','A0010_Qcontact.py','A0010_Qtest.py','A0010-3210-rational-rows.json']
    digest=sha256(b''.join((W/n).read_bytes() for n in src)).hexdigest()
    for name in ['A0010-3210-collision-Q.json','A0010-3210-collision-peer-Q.json']:
        if not (W/name).is_file():continue
        z=read(W/name)
        assert z['source']==digest and z['flag']==[list(v) for v in BASE]
        roots[name]=len(z['values'])
        for k,row in z['values'].items():
            clean={n:row[n] for n in ('v','residue','direction')}
            if k in values:assert values[k]==clean,k;overlap+=1
            values[k]=clean
        for j,row in z['summary'].items():
            if j in summaries:assert summaries[j]==row,j
            summaries[j]=row
    out=dict(roots_by_file=roots,duplicate_agreements=overlap,distinct_roots=len(values),completed_marks=sorted(summaries))
    if snapshot:
        f=W/'A0010-3210-collision-report-snapshot.json'
        document=dict(source=digest,flag=BASE,values=dict(sorted(values.items())),summary=summaries,coverage=out)
        if f.is_file():assert read(f)==json.loads(json.dumps(document))
        else:
            temp=f.with_suffix('.partial');temp.write_text(json.dumps(document,separators=(',',':')));robust(temp,f)
    if len(values)<60:
        if record:raise ValueError(out)
        return out
    c=read(W/'A0010-collision.json')['common_angular_charts']
    expected={f'{j}-{t}-{i}':d for j,ts in c.items() for t,d in ts for i in range(7) if i!=int(j)}
    assert set(expected)==set(values) and all(values[k]['direction']==d for k,d in expected.items())
    result=dict(flag=BASE,source=digest,values=dict(sorted(values.items())),summary={})
    for j in range(3,7):
        q={}
        for key,attr in [('regular','v'),('residue','residue')]:
            q[key]=list(map(str,project(values,j,9,lambda x:list(map(Q,x[attr])))))
        if str(j) in summaries:assert q==summaries[str(j)]
        result['summary'][str(j)]=q
    for k in ('regular','residue'):
        result[k]=[str(sum(map(Q,col))) for col in zip(*[v[k] for v in result['summary'].values()])]
    if record:
        f=W/'A0010-3210-collision-complete-Q.json'
        if f.is_file():
            assert read(f)==json.loads(json.dumps(result))
        else:
            temp=f.with_suffix('.partial');temp.write_text(json.dumps(result,separators=(',',':')));robust(temp,f)
    return out
if __name__=='__main__':print(json.dumps(main(sys.argv[1:]==['--record'],sys.argv[1:]==['--snapshot']),indent=2))
