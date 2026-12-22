"""Validate the immutable rational contact snapshot accompanying REPORT A10."""
from A0010_collision_pole_sum import project,read,W,Q,controls,json
from A0010_residual import flags
def main():
    controls();z=read(W/'A0010-3210-collision-report-snapshot.json');rows=z['values']
    assert flags(z['flag'])==[-3920,-3920,-3920,0]
    charts=read(W/'A0010-collision.json')['common_angular_charts']
    closed={};counts={}
    for j in range(3,7):
        keys={f'{j}-{t}-{i}':d for t,d in charts[str(j)] for i in range(7) if i!=j}
        present={k for k in rows if k.startswith(str(j)+'-')};assert present<=keys.keys()
        counts[str(j)]=len(present)
        for k in present:
            v=rows[k];assert v['direction']==keys[k]
            assert len(v['v'])==len(v['residue'])==9
            assert all(Q(x).denominator>0 for x in v['v']+v['residue'])
            if {j,int(k.split('-')[-1])}!={3,6}:assert not any(map(Q,v['residue']))
        if present==keys.keys():
            q={key:list(map(str,project(rows,j,9,lambda r:list(map(Q,r[attr]))))) for key,attr in [('regular','v'),('residue','residue')]}
            if str(j) in z['summary']:assert z['summary'][str(j)]==q
            closed[str(j)]=q
    assert sum(counts.values())==len(rows)==z['coverage']['distinct_roots']
    ctrl=read(W/'A0010-collision-control.json')['regular_contact']
    j,t,i=ctrl['root'];r=rows[f'{j}-{t}-{i}'];assert r['v']==ctrl['exact_regular'] and r['residue']==ctrl['exact_principal']
    return dict(angular_roots=len(rows),planned_roots=60,count_by_mark=counts,complete_marks=closed,
                exceptional_root_with_independent_ordinary_chart_check=ctrl['root'])
if __name__=='__main__':print(json.dumps(main(),indent=2))
