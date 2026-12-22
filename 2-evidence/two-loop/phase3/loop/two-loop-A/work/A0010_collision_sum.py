"""The complete characteristic-zero collinear 3210 functional after return."""
from A0010_collision_pole_sum import main as poles,project,read,W,controls,Q,json
def main():
    controls();p=poles();c=read(W/'A0010-3210-collision-complete-Q.json')
    assert len(c['values'])==60 and c['flag']==p['flag']
    totals={}
    for attr,markkey in [('v','regular'),('residue','residue')]:
        marks=[]
        for j in range(3,7):
            row=project(c['values'],j,9,lambda r:list(map(Q,r[attr])))
            assert row==list(map(Q,c['summary'][str(j)][markkey]))
            marks.append(row)
        totals[markkey]=[sum(q) for q in zip(*marks)]
        assert totals[markkey]==list(map(Q,c[markkey]))
    regular=totals['regular'];residue=totals['residue'].copy()
    residue[0]+=Q(p['residue'])
    assert not any(residue),list(map(str,residue))
    fixed=regular.copy();fixed[0]+=Q(p['ordered_inner'])
    cols=[q/-3920 for q in fixed]
    v=(12*cols[2]+2*cols[3]+8*cols[4]-5*cols[6]-8*cols[8])/504
    return dict(order=['fixed GX',*['h'+str(i) for i in range(8)]],
                raw_regular=list(map(str,regular)),raw_ordered_inner=p['ordered_inner'],
                raw_outer='0',raw_residues=list(map(str,residue)),functional=list(map(str,cols)),
                fixed_minus_candidate_fill=str(cols[0]-v))
if __name__=='__main__':print(json.dumps(main(),indent=2))
