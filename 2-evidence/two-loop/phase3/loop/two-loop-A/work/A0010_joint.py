"""Compare the two independent 3321 reads and the 3210 reads on the same
eight compatible sextics. Reconstruct B's normalized rows from its individual
field-channel sums. All rank claims are lower bounds over Q."""
from A0010_verify_matrix import main as load3210,piv,read,W,P
from A0006_benchmark import controls
from itertools import combinations
import numpy as np,json
def main():
    controls()
    b=W.parents[1]/'two-loop-B/work'
    cert=read(b/'B6-3321-global-minor.json')
    z=read(b/'B6-3321-full-flag0.json')
    raw=sum(np.array(row,dtype=np.int64).sum(axis=1) for row in z['summary'].values())%P
    assert raw.tolist()==cert['full'] and set(z['summary'])==set('3456')
    rows=(raw*pow(cert['C'],-1,P)%P).tolist()
    assert rows==cert['normalized']
    labels=['3321 compact row 0','3321 compact row 1']
    a=load3210()
    rows.extend(a['homogeneous_columns'])
    labels.extend('3210 flag '+str(i) for i in a['completed_flags'])
    p=W/'A0010-3330-reference-0.json'
    if p.exists() and 'normalized_ordered' in read(p):
        t=read(p)['normalized_ordered'][2:]
        assert len(t)==8 and t[:2]==[0,(-1512)%P]
        rows.append(t);labels.append('3330 normalized')
    r=len(piv(rows)[0]);minor=None
    for ids in combinations(range(len(rows)),r):
        rr=[rows[i] for i in ids];cols,d=piv(rr)
        if len(cols)==r:
            _,d=piv([[v[k] for k in cols] for v in rr])
            minor=dict(row_indices=ids,columns=cols,determinant=d);break
    assert minor
    return dict(prime=P,row_labels=labels,rows=rows,minor=minor,global_rigid_and_lower_image_dimension_at_least=r)
if __name__=='__main__':print(json.dumps(main(),indent=2))

