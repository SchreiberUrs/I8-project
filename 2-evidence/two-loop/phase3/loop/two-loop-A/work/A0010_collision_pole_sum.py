"""Independent coefficient extraction from every actual six-particle
partition at the partly collinear 3210 flag, including possible residues."""
from A0010_verify_matrix import W,read,controls
from A0010_residual import inverse,flags
from fractions import Fraction as Q
import json
def project(vs,j,n,at):
    k=4 if j==3 else j-3
    ts=sorted({int(a.split('-')[1]) for a in vs if a.startswith(str(j)+'-')})
    parity=k%2
    assert len(ts)==3-parity
    weights=inverse([[Q(t*t)**a for a in range(len(ts))] for t in ts])[(k-parity)//2]
    out=[Q(0)]*n
    for w,t in zip(weights,ts):
        for i in range(7):
            if i!=j:
                vals=at(vs[f'{j}-{t}-{i}'])
                assert len(vals)==n
                out=[p+w*q/(t if parity else 1) for p,q in zip(out,vals)]
    return out
def main():
    controls();z=read(W/'A0010-3210-collision-poles-Q.json')
    assert len(z['values'])==60 and flags(z['flag'])==[-3920,-3920,-3920,0]
    def at(r):
        assert all(len(t)==10 for t in r['parts'])
        finite=sum(sum(map(Q,t)) for t in r['parts'])
        assert finite==Q(r['total'])
        return [finite,Q(r['residue'])]
    by={}
    for j in range(3,7):
        row=project(z['values'],j,2,at);ref=z['summary'][str(j)]
        assert row==[Q(ref['finite']),Q(ref['residue'])]
        by[str(j)]=list(map(str,row))
    total=[sum(map(Q,c)) for c in zip(*by.values())];assert total==[Q(z['finite']),Q(z['residue'])]
    return dict(flag=z['flag'],angular_attachments=60,actual_mass_partitions=600,
                field_partition_values=sum(10*len(r['parts']) for r in z['values'].values()),
                finite_and_residue_by_mark=by,ordered_inner=str(total[0]),residue=str(total[1]),
                contribution_to_a_plus_b_plus_c=str(total[0]/-3920))
if __name__=='__main__':print(json.dumps(main(),indent=2))
