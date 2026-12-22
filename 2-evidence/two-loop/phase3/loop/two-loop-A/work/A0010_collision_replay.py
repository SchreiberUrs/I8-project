"""Read-only cold replay of rational 3210 roots. The contact replay
uses independently denominator-cleared integer polynomials at each Bose
multidegree. Use --root all to reconstruct every saved attachment."""
from A0010_verify_matrix import W,read,controls
from A0010_collision import check
from fractions import Fraction as Q
import argparse,json
def records(kind):
    if kind=='poles':return read(W/'A0010-3210-collision-poles-Q.json')['values']
    for n in ('A0010-3210-collision-complete-Q.json',):
        if (W/n).is_file():return read(W/n)['values']
    ans={}
    for n in ('A0010-3210-collision-report-snapshot.json','A0010-3210-collision-Q.json','A0010-3210-collision-peer-Q.json'):
        if (W/n).is_file():ans.update(read(W/n)['values'])
    return ans
def main(kind,root):
    controls();charts=check()['common_angular_charts'];rows=records(kind)
    keys=sorted(rows) if root=='all' else [root]
    if root=='all':assert len(keys)==60
    checked=[]
    for key in keys:
        controls();j,th,i=map(int,key.split('-'));row=rows[key]
        d=dict(charts[str(j)])[th]
        if kind=='poles':
            from A0010_collision_inner import one
            q=one(j,i,th,d)
            for a in ('parts','residue','total'):assert q[a]==row[a],(key,a)
        else:
            import A0010_collision as C
            from A0010_Zcut import evalcut
            C.evalcut=evalcut
            L,B,r,p,s,ex=C.geometry(j,i,th,d)
            v,_=C.state(j,i,L,B,r,p,s,C.R.D)
            res=C.state(j,i,L,B,r,p,s,(*C.R.D[:-1],0))[0] if ex else ['0']*9
            assert list(map(Q,v))==list(map(Q,row['v'])) and list(map(Q,res))==list(map(Q,row['residue'])),key
        checked.append(key)
    return dict(component=kind,recomputed_roots=checked)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--component',choices=['poles','contacts'],required=True)
    p.add_argument('--root',required=True);a=p.parse_args();print(json.dumps(main(a.component,a.root),indent=2))
