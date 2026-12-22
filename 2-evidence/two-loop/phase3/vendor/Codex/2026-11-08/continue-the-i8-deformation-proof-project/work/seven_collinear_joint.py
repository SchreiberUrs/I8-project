"""Resumable two-map rank certificate on highest multiplicities."""
from pathlib import Path
import sys,json
import numpy as np
import seven_collinear_tertiary_test as J
A=J.A;C=A.C;M=J.M;P=J.P

def char(q,w):
    ch=json.loads((A.root/'seven-rank-one-characters.json').read_text())
    return next((r['multiplicity'] for r in ch[str(q)]['branches'] if tuple(r['highest'])==tuple(w)),0)

def outgoing(w):
    pat=f'7-{w[0]}-{w[1]}.json'
    old=A.root/('seven-rank-one-hook-q'+pat)
    if old.exists():return json.loads(old.read_text())['target']
    batch=A.root/'seven-hook-batch'/('q'+pat)
    return json.loads(batch.read_text())['rank'] if batch.exists() else 0

def sketch(v,n):
    r=[0]*n
    mask=(1<<64)-1
    for (f,cm),a in v.items():
        x=1024*f+cm+1;x=((x^(x>>30))*0xbf58476d1ce4e5b9)&mask;x=((x^(x>>27))*0x94d049bb133111eb)&mask;x^=x>>31
        j=x%n;r[j]=(r[j]+(-1 if x>>63 else 1)*int(a))%J.p
    return r

def run(w):
    m6,m7=char(6,w),char(7,w);s=outgoing(w);goal=m6+m7-s
    root=A.root/'seven-joint-batch';root.mkdir(exist_ok=True)
    path=root/f'{w[0]}-{w[1]}.json'
    db=json.loads(path.read_text()) if path.exists() else dict(rho=w,source_q=4,prime=J.p,m6=m6,m7=m7,tested=0,rank=0,columns=[])
    db.update(outgoing_lower_bound=s,joint_goal=goal)
    if db['rank']>=goal:return
    j=0;J.B.prime=J.p
    for _,lam,pi,sig,pm,sm in A.specifications(4,w):
        if j+pm*sm<=db['tested']:j+=pm*sm;continue
        for sj,spin in enumerate(A.highest(lam,sig,4,6)):
            for pj,pol in enumerate(P.highest(lam,pi,pm)):
                j+=1
                if j<=db['tested']:continue
                block=P.paired(pol,spin);v=J.evaljets(block)
                a,b=J.tertiary(v,4,6,False)
                col=sketch(a,4*m6+8)+sketch(b,4*m7+12)
                marked,rows,d=J.B.pivs(np.array([*[r['sketch'] for r in db['columns']],col],dtype=np.int64).T)
                if len(marked)>db['rank']:
                    db['columns'].append(dict(lam=lam,pi=pi,sigma=sig,spin=sj,polynomial=pj,sketch=col))
                    db.update(rank=len(marked),rows=rows,minor=d)
                db['tested']=j;path.write_text(json.dumps(db,separators=(',',':')))
                print(w,j,db['rank'],'of',goal,flush=True)
                if db['rank']>=goal:return
    db['cartan_exhausted']=True;path.write_text(json.dumps(db,separators=(',',':')))

if __name__=='__main__':
    for label in (sys.argv[1:] or ['7,5','8,2','8,0','7,4','6,5','7,0','5,5','7,3','7,2']):
        run(tuple(map(int,label.split(','))))
