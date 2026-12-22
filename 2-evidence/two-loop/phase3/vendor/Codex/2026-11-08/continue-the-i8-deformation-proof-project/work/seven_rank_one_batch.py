"""Resumable exact prime-minor bounds for the two W20 collinear hook maps."""
from pathlib import Path
from functools import cache
import json,sys,hashlib,numpy as np,time,traceback
import seven_rank_one_extreme_hooks as A
Q=A.Q;M=A.M;E=A.E;P=A.P;root=A.root
prime=1000003
Y=[[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0],[1,1,1,1]]
def sketch(z,size,den):
    out=[0]*size;mod=(1<<64)-1
    for (mask,cm),v in z.items():
        x=1024*mask+cm+1;x=((x^(x>>30))*0xbf58476d1ce4e5b9)&mod;x=((x^(x>>27))*0x94d049bb133111eb)&mod;x^=x>>31
        c=Q(v);t=(c.numerator%prime)*pow(int(c.denominator*den%prime),-1,prime)%prime
        j=x%size;out[j]=(out[j]+(-t if x>>63 else t))%prime
    return out
def pivs(M):
    a=np.array(M,dtype=np.int64).copy()%prime;cols=[];rows=list(range(len(a)));d=1
    for j in range(a.shape[1]):
        i=len(cols);idx=np.flatnonzero(a[i:,j])
        if not len(idx):continue
        k=i+int(idx[0])
        if k!=i:a[[i,k]]=a[[k,i]];rows[i],rows[k]=rows[k],rows[i];d=-d
        z=int(a[i,j]);d=d*z%prime
        if i+1<len(a):a[i+1:] = (a[i+1:]-(a[i+1:,j,None]*pow(z,-1,prime)%prime)*a[i])%prime
        cols.append(j)
        if len(cols)==len(a):break
    return cols,rows[:len(cols)],d%prime
def one(q,w,want):
    path=root/f'seven-hook-batch/q{q}-{w[0]}-{w[1]}.json';path.parent.mkdir(exist_ok=True)
    db=json.loads(path.read_text()) if path.exists() else dict(q=q,rho=w,target=want,columns=[],rank=0,tested=0)
    if db['rank']==want or db.get('exhausted'):return
    j={4:6,7:12}[q];i=0
    for _,lam,pi,sig,pm,sm in A.specifications(q,w):
        if i+sm*pm<=db['tested']:i+=sm*pm;continue
        ss=A.highest(lam,sig,q,j);assert len(ss)==sm
        ps=P.highest(lam,pi,pm)
        for sj,s in enumerate(ss):
            for pj,p in enumerate(ps):
                i+=1
                if i<=db['tested']:continue
                h=P.paired(p,s);v,dv=E.evalblock(h,Y);v,dv,den=E.qtop(v,dv,Y,normalize='scale')
                z=E.quotient(E.hook(dv))
                if i==1:assert all(not E.Q(v,Y,a) and not E.quotient(E.Q(z,Y,a)) for a in range(4))
                col=sketch(z,4*want+16,den);old=[r['sketch'] for r in db['columns']]
                cc,rs,d=pivs(np.array(old+[col],dtype=np.int64).T)
                if len(cc)>db['rank']:
                    db['columns'].append(dict(lam=lam,pi=pi,sigma=sig,spin=sj,poly=pj,sketch=col))
                    db.update(rank=len(cc),rows=rs,det_mod_prime=d)
                db['tested']=i;path.write_text(json.dumps(db,separators=(',',':')))
                if len(cc)==want:
                    print('certified',q,w,want,'columns tested',i,flush=True);return
    db['exhausted']=True;path.write_text(json.dumps(db,separators=(',',':')));print('Cartan rank',q,w,db['rank'],want,flush=True)
def main(q):
    c=json.loads((root/'seven-rank-one-characters.json').read_text());E.BP=A.bp(q+2,6 if q==2 else 9 if q==4 else 15)
    rows=sorted([(x['multiplicity'],tuple(x['highest'])) for x in c[str(q+2)]['branches']],key=lambda x:(x[0],-x[1][0],-x[1][1]))
    for n,w in rows:
        if (root/f'seven-rank-one-hook-q{q}-{w[0]}-{w[1]}.json').exists():continue
        try:one(q,w,n)
        except (ValueError,AssertionError,MemoryError,ArithmeticError) as err:
            print('type needs separate construction',q,w,repr(err),flush=True)
            (root/f'seven-hook-batch/error-q{q}-{w[0]}-{w[1]}.txt').write_text(traceback.format_exc())
        # Each type's finite construction can be reopened from its exact sketch and source indices.
if __name__=='__main__':main(int(sys.argv[1]))
