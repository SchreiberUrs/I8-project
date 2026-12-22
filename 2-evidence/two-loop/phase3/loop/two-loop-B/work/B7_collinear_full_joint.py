"""Joint primary/secondary minors for types without an archived Cartan joint batch."""
from B7_collinear_joint import A,J,T,H,Q,W,ARCH,Path,sha256,json,witness,candidates
import sys
def stream(w):
    for _,lam,pi,sig,pm,sm in A.specifications(4,w):
        for si,s in enumerate(A.highest(lam,sig,4,6)):
            for pj,pol in enumerate(A.P.highest(lam,pi,pm)):
                yield dict(lam=lam,pi=pi,sigma=sig,spin=si,polynomial=pj),lambda a=pol,b=s:A.P.paired(a,b)
    yield from candidates(w)
def run(w):
    m6,m7=[T.char(q,w) for q in (6,7)];out=T.outgoing(w);goal=m6+m7-out
    if w[1]==1 and 1<=w[0]<=8:goal-=1
    files=[Path(__file__),W/'B7_collinear_joint.py',ARCH/'seven_collinear_tertiary_test.py',ARCH/'seven_physical_coupling.py',ARCH/'seven_collinear_joint.py',ARCH/'seven-rank-one-characters.json']
    hashes={p.name:sha256(p.read_bytes()).hexdigest() for p in files}
    p=W/f'B7-collinear-joint-{w[0]}-{w[1]}.json'
    if p.exists():
        doc=json.loads(p.read_bytes());assert doc['inputs']==hashes
        cv=doc['columns'];done=doc['tested_corrected']
        if len(cv)>=goal or doc.get('exhausted'):return
    else:done=0;cv=[]
    for idx,(s,mk) in enumerate(stream(w)):
        if idx<done:continue
        b=mk();v,dv=A.E.evalblock(b,J.Y);v,dv,den=A.E.qtop(v,dv,J.Y,normalize='scale')
        for short,acts in ((False,((3,2,1),(0,1,-1))),(True,((1,4,-1),(4,3,1)))):
            z=A.M.H(v,short)
            for dst,src,sign in acts:
                for a,y in enumerate(J.Y[src]):
                    if y:
                        for k,x in dv[4*dst+a].items():A.M.add(z,k,sign*y*x)
            assert not z
        jj=J.evaljets(b);fac=pow(den%Q,-1,Q)
        for i,ds in enumerate([v]+dv):
            assert {k:int(z[0,i]) for k,z in jj.items() if z[0,i]}=={k:int(x*fac%Q) for k,x in ds.items() if x%Q}
        prim,sec=J.tertiary(jj,4,6,False)
        c=dict(s,sketch=T.sketch(prim,4*m6+8)+T.sketch(sec,4*m7+12))
        if witness(cv+[c])[0]:cv=cv+[c]
        rows,minor=witness(cv)
        doc=dict(so5=w,prime=Q,rank=len(cv),target=goal,tested_corrected=idx+1,rows=rows,minor=minor,columns=cv,inputs=hashes)
        p.write_text(json.dumps(doc,separators=(',',':'))+'\n')
        print(w,idx+1,len(cv),goal,flush=True)
        if len(cv)==goal:return
    doc['exhausted']=True;p.write_text(json.dumps(doc,separators=(',',':'))+'\n')
if __name__=='__main__':run(tuple(map(int,sys.argv[1:3])))
