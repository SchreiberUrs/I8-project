"""Select inexpensive proper quadratic Fourier margins satisfying the full modular comparison."""
from small_shear_margins import np,P,MARG,hc,Projection,pivots,gz,frame
from hashlib import sha256
from collections import Counter
from time import monotonic
import json,sys
@__import__('functools').cache
def matrices():
    pr=Projection(P);L=np.array([[int(x)%P for x in row['coeff']] for row in gz('morning-affine-tests')['rows']],np.int64)
    aux=np.column_stack((-L@pr.GK%P,L@(pr.u0-pr.G@pr.ys%P)%P,np.zeros(len(L),np.int64)))
    return pr,aux
def loadset(spec):
    pr,aux=matrices();labels=[];data=[];pins={}
    for pattern,n in spec:
        path=hc.HERE/('small-shear-'+pattern+'.npz');q=np.load(path);V=q['valid'];F=q['binary'];assert len(F)>=n
        for fid,m,c in V:
            if fid<n:
                labels.append((pattern,int(fid),int(m),int(c)));data.append(F[fid,m])
        pins[pattern]=sha256(F[:n].tobytes()).hexdigest()
    H=np.array(data,np.int64);X=H[:,:-1];M=np.vstack((aux,np.column_stack((X@pr.K%P,X@pr.ys%P,80*H[:,-1]%P))))
    return labels,M,pins
def select(labels,M,seed):
    rng=np.random.default_rng(7321+seed);n=len(M)-len(labels)
    order=list(range(n))+[i+n for i in sorted(range(len(labels)),key=lambda i:(labels[i][-1],rng.random()))]
    red={};winners=[]
    for a in order:
        row=M[a].copy()
        for p in sorted(red):
            if row[p]:row=(row-row[p]*red[p])%P
        hit=np.flatnonzero(row)
        if len(hit):
            p=int(hit[0]);red[p]=row*pow(int(row[p]),-1,P)%P;winners.append(a)
            if p==375:
                Z=M[winners];cols=pivots(Z,P)[0];assert 375 in cols and len(cols)==len(winners)
                A=np.column_stack((Z[:,cols].T,[80*int(i==375) for i in cols]));ac,U=pivots(A,P)
                assert ac==list(range(len(winners)));xx=U[:,-1]
                assert np.array_equal(xx@Z%P,np.r_[np.zeros(375,np.int64),80])
                ids=[j for k,j in enumerate(winners) if j>=n and xx[k]]
                return (sum(labels[j-n][-1] for j in ids),len(ids)),[labels[j-n] for j in winners if j>=n],len(winners),len(ids),[labels[j-n] for j in ids]
    return None
def run(spec,save,filename='small-shear-selected.json'):
    st=monotonic();labels,M,pins=loadset(spec)
    cand=[z for seed in range(5) if (z:=select(labels,M,seed))]
    if not cand:print('available comparisons do not normalize');return
    cost,sel,rank,k,sparse=min(cand,key=lambda z:z[0])
    out=dict(frames=spec,table_prefix_sha256=pins,selected=sel,nonzero_modular=sparse,prime=P,modular_cost=cost,solving_rank=rank,valid_candidates=len(labels))
    if save:(hc.HERE/filename).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print('quadratic margins, cost and nonzero ensembles',cost,'solving rows',len(sel),'patterns',Counter(r[0] for r in sparse),'physical frames',len({r[:2] for r in sparse}),'max cell tariff',max(r[-1] for r in sparse),'seconds',round(monotonic()-st,2),flush=True)
if __name__=='__main__':run([('11',9),('12',int(sys.argv[1]))],'--save' in sys.argv)



