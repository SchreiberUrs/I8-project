"""Exact necessary regularity conditions at the six-wave one-soft divisor."""
from B4_six_radial import *
import five_soft_boundary as S
def soft_ops():
    pairs=[(a,b,int(T[1,a,b])) for a,b in combinations(range(8),2) if T[1,a,b]]
    C=np.zeros((8,8),dtype=np.int64)
    for i,(a,b,t) in enumerate(pairs):
        C[a,i]=C[a,i+4]=1;C[b,i]=I*t;C[b,i+4]=-I*t
    red,_,_=M.rr(np.column_stack((C,np.eye(8,dtype=np.int64))),P)
    D=red[:,8:]
    e=D@T[1]@D.T%P;f=C.T@T[1]@C%P
    cre=[(((j,True),(i,True)),int(e[i,j])) for i,j in combinations(range(8),2) if e[i,j]]
    ann=[(((i,False),(j,False)),int(f[i,j])) for i,j in combinations(range(8),2) if f[i,j]]
    return cre,ann
def soft_tests(waves,small,dmax):
    cre,ann=soft_ops()
    ws=waves;out=[]
    for d in range(dmax+1):
        imgs=[]
        for w in ws:
            fe=linear_image(linear_image(w,cre),ann)
            q=Counter({m:4*c for m,c in fe.items()})
            for m,c in w.items():
                h=(m&255).bit_count()-4
                q[m]+=(h*(h+2)-d*(d+2))*c
            imgs.append({m:v%P for m,v in q.items() if v%P})
        mat=matrix(imgs)
        gs=mat@small%P;test=kernels(gs.T).T@mat%P
        out.append(test[M.rr(test,P)[2]])
        ws=imgs
    return out

def soft_pol(r,data,d):
    u2,u4,x,y,areas,_=data
    a,b,n=r['a'],r['b'],r['n'];k=a-b
    mul=lambda l,t:J.series_product(l,t,d,P)
    tt=np.arange(k+1,dtype=np.int64)[:,None]
    ws={2:[v[None,:] for v in u2],3:[(v[None,:]+tt*w[None,:])%P for v,w in zip(x,y)],4:[v[None,:] for v in u4]}
    af=[1]+[0]*d
    for _ in range(b):af=mul(af,areas)
    pol=[]
    for tab in r['tableaux']:
        tab=tuple(map(tuple,tab));jets=[F.sym_table(tab,n)[None,:].astype(np.int64)]+[0]*d
        for z in tab:jets=mul(jets,[v[:,F.maps[z]] for v in ws[len(z)]])
        js=mul(af,[v.sum(axis=1)%P for v in jets])
        pol.append([M.vander(k,P)@(np.repeat(v,k+1) if len(v)==1 and k else v)%P for v in js])
    return np.array(pol).transpose(1,2,0)
def soft_eval(recs,blocks,n,tests):
    mats=[[] for _ in tests]
    seeds=json.loads((ROOT/'five-soft-boundary-1009-3.json').read_bytes())['seeds']
    for seed in seeds:
        data=S.data(seed,P,len(tests)-1)
        pol={(r['a'],r['b']):soft_pol(r,data,len(tests)-1) for r in recs}
        for j,test in enumerate(tests):
            ma=np.zeros((len(test),n),dtype=np.int64)
            for r,row,col in blocks:
                z=pol[r['a'],r['b']][j]
                ma[:,col:col+z.shape[1]]=test[:,row:row+len(z)]@z%P
            mats[j].append(ma)
    return [np.vstack(ms) for ms in mats]
def main():
    recs,waves,blocks,n,small,G=setup()
    frames=json.loads((ROOT/'four-flag-trace-certificate.json').read_bytes())['fixtures']
    mats=evaluate(recs,blocks,n,[high_test(waves,small,G,d) for d in range(2)],frames)
    st=soft_tests(waves,small,3)
    print('soft fibre',list(map(len,st)),flush=True)
    for j,mat in enumerate(soft_eval(recs,blocks,n,st)):
        mats.append(mat);_,cols,_=M.rr(np.vstack(mats),P)
        print('soft order',j,'combined rank',len(cols),'high remain',n-96-len(cols),flush=True)
if __name__=='__main__':main()
