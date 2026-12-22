"""Mass-free momentum insertions and additional little-index contractions of the chiral hook."""
import json,random,sys
import numpy as np
import B5_raw_fourbridges as D
B=D.B;P=D.P;A=D.A;K=D.K
from seven_gram_hook_three_split import triple_tensor
from seven_gram_crossed_cartan import pm
def setup_four():
    base,n=D.setup_two();r=json.loads((A.root/'B5-raw-fourbridges-45.json').read_bytes())
    per=D.perm_indices();inds=[v[1] for v in r['pivots']];idx=[(j,r['patterns'][k-n]) for j,k in enumerate(inds) if k>=n]
    ids=np.asarray(inds);keep=ids<n
    ap=[per(a) for a in r['triples']];bp=[per(a) for a in r['singles']]
    sel=[(j,ap[a],bp[b],per(q)) for j,(a,b,q) in idx]
    def row(l,z,ms):
        core=base(l,z,ms);w=np.empty(len(inds),np.int64);w[keep]=core[ids[keep]]
        t=[D.tensors(l,v) for v in z]
        for j,a,b,q in sel:
            n=0
            for h in (0,1):
                x=np.einsum('pi,pi->p',t[h][0],t[1-h][1][a],dtype=np.int32)%P
                y=np.einsum('pi,pi->p',t[h][2],t[1-h][3][b],dtype=np.int32)%P
                n+=x.astype(np.int64)@y[q]
            w[j]=n%P
        return w
    return row,len(ids)
def main(N=90,limit=420,verify=0):
    path=A.root/('B5-raw-hook-chain-'+str(N)+'.json')
    base,n0=setup_four();per=D.perm_indices();rng=random.Random(775273)
    ends=[(4,5,6),(0,4,6),(0,1,4),(3,4,1),(0,1,2),(0,5),(5,6),(1,5),(0,2)]
    pat=[];Js=np.array(K.J4,dtype=np.int32)
    for _ in range(N):
        a,b=rng.choices(range(len(ends)),k=2);s=rng.randrange(2);seq=rng.sample(range(7),7)
        pat.append((a,b,s,seq,rng.sample([(i,j) for i in range(7) for j in range(7) if i!=j],12),rng.sample(range(21),8)))
    ps=[(a,b,s,per(q),u,v) for a,b,s,q,u,v in pat]
    if verify:
        rec=json.loads(path.read_bytes());seeds=[a for a,k,d in rec['pivots']];target=[k for a,k,d in rec['pivots']]
    else:seeds=range(61250,61999);rec=dict(ends=ends,patterns=pat,pivots=[])
    piv={};last=seen=0
    for seed in seeds:
        ff=B.sample(seed)
        if ff is None:continue
        mass,l,z=ff;m=mass[D.emap.T];core=base(l,z,m)
        x,y=l[:,::2].T,l[:,1::2].T
        biv=(x[:,:,None]*y[:,None,:]-y[:,:,None]*x[:,None,:])%P
        endo=(biv[:,None]@(Js@biv@Js.T)[None,:]%P).reshape(49,16).astype(np.int32)
        t=[[((B.tensor if len(e)==3 else triple_tensor)(l,w,e)).astype(np.int32) for e in ends] for w in z]
        dual=[[Js@v@Js.T%P for v in r] for r in t]
        parts=[core]
        for a,b,s,q,es,ms in ps:
            mat=0
            for h in (0,1):
                v=dual[1-h][b]
                if s:v=v.transpose(0,2,1)
                mat+=np.einsum('pbd,pad->pab',t[h][a],v[q],dtype=np.int32)
            mat=mat%P;diag=np.trace(mat,axis1=1,axis2=2)%P
            parts.append(diag.astype(np.int64)@m[:,ms]%P)
            ds=mat.reshape(5040,16)
            parts.append(np.array([np.einsum('pi,pi->',ds,endo[7*pm[:,i]+pm[:,j]],dtype=np.int64)%P for i,j in es]))
        w=np.concatenate(parts)
        if verify:w=w[target]
        for j,v in piv.items():
            if w[j]:w=(w-w[j]*v)%P
        nz=np.flatnonzero(w)
        if len(nz):
            k=int(nz[0]);d=int(w[k]);piv[k]=w*pow(d,-1,P)%P;last=seen
            if verify:assert k==len(piv)-1 and d==rec['pivots'][k][2]
            else:rec['pivots'].append([seed,k,d])
        seen+=1
        if not verify and (seen%32==0 or seen-last>=12 or len(piv)>=limit):
            path.write_text(json.dumps(rec,separators=(',',':')));print('chains',seen,len(piv),flush=True)
        if not verify and (seen-last>=12 or len(piv)>=limit):break
    return len(piv)
if __name__=='__main__':print(main(*map(int,sys.argv[1:])),flush=True)
