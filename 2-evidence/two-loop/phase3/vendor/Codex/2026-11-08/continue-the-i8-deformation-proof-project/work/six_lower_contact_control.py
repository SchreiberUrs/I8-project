"""Full six-wave homogeneous contact control at weights eight and fourteen."""
import json,numpy as np
from math import comb
from collections import Counter
import four_flag_dimension as C
import five_ward_extension as W
import spin7_flag_contacts as S
import geometric_flag_basis as F
import geometric_trace_map as M
root=F.root
def phase(t,sg):
    v=F.sg.copy() if sg else np.ones(720,dtype=np.int8)
    for z in t:v*=F.signs[z]
    return v
def parts(w):
    rng=np.random.default_rng(1187);ws=F.uniforms(20,rng);rows=[]
    for n in range(0,17,4):
        a0=(2*(w-20)+n)//4;c=4+a0
        for a in range((n+1)//2,min(8,n)+1):
            b=n-a;lam=(w-8,w-8,a+a0,b+a0);mult=S.h(a,b)-S.h(a+1,b-1)
            if not mult or c<0 or min(lam)<0 or any(x<y for x,y in zip(lam,lam[1:])):continue
            sg=a0%2;C.part=lam;C.weights=list(C.comp(c,4))
            dim=sum(720//W.z(cs)*(-1)**((6-len(cs))*sg)*C.char(cs) for cs in C.types(6))//720
            if not dim:continue
            piv={};tabs=[]
            for it in range(2000):
                t=F.tableau(lam,c,rng) if c else ();v=phase(t,sg)[None,:].astype(np.int64)
                for z in t:v=v*ws[len(z)][:,F.maps[z]]%1009
                v=v.sum(axis=1)%1009
                for j,u in piv.items():v=(v-v[j]*u)%1009
                ix=np.flatnonzero(v)
                if len(ix):
                    j=int(ix[0]);piv[j]=v*pow(int(v[j]),-1,1009)%1009;tabs.append(t)
                if len(piv)==dim:break
            assert len(piv)==dim
            rows.append(dict(n=n,a=a,b=b,mult=mult,tables=tabs,sign=sg))
    return rows
def matrix(rows,fs,p):
    cols=[]
    for r in rows:
        a,b=r['a'],r['b']
        for h in range(r['mult']):
            base=[{i:x*pow(comb(a-b,j),-1,p)%p for i,x in M.B.broken(v).items()} for j,v in enumerate(M.B.basis(a,b,h))]
            for tab in r['tables']:cols.append((r,base,tab))
    ids=sorted(set().union(*(set(z) for _,base,_ in cols for z in base)));out=[]
    for f in fs:
        _,x,y,u2,u4=M.frame_data(f,p)
        wave=[]
        for r,base,tab in cols:
            k=r['a']-r['b'];u3=(x[None,:]+np.arange(k+1)[:,None]*y[None,:])%p
            ws={2:u2[None,:],3:u3,4:u4[None,:]};v=phase(tab,r['sign'])[None,:].astype(np.int64)
            for t in tab:v=v*ws[len(t)][:,F.maps[t]]%p
            z=v.sum(axis=1)%p
            if len(z)==1 and k:z=np.repeat(z,k+1)
            poly=M.vander(k,p)@z%p
            wave.append([sum(c*b0.get(i,0) for c,b0 in zip(poly,base))%p for i in ids])
        out.append(np.array(wave).T)
    return np.vstack(out),ids
def main():
    fs=json.loads((root/'radial-flag-injection.json').read_text())['frames'][:8]
    for w in (8,14):
        rows=parts(w);a,coords=matrix(rows,fs,1009);_,piv,rr=M.rr(a,1009)
        rec=dict(w=w,shapes=rows,frames=fs,components=coords,columns=piv,selected=rr,rank=len(piv),domain=a.shape[1])
        if len(piv)==a.shape[1]:
            rec['minor_1009']=M.det(a[rr],1009)
            aa,cc=matrix(rows,fs,1013);assert coords==cc;rec['minor_1013']=M.det(aa[rr],1013)
        print('weight',w,'domain',a.shape[1],'Spin8 defect rank',len(piv),rec.get('minor_1009'),flush=True)
        (root/f'six-lower-contact-{w}.json').write_text(json.dumps(rec,separators=(',',':')))
if __name__=='__main__':main()
