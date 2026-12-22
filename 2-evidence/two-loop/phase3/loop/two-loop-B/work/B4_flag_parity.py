"""Exact involution traces via unit minors and the integral trace bound."""
from pathlib import Path
import json,sys
import numpy as np
from B4_six_spherical import ROOT
sys.path.insert(0,str(ROOT))
import geometric_flag_basis as gf
from five_angular_frames import inverse

def selected_rows(M,p):
    piv={}
    rows=[]
    for i,row in enumerate(M):
        v=row.copy()%p
        for k,u in sorted(piv.items()):
            v=(v-v[k]*u)%p
        nz=np.flatnonzero(v)
        if len(nz):
            k=int(nz[0])
            piv[k]=v*pow(int(v[k]),-1,p)%p
            rows.append(i)
    return rows

def main():
    data=json.loads((ROOT/"five-final-injection.json").read_bytes())
    p=1009
    ws=gf.uniforms(40,np.random.default_rng(44519))
    wsstar={}
    for k in (2,3,4):
        items=[]
        for v in gf.minors[k]:
            comp=tuple(i for i in range(6) if i not in v)
            items.append(gf.parity(v+comp)*ws[6-k][:,gf.minors[6-k].index(comp)])
        wsstar[k]=np.array(items).T%p
    traces={}
    for rec in data["records"]:
        if rec["j"]!=0 or rec["n"]!=8:continue
        tabs=[[tuple(v) for v in tab] for tab in rec["tableaux"]]
        M=np.column_stack([gf.val(t,8,ws) for t in tabs])
        N=np.column_stack([gf.val(t,8,wsstar) for t in tabs])
        rows=selected_rows(M,p)
        assert len(rows)==len(tabs)
        H=inverse(M[rows],p)@N[rows]%p
        assert np.array_equal(M@H%p,N)
        assert np.array_equal(H@H%p,np.eye(len(tabs),dtype=np.int64))
        tr=int(np.trace(H)%p)
        if tr>p//2:tr-=p
        assert abs(tr)<=len(tabs) and (tr-len(tabs))%2==0
        traces[rec["a"]]=(len(tabs),tr)
    return traces
if __name__=="__main__": print(main())
