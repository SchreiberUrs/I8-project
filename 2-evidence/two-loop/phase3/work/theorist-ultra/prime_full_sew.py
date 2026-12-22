"""Reconstruct all 681 singular entries and sew the complete archived CJS Pauli/source corner."""
import hashlib,json,sys
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import numpy as np
import prime_longitudinal_sew as b
P=b.P
HERE=b.HERE

def value_at(r,t,make):
    p=tuple(map(F,(*r,1,0,0,0,0,-F(t*t,2),t)))
    return make(p)

def derivative(r,make):
    # The compared input screen and charged matrices have degree <=3 in the normal coordinate.
    return ((8*(value_at(r,1,make)-value_at(r,-1,make))-
             (value_at(r,2,make)-value_at(r,-2,make)))*pow(12,-1,P))%P

def linear(samples):
    return {e:(samples[e]-samples[b.ZERO])%P if e!=b.ZERO else samples[e] for e in b.LIN}

def out_derivative():
    z=np.zeros((32,32),dtype=np.int64)
    for j in range(32):
        for i,c in b.gm(10,b.gm(9,{j:F(1)})).items():z[i,j]=b.red(c/2)
    return {b.ZERO:z}

def shelves(psi):
    xs_at=lambda p:b.leak_matrix(b.phys.move(psi,p,-1,True))
    x=b.coeffs({a:value_at(a,0,xs_at) for a in b.QUAD})
    inp=b.coeffs({a:value_at(a,0,b.in_matrix) for a in b.QUAD})
    out=linear({a:value_at(a,0,b.out_matrix) for a in b.LIN})
    dx=linear({a:derivative(a,xs_at) for a in b.LIN})
    din=linear({a:derivative(a,b.in_matrix) for a in b.LIN})
    return (out,x,inp),(out_derivative(),x,inp),(out,dx,inp),(out,x,din)

def weighted(blocks,m,g,t,shifts):
    outs,xs,ins=blocks
    pairs=[(e,a) for e in outs for a in xs]
    mats=np.stack([(outs[e]@g@xs[a]@t%P).reshape(-1) for e,a in pairs]).astype(float)
    exps=[b.add(e,a) for e,a in pairs]
    keys=list(ins)
    stacked=np.concatenate([ins[c].astype(float) for c in keys],axis=0)
    co=[]
    for sh in shifts:
        for c in keys:
            off=b.add(c,sh)
            co.append([m.get(b.add(k,off),0) for k in exps])
    row=np.rint(np.array(co,dtype=float)@mats).astype(np.int64)%P
    row=row.reshape(len(shifts),len(keys),32,len(b.C3)).transpose(0,2,1,3).reshape(len(shifts)*32,-1)
    return np.rint(row.astype(float)@stacked).astype(np.int64).reshape(len(shifts),32,len(b.C4))%P

def main():
    h,fields=b.hp.raw.prepare(0,0,0)
    _,ff,fd=fields[9]
    psi={j:F(c,fd) for j,c in ff}
    tt,gg=b.base_fields(h,fields,b.hp.D)
    allblocks=shelves(psi)
    normal=np.zeros((32,len(b.C4)),dtype=np.int64)
    tang=np.zeros((5,32,len(b.C4)),dtype=np.int64)
    live=0
    shifts=(*b.ONE,b.ZERO)
    for o in permutations(b.hp.D):
        if (HERE/'STOP').exists():raise SystemExit('STOP')
        d=o.index(9)
        if d>2:continue
        g=np.eye(32,dtype=np.int64)
        for lab in o[:d]:g=g@gg[lab]%P
        if not g.any():continue
        t=np.eye(len(b.BOS),dtype=np.int64)[:,:len(b.C3)]
        for lab in reversed(o[d+1:]):t=tt[lab]@t%P
        if not t.any():continue
        live+=1
        m=b.moments(h,o)
        normal=(normal+weighted(allblocks[0],m,g,t,[b.ZERO])[0])%P
        for bj in allblocks[1:]:
            tang=(tang+weighted(bj,m,g,t,shifts))%P
    result=np.zeros((11,32,len(b.C4)),dtype=np.int64)
    result[:5]=tang
    result[10]=normal
    data=json.loads((HERE/'hard-first-marked.json').read_text())
    known=np.zeros_like(result)
    for j,k,x in data['components']:
        i,m=divmod(j,32)
        known[i,m,b.I4[k]]=b.red(11*F(x))
    diff=np.argwhere(result!=known)
    print('mismatches',len(diff),'nonzero',np.count_nonzero(result),flush=True)
    if len(diff):
        print([(i,m,b.C4[c],result[i,m,c],known[i,m,c]) for i,m,c in diff[:10]])
        raise AssertionError('full once-marked current')
    ar=json.loads((HERE/'hard-first-rarita.json').read_text())
    reg={}
    for j,k,x in ar['components']:
        v=b.red(F(x))
        if v:reg.setdefault(j,{})[k]=F(v)
    marked={}
    for i,m,k in np.argwhere(result):
        j=32*int(i)+int(m)
        marked.setdefault(j,{})[b.C4[k]]=F(int(result[i,m,k]))
    co,fl=b.hp.contract(reg,marked)
    corner=[b.red(co),b.red(fl),b.red(co+fl)]
    assert corner[-1]==7
    ans=dict(entries=result.size,nonzero=int(np.count_nonzero(result)),by_vector_index=[int(np.count_nonzero(x)) for x in result],
             live_orders=live,connection_flux_total=corner,
             sha256_uint8=hashlib.sha256(result.astype('uint8').tobytes()).hexdigest(),
             inputs={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in
                     (Path(__file__),HERE/'prime_longitudinal_sew.py',HERE/'hard-first-marked.json',
                      HERE/'hard-first-rarita.json',HERE/'hard_pauli.py')})
    print(json.dumps(ans,indent=2))
    if '--save' in sys.argv:
        (HERE/'prime-full-sew.json').write_text(json.dumps(ans,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
