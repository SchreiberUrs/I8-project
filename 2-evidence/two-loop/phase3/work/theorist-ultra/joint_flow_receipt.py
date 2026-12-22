"""Compare both free-end screens to native A22 and recompute complete product tariffs."""
from simplex_expanded_price import *
from pathlib import Path
def simulate(exe,lines):
    p=subprocess_run([str(exe)],cwd=ROOT,input=''.join(lines),capture_output=True,text=True,check=True)
    rows=[]
    for i,ln in enumerate(p.stdout.splitlines()):
        j,*items=map(int,ln.split());assert i==j;rows.append(items)
    assert len(rows)==len(lines);return rows
def run(save):
    inputs=[('HHCC',(-4,-4,0,2)),('HHHH',(4,-4,4,-4)),('HCSS',(4,-2,-1,-1)),('HHHCCCCCC',(-4,-4,4,0,0,0,0,0,0)),('HHHCCCCSS',(-2,4,4,-2,-2,-2,0,-3,-1))]
    jobs=[(w,q,mode) for w,q in inputs for mode in ('ward','dressed')]
    lines=[f'{i} {w} {mode} tight 0 '+','.join(map(str,q))+'\n' for i,(w,q,mode) in enumerate(jobs)]
    old=simulate(TRACK/'A0022Flow.exe',lines);one=simulate(ROOT/'EndpointFlow.exe',lines);joint=simulate(ROOT/'JointFlow.exe',lines)
    counts=[]
    for (w,q,mode),base,c1,c2 in zip(jobs,old,one,joint):
        assert base==c1[:3]==c2[:3] and c1[3:5]==c2[3:5]
        assert all(x<=y for x,y in zip(c2[-3:],c1[-3:])),(w,mode,c1,c2)
        counts.append(dict(word=w,charges=q,mode=mode,original=base,one_endpoint=c1,joint=c2))
    prev=load(ROOT/'simplex-global-profile-price-02468.json')['rows'];ref={(k,tuple(q)):fees for _,k,q,fees,*_ in prev}
    coupons=lookup('coupons');comparisons=[]
    for i,(w,q) in enumerate(inputs):
        if len(w)!=9:continue
        k=','.join(str(w.count(c)) for c in 'HCS')
        q0=tuple(q);canon=tuple(sorted(q[:w.count('H')]))+tuple(sorted(q[w.count('H'):w.count('H')+w.count('C')]))+tuple(sorted(q[w.count('H')+w.count('C'):]))
        if (k,canon) not in ref:canon=tuple(x for s in 'HCS' for x in sorted(-t for c,t in zip(w,q) if c==s))
        assert (k,canon) in ref
        # A22's perturbiner counts depend on the ordered marks. The first four hard momenta are generic;
        # the one-normal all-profile routine passes identical first-four charges with two extra zero axes.
        line=w+' 1 '+','.join(str(code((v,))) for v in q)+' '+','.join(str(code((v,0,0))) for v in q[:4])+'\n'
        trees={}
        for tok in call('A0022FermionTrees.exe',[line])[0].split():
            j,n=map(int,tok.split('='));trees[f'{j//100},{j//10%10},{j%10}']=n
        good=[(j,s) for _,__,___,j,s in merges(w,q) if (j,s) in coupons]
        for r in range(3,8):
            keys,unit,rate=params(r);rt=dict(zip(keys,rate));raw=sum(n*rt[j] for j,n in trees.items())
            raw-=sum(max(0.,rt[j]-unit(j,coupons[j,s])) for j,s in good)
            def tariff(b,c):return min(raw-max(0.,rt[k]-unit(k,b)),unit(k,c))
            pre=tariff(old[2*i],old[2*i+1]);post=tariff(joint[2*i][-3:],joint[2*i+1][-3:])
            assert abs(pre-ref[k,canon][r-3])<.01,(w,pre,ref[k,canon][r-3]);comparisons.append([w,q,r,pre,post,pre-post])
    for p in (Path(__file__),ROOT/'joint_flow_fragment.cs',ROOT/'joint_flow_build.py',ROOT/'endpoint_loss_fragment.cs',ROOT/'endpoint_flow_build.py',ROOT/'JointFlow.cs',ROOT/'EndpointFlow.cs',TRACK/'A0022Flow.cs'):
        pins[p.name]=sha256(p.read_bytes()).hexdigest()
    z=dict(input_sha256=pins,cases=counts,whole_product_comparisons=comparisons)
    if save:(ROOT/'joint-flow-controls.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    for x in comparisons:print(x[0],x[2],x[3:])
if __name__=='__main__':run('--save' in sys.argv)
