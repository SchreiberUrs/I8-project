"""Compare the eight complete sectional tensors with the archived polarized exterior states."""
from A0010_thincheck import archive,controls,F,M,Path,Rat,json,np,P
from B6_fulltensor import evaluate
from A0010_modstate import V
from itertools import product,combinations,combinations_with_replacement
from math import prod
def main():
    controls();F.setring((0,));l,t=M.m.frame(6,137);G=M.hard(l,t)
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    ker=[[Rat(a) for a in r] for r in json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    tensors=evaluate(G[:4],G[4:]);base=archive(G,[0]*len(ker[0]));receipt=[]
    from B6_static_pole import audit
    print('pole audit',audit(G,base),flush=True)
    for j,col in enumerate(ker):
        controls();changed=archive(G,col);checks=[]
        for b in range(5):
            masks=[sum(1<<i for i in ix) for ix in combinations(range(4),b)]
            inp=np.array([[(7*f+3)*(h+2)**2+(-1)**h*(f+2)**2 for h in range(len(masks))] for f in range(4)],dtype=np.int64)
            total=Rat(0)
            for ids in product(range(len(masks)),repeat=4):
                k=sum(masks[h]<<(4*f) for f,h in enumerate(ids))
                total+=(changed[k]-base[k])*prod(int(inp[f,h]) for f,h in enumerate(ids))
            v=inp if b!=3 else (inp[:,::-1]*np.array([1,-1,1,-1]))@V.J.K.JR
            pa,pb=np.array(list(combinations_with_replacement(range(v.shape[1]),2))).T
            x,y=[(v[g,pa]*v[g+1,pb]+v[g,pb]*v[g+1,pa])%P*pow(2,-1,P)%P for g in (0,2)]
            T=tensors[min(b,4-b)][0,j].reshape(len(pa),len(pa))
            e=int((x@T%P)@y%P);assert e==F.red(total),(j,b,e,F.red(total))
            checks.append(e)
        receipt.append(checks);print(j,checks,flush=True)
    Path(__file__).with_name('B6-homogeneous-sector-audit.json').write_text(json.dumps(dict(seed=137,prime=P,checks=receipt))+'\n')
if __name__=='__main__':main()

