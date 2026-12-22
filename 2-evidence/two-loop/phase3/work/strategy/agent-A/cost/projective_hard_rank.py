"""Test joint rational ranks of both recoil endpoint hard tensors in a common homogeneous pencil."""
from fractions import Fraction as Q
from time import process_time
import json
from linear_normal_pencil import COST,ULTRA,read,check_stop,RHO
from charged_killing_born import upper_pull
from bench_b21_join import single_core
from flint import fmpq as F,fmpq_mat as M

def main():
    single_core();check_stop();st=process_time();pairs=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs']
    seeds=[[upper_pull({int(k):Q(v) for k,v in row[t].items()},tuple(-q for q in RHO[j])) for j,rr in enumerate(pairs) for row in rr] for t in range(2)]
    def basis(xs):
        keys=sorted(set().union(*(set(a) for a in xs)));m=M([[F(str(row.get(k,0))) for row in xs] for k in keys]);b=[]
        for i in range(len(keys)):
            candidate=b+[i]
            if M([[m[t,j] for j in range(4)] for t in candidate]).rank()>len(b):b=candidate
        return M([[m[t,j] for j in range(4)] for t in b]),[keys[i] for i in b]
    L,k=basis(seeds[0]);R,l=basis(seeds[1]);results=[]
    for a,b in [(1,0),(0,1),(1,1),(1,-1),(2,3),(-7,4)]:
        core=L*M([[a if i==j and i<2 else b if i==j else 0 for j in range(4)] for i in range(4)])*R.transpose()
        results.append([a,b,core.rank()])
    d=dict(strong_basis=k,weak_basis=l,strong_rank=L.rank(),weak_rank=R.rank(),hard_tensor_ranks=results,
           convention='the hard-pair array includes the signed oriented weights in its two factors',cpu_s=process_time()-st)
    check_stop();(COST/'projective-hard-rank.json').write_text(json.dumps(d)+'\n','ascii');print(d,flush=True)
if __name__=='__main__':main()
