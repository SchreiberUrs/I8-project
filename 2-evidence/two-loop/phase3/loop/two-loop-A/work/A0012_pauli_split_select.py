"""Select actual nonzero Wick rows for the one-pair physical split."""
from A0012_pauli_metric_split import *
from A0012_split_wick_pivots import fjet,mpoly,evaluate
def mz(Z):
    m=None
    for j,t in enumerate(Z):
        if t is not None:m=mod(pow(1<<20,j,P)*t) if m is None else mod(m+pow(1<<20,j,P)*t)
    return m
def main():
    cnf=(0,0,0);q=(1,3,-2,1,2)+(0,)*6;hs,pol,ferm,_=inputs(*cnf);rng=Random(45678)
    dirs=[(add(unit(11,i),scale(s,unit(11,5+i))),s) for i in range(5) for s in (-1,1)]+[(unit(11,10),2)]
    st=perf_counter();piv=[];labels=[1,3,4,5,6,7,9]
    for label in labels:
        E1=mod(sum((q[i]*e1(label,cnf,i) for i in range(5)),csr_matrix((165,352),dtype=np.int64)).T)
        E3=[[a.T if a is not None else None for a in map(mz,ends3(label,cnf,q,v))] for v,w in dirs]
        for n in range(200):
            path=[i for i in range(10) if i!=label];rng.shuffle(path)
            M=[free()[0]];m=0
            for i in path:
                F=fjet(m,i,q,ZERO);M=mpoly(F[:1],M);m|=1<<i
                if M[0] is None:break
            v1=int(M[0].multiply(E1).sum())%P if M[0] is not None else 0
            v3=sum(w*evaluate(path,q,v,B) for (v,w),B in zip(dirs,E3))%P
            if v1 or v3:
                z=traces(path,label,q,cnf);assert [x%P for x in z]==[v1,v3]
                piv.append(dict(label=label,path=path,prime_rank_rows=[v1,v3],actual_Q=list(map(str,z)),trial=n+1))
                break
            if n%16==15:fjet.cache_clear()
        if len(piv)>=2:break
    print(json.dumps(dict(pivots=piv,elapsed=perf_counter()-st),indent=2))
if __name__=='__main__':main()

