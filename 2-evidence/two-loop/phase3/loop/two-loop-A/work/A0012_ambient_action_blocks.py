"""Stationary action basis sizes by H,C,psi content for the direct adjoint pricing."""
from A0012_lower_chart_dimensions import calc,action_cases,primes,TRACK,counts,perf_counter,json
def main():
    v=[0]*len(action_cases);q=1;rec=[]
    bound=counts()['total_lower']+counts()['ambient_count']
    for p in primes(51):
        t=perf_counter();x=calc(51,p,True);rec.append([p,perf_counter()-t,x])
        for i,y in enumerate(x):v[i]+=q*((y-v[i])*pow(q,-1,p)%p)
        q*=p
        if q>2*bound:break
    assert all(a<bound for a in v)
    p=next(primes(51*53));assert calc(53,p,True)==[a%p for a in v]
    # At n=2 use the unreduced conserved action ceiling. At non-null p the
    # metric is 54+10+2 singlets under Spin(10), C is 120+45, and there
    # is no mixed bilinear. The independent exact total eleven fixes psi-psi.
    rows=[[2,2,0,0,5],[2,1,1,0,0],[2,0,2,0,2],[2,0,0,2,4]]+[[*k,x] for k,x in zip(action_cases,v)]
    ref=json.loads((TRACK/'work/A0012-stationary-spin11.json').read_bytes())['action_stationary_ceiling_by_valence']
    for n in range(2,10):assert sum(row[-1] for row in rows if row[0]==n)==ref[n]
    print(json.dumps(dict(by_histogram={f'{h},{c},{s}':a for n,h,c,s,a in rows},CRT=str(q),second_grid=[53,p],receipts=rec),indent=2))
if __name__=='__main__':main()
