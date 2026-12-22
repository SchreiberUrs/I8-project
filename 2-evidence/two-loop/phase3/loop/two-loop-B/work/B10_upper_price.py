"""Price the complete neutral packets and count signed scalar upper sews without enumerating ten-point quantum graphs."""
from fractions import Fraction as Q
from functools import reduce
from hashlib import sha256
from itertools import product
from math import comb,factorial as fact,prod
from pathlib import Path
import json
from B10_contact_exact import W
from B8_nine_plane_d9 import fmpz_mat
def allocations(G,L,n=8):
    P=[1]+[0]*n
    for cap in [4]*G+[2]*L:
        P=[sum(comb(r,j)*P[r-j] for j in range(min(cap,r)+1)) for r in range(n+1)]
    return P[-1]
def matrices(caps,n=8):
    length=1<<n;full=length-1
    data=[]
    for j,c in enumerate(caps):
        slots={}
        for m in range(length):
            if m.bit_count()<=c:
                slots[m]=fmpz_mat([[((m+7*j)*(i+3)*(k+1)+13*i*k+5*j)%31-15 for k in range(3)] for i in range(3)])
        data.append(slots)
    prev={0:fmpz_mat([[int(i==j) for i in range(3)] for j in range(3)])}
    def zero():return fmpz_mat(3,3)
    for fields in data:
        curr={}
        for m in range(length):
            t=m;z=zero()
            while True:
                if t in fields and (m^t) in prev:z+=prev[m^t]*fields[t]
                if not t:break
                t=(t-1)&m
            curr[m]=z
        prev=curr
    want=prev[full]
    count=(sum(caps)-n)//2+1;nodes=list(range(1,count+1));at=[]
    for x in nodes:
        transforms=[]
        for fields in data:
            arr=[x**m.bit_count()*fields[m] if m in fields else zero() for m in range(length)]
            for i in range(n):
                bit=1<<i
                for m in range(length):
                    if not m&bit:
                        a,b=arr[m],arr[m|bit];arr[m],arr[m|bit]=a+b,a-b
            transforms.append(arr)
        t=zero()
        for m in range(length):
            z=reduce(lambda a,b:a*b,(arr[m] for arr in transforms))
            t+=(-1)**m.bit_count()*z
        at.append(t)
    w=[prod(Q(-y*y,x*x-y*y) for y in nodes if x!=y)/((1<<n)*x**n) for x in nodes]
    for i,j in product(range(3),repeat=2):assert sum(s*int(v[i,j]) for s,v in zip(w,at))==int(want[i,j])
    return dict(ordinary_sews=len(nodes)*length,trace=int(sum(want[i,i] for i in range(3))),maximum_abs_entry=str(max(abs(int(x)) for x in want.entries())),
        exact_reconstructed_matrix=[[str(want[i,j]) for j in range(3)] for i in range(3)])
def main():
    rates={0:Q('38.47'),164:Q('26.78'),91:Q('46.11')}
    sizes={};entries={}
    for j in rates:
        a=json.loads((W/f'B10-flag-packet-{j}.json').read_bytes())['results']
        sizes[j]=sum(v['compressed_bytes'] for v in a.values())
        entries[j]=sum(sum(v['stored_integer_entries_by_flux_degree']) for v in a.values())
    ac={(3,2):4,(4,3):15,(5,4):12}
    num=sum(v*allocations(*u) for u,v in ac.items());key=3*4*sum(comb(8,r)*2**(8-r) for r in range(5))
    graphs={str(u):dict(differentiated_terms=v,distinct_label_allocations=allocations(*u)) for u,v in ac.items()}
    grid=[(4,4,4,2,2),(8,4,4,2,2),(8,8,4,2,2)]
    tests={str(c):matrices(c) for c in grid}
    dst=W/'B10-upper-price.json';prior=W/'B10-upper-branches.json'
    src=(Path(__file__),prior,W/'B10-library-recheck.json',W/'B10-moving-recheck.json',W/'B10-flag-recheck.json',
        *(W/f'B10-flag-packet-{j}.json' for j in rates))
    dst.write_text(json.dumps(dict(measured_full_packet_seconds={str(i):str(x) for i,x in rates.items()},compressed_packet_bytes=sizes,
      individual_integer_entries=entries,unshared_231_fixture_time_transfer={str(i):str(231*x) for i,x in rates.items()},
      unshared_231_fixture_byte_transfer={str(i):231*s for i,s in sizes.items()},distinct_neutral_segment_keys_one_ray=key,
      bare_charged_resolvent_allocations=graphs,total_bare_neutral_label_allocations=num,exact_sign_filter=tests,
      fully_dressed_five_factors_maximum_sew_nodes=256*17,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(key,num,[(c,v['ordinary_sews']) for c,v in tests.items()],sizes,entries,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
