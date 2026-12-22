"""The 4->6 d1 on the relative chart and the full even hardening tail."""
from B7_five_mark_hardening import *
def repmany(symcount,marks):
    v=sym(symcount)
    for spin in marks:v=addspin(v,spin)
    return v
def multiplicity(symcount,marks,line,i,l):
    many=repmany(symcount,marks)
    return sum(c for q,c in many.items() if bbd(q,line,symcount+len(marks))==(i,l))
def main():
    hi=(3,)*8;mid=(2,)*8
    vals=dict(S5=multiplicity(5,(),-8,9,hi),S4=multiplicity(4,(0,),-8,9,hi),S3=multiplicity(3,(0,0),-8,9,hi),
        incoming_quot=multiplicity(3,(0,1),-7,8,hi),remaining_four=sum(c for q,c in sym(4).items() if (v:=bbd(q,-8,4)) and v[0]==9))
    assert list(vals.values())==[0,1,2,1,0]
    # In the standard S5 the S4 invariant singles out slot m; removing
    # any one of the other four makes its standard S4 component nonzero.
    v=(-1,-1,-1,-1,4);u=(4,-1,-1,-1,-1)
    assert sum(v)==sum(u)==0 and v[0]*u[4]!=v[4]*u[0]
    # D8 highest half-spin weight restricts to the highest symmetric rank-two
    # Spin9 vector. Its Cartan cube has a single highest harmonic rank six.
    lweights=lambda q:tuple(sum(x*y for x,y in zip(q,col))//2 for col in zip(*pos))
    assert lweights((1,)*8)==(4,0,0,0) and lweights(hi)==(12,0,0,0)
    checks=[]
    for w in range(6,19,2):
        n0=w-2;total=0;survive=[]
        for k in range(5):
            for n,K in [(n0,1),*((a,0) for a in range(n0,w+6))]:
                q=5-k-K;A=8+n
                for mu,c in (addspin(sym(k),0) if K else sym(k)).items():
                    z=bbd(mu,A-18,k+K)
                    if not z or z[0]+q+A-18 not in (1,2):continue
                    total+=1
                    # Twice the maximum B4 Cartan coordinate of Res D8 is at
                    # most sum(|lambda|), in doubled coordinate conventions.
                    if 4*(w+2)<=sum(map(abs,z[1]))+8*(4-k)+8*(1-K):survive.append([k,n,K,z])
        assert not survive
        checks.append([w,n0,total])
    rec=R/'B7-five-hardening-4-6.json';p=R/'B7-five-hardening-exact.json'
    p.write_text(json.dumps(dict(D8_multiplicities=vals,tail_windows=checks,standard_vectors=[v,u],inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),rec,R/'B7-five-hardening-6-8.json',R/'B7-five-one-mark-4-check.json')}),separators=(',',':'))+'\n')
    print('4->6 nonzero, tails',checks,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
