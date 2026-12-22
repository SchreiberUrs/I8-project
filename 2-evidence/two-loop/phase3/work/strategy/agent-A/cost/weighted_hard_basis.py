"""Select actual physical five-to-three occupations by price and certify the rational dual."""
from fractions import Fraction
from hashlib import sha256
from time import process_time
import json
from price_root_profiles import COST,ULTRA,check_stop,read,A
import sys
sys.path[:0]=[str(A),str(ULTRA)]
import physical_gravitino_cut
from five_three_ordinary import transform,pivots,flint_types,system,np

def inputs(data,rule):
    path=ULTRA/'two-color-harmonic-integers.npz'
    assert sha256(path.read_bytes()).hexdigest()==rule['table_sha256']
    a=np.load(path)['table'].astype(str)
    a=np.array([int(v) for v in a.flat],dtype=object).reshape(a.shape)
    V,keys=transform(3);actions={}
    rows=[]
    for rec in data:
        k,mode,t=rec['pair'];pat=tuple(rec['counts'])
        key=(mode,t,pat)
        if key not in actions:
            actions[key]=sum((v*t**abs(i-3) for v,(s,i) in zip(V,keys)
                              if s==pat and (i>=3 if mode=='upper' else i<=3)),np.zeros(V.shape[1],np.int64))
        rows.append(actions[key].astype(object)@a[k])
    m=np.stack(rows)
    return system(m[:,:-1],m[:,-1])

def verify(T,ids,nums,den):
    tgt=np.zeros(T.shape[1],dtype=object);tgt[-1]=80*den
    assert np.array_equal(np.array(nums,dtype=object)@T[ids],tgt)

def main():
    t=process_time();pricefile='hard-pair-candidate-upper-prices.json'
    receipt=read(COST/pricefile);rows=receipt['rows']
    rule=read(ULTRA/'five-three-ordinary-exact.json')
    m=len(rows);T=inputs(rows,rule);idx={(tuple(z['pair']),tuple(z['counts'])):i for i,z in enumerate(rows)}
    old=[idx[tuple(pair),tuple(c)] for pair,c in rule['support']]
    aux=[m+i for i in rule['auxiliary_rows']]
    verify(T,old+aux,list(map(int,rule['numerators']+rule['auxiliary_numerators'])),int(rule['denominator']))
    red=np.asarray(T%1009,np.int64);cols=pivots(red,1009)[0];out=[]
    Z,R=flint_types();inc=set(old)
    base=sum(rows[i]['total'] for i in old)
    def costs(active):
        s=set(active);added=s-inc;removed=inc-s
        direct=sum(rows[i]['total'] for i in s)
        retain=base-sum(rows[i]['graph'] for i in removed)+sum(rows[i]['total'] for i in added)
        return dict(direct=direct,keep_old_common=retain,nodes=sum(rows[i]['nodes'] for i in s),
                    active=len(s),added=len(added),removed=len(removed),
                    common_preserved_on_removed=sum(rows[i]['common'] for i in removed))
    def chosen(beta):
        ord0=sorted(range(m),key=lambda i:((rows[i]['graph'] if i in inc else rows[i]['total'])+beta*rows[i]['nodes'],i))
        z=np.array(list(range(m,len(T)))+ord0);ids=z[pivots(red[z][:,cols].T,1009)[0]].tolist()
        return ord0,sum(rows[i]['nodes'] for i in ids if i<m)
    limit=sum(rows[i]['nodes'] for i in inc);safe=None;lo=0.;hi=1.e10
    available,n=chosen(hi)
    if n<=limit:
        safe=available
        for _ in range(8):
            check_stop();mid=(lo+hi)/2;arr,n=chosen(mid)
            if n<=limit:hi=mid;safe=arr
            else:lo=mid
    modes=['historical','total','retained-shared']+(['old-node-budget'] if safe is not None else [])
    for mode in modes:
        check_stop()
        if mode=='historical':prior=sorted(range(m),key=lambda i:i not in inc)
        elif mode=='old-node-budget':prior=safe
        else:prior=sorted(range(m),key=lambda i:(rows[i]['graph'] if mode=='retained-shared' and i in inc else rows[i]['total'],i))
        order=np.array(list(range(m,len(T)))+prior);selected=order[pivots(red[order][:,cols].T,1009)[0]].tolist()
        sm=Z(T[np.ix_(selected,cols)].tolist())
        zz=R(sm.transpose()).solve(R(Z([[80*int(i==T.shape[1]-1)] for i in cols])),algorithm='dixon')
        num,den=zz.numer_denom();nums=[int(num[i,0]) for i in range(len(selected))];den=int(den)
        verify(T,selected,nums,den)
        act=[i for i,n in zip(selected,nums) if i<m and n]
        aux=[i-m for i,n in zip(selected,nums) if i>=m and n]
        shares=costs(act)
        if mode=='historical':assert set(act)==inc
        out.append(dict(mode=mode,**shares,indices=act,support=[[rows[i]['pair'],rows[i]['counts']] for i in act],
           numerators=[str(n) for i,n in zip(selected,nums) if i<m and n],
           auxiliary_rows=aux,auxiliary_numerators=[str(n) for i,n in zip(selected,nums) if i>=m and n],
           denominator=str(den),checked_columns=T.shape[1],normalization='weight divided by product of k! (m-k)! on the fully labelled product'))
        print(mode,shares,'digits',len(str(den)),'CPU',round(process_time()-t,2),flush=True)
    check_stop();(COST/'weighted-hard-pair-upper.json').write_text(json.dumps(dict(
       original=base,variants=out,cpu_s=process_time()-t,
       table_sha256=rule['table_sha256'],prices_sha256=sha256((COST/pricefile).read_bytes()).hexdigest()),
       separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
