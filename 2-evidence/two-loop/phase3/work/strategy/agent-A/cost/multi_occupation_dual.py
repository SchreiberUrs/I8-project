"""Select a normalized upper from priced historic and additional genuine physical centers."""
from functools import cache
from hashlib import sha256
from itertools import product
from math import prod
from time import process_time
import argparse,json
from upper_color_orbit_screen import canonical,coeff,COST,ULTRA,read,np,check_stop
from weighted_hard_basis import verify,flint_types,pivots,inputs

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--centers',type=int,default=40);ap.add_argument('--budgeted',action='store_true')
    ap.add_argument('--through',type=int,default=7);ap.add_argument('--mix',type=int,default=24);ap.add_argument('--uniform',action='store_true')
    z=ap.parse_args();start=process_time();M,V=canonical();P=1009;Z,R=flint_types()
    rule=read(ULTRA/'five-three-ordinary-exact.json');pat=tuple(rule['pattern'])
    counts=list(product(*(range(i+1) for i in pat)))
    original=read(COST/'hard-pair-candidate-upper-prices.json')['rows'];hist=len(original);rows=original.copy()
    for ic in range(z.centers):
        check_stop();rows.extend(read(COST/f'new-center-tariff-{ic}.json')['rows'])
    centers=read(COST/'extended-color-centers.json')['centers'];assert all(tuple(r['pair'])==tuple(centers[r['ic']]['color_pair']) for r in rows[hist:])
    for row in original:row['center_set']='old'
    for row in rows[hist:]:row['center_set']='new'
    for ic in range(z.mix):
        check_stop();rows.extend(read(COST/f'multi-center-tariff-{z.through}-{ic}.json')['rows'])
    @cache
    def action(k,t,s):
        return np.array([prod(coeff(m,v,j,t,s) for m,v,j in zip(pat,k,d)) for d in counts],dtype=object)
    def coords(row):
        a,b,c=row['pair']
        return (a,c,0) if b=='upper' else (a,0,c) if b=='lower' else (a,b,c)
    def vec(row):
        a,t,s=coords(row);return action(tuple(row['counts']),t,s)@M[a]
    # Independent historical transform and calibration, including auxiliary source rules.
    old=inputs(original,rule);assert np.array_equal(old[hist:],V)
    assert all(np.array_equal(vec(original[i]),old[i]) for i in range(0,hist,5))
    ids0=[i for i,row in enumerate(rows) if row['incumbent']];assert len(ids0)==227
    index={(tuple(row['pair']),tuple(row['counts'])):i for i,row in enumerate(original)}
    oldids=[index[tuple(pair),tuple(c)] for pair,c in rule['support']]
    verify(old,oldids+[hist+i for i in rule['auxiliary_rows']],list(map(int,rule['numerators']+rule['auxiliary_numerators'])),int(rule['denominator']))
    mp=np.asarray(M%P,np.int64);m=len(rows)
    red=np.vstack((np.asarray(old[:hist]%P,np.int64),
       *[np.asarray(action(tuple(row['counts']),*coords(row)[1:])%P,np.int64)@mp[coords(row)[0]]%P for row in rows[hist:]],
       np.asarray(V%P,np.int64)))
    eligible=[i for i,r in enumerate(rows) if not z.uniform or 1 not in r['counts'][:2]]
    basis_rows=eligible+list(range(m,len(red)))
    cols=pivots(red[basis_rows],P)[0];inc=set(ids0);base=sum(original[i]['total'] for i in inc)
    def charged(i):return rows[i]['graph'] if i in inc else rows[i]['total']
    def choose(penalty):
        order=np.array(list(range(m,len(red)))+sorted(eligible,key=lambda i:(charged(i)+penalty*rows[i]['nodes'],i)))
        return order[pivots(red[order][:,cols].T,P)[0]].tolist()
    sets={'conservative':choose(0)};old_nodes=sum(rows[i]['nodes'] for i in inc)
    if z.budgeted:
        lo=0;hi=1e10
        for _ in range(10):
            check_stop();x=(lo+hi)/2;choice=choose(x)
            if sum(rows[i]['nodes'] for i in choice if i<m)<=old_nodes:hi=x;sets['node-budget']=choice
            else:lo=x
    variants=[]
    for mode,choice in sets.items():
        check_stop();T=np.stack([V[i-m] if i>=m else old[i] if i<hist else vec(rows[i]) for i in choice]);square=Z(T[:,cols].tolist())
        sol=R(square.transpose()).solve(R(Z([[80*int(i==T.shape[1]-1)] for i in cols])),algorithm='dixon')
        nums,den=sol.numer_denom();nn=[int(nums[i,0]) for i in range(len(choice))];den=int(den)
        verify(T,list(range(len(T))),nn,den)
        active={i for i,n in zip(choice,nn) if i<m and n};removed=inc-active;added=active-inc
        d=sum(rows[i]['total'] for i in active);reserve=sum(rows[i]['common'] for i in removed)
        total=d+reserve;assert abs(total-(base-sum(rows[i]['graph'] for i in removed)+sum(rows[i]['total'] for i in added)))<2
        used=sorted({rows[i]['ic'] for i in active if rows[i]['center_set']=='new'})
        rec=dict(mode=mode,checked=T.shape[1],rank=len(cols),active=len(active),historic_retained=len(inc&active),
            added=len(added),removed=len(removed),new_centers=used,occupations_new_centers=sum(rows[i]['center_set']=='new' for i in active),minorities=dict(__import__('collections').Counter(sum(rows[i]['counts']) for i in active)),split=sum(1 in rows[i]['counts'][:2] for i in active),
            nodes=sum(rows[i]['nodes'] for i in active),direct=d,reserve=reserve,total=total,
            denominator=str(den),support=[dict(origin=rows[i]['center_set'],ic=rows[i]['ic'],plane=coords(rows[i])[0],
                shears=coords(rows[i])[1:],counts=rows[i]['counts'],numerator=str(n)) for i,n in zip(choice,nn) if i<m and n],
            auxiliary=[[i-m,str(n)] for i,n in zip(choice,nn) if i>=m and n])
        variants.append(rec);print(mode,rec['active'],'purchased new',rec['occupations_new_centers'],'centers',len(used),
            'direct',d,'reserved',reserve,'full',total,'nodes',rec['nodes'],'digits',len(str(den)),flush=True)
    signature=sha256((COST/'extended-color-centers.json').read_bytes()).hexdigest()
    check_stop();(COST/f'multi-upper-dual-{z.through}-{z.mix}-{"uniform" if z.uniform else "all"}.json').write_text(json.dumps(dict(variants=variants,
        table=rule['table_sha256'],three_centers=z.centers,additional_occupation_centers=z.mix,uniform=z.uniform,centers_sha256=signature,cpu_s=process_time()-start),separators=(',',':'))+'\n','ascii')
    print('CPU',round(process_time()-start,2))
if __name__=='__main__':main()
