"""Apply the completed B19 charged tariffs to the frozen higher-weight A22 NOTE 3 allocation."""
import argparse
from hashlib import sha256
from io import BytesIO
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
import json

from B18_flags import WORK,publish
from B19_a22_inputs import frozen
from B19_price import A,b

ARCH=WORK/'B19-a22-schedule.zip'
SOURCES=('A0022-schedule.json','A0022-boost-price.json')


def source(readonly):
    if not ARCH.is_file():
        assert not readonly
        out=BytesIO()
        with ZipFile(out,'w') as z:
            for name in SOURCES:
                z.writestr(ZipInfo(name,(1980,1,1,0,0,0)),(A/name).read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=6)
        ARCH.write_bytes(out.getvalue())
    with ZipFile(ARCH) as z:
        raw=[z.read(k) for k in SOURCES]
    return [json.loads(x) for x in raw],{k:sha256(x).hexdigest() for k,x in zip(SOURCES,raw)}


def compute(verify):
    (sc,boost),hashes=source(verify)
    old=frozen('A0022-price-joint1');front=b('B19-hard-frontier')
    new=b('B19-dressed-price');delivery=b('B19-delivery-price')
    rs=range(3,8);final={}
    assert sc['total']==2746742
    for name in ('angular','direct'):
        orig=old['models'][name];base={};eff={}
        for k,v in boost['best'].items():
            if k.endswith(','+name):
                key=v['rank'],v['boost'];base[key]=eff[key]=v['per_row']
        if name=='angular':
            unchanged=front['rank_details'];improved=new['rank_details']
            upper=new['upper'];tomo=new['tomography']
        else:
            unchanged=[dict(whole_per_row=v['per_row']) for v in orig['ranks']]
            improved=[dict(whole_per_row=p) for p in delivery['fully_direct']['whole_row_ceilings']]
            upper=delivery['fully_direct']['upper'];tomo=0
        for r,ref,q,z in zip(rs,orig['ranks'],unchanged,improved):
            base[r,2]=min(ref['per_row'],q['whole_per_row'])
            eff[r,2]=min(base[r,2],z['whole_per_row'])
        for mode in ('ordinary','boost'):
            stages=[]
            for r,w in base:
                if mode=='ordinary' and w!=2:continue
                original=max(base[i,w] for i in rs if i<=r)
                reduced=max(eff[i,w] for i in rs if i<=r)
                stages.append((original,r,-w,reduced))
            oldlist=sc['results'][name+','+mode];lookup={(s['rank'],s['boost']):s for s in oldlist['rank_and_weight_steps']}
            price=0.;before=0.;prefix=0.;cap=sc['total'];steps=[]
            for cost,r,neg,reduced in sorted(stages):
                w=-neg;prefix=max(prefix,reduced)
                if (r,w) not in lookup:continue
                z=lookup[r,w]
                assert abs(cost-z['per_row'])<1.e-4 and cap-z['remaining']==z['rows_at_full_budget']
                take=cap-z['remaining'];before+=cost*take;price+=prefix*take
                steps.append(dict(rank=r,weight=w,rows=take,tariff=prefix,whole_cell=prefix*take,
                                  original_tariff=cost,threshold_price=reduced))
                cap=z['remaining']
                if not cap:break
            assert not cap and abs(before-oldlist['lower'])<8
            sec=price+upper+tomo+sum(sc['period_setup']);assert sec<=oldlist['seconds']+8
            final[name+','+mode]=dict(seconds=sec,lower=price,upper=upper,tomography=tomo,
                                     shared_periods=sum(sc['period_setup']),steps=steps,old_seconds=oldlist['seconds'])
    return dict(support=sc['total'],frozen_A22_input_sha256=hashes,archive_sha256=sha256(ARCH.read_bytes()).hexdigest(),
                models=final,assumptions='A22 NOTE 3 cumulative support ceilings and original covariant high-weight stages. Prefix maxima cover every selected and unselected intermediate threshold at the same or smaller momentum rank.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=compute(v.verify);publish('B19-weighted-transfer.json',z,v.verify);print([(k,q['seconds']) for k,q in z['models'].items()])
