"""Convert verified block factors to primitive ordinary physical waves and price their matched rule."""
from functools import cache
from itertools import product
from math import prod
from time import process_time
from unittest.mock import patch
import argparse,json,sys
from block_factor import norm,Mat,check_stop,COST,read,DIMS,PAT,np,Q,Z
from single_site_tensor import lift,ULTRA
from one_center_upper import centered,fmatrix,image,primitive,Fields,get_tables,price,pool,options
from mark_transpose_upper import envelope
from bench_b21_join import single_core
import new_center_tariffs as base

def main():
    ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['line','pencil']);ap.add_argument('--version',type=int,default=0)
    z=ap.parse_args();single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time()
    fs=f'block-factors-{z.kind}-{z.version}.json';fac=read(COST/fs);src=fac['source'];rule=read(COST/src)
    data=read(COST/'single-site-kernels.json')['frequencies'];bases=rule['bases']
    cen=centered()['old'][4];T=fmatrix(cen['center']);fields=Fields(cen,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],get_tables())
    common=pool(cen,options()[1])['total'];previous=read(COST/'single-site-tariffs.json')
    def fee(legs):
        return price(cen,fields,tuple(v for b in legs for v in (b,b)),[(0,)*6])[0]['graph']
    @cache
    def directions(i,j):
        r=data[i]['directions'][bases[i][j]];b,s=primitive(image(T,lift(i,r['x'])))
        assert b==tuple(r['physical']) and str(s)==r['scale']
        return b,Q(str(s))
    terms=[];graph=0.;envsum=0.;maxbits=0;expanded=0.;mixed=[];pure=0;allids=set()
    for g in rule['groups']:
        for k,m in g['weights'].items():
            assert int(m) and k not in allids;allids.add(k)
            p=list(map(int,np.unravel_index(int(k),DIMS)));name=','.join(str(bases[i][j]) for i,j in enumerate(p))
            if name not in previous:previous[name]=fee([directions(i,j)[0] for i,j in enumerate(p)])
            expanded+=previous[name]
    for j,t in enumerate(fac['terms']):
        check_stop();sc=Q(Z(int(t['scalar'][0],16)),Z(int(t['scalar'][1],16)));legs=[];ops=[];nmark=0
        for i,h in enumerate(t['coords']):
            v=[Z(int(a,16)) for a in h];active=[k for k,x in enumerate(v) if x]
            if i<2:assert len(active)==1 and v[active[0]]==1
            nmark+=int(len(active)>1)
            raw=[sum(v[k]*directions(i,k)[1]*directions(i,k)[0][l] for k in active) for l in range(4)]
            b,s=norm(raw);sc*=s**PAT[i];legs.append(tuple(map(int,b)));bs=[directions(i,k)[0] for k in active]
            ops.extend([bs,bs])
        maxbits=max(maxbits,max(abs(x).bit_length() for b in legs for x in b))
        rd,get=envelope(fields,ops)
        with patch.object(base,'lines_at',lambda c,h:rd):ec=base.prices(0,cen,get,None,[(0,)*6],located=True)[0]['graph']
        gc=fee(legs);assert gc<=ec+2
        if not nmark:assert abs(gc-ec)<2;pure+=1
        graph+=gc;envsum+=ec;mixed.append(nmark)
        terms.append(dict(group=t['group'],physical=[[hex(x) for x in b] for b in legs],
                     multiplier=[hex(int(sc.p)),hex(int(sc.q))],marked_slots=nmark,tariff=gc,envelope=ec))
        if j%20==0:print('term',j,'marks',nmark,'maxbits',maxbits,'CPU',round(process_time()-st,2),flush=True)
    num=len(terms);assert len(allids)==rule['scalar_coefficients'] and num==fac['products'] and rule['verified']==376
    offers=[dict(kind='large',name=z.kind+' exact factors',total=graph+common,products=num,nodes=280*num),
            dict(kind='small',name=z.kind+' fixed scalar axes',total=expanded+common,products=len(allids),nodes=280*len(allids))]
    out=dict(source=src,factors=fs,offers=offers,terms=terms,common=common,denominator=rule['denominator'],
             auxiliary=rule['auxiliary'],normalization='multiply each primitive physical reading by multiplier/(4*denominator); signed hexadecimal pairs in multiplier',
             envelope_total=envsum+common,unmixed=pure,mixed_histogram={i:mixed.count(i) for i in set(mixed)},
             largest_physical_bits=maxbits,cpu_s=process_time()-st)
    check_stop();(COST/f'block-priced-upper-{z.kind}-{z.version}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('offers',offers,'maxbits',maxbits,'small-basis envelope',envsum+common,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
