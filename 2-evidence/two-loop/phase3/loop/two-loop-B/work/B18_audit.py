"""Compare already-derived B18 results with all relevant target data from A20."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import argparse
import json

from B18_flags import WORK, cases, center, conjugate, publish
from B18_crossing import trace_shapes

TRACK=WORK.parent
A=TRACK.parent/'two-loop-A'
AW=A/'work'


def data(p):
    return json.loads(p.read_bytes())


def coefficient_support():
    maxima=Counter()
    def weight(shape,vals):
        return sum(x*y for x,y in zip(shape,sorted(vals,reverse=True)))
    for n,j,Adeg,mu,nu in cases():
        f=conjugate(mu)+(0,)*8
        spin=weight(f,[1,1,0,0,0,0,-1,-1])
        charge=weight(f,[1]*4+[-1]*4)
        vec=weight(nu,[1,1,0,-1,-1])
        vals={'nine_Cartan_with_measure':spin+vec+4,'nine_charge':charge,
              'eight_Cartan_with_measure':spin+weight(nu,[1,1,-1,-1])+2,
              'eight_disconnected_Cartan':charge//2+weight(nu,[1,0,0,-1])+2,
              'eight_charge_with_projector':charge+2}
        if 2*Adeg==20-j and mu==tuple(8-x for x in mu[::-1]):
            hi=[2*x-(n-4) for x in f[:4]]
            vals.update(folded_Cartan_with_measure=sum(hi[:2])+vec+4,folded_charge=sum(hi))
            if not j:
                body=(10,10,*mu,-2,-2)
                vals['label_fold_maximum_variable_power']=body[0]-4
        for k,v in vals.items():
            maxima[k]=max(maxima[k],v)
    assert max(maxima.values())<31
    return dict(maxima)


def research_trace_requests():
    direct=[]
    for line in (AW/'A0020-crossing-table.txt').read_text().splitlines():
        n,m,c,mask,value=line.split()
        n,m,v=int(n),int(m),int(value)
        mask=int(mask)
        beads=[i for i in range(mask.bit_length()) if mask>>i&1]
        shape=[x-i for i,x in reversed(list(enumerate(beads)))]
        shape=shape+[0]*(n-len(shape))
        key,det=center(tuple(x+4-m for x in shape))
        direct.append((key,c,(det-4+m)%2,v))
    horizontal=[]
    for n,m,shape,values in data(AW/'A0020-gale-characters.json')['shapes']:
        key,det=center(tuple(x+4-m for x in shape))
        horizontal.append((key,(det-4+m)%2,values))
    return direct,horizontal


def raw_comparison(verify):
    ours={(n,m,tuple(s)):d for n,m,s,d in data(WORK/'B18-crossing.json')['shapes']}
    direct,horizontal=research_trace_requests()
    missing=sorted(({k for k,*_ in direct}|{k for k,*_ in horizontal})-set(ours))
    extra=trace_shapes(missing)
    publish('B18-comparison-traces.json',{'additional_shapes':extra},verify)
    combined={**ours,**{(n,m,tuple(s)):d for n,m,s,d in extra}}
    for k,c,d,w in direct:
        assert combined[k][c]*(-1)**(d*(k[0]-len(c)))==w
    zeros=nonzero=0
    for k,d,reference in horizontal:
        for c,x in combined[k].items():
            assert x*(-1)**(d*(k[0]-len(c)))==reference.get(c,0)
            if x:
                nonzero+=1
            else:
                zeros+=1
    return {'published_raw_entries':len(direct),'additional_independent_shapes':len(extra),
            'A_horizontal_shapes':len(horizontal),'A_horizontal_nonzero_traces':nonzero,
            'A_horizontal_zero_traces':zeros,
            'ordinary_raw_entries_in_original_B_set':sum(k in ours for k,*_ in direct)}


def compare(verify=False):
    source_manifest=AW/'A0020-manifest.json'
    source_hash=sha256(source_manifest.read_bytes()).hexdigest()
    assert source_hash=='6acedf6bf5bcc5a3daac38729de17622c5ee42c129f9d395bc59a031f5124d17'
    files=data(source_manifest)
    for name,w in files.items():
        assert sha256((A/name).read_bytes()).hexdigest()==w,name
    a=data(AW/'A0020-closed-caps.json')
    nine=data(WORK/'B18-capacity-nine.json')
    eight=data(WORK/'B18-capacity-eight.json')
    for local,key in ((nine,'closed_nine'),(eight,'compatible_angular_eight')):
        assert local['jets']==a[key]['by_jet'] and local['flag_totals']==a[key]['by_grade']
    assert nine['capacities']==a['absolute_closed_caps']
    assert nine['charged_support']==a['lower']==3432993 and eight['charged_support']==a['eight_lower']==16634175
    z=data(WORK/'B18-nine-characters.json')['rows']
    spin={(tuple(mu),tuple(nu)):row for mu,nu,*row in z}
    ref=data(AW/'A0020-spin-factors.json')['rows']
    assert [row[:5] for row in z]==ref
    parity=data(AW/'A0020-parity.json')['trace_bounds']
    for mu,nu,conn,reflected,bound,zero in parity:
        row=spin[tuple(mu),tuple(nu)]
        assert row[2:]==[zero,conn,reflected,bound]
    assert data(WORK/'B18-eight-characters.json')['rows']==data(AW/'A0020-angular-factors.json')['rows']
    label={(int(n),tuple(mu)):(L,T) for n,group in data(WORK/'B18-label-parity.json')['rows'].items() for mu,L,T in group}
    label_ref=data(AW/'A0020-label-parity.json')['rows']
    for n,mu,L,T,*rest in label_ref:
        assert label[n,tuple(mu)]==(L,T)
    upper=data(WORK/'B18-upper.json')
    ref=data(AW/'A0020-cayley-tensor.json');prime=ref['prime']
    prior=data(AW/'A0019-upper-tensor.json')
    def mod(u):
        x=Q(u);return x.numerator*pow(x.denominator,-1,prime)%prime
    assert upper['rational_reconstructed']==prior['reconstructed']==ref['rational_target']=='3/1408'
    for site,ab,ac in zip(upper['slopes'],prior['twelve_comparisons'],ref['targets'],strict=True):
        assert site['rational_centres']==ab
        assert list(map(mod,ab))==ac['direct']==ac['recoil']
    assert upper['proper_channels_proved_nonzero_over_Q']==501*31*12==186372
    assert upper['price']+nine['charged_support']==6182817
    return {'A20_manifest_sha256':source_hash,'A20_hashed_files':len(files),
            'nine_connected_and_reflected_rows':len(spin),'nine_self_dual_traces':len(parity),
            'eight_connected_and_reflected_rows':len(spin),'body_label_trace_checks':len(label_ref),
            'full_target_ledger_jets':2*6*13,'exact_upper_target':upper['rational_reconstructed'],
            'exact_regular_upper_products':upper['rational_regular_products'],
            'exact_proper_channel_tests':upper['proper_channels_proved_nonzero_over_Q'],
            'fourier_support_including_measures':coefficient_support(), 'crossed_label_audit':raw_comparison(verify)}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    value=compare(a.verify)
    publish('B18-audit.json',value,a.verify)
    print(value['crossed_label_audit'],value['fourier_support_including_measures'],flush=True)

