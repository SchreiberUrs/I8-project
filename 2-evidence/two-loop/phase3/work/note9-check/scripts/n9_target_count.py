"""Recompute T = 2231 per Sp6 label from archive data (seven-gram-leading-exact.json, seven-gram-even-fourier.json,
seven_sixspan_hidden_contacts.mult): T_nu = (copies at exterior 4 + 8 + even part at 12) x sections_nu."""
import os, sys, json
ARCH=os.environ.get('N9_ARCH','<private-archive>/n9/arch/research/work'); sys.path.insert(0,ARCH)
import seven_sixspan_hidden_contacts as H
d=json.load(open(os.path.join(ARCH,'seven-gram-leading-exact.json')))
ev={tuple(x['nu']):x for x in json.load(open(os.path.join(ARCH,'seven-gram-even-fourier.json'))) if x['angular']==2}
tot=0; out={}
for x in d['labels']:
    nu=tuple(x['shape']); s=x['dimension']
    m=[H.mult(sh,nu) for sh in [(2,2),(4,2,2),(4,4,2,2)]]
    e=ev.get(nu,{}).get('even_bound',0); assert m[2]==ev.get(nu,{}).get('copies',0)
    t=(m[0]+m[1]+e)*s; tot+=t
    if t: out[''.join(map(str,nu))]=dict(sections=s,copies_4_8_12even=[m[0],m[1],e],T=t)
print(json.dumps(out)); print('total',tot); assert tot==2231
