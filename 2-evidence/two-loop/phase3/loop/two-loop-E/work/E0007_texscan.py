"""Versioned TeX cross-check of explicit cubic-primitive notation in core sources."""
import argparse
import hashlib
import json
import re
from E0007_primary import ROOT,texts
IDS=('1212.5175v2','1412.5983v3','1307.1762v1','1506.07505v2','1703.05116v2','2006.06014v1',
     '2006.06022v3','2210.06141v1','2212.13653v1','2212.14417v1','2305.19898v1','2508.19744v2',
     '2508.19748v2','1004.2692v4','1009.5906v1','1008.1778v3','1303.3966v2','1306.1963v2')
REC=ROOT/'E0007-tex-index.json'
# Underscript b_3 is the third barred component in these papers. Superscripts
# b^3 or a literal product b b b are retained, including if they are false hits.
POWER=re.compile(r'(?<![a-zA-Z])b\s*(?:\^\s*(?:\{\s*3\s*\}|3\b)|(?:[\s\\,{}]*b){2}(?![a-zA-Z]))')
def retrieve():
    out={}
    for id in IDS:
        blob,docs=texts(id)
        hits={}
        for name,v in docs.items():
            lines=[re.split(r'(?<!\\)%',line,maxsplit=1)[0] for line in v.splitlines()]
            # Preserve multiline matches without storing the licensed text.
            body='\n'.join(lines)
            for m in POWER.finditer(body):hits.setdefault(name,[]).append(body.count('\n',0,m.start())+1)
        out[id]=dict(url='https://arxiv.org/src/'+id,sha256=hashlib.sha256(blob).hexdigest(),candidate_tex_lines=hits)
    return out
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--capture',action='store_true');cli.add_argument('--online',action='store_true');a=cli.parse_args()
    if a.capture:
        ret=retrieve()
        with REC.open('xb') as f:f.write((json.dumps(ret,indent=2,sort_keys=True)+'\n').encode())
    current=json.loads(REC.read_bytes())
    if a.online:assert retrieve()==current
    print(json.dumps(dict(core_source_archives=len(current),
                 candidate_lines={k:v['candidate_tex_lines'] for k,v in current.items() if v['candidate_tex_lines']},
                 receipt_sha256=hashlib.sha256(REC.read_bytes()).hexdigest())))
