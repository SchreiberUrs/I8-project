"""Frozen INSPIRE forward-citation census and in-memory PDF screening."""
import argparse
import hashlib
import io
import json
import os
import re
import unicodedata
from datetime import datetime,timezone
from urllib.parse import urlencode
from E0007_primary import ROOT,fetch,pdf,version

SEEDS={'1212.5175':1208359,'1412.5983':1334993,'1703.05116':1517547,
       '2212.13653':2618703,'2305.19898':2664179}
EXTRA=['hep-th/0509120','1008.1778','1303.3966','1305.0693','1306.1963','2101.01129',
       '2307.02563','1004.2692','1009.5906','hep-th/9802162','1804.09311']
EXTERNAL={'Guillen masters thesis':('https://inspirehep.net/files/dc1994a99330048c6f153d322a0863ee','no arXiv; INSPIRE 1621037'),
          'Karlsson doctoral synthesis':('https://publications.lib.chalmers.se/records/fulltext/219849/219849.pdf','no arXiv; ISBN 978-91-7597-230-5')}
REC=ROOT/'E0007-corpus.json'
def sha(x):return hashlib.sha256(x).hexdigest()
def discover():
    universe={};seedrows={}
    for id,rec in SEEDS.items():
        u='https://inspirehep.net/api/literature?'+urlencode(dict(q='refersto:recid:'+str(rec),size=150,fields='control_number,arxiv_eprints,titles'))
        hits=json.loads(fetch(u))['hits']
        assert len(hits['hits'])==hits['total']
        refs=[]
        for result in hits['hits']:
            m=result['metadata'];key=str(result['id'])
            universe[key]=dict(arxiv=(m.get('arxiv_eprints') or [{}])[0].get('value'),title=m['titles'][0]['title'])
            refs.append(key)
        seedrows[id]=dict(url=u,total=hits['total'],recids=sorted(refs,key=int))
    return seedrows,universe
def screen(data,reader,url):
    tags={k:[] for k in ['square_or_OPE','nilpotence_near_b','cubic_over_box_candidates','UV_or_regularization']}
    for i,p in enumerate(reader.pages,1):
        line=unicodedata.normalize('NFKC',p.extract_text() or '').lower()
        words=' '.join(line.split())
        compact=re.sub(r'[\s{}^_\-\u2212]','',words)
        checks={'square_or_OPE':bool(re.search(r'b,b|bb[=≠]|b2[=≠]|b\(z\)b\([wy]\)',compact)),
                'nilpotence_near_b':bool(re.search(r'(?:b.ghost|b ghost|bghost).{0,185}nilpoten|nilpoten.{0,185}(?:b.ghost|b ghost|bghost)',words)),
                'cubic_over_box_candidates':bool(re.search(r'b3/(?:p2|□|box)|b3\\square|b3p[−-]2',compact)),
                'UV_or_regularization':bool(re.search(r'ultraviolet|uv divergence|regulari[sz]ation|zero modes of',words))}
        for key,live in checks.items():
            if live:tags[key].append(i)
    return dict(url=url,bytes=len(data),sha256=sha(data),pdf_pages=len(reader.pages),candidate_pages=tags)
def get_one(id):
    ver=version(id)
    data,reader=pdf(ver)
    return ver,screen(data,reader,'https://arxiv.org/pdf/'+ver)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',action='store_true')
    p.add_argument('--online',action='store_true')
    opt=p.parse_args()
    if opt.capture:
        if REC.exists():raise RuntimeError('Frozen corpus exists.')
        seeds,records=discover()
        ids=sorted(set(SEEDS)|set(EXTRA)|{v['arxiv'] for v in records.values() if v['arxiv']})
        items={}
        for id in ids:
            ver,row=get_one(id);items[ver]=row
            print('Screened '+ver,flush=True)
        for title,(url,origin) in EXTERNAL.items():
            data,r=pdf(url);items[title]=dict(origin=origin,**screen(data,r,url))
            print('Screened '+title,flush=True)
        rec=dict(captured_utc=datetime.now(timezone.utc).isoformat(),citation_seeds=seeds,
                 citing_records=records,primary_sources=items,
                 nonarxiv_proceedings=dict(recid=1309799,doi='10.1007/978-3-319-03774-5_5',
                  publisher='https://doi.org/10.1007/978-3-319-03774-5_5',
                  author_record='https://research.chalmers.se/en/publication/185012'),
                 search_limits='INSPIRE indexed direct citations at capture; primary PDF search includes bibliography and may miss equations using custom fonts; the literature table relies on manual passage checks.')
        payload=(json.dumps(rec,indent=2,sort_keys=True,ensure_ascii=False)+'\n').encode()
        stage=REC.with_suffix('.pending')
        with stage.open('xb') as f:f.write(payload)
        os.replace(stage,REC)
    rec=json.loads(REC.read_bytes());checked=0
    for id,entry in rec['primary_sources'].items():
        assert len(entry['sha256'])==64 and entry['pdf_pages']>0
        if opt.online:
            assert sha(fetch(entry['url']))==entry['sha256'];checked+=1
    print(json.dumps(dict(frozen_records=len(rec['citing_records']),primary_sources=len(rec['primary_sources']),
                          source_hashes_rechecked=checked,receipt_sha256=sha(REC.read_bytes()))))
if __name__=='__main__':main()
