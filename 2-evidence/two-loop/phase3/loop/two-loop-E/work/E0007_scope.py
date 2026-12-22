"""Additional primary-source hashes and citation loci; no source payload is written."""
import argparse
import json
import re
import unicodedata
from pathlib import Path
from E0007_primary import ROOT,pdf,fetch
from E0007_corpus import REC,screen,sha
EXT=['0912.1814v2','1001.0112v1','0704.1219v1','0903.3903v3','1311.7012v3','1910.04791v2']
CHAPTER='https://link.springer.com/content/pdf/10.1007/978-3-319-03774-5_5.pdf'
OUT=ROOT/'E0007-extra-sources.json'
SOURCES={'1212.5175':['1212.5175','loop amplitudes in maximal supergravity with manifest supersymmetry'],
         '1412.5983':['1412.5983','ultraviolet divergences in maximal supergravity from a pure spinor point of view']}
def norm(s):
    s=s.translate({0xf730+i:ord('0')+i for i in range(10)})
    return ' '.join(unicodedata.normalize('NFKC',s).lower().split())
def refs(pages,pats):
    anchors=[];cites=set()
    for j,s in enumerate(pages,1):
        for t in pats:
            for m in re.finditer(re.escape(t),s):
                prev=list(re.finditer(r'\[\s*(\d+)\s*\]',s[max(0,m.start()-400):m.start()]))
                if prev:
                    num=int(prev[-1].group(1));anchors.append([j,num])
    if anchors:
        top=max(n for n,_ in anchors)
        for j,s in enumerate(pages[:top-1],1):
            for match in re.finditer(r'\[\s*(\d+(?:\s*[,\u2013\u2014\-]\s*\d+)*)\s*\]',s):
                for g in match[1].split(','):
                    ends=list(map(int,re.findall(r'\d+',g)))
                    if len(ends)>0 and any(ends[0]<=a<=ends[-1] for _,a in anchors):cites.add(j)
    return dict(candidates=sorted(cites),anchors=sorted(set(map(tuple,anchors))))
def run(capture=False,online=False):
    if capture:
        assert not OUT.exists()
        base=json.loads(REC.read_bytes());more={}
        for id in EXT:
            data,r=pdf(id);more[id]=screen(data,r,'https://arxiv.org/pdf/'+id)
        data,r=pdf(CHAPTER);more['2014 Karlsson chapter']=screen(data,r,CHAPTER)
        links={}
        for k,row in sorted(base['primary_sources'].items()):
            data,r=pdf(row['url']);assert sha(data)==row['sha256']
            ss=[norm(p.extract_text() or '') for p in r.pages]
            links[k]={id:refs(ss,pats) for id,pats in SOURCES.items()}
        doc=dict(parent_sha256=sha(REC.read_bytes()),additional_sources=more,body_reference_candidates=links,
                 scope='Body page indices are candidates; bracket ranges, OCR and bibliography layouts can give false positives or misses. Manually checked passages take precedence.')
        OUT.write_bytes((json.dumps(doc,indent=2,ensure_ascii=True,sort_keys=True)+'\n').encode())
    doc=json.loads(OUT.read_bytes())
    assert doc['parent_sha256']==sha(REC.read_bytes())
    if online:
        for row in doc['additional_sources'].values():assert sha(fetch(row['url']))==row['sha256']
    print(json.dumps(dict(additional_sources=len(doc['additional_sources']),citation_documents=len(doc['body_reference_candidates']),
                          sha256=sha(OUT.read_bytes()))))
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--capture',action='store_true');cli.add_argument('--online',action='store_true')
    args=cli.parse_args();run(args.capture,args.online)
