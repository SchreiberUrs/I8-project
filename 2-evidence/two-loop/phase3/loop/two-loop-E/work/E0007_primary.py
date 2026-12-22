"""In-memory primary-source reader for the E7 bibliographic audit."""
import argparse
import gzip
import hashlib
import io
import json
import logging
import re
import tarfile
import time
import urllib.request
from pathlib import Path
from pypdf import PdfReader
logging.getLogger('pypdf').setLevel(logging.ERROR)
ROOT=Path(__file__).resolve().parent
def fetch(url):
    last=None
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url,timeout=30) as r: return r.read()
        except OSError as exc:
            last=exc
            if attempt<2: time.sleep(attempt+1)
    raise last
def version(id):
    if re.search(r'v\d+$',id): return id
    html=fetch('https://arxiv.org/abs/'+id).decode('utf8','replace')
    hist=html[html.find('Submission history'):][:16000]
    versions=[int(x) for x in re.findall(r'\[v(\d+)\]',hist)]
    if not versions: raise ValueError('No arXiv version '+id)
    return id+'v'+str(max(versions))
def pdf(url_or_id):
    u=url_or_id if url_or_id.startswith('http') else 'https://arxiv.org/pdf/'+url_or_id
    data=fetch(u)
    if not data.startswith(b'%PDF-'): raise ValueError('Expected PDF '+u)
    return data,PdfReader(io.BytesIO(data),strict=False)
def texts(id):
    data=fetch('https://arxiv.org/src/'+id)
    try:
        with tarfile.open(fileobj=io.BytesIO(data)) as f:
            docs={n:f.extractfile(n).read().decode('utf8','replace')
                  for n in f.getnames() if n.lower().endswith('.tex') and f.getmember(n).isfile()}
    except tarfile.ReadError:
        if data[:2]==b'\x1f\x8b': raw=gzip.decompress(data)
        else: raw=data
        if raw.startswith(b'%PDF-'): raise ValueError('PDF-only arXiv source '+id)
        docs={'main.tex':raw.decode('utf8','replace')}
    if not docs: raise ValueError('No TeX in '+id)
    return data,docs
def single(id,expr,mode,context=85,limit=14):
    if mode=='tex':
        _,ss=texts(id);out=[]
        for name,s in ss.items():
            for k,line in enumerate(s.splitlines(),1):
                mat=re.search(expr,line,re.I)
                if mat: out.append([name,k,line[max(0,mat.start()-context):mat.end()+context]])
        return out[:limit]
    _,r=pdf(id);out=[]
    for i,page in enumerate(r.pages,1):
        s=' '.join((page.extract_text() or '').split())
        for m in re.finditer(expr,s,re.I):
            out.append([i,s[max(0,m.start()-context):m.end()+context]])
            if len(out)>=limit: return out
    return out
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('id');ap.add_argument('pattern');ap.add_argument('--mode',choices=['tex','pdf'],default='pdf')
    ap.add_argument('--context',type=int,default=75);ap.add_argument('--limit',type=int,default=10)
    args=ap.parse_args()
    print(json.dumps(single(args.id,args.pattern,args.mode,args.context,args.limit),ensure_ascii=True,indent=2))
