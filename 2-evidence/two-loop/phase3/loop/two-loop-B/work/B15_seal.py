"""Pin B15 inputs and receipts. Default checks the frozen list and report links.

--create writes one SHA-256 manifest in the track work directory after verifying
the complete arithmetic delivery. --inventory checks paths without writing.
"""
import argparse
import json
from hashlib import sha256
import os
from pathlib import Path
import re

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
LOOP = TRACK.parent
PROJECT = LOOP.parent
PUBLIC = PROJECT.parent / 'I8'
A = LOOP / 'two-loop-A'
MANIFEST = WORK / 'B15-SHA256SUMS.txt'
REPORTS = [TRACK / 'outbox' / f'REPORT-B-{n:04d}.md' for n in (15,16,17)]
RECEIPTS = [WORK / f'B15-verification{s}.json' for s in ('','-sample','-full')]


def digest(path):
    h = sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def links(doc):
    text = doc.read_text(encoding='utf-8-sig')
    for target in re.findall(r'\[[^\]\n]+\]\(([^)\n]+)\)', text):
        target = target.split('#',1)[0].strip('<>')
        if not target or '://' in target:
            continue
        path = (doc.parent / target).resolve()
        if not path.is_file():
            raise FileNotFoundError(f'{doc.name} links to {target}')
        yield path


def sources(require_receipts):
    notes = [TRACK / 'outbox' / f'NOTE-B-0015-{n}.md' for n in range(1,15)]
    proofs = sorted(WORK.glob('B15-*.md'))
    result = set(proofs+notes)
    for doc in notes+proofs:
        result.update(links(doc))
    result.update(WORK.glob('B15_*.py'))
    result.update(p for p in WORK.glob('B15-*.json') if not p.name.startswith('B15-verification'))
    for dirname,number in [('B15-euler-shards',102),('B15-portfolio-shards',14),
                           ('B15-undifferentiated-shards',14)]:
        items = list((WORK / dirname).glob('*.json'))
        assert len(items) == number, dirname
        result.update(items)
    for receipt in RECEIPTS:
        if require_receipts or receipt.is_file():
            result.add(receipt)
    result.add(LOOP / 'PROTOCOL.md')
    result.update(TRACK / 'inbox' / f'INSTR-B-{n:04d}.md' for n in (15,16,17))
    result.update(TRACK / 'outbox' / f'REPORT-B-{n:04d}.md' for n in (4,9,10,11,14))
    result.update(WORK / n for n in ('B4-certificate.json','B14_primary_spin.py','B14_four_vacua.py',
           'B14-symmetric-parents.json','B14-supplement-manifest.json','B14-manifest.json'))
    result.update(A / 'outbox' / f'NOTE-A-0020-{n}.md' for n in range(1,9))
    result.update(A / 'outbox' / n for n in ('REPORT-A-0012.md','REPORT-A-0013.md','REPORT-A-0019.md',
           'NOTE-A-0013-11.md','NOTE-A-0019-15.md','NOTE-A-0019-17.md'))
    result.update(A / 'work' / n for n in ('A0012_ordinary_species.py','A0012_tree_transport.py',
           'physical_gravitino_cut.py','A0012-ordinary-species.json','A0012-price.json',
           'A0012-grouped-price.json','A0013-ward-blocks.json','A0019-primitive-price.json',
           'A0019-symmetric-price.json','A0019_minor_replay.py','A0019-schmidt-direct.json',
           'A0019-manifest.json','A0019-verification.json','A0020-price-stationary.json',
           'A0020-gale-rank.json','A0020-gale-characters.json','A0020-spin-factors.json',
           'A0020-price-gale31.json','A0020-price-gale-ct.json','A0020-low-euler.json',
           'A0020-laurent-upper.json','A0020-neutral-recoil.json'))
    for p in (1009,65537):
        result.add(A / 'work' / f'A0019-minor-replay-{p}.json')
        result.update(A / 'work' / f'A0019-{kind}-{p}.npz' for kind in ('curvature-span','forms-extend'))
    result.add(PROJECT / 'work' / 'two-loop-strategy' / 'TWO-LOOP-PROOFS.md')
    result.add(PROJECT / 'work' / 'audit-paper3-g1' / 'AUDIT-paper3-g1.md')
    paper = PUBLIC / '1-papers' / 'src'
    result.update(paper / n for n in ('order-two/main.tex','order-two/appendices/conservation.tex',
                                     'order-two/appendices/classical.tex','order-three/onshell.tex'))
    for path in result:
        if not path.is_file():
            raise FileNotFoundError(path)
    return sorted((os.path.relpath(p.resolve(),WORK).replace(os.sep,'/'),p) for p in result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--create',action='store_true')
    group.add_argument('--inventory',action='store_true')
    args = parser.parse_args()
    paths = sources(require_receipts=not args.inventory)
    names = [name for name,_ in paths]
    assert len(names) == len(set(names))
    if args.inventory:
        print('Validated',len(paths),'input paths and the local proof/note links.')
        return
    prior = json.loads((A / 'work' / 'A0019-manifest.json').read_bytes())
    assert len(prior) == 186
    for name,checksum in prior.items():
        assert digest((A/name).resolve()) == checksum, name
    data = ''.join(digest(path)+'  '+name+'\n' for name,path in paths).encode()
    if args.create and not MANIFEST.exists():
        assert not any((d/k).is_file() for d in (LOOP,TRACK) for k in ('STOP','PAUSE'))
        temp = WORK / 'B15-SHA256SUMS.tmp'
        with temp.open('xb') as stream:
            stream.write(data)
        temp.replace(MANIFEST)
    assert MANIFEST.read_bytes() == data
    for report in REPORTS:
        if report.is_file():
            list(links(report))
    print(len(paths),'pinned files and',len(prior),'verified A19 upstream files',digest(MANIFEST),'SHA-256')


if __name__ == '__main__':
    main()
