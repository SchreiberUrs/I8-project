"""Package only first-party report, scripts and exact receipts; exclude scratch."""
from pathlib import Path
import hashlib,zipfile
ROOT=Path(__file__).resolve().parents[1]
def main():
 names=['TOYSYM-NA.md','README.md','TASK.md','sources.json','inputs.json']
 files=[ROOT/n for n in names]
 for directory,patterns in [('scripts',['*.py']),('results',['*.json','*.json.gz']),('handoffs',['*.md'])]:
  for pattern in patterns:files.extend((ROOT/directory).glob(pattern))
 files=sorted(set(files),key=lambda p:p.relative_to(ROOT).as_posix())
 assert all(p.is_file() and p.resolve().is_relative_to(ROOT.resolve()) for p in files)
 assert not any(p.suffix.lower()=='.pdf' or 'scratch' in p.relative_to(ROOT).parts for p in files)
 manifest=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(ROOT).as_posix()+'\n' for p in files)
 (ROOT/'SHA256SUMS').write_text(manifest,encoding='utf-8');files.append(ROOT/'SHA256SUMS')
 target=ROOT/'TOYSYM-NA-replay.zip'
 with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
  for p in files:z.write(p,p.relative_to(ROOT).as_posix())
 with zipfile.ZipFile(target) as z:
  assert z.testzip() is None
  assert not any(name.lower().endswith('.pdf') or name.startswith('scratch/') for name in z.namelist())
  for line in manifest.splitlines():
   digest,name=line.split('  ',1);assert hashlib.sha256(z.read(name)).hexdigest()==digest
 print('Archive verified:',len(files),'members;',target.stat().st_size,'bytes; SHA256',hashlib.sha256(target.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()

