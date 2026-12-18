#!/usr/bin/env python3
"""Build a clean, checksummed source snapshot without research data or work files."""
import argparse,gzip,hashlib,json,shutil,subprocess,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--snapshot-date',required=True,help='Snapshot date YYYY-MM-DD');a=p.parse_args()
out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
name='Pan4NGS-0.4.0-dev';source=out/name;source.mkdir()
files=[Path(x) for x in ['main.nf','nextflow.config','README.md','CHANGELOG.md','LICENSE','CITATION.cff','requirements-test.txt','.gitignore','scripts/package_somatic.py','scripts/draw_workflow.py']]
for folder in ['bin','conf','examples','modules','workflows','tests','docs','resources','.github']:
 files.extend(f.relative_to(ROOT) for f in (ROOT/folder).rglob('*') if f.is_file() and '__pycache__' not in f.parts and f.suffix!='.pyc' and f.name!='.DS_Store')
entries=[]
for rel in sorted(set(files)):
 dest=source/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/rel,dest)
 entries.append({'file':str(rel),'bytes':dest.stat().st_size,'sha256':hashlib.sha256(dest.read_bytes()).hexdigest()})
commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
(source/'SOURCE_MANIFEST.json').write_text(json.dumps({'version':'0.4.0-dev','date':a.snapshot_date,'baseline_commit':commit,'identity':'local development snapshot; use file hashes, not the baseline commit alone','files':entries},indent=2)+'\n')
archive=out/(name+'.tar.gz')
with archive.open('wb') as raw,gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) as zipped,tarfile.open(fileobj=zipped,mode='w') as tar:
 for path in sorted(source.rglob('*')):
  info=tar.gettarinfo(str(path),arcname=str(Path(name)/path.relative_to(source)));info.uid=info.gid=0;info.uname=info.gname='';info.mtime=0
  if path.is_file():
   with path.open('rb') as stream:tar.addfile(info,stream)
  else:tar.addfile(info)
manual=out/'Pan4NGS_0.4.0-dev_Somatic_Quick_Start_EN.md';shutil.copy2(ROOT/'docs/SOMATIC_QUICK_START.md',manual)
(out/'SHA256SUMS.txt').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name+'\n' for f in [archive,manual]))
# Verify the actual archived bytes against the source inventory.
with tarfile.open(archive,'r:gz') as tar:
 for entry in entries:
  blob=tar.extractfile(name+'/'+entry['file']).read();assert hashlib.sha256(blob).hexdigest()==entry['sha256']
print(json.dumps({'package':str(archive),'source':str(source),'manual':str(manual),'files_verified':len(entries),'archive_bytes':archive.stat().st_size},indent=2))
