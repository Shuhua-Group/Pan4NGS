#!/usr/bin/env python3
"""Nextflow scheduling and actual process interpolation; callers remain mocked."""
import argparse,csv,json,os,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--nextflow',required=True);p.add_argument('--output',required=True);a=p.parse_args()
out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
fix=out/'fixture'
subprocess.run([sys.executable,str(ROOT/'tests/make_fixture.py'),str(fix)],cwd=ROOT,check=True)
for name in ['catalog.json','metadata.json']:(fix/name).write_text('{}')
for name in ['resources.json','resources.bam_cram.json']:
 c=json.loads((fix/name).read_text());c.update(germline_ref=c['ref'],germline_reference_build='CHM13v2.0',cnv_bin_size=1000,cnv_chromosomes=['chr22'],str_catalog=str(fix/'catalog.json'),str_catalog_metadata=str(fix/'metadata.json'));(fix/name).write_text(json.dumps(c))
results=[]
for mode in ['fastq','bam_cram']:
 for branch in ['sv_calling','cnv','str','discovery']:
  dest=out/(mode+'-'+branch);dest.mkdir()
  cfg=fix/('resources.json' if mode=='fastq' else 'resources.bam_cram.json');sheet=fix/('samples.csv' if mode=='fastq' else 'samples.bam_cram.csv')
  cmd=[a.nextflow,'-log',str(dest/'nextflow.log'),'run',str(ROOT/'main.nf'),'-ansi-log','false','-stub-run','-c',str(ROOT/'conf/stub.config'),'--variant_type',branch,'--input_type',mode,'--input',str(sheet),'--resources',str(cfg),'--outdir',str(dest/'results'),'-work-dir',str(dest/'work')]
  r=subprocess.run(cmd,cwd=ROOT,env=dict(os.environ,NXF_OFFLINE='true'),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120);(dest/'console.log').write_text(r.stdout);assert r.returncode==0,r.stdout
  trace=next((dest/'results/pipeline_info').glob('trace*'));rows=list(csv.DictReader(trace.open(),delimiter='\t'))
  assert all(r['status']=='COMPLETED' for r in rows)
  names=[r['name'] for r in rows];assert len(rows)==(18 if branch=='discovery' else 14),names
  assert sum('EVIDENCE_BAM (' in x for x in names)==2,names
  assert not any(any(s+' (' in x for s in ['SOMATIC','SURJECT','SEX','ABRA2','SPLIT_LEFT','DV_AUTO','DV_SEX','DECONSTRUCT','PANGENIE']) for x in names),names
  expected=['sv_calling','cnv','str'] if branch=='discovery' else [branch]
  for b in expected:assert {x.name for x in (dest/'results/germline'/b).iterdir()}=={'male1.'+b,'female1.'+b}
  results.append({'case':mode+'-'+branch,'tasks':len(rows),'status':'PASS'});print(results[-1],flush=True)
# Evaluate the real module scripts rather than their stub replacements.
real=out/'non_stub';real.mkdir();(real/'bin').mkdir()
mock=real/'bin/pan4ngs-discovery';mock.write_text('''#!/usr/bin/env python3
import argparse,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('stage');p.add_argument('--config');p.add_argument('--id');p.add_argument('--sex',default='auto');p.add_argument('--cpus');p.add_argument('--memory-gb');p.add_argument('--inputs',nargs='+');a=p.parse_args()
assert a.cpus=='2' and a.memory_gb=='2'
assert len(a.inputs)==2 and all(Path(x).is_file() for x in a.inputs)
if a.stage=='bam':
 for suffix in ['.germline.bam','.germline.bam.bai','.alignment.json','.markdup.txt']:Path(a.id+suffix).write_text('MOCK')
else:
 assert a.sex in ['male','female']
 assert a.inputs[0].endswith(a.id+'.germline.bam')
 Path(a.id+'.'+a.stage).mkdir()
Path('received.json').write_text(json.dumps(vars(a)))
''');mock.chmod(0o755)
for f in ['cfg.json','ref.fa','r1.gz','r2.gz','g.gbz','g.dist','g.min','g.gam']:(real/f).write_text('{}')
(real/'main.nf').write_text(f'''include {{ EVIDENCE_BAM; GERMLINE_CALL }} from '{ROOT}/modules/discovery'
workflow {{
 cfg=Channel.value(file('{real}/cfg.json'));resources=Channel.value([file('{real}/ref.fa')])
 tasks=Channel.of(tuple('M','male'),tuple('F','female')).map{{id,sex->tuple(id,sex,file('{real}/r1.gz'),file('{real}/r2.gz'),file('{real}/g.gbz'),file('{real}/g.dist'),file('{real}/g.min'),file('{real}/g.gam'))}}
 EVIDENCE_BAM(tasks,cfg,resources)
 calls=EVIDENCE_BAM.out.alignments.flatMap{{id,sex,bam,bai->['sv_calling','cnv','str'].collect{{branch->tuple(id,sex,branch,bam,bai)}}}}
 GERMLINE_CALL(calls,cfg,resources)
}}
''')
(real/'nextflow.config').write_text(f"params.outdir='{real}/results'\nprocess {{ cpus=2; memory='2 GB'; maxForks=1 }}\n")
r=subprocess.run([a.nextflow,'run',str(real/'main.nf'),'-ansi-log','false','-work-dir',str(real/'work')],cwd=real,env=dict(os.environ,NXF_OFFLINE='true'),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180);(real/'console.log').write_text(r.stdout);assert r.returncode==0,r.stdout
received=[json.loads(x.read_text()) for x in (real/'work').glob('*/*/received.json')]
assert len(received)==8,received
results.append({'case':'non-stub command interpolation','tasks':8,'status':'PASS'})
(out/'summary.json').write_text(json.dumps(results,indent=2)+'\n');print('PASS: 8 routing cases and 8 non-stub process invocations',flush=True)
