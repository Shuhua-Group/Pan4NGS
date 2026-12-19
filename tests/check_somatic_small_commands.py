#!/usr/bin/env python3
"""Run the entire production somatic subworkflow without stubs, using mock tools."""
import argparse,json,os,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--nextflow',required=True);p.add_argument('--output',required=True);a=p.parse_args()
out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);(out/'bin').mkdir()
mock='''#!/usr/bin/env python3
import argparse,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('stage');p.add_argument('--config');p.add_argument('--id');p.add_argument('--chr',default='');p.add_argument('--tumor',default='');p.add_argument('--cpus');p.add_argument('--memory-gb');p.add_argument('--input-type');p.add_argument('--inputs',nargs='+');a=p.parse_args()
assert a.cpus=='2'
for value in a.inputs:assert Path(value).exists(),value
Path('received.json').write_text(json.dumps(vars(a)))
s=a.id;ch=a.chr
if a.stage=='prep':
 Path('chunks').mkdir()
 for suffix in ['.combined_R1.fastq.gz','.combined_R2.fastq.gz']:Path(s+suffix).write_text('MOCK')
elif a.stage=='kmc':Path(s+'_kmc.kff').write_text('MOCK')
elif a.stage=='hap':Path(s+'.gbz').write_text('MOCK')
elif a.stage=='index':
 assert a.inputs[0]==s+'.gbz'
 for suffix in ['.dist','.min']:Path(s+suffix).write_text('MOCK')
elif a.stage=='map':
 assert a.inputs[0]==s+'.gbz'
 Path(s+'.gam').write_text('MOCK')
elif a.stage=='surject':
 for suffix in ['.giraffe.sorted.bam','.giraffe.sorted.bam.bai']:Path(s+suffix).write_text('MOCK')
elif a.stage=='left':
 d=Path(s+'.'+ch+'.left');d.mkdir();(d/'status.json').write_text(json.dumps({'sample':s,'chromosome':ch,'status':'ready'}))
 for suffix in ['.left.bam','.left.bam.bai']:(d/(s+'.'+ch+suffix)).write_text('MOCK')
elif a.stage=='markdup':
 assert a.inputs[0].endswith(s+'.'+ch+'.left')
 for suffix in ['.dedup.bam','.dedup.bam.bai','.markdup.txt','.markdup.json']:Path(s+'.'+ch+suffix).write_text('MOCK')
elif a.stage=='mutect2':
 assert a.tumor=='T' and ch in ['chr1','chr2'] and s=='CASE.'+ch
 assert a.inputs[0]=='T.'+ch+'.dedup.bam'
 d=Path(s+'.mutect2');d.mkdir();(d/'provenance.json').write_text(json.dumps({'case':s,'region':ch,'mode':'tumor_only'}))
 for suffix in ['.filtered.vcf.gz','.filtered.vcf.gz.tbi']:(d/(s+suffix)).write_text('MOCK')
elif a.stage=='gather':
 assert len(a.inputs)==4 and all(any(ch in value for value in a.inputs) for ch in ['chr1','chr2'])
 d=Path(s+'.somatic');d.mkdir()
 for suffix in ['.somatic.final.vcf.gz','.somatic.final.vcf.gz.tbi']:(d/(s+suffix)).write_text('MOCK')
else:raise AssertionError(a.stage)
'''
for name in ['pan4ngs-stage','pan4ngs-somatic','pan4ngs-somatic-small']:
 f=out/'bin'/name;f.write_text(mock);f.chmod(0o755)
(out/'cfg.json').write_text('{}');(out/'ref.fa').write_text('MOCK');(out/'r1.gz').write_text('MOCK');(out/'r2.gz').write_text('MOCK');(out/'pairs.csv').write_text('pair,tumor,normal\nCASE,T,\n')
(out/'main.nf').write_text(f'''include {{ SOMATIC }} from '{ROOT}/workflows/somatic'
workflow {{
 samples=Channel.of(tuple('T','auto',[file('{out}/r1.gz'),file('{out}/r2.gz')]))
 SOMATIC(samples,Channel.value(file('{out}/cfg.json')),Channel.value([file('{out}/ref.fa')]),['chr1','chr2'])
}}
''')
(out/'nextflow.config').write_text(f"params {{ outdir='{out}/results'; input_type='fastq'; variant_type='snv_indel'; pairs='{out}/pairs.csv' }}\nprocess {{ cpus=2; memory='2 GB'; maxForks=1 }}\n")
r=subprocess.run([a.nextflow,'run',str(out/'main.nf'),'-ansi-log','false','-work-dir',str(out/'work')],cwd=out,env=dict(os.environ,NXF_OFFLINE='true'),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180);(out/'console.log').write_text(r.stdout);assert r.returncode==0,r.stdout
received=[json.loads(x.read_text()) for x in (out/'work').glob('*/*/received.json')]
assert len(received)==13,received
for suffix in ['markdup.json','markdup.txt']:
 assert len(list((out/'results/somatic/preparation/161.markdup').glob('*.'+suffix)))==2
for stage in ['left','markdup','mutect2']:assert {x['chr'] for x in received if x['stage']==stage}=={'chr1','chr2'},received
(out/'summary.json').write_text(json.dumps({'status':'PASS','tasks':13,'scope':'actual workflow, mocked executables; preserves both chromosomes through case join','received':received},indent=2)+'\n')
print('PASS: 13 non-stub production workflow tasks; shared KMC/HAP/map/surject, two left/markdup/Mutect2 chains and gather')
