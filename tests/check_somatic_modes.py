#!/usr/bin/env python3
"""Real Nextflow scheduling / routing tests with stubbed tools, not accuracy tests."""
import argparse,csv,json,os,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--nextflow',required=True);p.add_argument('--output',required=True);a=p.parse_args()
out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
fix=out/'fixture'
subprocess.run([sys.executable,str(ROOT/'tests/make_fixture.py'),str(fix)],cwd=ROOT,check=True)
for name in ['resources.json','resources.bam_cram.json']:
 c=json.loads((fix/name).read_text());c.update(somatic_ref=c['ref'],somatic_reference_build='CHM13v2.0')
 (fix/name).write_text(json.dumps(c))
(fix/'paired.csv').write_text('pair,tumor,normal\nP1,male1,female1\n')
(fix/'tumor_only.csv').write_text('pair,tumor,normal\nP1,male1,\nP2,female1,\n')
results=[]
env=dict(os.environ,NXF_OFFLINE='true')
def check(branch,mode,design,error=None):
 name=f'{branch}-{mode}-{design}'; dest=out/name;dest.mkdir()
 sheet='samples.csv' if mode=='fastq' else 'samples.bam_cram.csv'
 cfg='resources.json' if mode=='fastq' else 'resources.bam_cram.json'
 if design=='mixed':sheet='samples.mixed.csv'
 cmd=[a.nextflow,'-log',str(dest/'nextflow.log'),'run',str(ROOT/'main.nf'),'-ansi-log','false','-stub-run','-c',str(ROOT/'conf/stub.config'),
      '--analysis_type','somatic','--variant_type',branch,'--input_type',mode,'--input',str(fix/sheet),'--pairs',str(fix/(design+'.csv')),
      '--resources',str(fix/cfg),'--outdir',str(dest/'results'),'-work-dir',str(dest/'work')]
 r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120)
 (dest/'console.log').write_text(r.stdout)
 if error:
  assert r.returncode!=0 and error in r.stdout,(name,r.stdout)
  assert 'Submitted process' not in r.stdout,(name,'Started before validation')
  record={'case':name,'status':'PASS','expected_failure':error,'tasks':0}
 else:
  assert r.returncode==0,(name,r.stdout)
  traces=list((dest/'results/pipeline_info').glob('trace*'));assert len(traces)==1
  rows=list(csv.DictReader(traces[0].open(),delimiter='\t'));assert all(x['status']=='COMPLETED' for x in rows)
  names=[x['name'] for x in rows]
  assert not any(any(stage in n for stage in ['DECONSTRUCT','PANGENIE','DV_','SEX (','ABRA2','SPLIT_LEFT','POSTPROCESS']) for n in names),names
  assert len(rows)==(14 if branch=='sv' else 38),names
  assert sum(':KMC ' in n for n in names)==2 and sum(':HAP ' in n for n in names)==2,names
  maps=[x for x in (dest/'work').glob('*/*/.command.sh') if 'touch male1.gam' in x.read_text() or 'touch female1.gam' in x.read_text()]
  assert len(maps)==2 and all(any((x.parent/(sample+'.gbz')).is_file() for sample in ['male1','female1']) for x in maps)
  if branch=='sv':
   for sample in ['male1','female1']:
    for suffix in ['.alignment.json','.markdup.txt']:
     assert (dest/'results/somatic/alignments'/sample/(sample+suffix)).is_file()
   assert sum(':MANTA ' in n for n in names)==2
   assert len(list((dest/'results/somatic/sv').glob('*/results/variants/tumorSV.vcf.gz')))==2
  else:
   assert sum(':SOMATIC_LEFT ' in n for n in names)==8
   assert sum(':SOMATIC_MARKDUP ' in n for n in names)==8
   assert sum(':MUTECT2_CHR ' in n for n in names)==8
   assert sum(':SOMATIC_GATHER ' in n for n in names)==2
   assert len(list((dest/'results/somatic/snv_indel').glob('*.somatic/*.somatic.final.vcf.gz')))==2
  record={'case':name,'status':'PASS','tasks':len(rows)}
 results.append(record);(out/'summary.json').write_text(json.dumps(results,indent=2)+'\n');print(name,'PASS',flush=True)
for mode in ['fastq','bam_cram']:
 for branch in ['snv_indel','sv']:
  check(branch,mode,'tumor_only')
  check(branch,mode,'paired','Current somatic workflow is tumor-only')
for name,body,error in [('unknown','P1,missing,','Unknown or missing sample'),('unused','P1,male1,','Every input sample'),('reuse','P1,male1,\nP2,male1,','Sample used in multiple roles'),('duplicate','P1,male1,\nP1,female1,','Invalid or duplicate pair')]:
 (fix/(name+'.csv')).write_text('pair,tumor,normal\n'+body+'\n');check('sv','fastq',name,error)

for name,body,error in [
 ('empty_case_sheet','pair,tumor,normal\n','Pair sheet is empty'),
 ('mistyped_normal','pair,tumor,normal_id\nP1,male1,female1\nP2,female1,\n','Expected case sheet columns'),
 ('extra_normal','pair,tumor,normal\nP1,male1,,female1\nP2,female1,\n','Expected three fields'),
]:
 (fix/(name+'.csv')).write_text(body)
 check('sv','fastq',name,error)
