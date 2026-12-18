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
 c=json.loads((fix/name).read_text());c.update(somatic_ref=c['ref'],somatic_reference_build='CHM13v2.0');(fix/name).write_text(json.dumps(c))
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
  assert len(rows)==(15 if design=='mixed' else 10),len(rows)
  if design in ['paired','mixed']:
   assert [n for n in names if ':HAP ' in n]==['SOMATIC:HAP (female1)'],names
   tumor_map=[path for path in (dest/'work').glob('*/*/.command.sh') if 'touch male1.gam' in path.read_text()]
   assert len(tumor_map)==1 and (tumor_map[0].parent/'female1.gbz').is_file()
  else:
   assert not any(':HAP ' in n or ':KMC ' in n for n in names),names
   scripts=[x for x in (dest/'work').glob('*/*/.command.sh') if '.dist ' in x.read_text()]
   assert len(scripts)==2 and all((x.parent/'graph.gbz').is_file() for x in scripts),scripts
  caller='MUTECT2' if branch=='snv_indel' else 'MANTA'
  assert sum(f':{caller} ' in n for n in names)==(1 if design=='paired' else 2)
  if branch=='sv':
   expected='somaticSV.vcf.gz' if design in ['paired','mixed'] else 'tumorSV.vcf.gz'
   assert len(list((dest/'results/somatic/sv').glob('*/results/variants/'+expected)))==(1 if design in ['paired','mixed'] else 2)
   if design=='mixed':assert len(list((dest/'results/somatic/sv').glob('*/results/variants/tumorSV.vcf.gz')))==1
  record={'case':name,'status':'PASS','tasks':len(rows)}
 results.append(record);(out/'summary.json').write_text(json.dumps(results,indent=2)+'\n');print(name,'PASS',flush=True)
for mode in ['fastq','bam_cram']:
 for design in ['paired','tumor_only']:
  for branch in ['snv_indel','sv']:check(branch,mode,design)
(fix/'samples.mixed.csv').write_text((fix/'samples.csv').read_text()+f'T3,auto,{fix}/T3.R1.fq.gz,{fix}/T3.R2.fq.gz,\n')
for mate in ['R1','R2']:(fix/f'T3.{mate}.fq.gz').touch()
(fix/'mixed.csv').write_text('pair,tumor,normal\nP1,male1,female1\nP3,T3,\n')
check('sv','fastq','mixed')
for name,body,error in [('same','P1,male1,male1','Tumor and normal must differ'),('unknown','P1,male1,missing','Unknown or missing sample'),('unused','P1,male1,','Every input sample'),('reuse','P1,male1,female1\nP2,female1,','Sample used in multiple roles'),('duplicate','P1,male1,\nP1,female1,','Invalid or duplicate pair')]:
 (fix/(name+'.csv')).write_text('pair,tumor,normal\n'+body+'\n');check('sv','fastq',name,error)
