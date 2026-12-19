#!/usr/bin/env python3
"""Nextflow integration tests for explicit input selection (stub tasks only)."""
import argparse,csv,json,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser()
p.add_argument('--nextflow',default='nextflow',help='Nextflow executable or executable wrapper')
p.add_argument('--output',required=True,help='New test workspace; contains trace evidence')
a=p.parse_args(); output=Path(a.output).resolve(); output.mkdir(parents=True,exist_ok=False)
fixture=output/'fixture'
subprocess.run([sys.executable,str(ROOT/'tests/make_fixture.py'),str(fixture)],cwd=ROOT,check=True)
results=[]
def check(name,branch,mode,sheet,config,expected_error=None,extra=()):
    destination=output/name;destination.mkdir()
    command=[a.nextflow,'-log',str(destination/'nextflow.log'),'run',str(ROOT/'main.nf'),'-ansi-log','false',
             '-stub-run','-c',str(ROOT/'conf/stub.config'),
             '--input',str(fixture/sheet),'--resources',str(fixture/config),
             '--outdir',str(destination/'results'),'-work-dir',str(destination/'work')]
    if branch is not None: command+=['--variant_type',branch]
    if mode is not None: command+=['--input_type',mode]
    command.extend(extra)
    run=subprocess.run(command,cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90)
    (destination/'console.log').write_text(run.stdout)
    if expected_error:
        assert run.returncode!=0 and expected_error in run.stdout,(name,run.stdout)
        assert 'Submitted process' not in run.stdout,(name,'Task submitted before validation')
        record={'case':name,'status':'PASS','expected_failure':expected_error,'tasks':0}
    else:
        assert run.returncode==0,(name,run.stdout)
        trace=next((destination/'results/pipeline_info').glob('trace-*.txt'))
        rows=list(csv.DictReader(trace.open(),delimiter='\t'))
        assert len(rows)==(10 if branch=='sv' else 37),(name,len(rows))
        assert all(r['status']=='COMPLETED' for r in rows),(name,rows)
        stage_names={r['name'].split(' ')[0] for r in rows}
        if branch=='sv':
            assert not stage_names.intersection({'MAP','INDEX'})
            assert not stage_names.intersection({'SURJECT','SEX','SPLIT_LEFT','ABRA2','DV_AUTO','DV_SEX','POSTPROCESS'})
            assert sorted(x.name for x in (destination/'results/210.pangenie').iterdir())==['female1_genotyping.vcf','male1_genotyping.vcf']
        else:
            assert not stage_names.intersection({'DECONSTRUCT','PANGENIE'})
            assert len(list((destination/'results/182.dv_post_process').glob('*.WGS.final.vcf.gz')))==2
            assert (destination/'results/155.sex_detect/male1.sex').read_text().strip()=='male'
            assert (destination/'results/155.sex_detect/female1.sex').read_text().strip()=='female'
            sex_outputs={x.name for x in (destination/'results/181.dv_sex_chr').iterdir()}
            assert any(x.startswith('male1.chrX.') for x in sex_outputs)
            assert any(x.startswith('male1.chrY.') for x in sex_outputs)
            assert any(x.startswith('female1.chrX.') for x in sex_outputs)
            assert not any(x.startswith('female1.chrY.') for x in sex_outputs)
        record={'case':name,'status':'PASS','tasks':len(rows)}
    results.append(record);print(json.dumps(record),flush=True)
for branch in ['sv','snv_indel']:
    check(branch+'_fastq',branch,'fastq','samples.csv','resources.json')
    check(branch+'_bam_cram',branch,'bam_cram','samples.bam_cram.csv','resources.bam_cram.json')
check('missing_mode','sv',None,'samples.csv','resources.json','Required: --input_type')
check('invalid_mode','sv','auto','samples.csv','resources.json','Required: --input_type')
check('fastq_rejects_alignment','sv','fastq','samples.bam_cram.csv','resources.json','FASTQ mode requires fastq_1 and fastq_2')
check('alignment_rejects_fastq','sv','bam_cram','samples.csv','resources.json','BAM/CRAM mode requires alignment')
check('cram_requires_reference','sv','bam_cram','samples.bam_cram.csv','resources.json','CRAM input requires input_cram_ref')
check('missing_variant',None,'fastq','samples.csv','resources.json','Required: --variant_type')
check('invalid_variant','all','fastq','samples.csv','resources.json','Required: --variant_type')
header='sample,sex,fastq_1,fastq_2,alignment\n'
for name,body,message in [
    ('empty',header,'Sample sheet is empty'),
    ('bad_header',header.replace('sex','gender')+'S,auto,r1,r2,\n','Expected sample sheet columns'),
    ('empty_lane',header+'S,auto,r1;;r3,r2;r4,\n','Empty FASTQ lane'),
    ('duplicate_reads',header+'S,auto,r1,r1,\n','Repeated FASTQ input'),
]:
    (fixture/'bad.csv').write_text(body)
    check(name,'sv','fastq','bad.csv','resources.json',message)
for lane in ['L1','L2']:
    (fixture/lane).mkdir()
    for mate in ['R1','R2']:(fixture/lane/(mate+'.gz')).touch()
lanes=','.join(f'{fixture}/L1/{mate}.gz;{fixture}/L2/{mate}.gz' for mate in ['R1','R2'])
(fixture/'lanes.csv').write_text(header+f'male1,auto,{lanes},\n'+(fixture/'samples.csv').read_text().splitlines()[-1]+'\n')
check('repeated_lane_basenames','sv','fastq','lanes.csv','resources.json')
staged=list((output/'repeated_lane_basenames/work').glob('*/*/reads04/R2.gz'))
assert len(staged)==1 and staged[0].resolve()==fixture/'L2/R2.gz'
for name,options,message in [
    ('pairs_without_somatic',['--pairs','pairs.csv'],'--pairs requires --analysis_type somatic'),
    ('hyphenated_somatic',['--analysis-type','somatic','--pairs','pairs.csv'],'Unknown Pan4NGS parameter'),
    ('mistyped_cpu',['--process_cpu','2'],'Unknown Pan4NGS parameter'),
    ('invalid_cpu',['--process_cpus','0'],'--process_cpus must be a positive integer'),
]:
    check(name,'sv','fastq','samples.csv','resources.json',message,options)
c=json.loads((fixture/'resources.json').read_text())
for image in ('kmc','vg'):
    directory=fixture/image
    directory.mkdir()
    asset=directory/'common.sif'
    asset.write_text(image)
    c['images'][image]=str(asset)
(fixture/'resource_names.json').write_text(json.dumps(c))
check('repeated_resource_basenames','sv','fastq','samples.csv','resource_names.json')
assert {f.read_text() for f in (output/'repeated_resource_basenames/work').glob('*/*/resources*/common.sif')}=={'vg','kmc'}
(output/'summary.json').write_text(json.dumps(results,indent=2)+'\n')
