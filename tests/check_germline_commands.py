#!/usr/bin/env python3
"""Exercise both germline routes using main.nf with stage executables replaced."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument('--nextflow', required=True)
parser.add_argument('--output', required=True)
args = parser.parse_args()
target = Path(args.output).resolve()
target.mkdir(parents=True, exist_ok=False)
project = target / 'pipeline'
project.mkdir()
for name in ['main.nf', 'nextflow.config']:
    shutil.copy2(root / name, project / name)
for name in ['modules', 'workflows']:
    shutil.copytree(root / name, project / name)
(project / 'bin').mkdir()
mock = project / 'bin/pan4ngs-stage'
mock.write_text("""#!/usr/bin/env python3
import argparse, json
from pathlib import Path
p = argparse.ArgumentParser()
p.add_argument('stage')
for name in ['--id','--chr','--sex','--cpus','--memory-gb','--input-type','--config']:
    p.add_argument(name)
p.add_argument('--inputs',nargs='+')
args = p.parse_args()
s, chrom, inputs = args.id,args.chr,args.inputs
assert all(Path(f).exists() for f in inputs), inputs
assert args.cpus == '1'
Path('received.json').write_text(json.dumps(vars(args)))
def write(*suffixes):
    for suffix in suffixes:
        Path(s+suffix).write_text('fixture')
if args.stage == 'prep':
    assert [Path(f).read_text() for f in inputs] == ['L1R1','L2R1','L1R2','L2R2']
    Path('chunks').mkdir()
    write('.combined_R1.fastq.gz','.combined_R2.fastq.gz')
elif args.stage == 'kmc':
    write('_kmc.kff')
elif args.stage == 'hap':
    write('.gbz')
elif args.stage == 'index':
    write('.dist','.min')
elif args.stage == 'map':
    assert inputs[-1]=='chunks'
    write('.gam')
elif args.stage == 'surject':
    write('.giraffe.sorted.bam','.giraffe.sorted.bam.bai')
elif args.stage == 'sex':
    assert args.sex=='female'
    Path(s+'.sex').write_text('female')
    write('.sex.json')
elif args.stage == 'split_left':
    write('.'+chrom+'.giraffe.left_shifted.bam','.'+chrom+'.giraffe.left_shifted.bam.bai')
elif args.stage == 'abra2':
    write('.'+chrom+'.giraffe.realigned.bam','.'+chrom+'.giraffe.realigned.bai')
elif args.stage in ['dv_auto','dv_sex']:
    assert Path(inputs[-1]).read_text()=='female'
    assert chrom == ('chrX' if args.stage=='dv_sex' else 'chr1')
    write(*['.'+chrom+'.giraffe_dv.'+ext for ext in ['vcf.gz','vcf.gz.tbi','g.vcf.gz','g.vcf.gz.tbi']])
elif args.stage == 'postprocess':
    assert inputs == [s+'.sex',s+'.chr1.giraffe_dv.vcf.gz',s+'.chrX.giraffe_dv.vcf.gz'], inputs
    assert all(Path(x+'.tbi').is_file() for x in inputs[1:])
    write('.WGS.final.vcf.gz','.WGS.final.vcf.gz.tbi','.completeness.json')
elif args.stage == 'deconstruct':
    assert inputs==[s+'.gbz']
    write('.pangenie_input.vcf','.gbz.vcf.gz','.gbz.vcf.gz.tbi','.panel.json')
elif args.stage == 'pangenie':
    assert inputs==[s+'.pangenie_input.vcf',s+'.combined_R1.fastq.gz',s+'.combined_R2.fastq.gz']
    write('_genotyping.vcf')
else:
    raise AssertionError(args.stage)
""")
mock.chmod(0o755)
fixture = target / 'fixture'
subprocess.run([sys.executable, str(root/'tests/make_fixture.py'), str(fixture)], cwd=root, check=True)
config = json.loads((fixture/'resources.json').read_text())
config['chromosomes'] = ['chr1','chrX','chrY']
(fixture/'resources.json').write_text(json.dumps(config))
for lane in ['L1','L2']:
    (fixture/lane).mkdir()
    for mate in ['R1','R2']:
        (fixture/lane/(mate+'.gz')).write_text(lane+mate)
paths = ','.join(f'{fixture}/L1/{m}.gz;{fixture}/L2/{m}.gz' for m in ['R1','R2'])
(fixture/'samples.csv').write_text('sample,sex,fastq_1,fastq_2,alignment\nS.1,female,'+paths+',\n')
results = []
for branch in ['snv_indel','sv']:
    dest = target/branch
    dest.mkdir()
    cmd = [args.nextflow,'run',str(project/'main.nf'),'-ansi-log','false','-c',str(root/'conf/stub.config'),
           '--input_type','fastq','--input',str(fixture/'samples.csv'),'--variant_type',branch,
           '--resources',str(fixture/'resources.json'),'--outdir',str(dest/'results'),'-work-dir',str(dest/'work')]
    run = subprocess.run(cmd,cwd=dest,env=dict(os.environ,NXF_OFFLINE='true'),text=True,
                         stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
    (dest/'console.log').write_text(run.stdout)
    assert run.returncode==0, run.stdout
    stages = sorted(json.loads(f.read_text())['stage'] for f in (dest/'work').glob('*/*/received.json'))
    expected = ['prep','kmc','hap']
    if branch == 'sv':
        expected += ['deconstruct','pangenie']
        assert (dest/'results/210.pangenie/S.1_genotyping.vcf').is_file()
    else:
        expected += ['index','map','surject','sex','split_left','split_left','abra2','abra2','dv_auto','dv_sex','postprocess']
        assert (dest/'results/182.dv_post_process/S.1.completeness.json').is_file()
    assert sorted(expected)==stages, stages
    results.append(dict(branch=branch,status='PASS',stages=stages))
(target/'summary.json').write_text(json.dumps(results,indent=2)+'\n')
print('PASS: main.nf, two germline routes with mock stages, repeated lane names and singleton VCF groups')
