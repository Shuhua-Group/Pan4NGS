#!/usr/bin/env python3
"""Run the actual DV_SEX Nextflow script with a mock stage executable.

This covers Groovy interpolation and staged sex-file routing, without running
DeepVariant or claiming biological validation.
"""
import argparse
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('--nextflow', default='nextflow')
p.add_argument('--output', required=True)
a = p.parse_args()
out = Path(a.output).resolve()
out.mkdir(parents=True, exist_ok=False)
(out/'bin').mkdir()
mock = out/'bin/pan4ngs-stage'
mock.write_text('''#!/usr/bin/env python3
import sys,json
from pathlib import Path
args=sys.argv[1:]
assert args[0]=='dv_sex' and '--sex' not in args
sample=args[args.index('--id')+1]
chrom=args[args.index('--chr')+1]
inputs=args[args.index('--inputs')+1:]
sex=Path(inputs[2]).read_text().strip()
assert sex==('female' if sample=='F' else 'male')
for suffix in ['vcf.gz','vcf.gz.tbi','g.vcf.gz','g.vcf.gz.tbi']:
    Path(f'{sample}.{chrom}.giraffe_dv.{suffix}').write_text('mock output')
Path(f'{sample}.{chrom}.command.json').write_text(json.dumps({'args':args,'sex':sex}))
''')
mock.chmod(0o755)
for name, content in [('male.sex','male\n'), ('female.sex','female\n'),
                      ('input.bam','mock'), ('input.bai','mock'), ('config.json','{}')]:
    (out/name).write_text(content)
script = "include { DV_SEX } from '"+str(ROOT/'modules/stages')+"'\n"
script += '''params.outdir = "${projectDir}/results"
workflow {
    tasks=Channel.of(
        tuple('M','chrX',file('male.sex'),file('input.bam'),file('input.bai')),
        tuple('M','chrY',file('male.sex'),file('input.bam'),file('input.bai')),
        tuple('F','chrX',file('female.sex'),file('input.bam'),file('input.bai')))
    DV_SEX(tasks,Channel.value(file('config.json')),Channel.value([file('config.json')]))
}
'''
(out/'main.nf').write_text(script)
run = subprocess.run([a.nextflow,'run',str(out/'main.nf'),'-ansi-log','false',
                      '-work-dir',str(out/'work')],cwd=out,text=True,
                     stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
(out/'console.log').write_text(run.stdout)
assert run.returncode==0, run.stdout
records=[json.loads(f.read_text()) for f in (out/'work').glob('*/*/*.command.json')]
assert len(records)==3, records
assert sorted(r['sex'] for r in records)==['female','male','male']
(out/'verification.json').write_text(json.dumps({'status':'PASS','cases':records},indent=2)+'\n')
print('PASS: non-stub DV_SEX commands for male chrX/chrY and female chrX')
