#!/usr/bin/env python3
"""Non-stub Nextflow command interpolation with mock callers; no variant analysis."""
import argparse,json,os,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--nextflow',required=True);p.add_argument('--output',required=True);a=p.parse_args()
out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);(out/'bin').mkdir()
mock=out/'bin/pan4ngs-somatic'
mock.write_text('''#!/usr/bin/env python3
import argparse,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('stage');p.add_argument('--config');p.add_argument('--id');p.add_argument('--tumor',default='');p.add_argument('--normal',default='');p.add_argument('--cpus',type=int);p.add_argument('--memory-gb',type=int);p.add_argument('--inputs',nargs='+');a=p.parse_args()
assert a.cpus==2 and a.memory_gb==2,vars(a)
assert Path(a.config).is_file()
for value in a.inputs:assert Path(value).is_file(),value
Path('received.json').write_text(json.dumps(vars(a),indent=2))
if a.stage=='bam':
 assert len(a.inputs)==2
 for suffix in ['.somatic.bam','.somatic.bam.bai']:Path(a.id+suffix).write_text('mock')
else:
 assert len(a.inputs)==(4 if a.normal else 2),vars(a)
 assert a.inputs[0].endswith(a.tumor+'.somatic.bam')
 if a.normal:assert a.inputs[2].endswith(a.normal+'.somatic.bam')
 target=Path(a.id+'.'+a.stage);target.mkdir();(target/'mock.txt').write_text('mock result, not calls')
''');mock.chmod(0o755)
for name in ['cfg.json','ref.fa','r1.gz','r2.gz','normal.gbz','normal.dist','normal.min','T.gam','N.gam']:(out/name).write_text('{}' if name=='cfg.json' else 'fixture')
(out/'main.nf').write_text(f'''nextflow.enable.dsl=2
include {{ SOMATIC_BAM; MUTECT2; MANTA }} from '{ROOT}/modules/somatic'
workflow {{
 cfg=Channel.value(file('{out}/cfg.json'))
 resources=Channel.value([file('{out}/ref.fa')])
 mapped=Channel.of('T','N').map{{ id -> tuple(id,'auto',file('{out}/r1.gz'),file('{out}/r2.gz'),file('{out}/normal.gbz'),file('{out}/normal.dist'),file('{out}/normal.min'),file("{out}/${{id}}.gam")) }}
 SOMATIC_BAM(mapped,cfg,resources)
 cases=SOMATIC_BAM.out.collect(flat:false).flatMap {{ rows ->
  def t=rows.find{{it[0]=='T'}};def n=rows.find{{it[0]=='N'}}
  [tuple('PAIRED','T','N',[t[1],t[2],n[1],n[2]]),tuple('ONLY','T','',[t[1],t[2]])]
 }}
 MUTECT2(cases,cfg,resources)
 MANTA(cases,cfg,resources)
}}
''')
(out/'nextflow.config').write_text("params.outdir='"+str(out/'results')+"'\nprocess { executor='local'; cpus=2; memory='2 GB'; maxForks=1 }\n")
cmd=[a.nextflow,'-log',str(out/'nextflow.log'),'run',str(out/'main.nf'),'-ansi-log','false','-work-dir',str(out/'work')]
r=subprocess.run(cmd,cwd=out,env=dict(os.environ,NXF_OFFLINE='true'),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
(out/'console.log').write_text(r.stdout);assert r.returncode==0,r.stdout
received=[json.loads(f.read_text()) for f in (out/'work').glob('*/*/received.json')]
assert len(received)==6,received
assert {(r['stage'],bool(r['normal'])) for r in received if r['stage']!='bam'}=={('mutect2',True),('mutect2',False),('manta',True),('manta',False)},received
(out/'summary.json').write_text(json.dumps({'status':'PASS','tasks':6,'scope':'non-stub Nextflow command interpolation with mock executables','received':received},indent=2)+'\n')
print('PASS: 6 non-stub process invocations; CPU/memory, paired/tumor-only arguments and staged paths verified')
