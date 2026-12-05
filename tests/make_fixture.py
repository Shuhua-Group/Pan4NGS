"""Write tiny empty scheduling fixtures, explicitly unsuitable for analysis."""
import json,sys
from pathlib import Path
root=Path(sys.argv[1]).resolve(); root.mkdir(parents=True,exist_ok=True)
c=json.loads(Path('examples/resources.json').read_text()); c['images']={}
for k,name in [('ref','ref.fa'),('ref_clean','clean.fa'),('graph_gbz','graph.gbz'),('graph_hapl','graph.hapl'),('par_bed','par.bed')]:
 c[k]=str(root/name); Path(c[k]).touch()
for name in ['ref.fa.fai','ref.dict','clean.fa.fai','male1.R1.fq.gz','male1.R2.fq.gz','female1.R1.fq.gz','female1.R2.fq.gz']: (root/name).touch()
c['chromosomes']=['chr22','chrX','chrY','chrM']; (root/'resources.json').write_text(json.dumps(c))
(root/'samples.csv').write_text('sample,sex,fastq_1,fastq_2,alignment\n'+''.join(f'{s},{sex},{root}/{s}.R1.fq.gz,{root}/{s}.R2.fq.gz,\n' for s,sex in [('male1','male'),('female1','female')]))

# Alignment fixtures exercise input selection only, not BAM/CRAM decoding.
for name in ['male1.bam','female1.cram']: (root/name).touch()
for name in ['GRCh38_original_alignment.fa','GRCh38_original_alignment.fa.fai']: (root/name).touch()
c['input_cram_ref']=str(root/'GRCh38_original_alignment.fa')
(root/'resources.bam_cram.json').write_text(json.dumps(c))
(root/'samples.bam_cram.csv').write_text('sample,sex,fastq_1,fastq_2,alignment\n'+
    f'male1,male,,,{root}/male1.bam\n'+f'female1,female,,,{root}/female1.cram\n')
