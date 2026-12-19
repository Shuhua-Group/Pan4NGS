import importlib.machinery, importlib.util, subprocess, tempfile, unittest, os, gzip, json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
loader=importlib.machinery.SourceFileLoader('stage',str(ROOT/'bin/pan4ngs-stage'))
spec=importlib.util.spec_from_loader('stage',loader); stage=importlib.util.module_from_spec(spec); loader.exec_module(stage)

class Contracts(unittest.TestCase):
    def test_default_process_resources(self):
        config=(ROOT/'nextflow.config').read_text()
        self.assertIn("process_cpus = 24",config)
        self.assertIn("process_memory = '160 GB'",config)
        self.assertIn('cpus = params.process_cpus',config)
        self.assertIn('memory = params.process_memory',config)
        stages=(ROOT/'modules/stages.nf').read_text()
        self.assertNotRegex(stages,r'(?m)^\s*(cpus|memory)\s')

    def test_pipeline_command_contract(self):
        text=(ROOT/'bin/pan4ngs-stage').read_text()
        required=[
            'C["reads_per_chunk"])*4', 'split -l {lines} -d -a 3',
            'kmc -k', 'vg haplotypes -v 2', 'vg giraffe',
            'ratio>0.02', 'bamleftalign --fasta-reference ref.fa --compressed',
            'RealignerTargetCreator', 'abra2 --in', '--model_type=WGS',
            'bcftools concat -a',
            'vg deconstruct -L 0.75', "F_MISSING > 0.2", '--min-ac 1',
            '--trim-alt-alleles', 'PanGenie-index', '-t {t} -j {t}',
        ]
        for fragment in required:
            self.assertIn(fragment,text,fragment)
        self.assertNotIn('MarkDuplicates',text)
        self.assertNotIn('Mutect2',text)

    def test_prefix_conversion_preserves_non_coordinate_fields(self):
        sam=('@SQ\tSN:CHM13#0#chr2\tLN:100\n'
             'read_CHM13#0#x\t0\tCHM13#0#chr2\t1\t60\t1M\tCHM13#0#chrX\t1\t0\tA\tI\tSA:Z:CHM13#0#chr1,1,+,1M,60,0;\tXX:Z:CHM13#0#unchanged\n')
        out=subprocess.check_output(['bash','-c',stage.coordinate_filter('CHM13#0#')],input=sam,text=True)
        self.assertEqual(out,'@SQ\tSN:chr2\tLN:100\nread_CHM13#0#x\t0\tchr2\t1\t60\t1M\tchrX\t1\t0\tA\tI\tSA:Z:chr1,1,+,1M,60,0;\tXX:Z:CHM13#0#unchanged\n')
    def test_step_155_threshold(self):
        for y_reads,expected in [(3,'male'),(2,'female'),(0,'female')]:
            with self.subTest(y_reads=y_reads), tempfile.TemporaryDirectory() as d:
                root=Path(d); mocks=root/'mocks'; mocks.mkdir()
                (root/'config.json').write_text(json.dumps({'images':{},'path_prefix':'CHM13#0#'}))
                (root/'input.bam').touch()
                samtools=mocks/'samtools'
                samtools.write_text(
                    '#!/bin/bash\n'
                    '[[ "$1" == idxstats ]] || exit 99\n'
                    'printf "CHM13#0#chrX\\t1000\\t100\\t0\\n"\n'
                    f'printf "CHM13#0#chrY\\t1000\\t{y_reads}\\t0\\n"\n')
                samtools.chmod(0o755)
                env=dict(os.environ,PATH=str(mocks)+os.pathsep+os.environ['PATH'])
                subprocess.run([str(ROOT/'bin/pan4ngs-stage'),'sex','--config','config.json',
                                '--id','S1','--inputs','input.bam'],cwd=d,env=env,
                               check=True,capture_output=True,text=True)
                self.assertEqual((root/'S1.sex').read_text().strip(),expected)

    def test_step_181_uses_step_155_sex(self):
        runtime = '''#!/bin/bash
printf '%s\n' "$*" > deepvariant.args
'''
        for sex in ['male','female']:
            with self.subTest(sex=sex), tempfile.TemporaryDirectory() as d:
                root=Path(d); mocks=root/'mocks'; mocks.mkdir()
                config={'ref_clean':'chm13.clean.fa','par_bed':'chm13.par.bed','bind':'',
                        'runtime':'mock-runtime','images':{'deepvariant':'deepvariant.sif'}}
                (root/'config.json').write_text(json.dumps(config))
                (root/'input.bam').touch(); (root/'input.bai').touch()
                (root/'S1.sex').write_text(sex+'\n')
                executable=mocks/'mock-runtime'; executable.write_text(runtime); executable.chmod(0o755)
                env=dict(os.environ,PATH=str(mocks)+os.pathsep+os.environ['PATH'])
                subprocess.run([str(ROOT/'bin/pan4ngs-stage'),'dv_sex','--config','config.json',
                                '--id','S1','--chr','chrX','--inputs','input.bam','input.bai','S1.sex'],
                               cwd=d,env=env,check=True,capture_output=True,text=True)
                command=(root/'deepvariant.args').read_text()
                if sex=='male':
                    self.assertIn('--haploid_contigs=chrX',command)
                    self.assertIn('--par_regions_bed=chm13.par.bed',command)
                else:
                    self.assertNotIn('--haploid_contigs',command)
                    self.assertNotIn('--par_regions_bed',command)

    def fifo(self,producer,consumer,success):
        with tempfile.TemporaryDirectory() as d:
            p=subprocess.run(['bash','-euo','pipefail','-c',stage.fifo(producer,consumer)],cwd=d,timeout=5,capture_output=True)
            self.assertEqual(p.returncode==0,success,p.stderr)
            self.assertFalse(Path(d,'reads.fq').exists())
            self.assertEqual(list(Path(d).iterdir()),[])
    def test_stream_success(self): self.fifo("printf '@r\\nACGT\\n+\\nIIII\\n'",'cat reads.fq > /dev/null',True)
    def test_stream_producer_failure(self): self.fifo('printf partial; exit 9','cat reads.fq > /dev/null',False)
    def test_stream_consumer_failure(self): self.fifo('yes A','exit 7',False)
    def test_stream_missing_input(self): self.fifo('gzip -cd definitely_missing.gz','cat reads.fq > /dev/null',False)
    def test_grch38_input_reference_is_separate_from_chm13(self):
        mock = '''#!/usr/bin/env python3
import gzip,json,os,sys
args=sys.argv[1:]
with open('samtools.calls.jsonl','a') as log: log.write(json.dumps(args)+'\\n')
if args[0]=='collate':
    if args[-1].endswith('.cram'):
        assert args[args.index('--reference')+1]==os.environ['EXPECTED_GRCH38_REF']
    else:
        assert '--reference' not in args
    sys.stdout.buffer.write(b'read-source')
elif args[0]=='fastq':
    assert sys.stdin.buffer.read()==b'read-source'
    for option in ['-1','-2']:
        with gzip.open(args[args.index(option)+1],'wb') as out:
            out.write(b'@r\\nACGT\\n+\\nIIII\\n')
else:
    sys.exit(99)
'''
        for suffix in ['bam','cram']:
            with self.subTest(suffix=suffix), tempfile.TemporaryDirectory() as d:
                root=Path(d); mocks=root/'mocks'; mocks.mkdir()
                grch38=str(root/'GRCh38_original_alignment.fa')
                chm13=str(root/'chm13v2.0.fa')
                (root/'config.json').write_text(json.dumps({'ref':chm13,'input_cram_ref':grch38,'reads_per_chunk':10,'images':{}}))
                (root/f'input.{suffix}').touch()
                executable=mocks/'samtools'; executable.write_text(mock); executable.chmod(0o755)
                pigz=mocks/'pigz'; pigz.write_text('#!/bin/bash\ncat\n'); pigz.chmod(0o755)
                zcat=mocks/'zcat'; zcat.write_text('#!/bin/bash\ngzip -cd "$@"\n'); zcat.chmod(0o755)
                split=mocks/'split'; split.write_text('#!/bin/bash\nprefix="${@: -1}"\ncat > "${prefix}000.fq.gz"\n'); split.chmod(0o755)
                env=dict(os.environ,PATH=str(mocks)+os.pathsep+os.environ['PATH'],EXPECTED_GRCH38_REF=grch38)
                result=subprocess.run([str(ROOT/'bin/pan4ngs-stage'),'prep','--config','config.json',
                                       '--id','S1','--input-type','bam_cram','--inputs',f'input.{suffix}'],
                                      cwd=d,env=env,capture_output=True,text=True,timeout=10)
                self.assertEqual(result.returncode,0,result.stdout+'\n'+result.stderr)
                calls=[json.loads(line) for line in (root/'samtools.calls.jsonl').read_text().splitlines()]
                self.assertEqual({call[0] for call in calls},{'collate','fastq'})
                self.assertFalse(any(chm13 in call for call in calls))
                for mate in ['R1','R2']:
                    with gzip.open(root/f'S1.combined_{mate}.fastq.gz','rb') as reads:
                        self.assertEqual(reads.read(),b'@r\nACGT\n+\nIIII\n')
                    self.assertTrue((root/'chunks'/f'{mate.lower()}.part000.fq.gz').is_file())
    def test_pangenie_preserves_native_multiallelic_vcf(self):
        native = ('##fileformat=VCFv4.2\n'
                  '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
                  'chr1\t10\tbubble1\tA\tC,ATTT\t.\tPASS\t.\tGT\t1/2\n')
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); mocks=root/'mocks'; mocks.mkdir()
            (root/'native.vcf').write_text(native)
            (root/'config.json').write_text(json.dumps({'ref':'ref.fa','images':{}}))
            (root/'panel.vcf').write_text(native)
            for mate in ['R1','R2']:
                with gzip.open(root/f'{mate}.fq.gz','wb') as f: f.write(b'@r\nACGT\n+\nIIII\n')
            commands={
                'PanGenie-index':'#!/bin/bash\nexit 0\n',
                'PanGenie':'#!/bin/bash\nset -euo pipefail\n[[ -p reads.fq ]]\ncat reads.fq > /dev/null\ncp native.vcf S1_genotyping.vcf\n',
                'bcftools':'#!/bin/bash\necho unexpected-postprocessing >&2\nexit 99\n'}
            for name,text in commands.items():
                f=mocks/name; f.write_text(text); f.chmod(0o755)
            env=dict(os.environ,PATH=str(mocks)+os.pathsep+os.environ['PATH'])
            subprocess.run([str(ROOT/'bin/pan4ngs-stage'),'pangenie','--config','config.json',
                            '--id','S1','--inputs','panel.vcf','R1.fq.gz','R2.fq.gz'],
                           cwd=d,env=env,check=True,capture_output=True,timeout=10)
            self.assertEqual((root/'S1_genotyping.vcf').read_bytes(),native.encode())
            self.assertEqual(sorted(x.name for x in root.glob('S1*')),['S1_genotyping.vcf'])
            self.assertFalse((root/'reads.fq').exists())
if __name__=='__main__': unittest.main()
