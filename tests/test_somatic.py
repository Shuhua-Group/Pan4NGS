"""Somatic evidence preservation and wrapper tests; mocked callers are not accuracy tests."""
import gzip,importlib.machinery,importlib.util,io,json,os,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
loader=importlib.machinery.SourceFileLoader('somatic',str(ROOT/'bin/pan4ngs-somatic'))
spec=importlib.util.spec_from_loader('somatic',loader);somatic=importlib.util.module_from_spec(spec);loader.exec_module(somatic)
HAVE_PYSAM=importlib.util.find_spec('pysam') is not None

class SamEvidence(unittest.TestCase):
 def sam(self):
  return ('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:CHM13#0#chr2\tLN:200\n@SQ\tSN:CHM13#0#chr1\tLN:100\n@RG\tID:old\tSM:old\n'
   'read_CHM13#0#literal\t2113\tCHM13#0#chr1\t2\t60\t2=1X2M5S\tCHM13#0#chr2\t20\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:old\tNM:i:1\tSA:Z:CHM13#0#chr2,20,+,5S2=1X2M,60,1;\tMC:Z:4=1X5M\tXX:Z:CHM13#0#unchanged\n')
 def test_coordinate_tags_and_cigars_preserve_evidence(self):
  output=io.StringIO();somatic.normalize_sam(io.StringIO(self.sam()),output,{'chr1':100,'chr2':200,'chrM':50},'CHM13#0#','T1')
  lines=output.getvalue().splitlines();record=lines[-1].split('\t')
  self.assertEqual([x.split('\t')[1] for x in lines if x.startswith('@SQ')],['SN:chr1','SN:chr2','SN:chrM'])
  self.assertEqual(record[0],'read_CHM13#0#literal');self.assertEqual(record[1],'2113')
  self.assertEqual(record[2],'chr1');self.assertEqual(record[6],'chr2');self.assertEqual(record[5],'5M5S')
  self.assertIn('SA:Z:chr2,20,+,5S5M,60,1;',record);self.assertIn('MC:Z:10M',record)
  self.assertIn('XX:Z:CHM13#0#unchanged',record);self.assertIn('RG:Z:T1',record)
  self.assertEqual(record[9:11],['ACGTACGTAC','IIIIIIIIII'])
 def test_length_mismatch_and_unknown_contig_fail(self):
  for ref in [{'chr1':101,'chr2':200},{'chr1':100}]:
   with self.assertRaises(ValueError):somatic.normalize_sam(io.StringIO(self.sam()),io.StringIO(),ref,'CHM13#0#','T')
 def test_no_records_fail(self):
  with self.assertRaises(ValueError):somatic.normalize_sam(io.StringIO('@SQ\tSN:chr1\tLN:100\n'),io.StringIO(),{'chr1':100},'','T')
 def test_vcf_build_mismatch_fails(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'grch38.vcf.gz'
   with gzip.open(p,'wt') as f:f.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n#CHROM\tPOS\n')
   with self.assertRaises(ValueError):somatic.validate_vcf_dictionary(p,{'chr1':248387328})
 def test_malformed_cigar_fails(self):
  for cigar in ['3Mgarbage','0M','3Z']:
   with self.assertRaises(ValueError):somatic.cigar_m(cigar)

class Wrapper(unittest.TestCase):
 def executable(self,path,body):
  path.write_text('#!'+sys.executable+'\n'+body);path.chmod(0o755)
 def setup(self,p):
  (p/'bin').mkdir();(p/'ref.fa').write_text('>chr1\nAAAA\n');(p/'ref.fa.fai').write_text('chr1\t100\t0\t100\t101\n');(p/'ref.dict').write_text('@SQ\tSN:chr1\tLN:100\n')
  c={'somatic_reference_build':'CHM13v2.0','somatic_ref':str(p/'ref.fa'),'path_prefix':'CHM13#0#','chromosomes':['chr1'],'images':{}}
  (p/'config.json').write_text(json.dumps(c))
  for sample in ['T','N']:
   (p/f'{sample}.somatic.bam').write_text('mock BAM');(p/f'{sample}.somatic.bam.bai').write_text('mock index')
  self.executable(p/'bin/samtools', '''import sys
from pathlib import Path
if sys.argv[1]=='view':
 sample=Path(sys.argv[-1]).name.split('.')[0]
 print('@HD\\tVN:1.6\\tSO:coordinate\\n@SQ\\tSN:chr1\\tLN:100\\n@RG\\tID:'+sample+'\\tSM:'+sample)
''')
  self.executable(p/'bin/gatk', '''import sys,json,os
from pathlib import Path
args=sys.argv[1:]
with open('gatk.calls.jsonl','a') as f:f.write(json.dumps(args)+'\\n')
if '--version' in args:print('MOCK GATK 4');sys.exit(0)
if os.environ.get('FAIL_CALLER')=='1':sys.exit(17)
assert args[:1]==['--java-options']
cmd=args[2]
assert '-Xmx6g' in args[1] and '-XX:ActiveProcessorCount=3' in args[1]
output=Path(args[args.index('-O')+1]);output.write_bytes(b'caller native payload')
if cmd=='Mutect2':
 assert args[args.index('--native-pair-hmm-threads')+1]=='3'
 output.with_name(output.name+'.stats').write_text('stats')
 Path(args[args.index('--f1r2-tar-gz')+1]).write_text('f1r2')
if cmd=='FilterMutectCalls':
 assert '--orientation-bias-artifact-priors' in args and '--stats' in args
 Path(str(output)+'.tbi').write_text('index')
if cmd=='CalculateContamination':Path(args[args.index('--tumor-segmentation')+1]).write_text('segments')
''')
  self.executable(p/'bin/configManta.py', '''import sys,json
from pathlib import Path
args=sys.argv[1:]
if '--version' in args:print('MOCK Manta 1.6');sys.exit(0)
Path('manta.calls.json').write_text(json.dumps(args));out=Path(args[args.index('--runDir')+1]);out.mkdir()
name='somaticSV' if '--normalBam' in args else 'tumorSV'
s=out/'runWorkflow.py'
s.write_text('#!'+sys.executable+'\\nimport sys,json\\nfrom pathlib import Path\\na=sys.argv[1:]\\nassert a==["-m","local","-j","3","-g","8"],a\\nout=Path(__file__).parent/"results"/"variants"\\nout.mkdir(parents=True)\\n(out/'+repr(name+'.vcf.gz')+').write_bytes(b"native BND payload")\\n(out/'+repr(name+'.vcf.gz.tbi')+').write_text("index")\\n');s.chmod(0o755)
''')
 def invoke(self,p,stage,paired,fail=False):
  env=dict(os.environ,PATH=str(p/'bin')+os.pathsep+os.environ['PATH'])
  if fail:env['FAIL_CALLER']='1'
  cmd=[str(ROOT/'bin/pan4ngs-somatic'),stage,'--config','config.json','--id','P1','--tumor','T','--normal','N' if paired else '', '--cpus','3','--memory-gb','8','--inputs','T.somatic.bam','T.somatic.bam.bai']
  if stage=='mutect2':cmd[2:2]=['--chr','chr1']
  if paired:cmd+=['N.somatic.bam','N.somatic.bam.bai']
  return subprocess.run(cmd,cwd=p,env=env,capture_output=True,text=True,timeout=20)
 def test_mutect2_tumor_only_native_output_and_paired_rejection(self):
  for paired in [True,False]:
   for contamination in [True,False]:
    with self.subTest(paired=paired,contamination=contamination),tempfile.TemporaryDirectory() as d:
     p=Path(d);self.setup(p)
     if contamination:
      with gzip.open(p/'sites.vcf.gz','wt') as f:f.write('##contig=<ID=chr1,length=100>\n#CHROM\tPOS\n')
      c=json.loads((p/'config.json').read_text());c.update({key:str(p/'sites.vcf.gz') for key in ['somatic_germline_resource','somatic_pon','somatic_contamination_sites']});(p/'config.json').write_text(json.dumps(c))
     r=self.invoke(p,'mutect2',paired)
     if paired:
      self.assertNotEqual(r.returncode,0);self.assertIn('tumor-only',r.stderr);self.assertFalse((p/'gatk.calls.jsonl').exists());continue
     self.assertEqual(r.returncode,0,r.stdout+r.stderr)
     calls=[json.loads(line) for line in (p/'gatk.calls.jsonl').read_text().splitlines()];m2=next(x for x in calls if 'Mutect2' in x)
     for call in calls:
      if any(step in call for step in ['Mutect2','GetPileupSummaries','FilterMutectCalls']):
       self.assertEqual(call[call.index('-L')+1],'chr1')
     self.assertEqual('-normal' in m2,paired);self.assertEqual(m2.count('-I'),2 if paired else 1)
     self.assertEqual(any('CalculateContamination' in x for x in calls),contamination)
     provenance=json.loads((p/'P1.mutect2/provenance.json').read_text());self.assertEqual(provenance['normal'],'N' if paired else None)
     self.assertEqual((p/'P1.mutect2/P1.filtered.vcf.gz').read_bytes(),b'caller native payload')
 def test_manta_tumor_only_native_output_and_paired_rejection(self):
  for paired in [True,False]:
   with self.subTest(paired=paired),tempfile.TemporaryDirectory() as d:
    p=Path(d);self.setup(p);r=self.invoke(p,'manta',paired)
    if paired:
     self.assertNotEqual(r.returncode,0);self.assertIn('tumor-only',r.stderr);self.assertFalse((p/'manta.calls.json').exists());continue
    self.assertEqual(r.returncode,0,r.stdout+r.stderr)
    name='somaticSV' if paired else 'tumorSV';self.assertEqual((p/f'P1.manta/results/variants/{name}.vcf.gz').read_bytes(),b'native BND payload')
    args=json.loads((p/'manta.calls.json').read_text());self.assertEqual('--normalBam' in args,paired)
    meta=json.loads((p/'P1.manta/provenance.json').read_text());self.assertEqual('not somatic-scored' in meta['output_semantics'],not paired)
 def test_caller_failure_does_not_emit_success_provenance(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);self.setup(p);r=self.invoke(p,'mutect2',False,fail=True);self.assertNotEqual(r.returncode,0);self.assertFalse((p/'P1.mutect2/provenance.json').exists())
 def test_wrong_sample_blocks_caller(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);self.setup(p);self.executable(p/'bin/samtools',"print('@HD\\tSO:coordinate\\n@SQ\\tSN:chr1\\tLN:100\\n@RG\\tID:wrong\\tSM:wrong')\n")
   r=self.invoke(p,'mutect2',False);self.assertNotEqual(r.returncode,0);self.assertIn('sample/reference dictionary mismatch',r.stderr);self.assertFalse((p/'gatk.calls.jsonl').exists())

class SharedPreparation(unittest.TestCase):
 def test_fastq_chunks_and_haplotype_resource_arguments(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'bin').mkdir()
   reads=b'@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nIIII\n'
   for mate in ['R1','R2']:
    with gzip.open(p/(mate+'.fastq.gz'),'wb') as f:f.write(reads)
   config={'reads_per_chunk':1,'compression_cpus':4,'images':{},'graph_gbz':'/fixture/normal graph.gbz','graph_hapl':'/fixture/normal graph.hapl'}
   (p/'config.json').write_text(json.dumps(config))
   scripts={
    'zcat':"import gzip,sys\nsys.stdout.buffer.write(gzip.open(sys.argv[1],'rb').read())\n",
    'pigz':"import gzip,sys\nassert sys.argv[1:]==['-p','2']\nsys.stdout.buffer.write(gzip.compress(sys.stdin.buffer.read()))\n",
    'split':"import sys,subprocess,os\na=sys.argv[1:];n=int(a[a.index('-l')+1]);prefix=a[-1];flt=next(x.split('=',1)[1] for x in a if x.startswith('--filter='));lines=sys.stdin.buffer.readlines()\nfor j,i in enumerate(range(0,len(lines),n)):\n env=dict(os.environ,FILE=prefix+str(j).zfill(3));subprocess.run(['bash','-euo','pipefail','-c',flt],input=b''.join(lines[i:i+n]),env=env,check=True)\n",
    'vg':"import sys,json\nfrom pathlib import Path\nPath('vg.args.json').write_text(json.dumps(sys.argv[1:]))\n"}
   for name,body in scripts.items():
    f=p/'bin'/name;f.write_text('#!'+sys.executable+'\n'+body);f.chmod(0o755)
   env=dict(os.environ,PATH=str(p/'bin')+os.pathsep+os.environ['PATH'])
   base=[sys.executable,str(ROOT/'bin/pan4ngs-stage')]
   r=subprocess.run(base+['prep','--config','config.json','--id','S','--cpus','2','--input-type','fastq','--inputs','R1.fastq.gz','R2.fastq.gz'],cwd=p,env=env,capture_output=True,text=True,timeout=15)
   self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   for mate in ['r1','r2']:
    chunks=sorted((p/'chunks').glob(mate+'.part*.fq.gz'));self.assertEqual(len(chunks),2)
    self.assertEqual(b''.join(gzip.open(f,'rb').read() for f in chunks),reads)
   r=subprocess.run(base+['hap','--config','config.json','--id','N','--cpus','2','--inputs','N.kff'],cwd=p,env=env,capture_output=True,text=True,timeout=10)
   self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   argv=json.loads((p/'vg.args.json').read_text());self.assertIn('/fixture/normal graph.hapl',argv);self.assertEqual(argv[-1],'/fixture/normal graph.gbz')

@unittest.skipUnless(HAVE_PYSAM,'pysam required for real BAM I/O')
class RealBam(unittest.TestCase):
 def test_actual_samtools_preparation_keeps_supplementary_and_marks_duplicates(self):
  import pysam
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'bin').mkdir();c={'somatic_reference_build':'CHM13v2.0','somatic_ref':str(p/'ref.fa'),'path_prefix':'CHM13#0#','chromosomes':['chr1'],'images':{}}
   (p/'config.json').write_text(json.dumps(c));(p/'ref.fa.fai').write_text('chr1\t1000\t0\t1000\t1001\n')
   header={'HD':{'VN':'1.6','SO':'unsorted'},'SQ':[{'SN':'CHM13#0#chr1','LN':1000}],'RG':[{'ID':'old','SM':'old'}]}
   with pysam.AlignmentFile(str(p/'projected_fixture.bam'),'wb',header=header) as bam:
    for qname in ['read1','duplicate']:
     for flag,pos,mate,tlen in [(99,10,100,140),(147,100,10,-140)]:
      a=pysam.AlignedSegment();a.query_name=qname;a.query_sequence='A'*50;a.query_qualities=pysam.qualitystring_to_array('I'*50);a.flag=flag;a.reference_id=0;a.reference_start=pos;a.mapping_quality=60;a.cigarstring='50M';a.next_reference_id=0;a.next_reference_start=mate;a.template_length=tlen;a.set_tag('RG','old');bam.write(a)
    a=pysam.AlignedSegment();a.query_name='read1';a.query_sequence='A'*50;a.query_qualities=pysam.qualitystring_to_array('I'*50);a.flag=2147;a.reference_id=0;a.reference_start=300;a.mapping_quality=30;a.cigarstring='20S30M';a.next_reference_id=0;a.next_reference_start=100;a.set_tag('SA','CHM13#0#chr1,11,+,50M,60,0;');bam.write(a)
   mock_vg=p/'bin/vg';mock_vg.write_text('#!'+sys.executable+'\nimport sys\nfrom pathlib import Path\nif "--help" in sys.argv:print("--supplementary")\nelif "version" in sys.argv:print("MOCK VG (BAM fixture only)")\nelse:sys.stdout.buffer.write(Path("projected_fixture.bam").read_bytes())\n');mock_vg.chmod(0o755)
   samtools=p/'bin/samtools';samtools.write_text('#!'+sys.executable+'\nimport sys,pysam\nif sys.argv[1]=="--version":print("samtools bundled in pysam "+pysam.__version__)\nelse:getattr(pysam.samtools,sys.argv[1])(*sys.argv[2:],catch_stdout=False)\n');samtools.chmod(0o755)
   env=dict(os.environ,PATH=str(p/'bin')+os.pathsep+os.environ['PATH'])
   r=subprocess.run([sys.executable,str(ROOT/'bin/pan4ngs-somatic'),'bam','--id','T','--config','config.json','--cpus','2','--memory-gb','4','--inputs','fixture.gam','fixture.gbz'],cwd=p,env=env,capture_output=True,text=True,timeout=30)
   self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   with pysam.AlignmentFile(str(p/'T.somatic.bam'),'rb') as bam:
    records=list(bam);self.assertEqual(bam.references,('chr1',));self.assertEqual(bam.header.to_dict()['RG'][0]['SM'],'T')
   self.assertEqual(len(records),5);self.assertEqual(sum(r.is_supplementary for r in records),1);self.assertGreaterEqual(sum(r.is_duplicate for r in records),2)
   self.assertTrue(any(r.has_tag('SA') and r.get_tag('SA').startswith('chr1,') for r in records))
   self.assertTrue((p/'T.somatic.bam.bai').is_file())

if __name__=='__main__':unittest.main()
