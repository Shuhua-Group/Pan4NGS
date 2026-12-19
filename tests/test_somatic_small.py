"""Source-aligned tumor-only routing/BAM operations; callers and left-align are mocked."""
import json,os,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
try:import pysam,pysam.bcftools
except ImportError:pysam=None

@unittest.skipIf(pysam is None,'Install requirements-test.txt')
class SomaticSmall(unittest.TestCase):
 def executable(self,p,s):p.write_text('#!'+sys.executable+'\n'+s);p.chmod(0o755)
 def fixture(self,p):
  (p/'bin').mkdir();(p/'ref.fa').write_text(''.join('>'+c+'\n'+'A'*1000+'\n' for c in ['chr1','chr2','chrY']));pysam.faidx(str(p/'ref.fa'))
  c={'somatic_ref':str(p/'ref.fa'),'somatic_reference_build':'CHM13v2.0','path_prefix':'CHM13#0#','chromosomes':['chr1','chr2','chrY'],'images':{}}
  (p/'config.json').write_text(json.dumps(c))
  header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'CHM13#0#'+x,'LN':1000} for x in c['chromosomes']],'RG':[{'ID':'S','SM':'S'}]}
  with pysam.AlignmentFile(str(p/'projected.bam'),'wb',header=header) as out:
   for tid in [0,1]:
    r=pysam.AlignedSegment();r.query_name='original_CHM13#0#name';r.query_sequence='A'*10;r.query_qualities=pysam.qualitystring_to_array('I'*10);r.flag=0;r.reference_id=tid;r.reference_start=100;r.cigarstring='10M';r.mapping_quality=60;r.set_tag('RG','S');out.write(r)
  pysam.index(str(p/'projected.bam'))
  self.executable(p/'bin/samtools', '''import sys,pysam
if sys.argv[1]=='--version':print(pysam.__samtools_version__)
else:
 result=getattr(pysam.samtools,sys.argv[1])(*sys.argv[2:],catch_stdout='-o' not in sys.argv)
 if result:
  if isinstance(result,bytes):sys.stdout.buffer.write(result)
  else:sys.stdout.write(result)
''')
  self.executable(p/'bin/bamleftalign', '''import sys,json
from pathlib import Path
assert '--fasta-reference' in sys.argv and '--compressed' in sys.argv
Path('leftalign.args.json').write_text(json.dumps(sys.argv[1:]))
sys.stdout.buffer.write(sys.stdin.buffer.read())
''')
  self.executable(p/'bin/gatk', '''import sys,json,shutil,pysam,os
from pathlib import Path
args=sys.argv[1:]
if '--version' in args:print('MOCK GATK');sys.exit(0)
if os.getenv('FAIL_MARKDUP'):sys.exit(17)
assert args[2]=='MarkDuplicates' and args[args.index('--REMOVE_DUPLICATES')+1]=='false' and args[args.index('--CREATE_INDEX')+1]=='true'
Path('markdup.args.json').write_text(json.dumps(args));out=args[args.index('-O')+1]
shutil.copyfile(args[args.index('-I')+1],out);pysam.index(out)
Path(out+'.bai').rename(Path(out).with_suffix('.bai'))
Path(args[args.index('-M')+1]).write_text('MOCK metrics')
''')
  self.executable(p/'bin/bcftools', '''import sys,pysam.bcftools
getattr(pysam.bcftools,sys.argv[1])(*sys.argv[2:],catch_stdout=False)
''')
  return c
 def run_stage(self,p,stage,inputs,chrom='',**extra):
  return subprocess.run([str(ROOT/'bin/pan4ngs-somatic-small'),stage,'--config','config.json','--id','S' if stage!='gather' else 'CASE','--chr',chrom,'--cpus','2','--memory-gb','4','--inputs',*inputs],cwd=p,env=dict(os.environ,PATH=str(p/'bin')+os.pathsep+os.environ['PATH'],**extra),capture_output=True,text=True,timeout=30)
 def test_left_then_gatk_markdup_and_explicit_zero_reads(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);self.fixture(p)
   for chrom in ['chr1','chrY']:
    r=self.run_stage(p,'left',['projected.bam','projected.bam.bai'],chrom);self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   meta=json.loads((p/'S.chrY.left/status.json').read_text());self.assertEqual(meta['status'],'zero_reads_skipped')
   self.assertFalse((p/'S.chrY.left/S.chrY.left.bam').exists())
   with pysam.AlignmentFile(str(p/'S.chr1.left/S.chr1.left.bam')) as bam:
    r=next(bam);self.assertEqual(r.reference_name,'chr1');self.assertEqual(r.query_name,'original_CHM13#0#name')
   r=self.run_stage(p,'markdup',['S.chr1.left'],'chr1');self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   self.assertTrue((p/'S.chr1.dedup.bam.bai').is_file());self.assertFalse((p/'S.chr1.dedup.bai').exists())
   r=self.run_stage(p,'markdup',['S.chrY.left'],'chrY');self.assertNotEqual(r.returncode,0)
 def calls(self,p):
  dirs=[]
  for chrom in ['chr1','chr2','chrY']:
   f=p/('S.'+chrom+'.left');f.mkdir();(f/'status.json').write_text(json.dumps({'sample':'S','chromosome':chrom,'status':'zero_reads_skipped' if chrom=='chrY' else 'ready'}));dirs.append(f.name)
   if chrom=='chrY':continue
   f=p/('CASE.'+chrom+'.mutect2');f.mkdir();(f/'provenance.json').write_text(json.dumps({'case':'CASE.'+chrom,'tumor':'S','region':chrom,'mode':'tumor_only'}));dirs.append(f.name)
   v=f/('CASE.'+chrom+'.filtered.vcf')
   v.write_text('##fileformat=VCFv4.2\n'+''.join('##contig=<ID='+c+',length=1000>\n' for c in ['chr1','chr2','chrY'])+'##FILTER=<ID=artifact,Description="fixture">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'+chrom+'\t101\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n'+chrom+'\t105\t.\tA\tG\t.\tartifact\t.\tGT\t0/1\n')
   pysam.tabix_compress(str(v),str(v)+'.gz',force=True);pysam.tabix_index(str(v)+'.gz',preset='vcf',force=True);v.unlink()
  return dirs
 def test_gather_preserves_native_filtered_and_source_final_selection(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);self.fixture(p);dirs=self.calls(p);r=self.run_stage(p,'gather',dirs);self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   all_records=list(pysam.VariantFile(str(p/'CASE.somatic/CASE.somatic.filtered.vcf.gz')));final=list(pysam.VariantFile(str(p/'CASE.somatic/CASE.somatic.final.vcf.gz')))
   self.assertEqual(len(all_records),4);self.assertEqual(len(final),2);self.assertTrue(all(tuple(r.samples['S']['GT'])==(0,1) for r in final))
   ledger=json.loads((p/'CASE.somatic/chromosome_status.json').read_text());self.assertEqual(ledger['zero_read_chromosomes'],['chrY'])
 def test_gather_rejects_cross_sample_calls(self):
  for source in ['ledger','provenance']:
   with self.subTest(source=source),tempfile.TemporaryDirectory() as d:
    p=Path(d);self.fixture(p);dirs=self.calls(p)
    for f in (p.glob('*.left/status.json') if source=='ledger' else p.glob('*.mutect2/provenance.json')):
     meta=json.loads(f.read_text());meta['sample' if source=='ledger' else 'tumor']='other';f.write_text(json.dumps(meta))
    r=self.run_stage(p,'gather',dirs)
    self.assertNotEqual(r.returncode,0);self.assertFalse((p/'CASE.somatic').exists())
 def test_gather_missing_call_duplicate_status_and_markdup_failure_fail(self):
  for failure in ['missing_call','duplicate_status']:
   with self.subTest(failure=failure),tempfile.TemporaryDirectory() as d:
    p=Path(d);self.fixture(p);dirs=self.calls(p)
    if failure=='missing_call':dirs.remove('CASE.chr2.mutect2')
    else:dirs.append('S.chr1.left')
    r=self.run_stage(p,'gather',dirs);self.assertNotEqual(r.returncode,0);self.assertFalse((p/'CASE.somatic').exists())
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);self.fixture(p);r=self.run_stage(p,'left',['projected.bam','projected.bam.bai'],'chr1');self.assertEqual(r.returncode,0,r.stderr)
   r=self.run_stage(p,'markdup',['S.chr1.left'],'chr1',FAIL_MARKDUP='1');self.assertNotEqual(r.returncode,0);self.assertFalse((p/'S.chr1.markdup.json').exists())

if __name__=='__main__':unittest.main()
