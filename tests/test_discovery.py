"""Caller boundary tests: actual HTSlib BAMs, mock discovery tools, no accuracy claims."""
import importlib.machinery,importlib.util,json,os,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
loader=importlib.machinery.SourceFileLoader('discovery',str(ROOT/'bin/pan4ngs-discovery'))
spec=importlib.util.spec_from_loader('discovery',loader);mod=importlib.util.module_from_spec(spec);loader.exec_module(mod)
try:import pysam
except ImportError:pysam=None

@unittest.skipIf(pysam is None,'Install requirements-test.txt for real HTSlib checks')
class Discovery(unittest.TestCase):
 def executable(self,path,code):path.write_text('#!'+sys.executable+'\n'+code);path.chmod(0o755)
 def fixture(self,p):
  (p/'bin').mkdir();ref=p/'ref.fa';ref.write_text(''.join('>'+c+'\n'+'A'*1000+'\n' for c in ['chr1','chrX','chrY']));pysam.faidx(str(ref))
  cat=p/'catalog.json';cat.write_text(json.dumps([{'LocusId':'test','LocusStructure':'(A)*','ReferenceRegion':'chrX:10-20','VariantType':'Repeat'}]))
  meta=p/'catalog.metadata.json';meta.write_text(json.dumps({'reference_build':'CHM13v2.0','source':'synthetic test only','version':'fixture','reference_sha256':mod.sha256(ref),'catalog_sha256':mod.sha256(cat)}))
  c={'germline_ref':str(ref),'germline_reference_build':'CHM13v2.0','chromosomes':['chr1','chrX','chrY'],'path_prefix':'CHM13#0#','images':{},'cnv_bin_size':100,'cnv_chromosomes':['chr1'],'str_catalog':str(cat),'str_catalog_metadata':str(meta)}
  (p/'config.json').write_text(json.dumps(c))
  header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':x,'LN':1000} for x in c['chromosomes']],'RG':[{'ID':'S','SM':'S'}]}
  with pysam.AlignmentFile(str(p/'S.germline.bam'),'wb',header=header) as out:
   for tid in range(3):
    for flag in ([0,256,512,1024,2048] if tid==0 else [0]):
     r=pysam.AlignedSegment();r.query_name=f'r{tid}_{flag}';r.flag=flag;r.reference_id=tid;r.reference_start=10;r.mapping_quality=60;r.cigarstring='10M';r.query_sequence='A'*10;r.query_qualities=pysam.qualitystring_to_array('I'*10);r.set_tag('RG','S');out.write(r)
  pysam.index(str(p/'S.germline.bam'))
  self.executable(p/'bin/samtools', '''import pysam,sys
if sys.argv[1]=='--version':print('samtools '+pysam.__samtools_version__);sys.exit(0)
try:
 result=getattr(pysam.samtools,sys.argv[1])(*sys.argv[2:],catch_stdout='-o' not in sys.argv)
 if result:
  if isinstance(result,bytes):sys.stdout.buffer.write(result)
  else:sys.stdout.write(result)
except Exception as e:print(e,file=sys.stderr);sys.exit(3)
''')
  self.executable(p/'bin/configManta.py', '''import sys,json,os
from pathlib import Path
args=sys.argv[1:]
if '--version' in args:print('MOCK Manta 1.6.0');sys.exit(0)
if os.getenv('FAIL_CALLER'):sys.exit(17)
assert '--bam' in args and '--tumorBam' not in args and '--normalBam' not in args
Path('manta.args.json').write_text(json.dumps(args));out=Path(args[args.index('--runDir')+1]);out.mkdir()
f=out/'runWorkflow.py';f.write_text('#!'+sys.executable+'\\nimport sys\\nfrom pathlib import Path\\nassert sys.argv[1:]==["-m","local","-j","3","-g","8"]\\np=Path(__file__).parent/"results/variants";p.mkdir(parents=True)\\n(p/"diploidSV.vcf.gz").write_bytes(b"native BND and FILTER payload")\\n(p/"diploidSV.vcf.gz.tbi").write_text("index")\\n');f.chmod(0o755)
''')
  self.executable(p/'bin/cnvnator', '''import sys,json,pysam,os
from pathlib import Path
args=sys.argv[1:]
if not args:print('CNVnator v0.4.1 MOCK');sys.exit(0)
if os.getenv('FAIL_CALLER'):sys.exit(17)
with open('cnv.args.jsonl','a') as f:f.write(json.dumps(args)+'\\n')
assert os.environ['OMP_NUM_THREADS']=='3'
assert args[args.index('-chrom')+1]=='chr1' and '-ngc' not in args
if '-tree' in args:
 with pysam.AlignmentFile(args[args.index('-tree')+1]) as bam:
  flags=[r.flag for r in bam.fetch(until_eof=True)]
 assert flags==[0,0,0],flags
 Path(args[args.index('-root')+1]).write_text('native ROOT fixture')
else:
 assert any(args[args.index(flag)+1]=='100' for flag in ['-his','-stat','-partition','-call'] if flag in args)
if '-his' in args:assert '-fasta' in args
if '-call' in args and not os.getenv('ZERO_CALLS'):print('deletion chr1:1-100 100 0.5 1e-5 1e-5 1e-5 1e-5 0')
''')
  self.executable(p/'bin/ExpansionHunter', '''import sys,json,os
from pathlib import Path
args=sys.argv[1:]
if '--version' in args:print('MOCK ExpansionHunter v5.0.0');sys.exit(0)
if os.getenv('FAIL_CALLER'):sys.exit(17)
assert args[args.index('--threads')+1]=='3'
assert args[args.index('--sex')+1] in ['male','female']
Path('eh.args.json').write_text(json.dumps(args));prefix=args[args.index('--output-prefix')+1]
Path(prefix+'.vcf').write_bytes(b'native repeat-length GT and REPCI')
Path(prefix+'.json').write_text('{"MOCK":true}')
''')
  return c
 def invoke(self,p,stage,sex='auto',**extra):
  env=dict(os.environ,PATH=str(p/'bin')+os.pathsep+os.environ['PATH'],**extra)
  return subprocess.run([str(ROOT/'bin/pan4ngs-discovery'),stage,'--config','config.json','--id','S','--sex',sex,'--cpus','3','--memory-gb','8','--inputs','S.germline.bam','S.germline.bam.bai'],cwd=p,env=env,text=True,capture_output=True,timeout=30)
 def test_germline_bam_adapter_with_real_htslib(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);self.fixture(p)
   self.executable(p/'bin/vg', """import sys
from pathlib import Path
if '--help' in sys.argv:print('--supplementary');sys.exit(0)
if sys.argv[1]=='version':print('MOCK vg');sys.exit(0)
sys.stdout.buffer.write(Path('S.germline.bam').read_bytes())
""")
   (p/'reads.gam').write_text('mock');(p/'graph.gbz').write_text('mock')
   env=dict(os.environ,PATH=str(p/'bin')+os.pathsep+os.environ['PATH'])
   r=subprocess.run([str(ROOT/'bin/pan4ngs-discovery'),'bam','--config','config.json','--id','S','--cpus','3','--memory-gb','8','--inputs','reads.gam','graph.gbz'],cwd=p,env=env,capture_output=True,text=True)
   self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   with pysam.AlignmentFile(str(p/'S.germline.bam')) as bam:
    records=list(bam.fetch(until_eof=True));self.assertTrue(any(r.is_supplementary for r in records))
    self.assertEqual(bam.header.to_dict()['RG'][0]['SM'],'S')
   prov=json.loads((p/'S.alignment.json').read_text());self.assertEqual(prov['analysis_type'],'germline')
 def test_manta_germline_mode_native_output(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);self.fixture(p);r=self.invoke(p,'sv_calling');self.assertEqual(r.returncode,0,r.stdout+r.stderr)
   self.assertEqual((p/'S.sv_calling/results/variants/diploidSV.vcf.gz').read_bytes(),b'native BND and FILTER payload')
 def test_cnv_primary_depth_gc_bin_and_zero_calls(self):
  for zero in ['', '1']:
   with self.subTest(zero=zero),tempfile.TemporaryDirectory() as d:
    p=Path(d);self.fixture(p);r=self.invoke(p,'cnv',ZERO_CALLS=zero);self.assertEqual(r.returncode,0,r.stdout+r.stderr)
    args=[json.loads(x) for x in (p/'cnv.args.jsonl').read_text().splitlines()]
    self.assertEqual([next(x for x in ['-tree','-his','-stat','-partition','-call'] if x in a) for a in args],['-tree','-his','-stat','-partition','-call'])
    self.assertEqual((p/'S.cnv/S.cnvnator.calls.txt').stat().st_size==0,bool(zero))
    self.assertFalse((p/'S.cnv/depth_input.bam').exists())
 def test_repeat_sex_inference_override_native_results(self):
  for request,expected in [('auto','male'),('female','female')]:
   with self.subTest(request=request),tempfile.TemporaryDirectory() as d:
    p=Path(d);self.fixture(p);r=self.invoke(p,'str',request);self.assertEqual(r.returncode,0,r.stdout+r.stderr)
    args=json.loads((p/'eh.args.json').read_text());self.assertEqual(args[args.index('--sex')+1],expected)
    self.assertEqual((p/'S.str/S.vcf').read_bytes(),b'native repeat-length GT and REPCI')
    qc=json.loads((p/'S.str/S.sex.json').read_text());self.assertEqual(qc['requested_sex'],request)
 def test_reference_catalog_checksum_and_bounds_rejected(self):
  for change in ['checksum','build','bounds']:
   with self.subTest(change=change),tempfile.TemporaryDirectory() as d:
    p=Path(d);c=self.fixture(p);m=json.loads((p/'catalog.metadata.json').read_text())
    if change=='checksum':m['catalog_sha256']='0'*64
    if change=='build':m['reference_build']='GRCh38'
    if change=='bounds':
     (p/'catalog.json').write_text(json.dumps([{'LocusId':'bad','LocusStructure':'(A)*','ReferenceRegion':'chrX:10-2000','VariantType':'Repeat'}]));m['catalog_sha256']=mod.sha256(p/'catalog.json')
    (p/'catalog.metadata.json').write_text(json.dumps(m))
    r=self.invoke(p,'str');self.assertNotEqual(r.returncode,0);self.assertFalse((p/'eh.args.json').exists())
 def test_cnv_rejects_sex_chromosome_and_invalid_bins(self):
  with tempfile.TemporaryDirectory() as d:
   c=self.fixture(Path(d))
   for key,val in [('cnv_bin_size',0),('cnv_bin_size',True),('cnv_chromosomes',['chrX'])]:
    bad=dict(c);bad[key]=val
    with self.assertRaises(ValueError):mod.validate_config(bad,'cnv')
 def test_real_caller_failures_propagate(self):
  for stage in ['sv_calling','cnv','str']:
   with self.subTest(stage=stage),tempfile.TemporaryDirectory() as d:
    p=Path(d);self.fixture(p);r=self.invoke(p,stage,FAIL_CALLER='1');self.assertNotEqual(r.returncode,0,r.stdout+r.stderr)
    self.assertFalse((p/('S.'+stage)/'provenance.json').exists())

if __name__=='__main__':unittest.main()
