"""Semantic regression tests: real HTSlib VCF I/O when pysam is installed."""
import gzip,importlib.util,json,os,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
HAVE_PYSAM=importlib.util.find_spec('pysam') is not None

class ReleaseSemantics(unittest.TestCase):
    def stage(self,work,stage,*extra,check=True):
        env=dict(os.environ,PATH=str(work/'bin')+os.pathsep+os.environ['PATH'])
        r=subprocess.run([sys.executable,str(ROOT/'bin/pan4ngs-stage'),stage,'--config','config.json','--id','S1',*extra],cwd=work,env=env,text=True,capture_output=True,timeout=15)
        if check:self.assertEqual(r.returncode,0,r.stdout+r.stderr)
        return r
    def setup_dir(self,path,chromosomes=None):
        (path/'bin').mkdir()
        (path/'config.json').write_text(json.dumps({'chromosomes':chromosomes or ['chr1','chrX','chrY'],'images':{},'path_prefix':'CHM13#0#'}))
    def executable(self,path,body):
        path.write_text('#!'+sys.executable+'\n'+body);path.chmod(0o755)
    def test_missing_contig_fails_before_concat(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.setup_dir(p,['chr1','chr2','chrX']);(p/'S1.sex').write_text('female')
            for c in ['chr1','chrX']:(p/f'S1.{c}.giraffe_dv.vcf.gz').write_text('synthetic placeholder')
            r=self.stage(p,'postprocess','--inputs','S1.sex','S1.chr1.giraffe_dv.vcf.gz','S1.chrX.giraffe_dv.vcf.gz',check=False)
            self.assertNotEqual(r.returncode,0);self.assertIn("missing=['chr2']",r.stderr);self.assertFalse((p/'S1.WGS.final.vcf.gz').exists())
    def test_duplicate_contig_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.setup_dir(p,['chr1']);(p/'S1.sex').write_text('female');(p/'S1.chr1.giraffe_dv.vcf.gz').write_text('fixture')
            r=self.stage(p,'postprocess','--inputs','S1.sex','S1.chr1.giraffe_dv.vcf.gz','S1.chr1.giraffe_dv.vcf.gz',check=False)
            self.assertNotEqual(r.returncode,0);self.assertIn('Duplicate chromosome',r.stderr)
    def test_unknown_sex_fails_and_override_is_recorded(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.setup_dir(p)
            self.executable(p/'bin/samtools',"print('CHM13#0#chrX\\t1000\\t0\\t0');print('CHM13#0#chrY\\t1000\\t0\\t0')\n")
            r=self.stage(p,'sex','--inputs','input.bam',check=False)
            self.assertNotEqual(r.returncode,0);self.assertFalse((p/'S1.sex').exists());self.assertEqual(json.loads((p/'S1.sex.json').read_text())['selected_sex'],'unknown')
            self.stage(p,'sex','--sex','male','--inputs','input.bam')
            qc=json.loads((p/'S1.sex.json').read_text());self.assertEqual(qc['requested_sex'],'male');self.assertEqual(qc['inferred_sex'],'unknown');self.assertEqual((p/'S1.sex').read_text().strip(),'male')
    def test_kmc_memory_mismatch_fails_before_tool(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.setup_dir(p);(p/'config.json').write_text(json.dumps({'kmc_ram':64,'images':{}}))
            r=self.stage(p,'kmc','--memory-gb','32','--inputs','r1','r2',check=False)
            self.assertNotEqual(r.returncode,0);self.assertIn('kmc_ram must leave',r.stderr)
    def test_zero_read_chromosome_fails(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.setup_dir(p);c=json.loads((p/'config.json').read_text());c['ref']='reference.fa';(p/'config.json').write_text(json.dumps(c))
            self.executable(p/'bin/samtools',"import sys\nfrom pathlib import Path\na=sys.argv[1:]\nif '-c' in a:print('0')\nelif '-o' in a:Path(a[a.index('-o')+1]).write_text('bam fixture')\n")
            r=self.stage(p,'split_left','--chr','chr2','--inputs','input.bam',check=False)
            self.assertNotEqual(r.returncode,0);self.assertIn('No mapped reads for expected chromosome chr2',r.stderr)
    @unittest.skipUnless(HAVE_PYSAM,'install requirements-test.txt for real HTSlib tests')
    def test_real_vcf_concat_preserves_PAR_multiallelic_phased_and_FORMAT(self):
        import pysam
        import pysam.bcftools
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.setup_dir(p)
            self.executable(p/'bin/bcftools',"import sys,pysam.bcftools\ngetattr(pysam.bcftools,sys.argv[1])(*sys.argv[2:],catch_stdout=False)\n")
            self.executable(p/'bin/tabix',"import sys,pysam\npysam.tabix_index(sys.argv[-1],preset='vcf',force=True)\n")
            (p/'S1.sex').write_text('male')
            header='##fileformat=VCFv4.2\n'+''.join(f'##contig=<ID={c},length=1000>\n' for c in ['chr1','chrX','chrY'])+'##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihood">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
            rows={'chr1':['chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:20'],
                  'chrX':['chrX\t5\tPAR_fixture\tA\tC\t50\tPASS\t.\tDP:GT:AD:PL\t20:0/1:10,10:20,0,20',
                          'chrX\t50\tmultiallelic_fixture\tA\tC,G\t50\tPASS\t.\tGT:AD:DP:PL\t2/2:0,0,20:20:50,40,30,20,10,0',
                          'chrX\t60\tphased_fixture\tA\tC\t50\tPASS\t.\tGT:DP\t1|1:20'],
                  'chrY':['chrY\t10\t.\tA\tC\t50\tPASS\t.\tGT:DP\t1/1:20']}
            names=[]
            for chrom,records in rows.items():
                raw=p/f'{chrom}.vcf';raw.write_text(header+'\n'.join(records)+'\n');name=f'S1.{chrom}.giraffe_dv.vcf.gz';pysam.tabix_compress(str(raw),str(p/name),force=True);pysam.tabix_index(str(p/name),preset='vcf',force=True);names.append(name)
            self.stage(p,'postprocess','--inputs','S1.sex',*names)
            with gzip.open(p/'S1.WGS.final.vcf.gz','rt') as f:actual=[line.strip() for line in f if not line.startswith('#')]
            self.assertEqual(actual,[record for records in rows.values() for record in records])
            self.assertTrue((p/'S1.WGS.final.vcf.gz.tbi').is_file());self.assertEqual(json.loads((p/'S1.completeness.json').read_text())['status'],'complete')
            with pysam.VariantFile(str(p/'S1.WGS.final.vcf.gz')) as variants:self.assertEqual(len(list(variants)),5)

if __name__=='__main__':unittest.main()
