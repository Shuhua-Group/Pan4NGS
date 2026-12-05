import json,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

class Preflight(unittest.TestCase):
    def fixture(self,p):
        config={'chromosomes':['chr1','chrX'],'reads_per_chunk':10,'kmer_length':29,'kmc_ram':64,'images':{}}
        for key in ['ref','ref_clean','graph_gbz','graph_hapl','par_bed']:
            config[key]=str(p/key);(p/key).write_text('fixture\n')
        for key in ['ref','ref_clean']:(p/(key+'.fai')).write_text('chr1\t100\t0\t100\t101\nchrX\t100\t0\t100\t101\n')
        (p/'ref.dict').write_text('dictionary fixture');(p/'par_bed').write_text('chrX\t0\t10\n')
        # Path.with_suffix for a suffixless ref path creates ref.dict.
        (p/'config.json').write_text(json.dumps(config));return config
    def run_check(self,p,*args):
        return subprocess.run([sys.executable,str(ROOT/'bin/pan4ngs-preflight'),'--resources',str(p/'config.json'),'--variant-type','snv_indel','--output',str(p/'out.json'),*args],text=True,capture_output=True)
    def test_lock_detects_changed_resource(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.fixture(p);r=self.run_check(p);self.assertEqual(r.returncode,0,r.stderr)
            lock=p/'approved.json';lock.write_bytes((p/'out.json').read_bytes());(p/'graph_gbz').write_text('changed')
            r=self.run_check(p,'--verify-lock',str(lock));self.assertNotEqual(r.returncode,0);self.assertIn('checksums differ',r.stderr)
    def test_bad_PAR_fails(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.fixture(p);(p/'par_bed').write_text('chrX\t0\t101\n');r=self.run_check(p);self.assertNotEqual(r.returncode,0);self.assertIn('Invalid PAR',r.stderr)
    def test_missing_asset_is_not_ready(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.fixture(p);(p/'graph_hapl').unlink();r=self.run_check(p);self.assertNotEqual(r.returncode,0);self.assertEqual(json.loads((p/'out.json').read_text())['status'],'incomplete')
if __name__=='__main__':unittest.main()
