import json,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

class Preflight(unittest.TestCase):
    def fixture(self,p):
        config={'autosomes':['chr1'],'path_prefix':'CHM13#0#','exclude_graph_sample':'GRCh38','expansion_bases':160,'chromosomes':['chr1','chrX'],'reads_per_chunk':10,'kmer_length':29,'kmc_ram':64,'images':{}}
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
    def test_inconsistent_routing_or_invalid_numeric_settings_block_lock(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);config=self.fixture(p)
            for key,value in [('chromosomes',['chr1','chr1','chrX']),('autosomes',['chrX']),('reads_per_chunk',0.5),('kmer_length',True),('expansion_bases',-1)]:
                with self.subTest(key=key):
                    (p/'config.json').write_text(json.dumps(dict(config,**{key:value})))
                    self.assertNotEqual(self.run_check(p).returncode,0)
                    self.assertEqual(json.loads((p/'out.json').read_text())['status'],'incomplete')
    def test_native_gatk3_lock_and_image_conflict(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder); config=self.fixture(p)
            for k in ('gatk3_jar','gatk3_java'):
                (p/k).write_text('fixture')
                config[k]=str(p/k)
            (p/'config.json').write_text(json.dumps(config))
            r=self.run_check(p)
            self.assertEqual(r.returncode,0,r.stderr)
            roles={x['role'] for x in json.loads((p/'out.json').read_text())['assets']}
            self.assertTrue({'gatk3_jar','gatk3_java'}<=roles)
            config['images']={'gatk3':config['gatk3_jar']}
            (p/'config.json').write_text(json.dumps(config))
            r=self.run_check(p)
            self.assertNotEqual(r.returncode,0)
            self.assertIn('Choose either images.gatk3',r.stderr)

    def test_preserve_verified_lock(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.fixture(p);self.assertEqual(self.run_check(p).returncode,0)
            old=(p/'out.json').read_bytes();(p/'graph_gbz').write_text('changed')
            self.assertNotEqual(self.run_check(p,'--verify-lock',str(p/'out.json')).returncode,0)
            self.assertEqual(old,(p/'out.json').read_bytes())
class SomaticPreflight(unittest.TestCase):
    def test_somatic_inventory_excludes_germline_tools_and_tracks_optional_vcf_index(self):
        import importlib.machinery,importlib.util
        loader=importlib.machinery.SourceFileLoader('preflight',str(ROOT/'bin/pan4ngs-preflight'))
        spec=importlib.util.spec_from_loader('preflight',loader);m=importlib.util.module_from_spec(spec);loader.exec_module(m)
        c={'ref':'/ref.fa','ref_clean':'/clean.fa','graph_gbz':'/graph.gbz','graph_hapl':'/graph.hapl','somatic_ref':'/chm13.fa','somatic_pon':'/pon.vcf.gz','images':{'gatk4':'/gatk4.sif','gatk3':'/gatk3.sif','manta':'/manta.sif','deepvariant':'/dv.sif'}}
        inv=m.inventory(c,'snv_indel','somatic')
        self.assertEqual(inv['somatic_ref_dict'],'/chm13.dict');self.assertEqual(inv['somatic_pon_tbi'],'/pon.vcf.gz.tbi')
        self.assertIn('image:gatk4',inv)
        for key in ['ref_clean','par_bed','image:gatk3','image:deepvariant','image:manta']:self.assertNotIn(key,inv)
        sv=m.inventory(c,'sv','somatic');self.assertIn('image:manta',sv);self.assertNotIn('image:gatk4',sv);self.assertNotIn('somatic_pon',sv)


class DiscoveryPreflight(unittest.TestCase):
    def test_discovery_inventory_requires_only_selected_resources(self):
        import importlib.machinery,importlib.util
        loader=importlib.machinery.SourceFileLoader('preflight_discovery',str(ROOT/'bin/pan4ngs-preflight'))
        spec=importlib.util.spec_from_loader('preflight_discovery',loader);m=importlib.util.module_from_spec(spec);loader.exec_module(m)
        c={'ref':'/ref.fa','graph_gbz':'/g.gbz','graph_hapl':'/g.hapl','germline_ref':'/exact.fa','str_catalog':'/str.json','str_catalog_metadata':'/meta.json','images':{'manta':'/manta.sif','cnvnator':'/cnv.sif','expansionhunter':'/eh.sif','deepvariant':'/dv.sif'}}
        inv=m.inventory(c,'sv_calling');self.assertEqual(inv['germline_ref_fai'],'/exact.fa.fai');self.assertIn('image:manta',inv)
        for key in ['str_catalog','image:cnvnator','image:expansionhunter','image:deepvariant','ref_clean']:self.assertNotIn(key,inv)
        all_branches=m.inventory(c,'discovery')
        for key in ['str_catalog','str_catalog_metadata','image:manta','image:cnvnator','image:expansionhunter']:self.assertIn(key,all_branches)

if __name__=='__main__':unittest.main()
