import importlib.util,importlib.machinery,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
loader=importlib.machinery.SourceFileLoader('panel_stage',str(ROOT/'bin/pan4ngs-stage'));spec=importlib.util.spec_from_loader('panel_stage',loader);stage=importlib.util.module_from_spec(spec);loader.exec_module(stage)
HEADER='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tpanel_sample\n'
class Panel(unittest.TestCase):
    def run_panel(self,rows):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'panel.vcf';p.write_text(HEADER+'\n'.join(rows)+'\n');return stage.inspect_panel(p)
    def test_counts_and_scope(self):
        r=self.run_panel(['chr1\t1\t.\tA\tC,G\t.\tPASS\t.\tGT\t1|2','chrX\t5\t.\tA\tC\t.\tPASS\t.\tGT\t0|1'])
        self.assertEqual(r['alternate_alleles'],3);self.assertEqual(r['records'],2);self.assertEqual(r['unvalidated_ploidy_contigs'],['chrX'])
    def test_symbolic_unphased_and_overlapping_rejected(self):
        for rows in [ ['chr1\t1\t.\tA\t<DUP>\t.\tPASS\t.\tGT\t0|1'],['chr1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0/1'],['chr1\t1\t.\tAAA\tA\t.\tPASS\t.\tGT\t0|1','chr1\t2\t.\tA\tC\t.\tPASS\t.\tGT\t0|1'] ]:
            with self.subTest(rows=rows),self.assertRaises(ValueError):self.run_panel(rows)
    def test_noncontiguous_contig_blocks_rejected(self):
        with self.assertRaises(ValueError):
            self.run_panel([f'{chrom}\t{pos}\t.\tA\tC\t.\tPASS\t.\tGT\t0|1' for chrom,pos in [('chr1',1),('chr2',2),('chr1',3)]])
if __name__=='__main__':unittest.main()
