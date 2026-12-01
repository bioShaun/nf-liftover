import gzip
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


FINALIZE = Path(__file__).resolve().parents[1] / 'bin/finalize_liftover_vcf.sh'
HEADER = ('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=700000000>\n'
          '##INFO=<ID=PR,Number=0,Type=Flag,Description="Provisional">\n'
          '##INFO=<ID=FAILED_REASON,Number=1,Type=String,Description="Reason">\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')


@unittest.skipUnless(shutil.which('bcftools') and shutil.which('tabix'), 'requires htslib and bcftools')
class TestFinalizeVCF(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def finalize(self, reasons):
        rows = [f'chr1\t{600000001+i}\t.\tA\tC\t.\t.\t{reason}\n' for i, reason in enumerate(reasons)]
        for name, records in [('success', []), ('rejected', rows)]:
            with gzip.open(self.root / f'{name}.vcf.gz', 'wt') as f:
                f.write(HEADER + ''.join(records))
        (self.root / 'original.vcf').write_text(HEADER + ''.join(row.rsplit('\t', 1)[0] + '\tPR\n' for row in rows))
        (self.root / 'source.fai').write_text('chr1\t700000000\n')
        (self.root / 'target.fai').write_text('chr1\t10000\n')
        return subprocess.run([FINALIZE, 'success.vcf.gz', 'rejected.vcf.gz', 'original.vcf', 'source.fai', 'target.fai'],
                              cwd=self.root, text=True, capture_output=True)

    def test_repair_and_query_beyond_tbi_limit(self):
        proc = self.finalize(['PRFAILED_REASON=NO_CHAIN', 'PR;FAILED_REASON=MULTIMAP'])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn('lifted=0 rejected=2', proc.stdout)
        self.assertTrue((self.root / 'out/success.vcf.gz.tbi').is_file())
        self.assertTrue((self.root / 'out/rejected.vcf.gz.csi').is_file())
        info = subprocess.check_output(['bcftools', 'query', '-r', 'chr1:600000001-600000002', '-f', '%INFO\n',
                                        'out/rejected.vcf.gz'], cwd=self.root, text=True)
        self.assertEqual(info.splitlines(), ['PR;FAILED_REASON=NO_CHAIN', 'PR;FAILED_REASON=MULTIMAP'])

    def test_unknown_concatenation_blocks_publication(self):
        proc = self.finalize(['XXFAILED_REASON=NO_CHAIN'])
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn('malformed FAILED_REASON', proc.stderr)
