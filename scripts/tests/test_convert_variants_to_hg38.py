import csv
import gzip
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / 'post_processing'
sys.path.insert(0, str(SCRIPTS))
from convert_variants_to_hg38 import (ADDED_FIELDS, Failure, REQUIRED_COLUMNS, Record, Table, check_failures, convert_row,
                                      genome_change, maf_coordinates, reverse_complement, same_variant)


class ConversionRulesTest(unittest.TestCase):
    def test_vcf_alleles_become_maf_columns(self):
        for ref, alt, expected in (('A', 'G', (100, 100, 'A', 'G', 'SNP')), ('AC', 'GT', (100, 101, 'AC', 'GT', 'DNP')),
                                   ('ACG', 'A', (101, 102, 'CG', '-', 'DEL')), ('A', 'ATT', (100, 101, '-', 'TT', 'INS'))):
            self.assertEqual(maf_coordinates(Record('chr1', 100, 'k', ref, alt)), expected)
        with self.assertRaises(Failure):
            maf_coordinates(Record('chr1', 100, 'k', 'ACG', 'TT'))
        self.assertEqual(genome_change('chr1', 100, 101, '-', 'TT', 'INS'), 'g.chr1:100_101insTT')
        self.assertEqual(genome_change('chr1', 101, 101, 'C', '-', 'DEL'), 'g.chr1:101delC')

    def test_a_changed_allele_is_not_the_same_variant(self):
        def same(a, b): return same_variant(Record('chr1', 1, 'k', *a), Record('chr1', 9, 'k', *b))
        self.assertTrue(same(('A', 'G'), ('A', 'G')) and same(('A', 'G'), ('T', 'C')))
        self.assertTrue(same(('GCA', 'G'), ('TAC', 'T')))   # deletion moved along a repeat
        self.assertFalse(same(('A', 'G'), ('A', 'C')) or same(('GCA', 'G'), ('GTT', 'G')))

    def test_repeated_columns_and_strand_follow_the_new_position(self):
        row = dict.fromkeys(REQUIRED_COLUMNS, '') | dict(
            Chromosome='1', Genome_Change='g.chr1:5A>G', ref_context='AACGT', helper_gene='TP53', helper_variant_key='old',
            Variant_Classification='M', chromosome='1', start_position='5', end_position='5', reference_allele='A', tumor_seq_allele2='G')
        record = Record('chr1', 9, 'k', 'T', 'C', True)
        new = convert_row(row, record, maf_coordinates(record), 'NC')
        self.assertEqual(new['helper_variant_key'], 'TP53|1|9|9|T|C|M')
        self.assertEqual((new['start_position'], new['reference_allele'], new['tumor_seq_allele2']), ('9', 'T', 'C'))
        self.assertEqual((new['ref_context'], new['source_Genome_Change_hg19']), ('ACGTT', 'g.chr1:5A>G'))

    def test_only_passengers_without_a_position_may_be_left_out(self):
        table = Table(Path('in'), Path('out'), excludable_rows=set(range(2, 1002)))
        check_failures([table], {f'0:{n}': ['vcf_liftover_rejected:NoTarget'] for n in range(2, 12)})
        for failures, message in (
                ({'0:2000': ['vcf_liftover_rejected:NoTarget']}, 'may not be left out'),   # a driver
                ({'0:2': ['invalid_variant:source REF mismatch']}, 'may not be left out'),  # wrong genome
                ({f'0:{n}': ['vcf_liftover_rejected:NoTarget'] for n in range(2, 13)}, 'limit 1%')):
            with self.assertRaisesRegex(SystemExit, message): check_failures([table], failures)


@unittest.skipUnless(all(map(shutil.which, ('picard', 'samtools', 'bcftools'))), 'needs picard, samtools and bcftools')
class SmallGenomeTest(unittest.TestCase):
    """hg38 chr1 = 7 extra bases + hg19 chr1; hg38 chr2 = reversed hg19 chr2; hg19 chr3 has no hg38 position."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name); rng = random.Random(1)
        def bases(n): return ''.join(rng.choice('ACGT') for _ in range(n))
        self.old = {'chr1': bases(100) + 'GCACACAT' + bases(192), 'chr2': bases(300), 'chr3': bases(300)}
        self.new = {'chr1': 'TTTTTTT' + self.old['chr1'], 'chr2': reverse_complement(self.old['chr2'])}
        (self.root / 'hg19.fa').write_text(''.join(f'>{c}\n{s}\n' for c, s in self.old.items()))
        with gzip.open(self.root / 'hg38.fa.gz', 'wt') as handle:   # ordinary gzip, as downloaded from UCSC
            handle.write(''.join(f'>{c}\n{s}\n' for c, s in self.new.items()))
        with gzip.open(self.root / 'chain.gz', 'wt') as handle:
            handle.write('chain 9 chr1 300 + 0 300 chr1 307 + 7 307 1\n300\n\nchain 9 chr2 300 + 0 300 chr2 300 - 0 300 2\n300\n\n')

    def write(self, variants):
        fields = ['Hugo_Symbol', *REQUIRED_COLUMNS, 'Project_Code', 'Donor_ID']
        with (self.root / 'icgc.maf').open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fields, delimiter='\t'); writer.writeheader()
            for n, (chrom, start, end, ref, alt, project) in enumerate(variants):
                writer.writerow(dict(Hugo_Symbol=f'G{n}', Chromosome=chrom, Start_position=start, End_position=end,
                    Reference_Allele=ref, Tumor_Seq_Allele1=ref, Tumor_Seq_Allele2=alt, Variant_Type='x',
                    Genome_Change=f'old{n}', Project_Code=project, Donor_ID='d'))

    def convert(self):
        r = self.root
        return subprocess.run([sys.executable, SCRIPTS / 'convert_variants_to_hg38.py', '--maf', r / 'icgc.maf', '--output', r / 'out.maf.gz',
            '--hg19-fasta', r / 'hg19.fa', '--hg38-fasta', r / 'hg38.fa.gz', '--chain', r / 'chain.gz', '--java-heap', '1g'],
            capture_output=True, text=True)

    def test_positions_alleles_order_and_report(self):
        other = lambda base: 'A' if base != 'A' else 'C'
        b1, b2, b3 = self.old['chr1'][49], self.old['chr2'][9], self.old['chr3'][9]
        self.write([('2', 10, 10, b2, other(b2), 'Breast-X'), ('1', 50, 50, b1, other(b1), 'Breast-X'),
                    ('1', 106, 107, 'CA', '-', 'Breast-X'),   # GCACACAT: the first CA is at 102
                    ('1', 50, 51, '-', 'GG', 'Breast-X'), ('1', 50, 50, b1, other(b1), 'Liver-X'),
                    ('3', 10, 10, b3, other(b3), 'Breast-X')])
        result = self.convert()
        self.assertEqual(result.returncode, 0, result.stderr[-2000:])
        with gzip.open(self.root / 'out.maf.gz', 'rt', newline='') as handle: rows = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual([r['Hugo_Symbol'] for r in rows], ['G0', 'G1', 'G2', 'G3'])
        self.assertEqual([(r['Chromosome'], r['Start_position'], r['End_position']) for r in rows][:3],
                         [('2', '291', '291'), ('1', '57', '57'), ('1', '109', '110')])
        self.assertEqual(rows[0]['Reference_Allele'], reverse_complement(b2))
        self.assertEqual((rows[2]['Reference_Allele'], rows[2]['Tumor_Seq_Allele2'], rows[2]['Variant_Type']), ('CA', '-', 'DEL'))
        for row in rows:
            start, ref = int(row['Start_position']), row['Reference_Allele']
            if ref != '-': self.assertEqual(self.new['chr' + row['Chromosome']][start - 1:start - 1 + len(ref)], ref)
            self.assertEqual((row['genome_assembly'], row['source_Genome_Change_hg19'][:3]), ('GRCh38', 'old'))
        at = list(rows[0]).index('Genome_Change'); self.assertEqual(list(rows[0])[at + 1:at + 4], ADDED_FIELDS)
        with (self.root / 'out.maf.not_converted.tsv').open() as handle: left, = csv.DictReader(handle, delimiter='\t')
        self.assertEqual((left['Hugo_Symbol'], left['reason']), ('G5', 'vcf_liftover_rejected:NoTarget'))
        # The line in the user's file, counting the row of another tumour type before it.
        self.assertEqual((left['source_file'], left['source_line']), ('icgc.maf', '7'))

    def test_wrong_reference_base_writes_nothing(self):
        wrong = next(b for b in 'ACGT' if b != self.old['chr1'][49])
        self.write([('1', 50, 50, 'A', 'C', 'Liver-X'), ('1', 50, 50, wrong, self.old['chr1'][49], 'Breast-X')])
        result = self.convert()
        self.assertEqual(result.returncode, 1); self.assertRegex(result.stderr, 'icgc.maf line 3: .*source REF mismatch')
        self.assertEqual(sorted(p.name for p in self.root.iterdir()), ['chain.gz', 'hg19.fa', 'hg38.fa.gz', 'icgc.maf'])


if __name__ == '__main__': unittest.main()
