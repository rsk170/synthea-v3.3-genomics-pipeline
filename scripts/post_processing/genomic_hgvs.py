"""Reference-aware genomic HGVS using biocommons hgvs and local FASTA only."""
from functools import lru_cache

class LocalProvider:
    def __init__(self, reference, sequences):
        self.reference = reference
        self.accessions = {}
        self.names = {}
        for seq in sequences:
            name = seq['name']
            if name not in {str(n) for n in range(1, 23)} | {'X', 'Y', 'MT'}:
                continue
            contig = reference.contig('M' if name == 'MT' else name)
            if contig is None:
                continue
            if reference.lengths[contig] != seq['length']:
                raise ValueError(f'{contig}: length does not match GRCh38 {seq["refseq_ac"]}')
            self.accessions[seq['refseq_ac']] = contig
            for alias in (name, contig, seq['refseq_ac'], 'chr' + name):
                self.names[alias] = seq['refseq_ac']
            if name == 'MT':
                self.names.update(M=seq['refseq_ac'], chrM=seq['refseq_ac'])

    @lru_cache(maxsize=8192)
    def get_seq(self, accession, start=None, end=None):
        contig = self.accessions[accession]
        start = max(0, start or 0)
        end = min(self.reference.lengths[contig], end if end is not None else self.reference.lengths[contig])
        return '' if start >= end else self.reference.fetch(contig, start + 1, end)

class GenomicHGVS:
    def __init__(self, reference, sequences=None):
        from bioutils.assemblies import get_assembly
        from hgvs.parser import Parser
        from hgvs.normalizer import Normalizer
        from hgvs.validator import Validator
        self.provider = LocalProvider(reference, sequences if sequences is not None else get_assembly('GRCh38')['sequences'])
        self.parser = Parser()
        self.normalizer = Normalizer(self.provider)
        self.validator = Validator(self.provider)

    def __call__(self, chrom, pos, ref, alt):
        accession = self.provider.names.get(chrom)
        if accession is None:
            raise ValueError(f'No supported GRCh38 accession for {chrom}')
        if not ref or not alt or set(ref + alt) - set('ACGT') or ref == alt:
            raise ValueError('Expected distinct concrete DNA alleles')
        pos = int(pos)
        if pos < 1 or self.provider.get_seq(accession, pos - 1, pos - 1 + len(ref)) != ref:
            raise ValueError('HGVS reference allele mismatch or out-of-range position')
        end = pos + len(ref) - 1
        span = str(pos) if end == pos else f'{pos}_{end}'
        kind = 'm' if accession == 'NC_012920.1' else 'g'
        change = f'{ref}>{alt}' if len(ref) == len(alt) == 1 else f'del{ref}ins{alt}'
        variant = self.parser.parse_hgvs_variant(f'{accession}:{kind}.{span}{change}')
        self.validator.validate(variant)
        normalized = self.normalizer.normalize(variant)
        self.validator.validate(normalized)
        return str(normalized)
