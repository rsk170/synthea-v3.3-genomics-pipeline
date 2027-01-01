import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
RESOURCES = ROOT / "scripts/post_processing/resources"
sys.path.insert(0, str(ROOT / "scripts/post_processing"))
import build_breast_cancer_clones as clones
import build_breast_cancer_enhanced_observations as observations
from breast_cancer_gene_selection import Selection, draw_pools
from build_breast_cancer_driver_library import (build_library, load_driver_calls, load_source_rows, maf_allele,
                                                rank_genes)

MAF_FIELDS = ["Hugo_Symbol", "Chromosome", "Start_position", "End_position", "Variant_Classification",
              "Reference_Allele", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "Genome_Change", "Project_Code"]
HELPERS = ["helper_gene", "helper_project_code", "helper_variant_key", "helper_is_coding_or_disruptive"]
FIELDS = HELPERS + MAF_FIELDS


def call(gene, tumour, pos, ttype="Breast-AdenoCa", driver="cds", category="mutational"):
    return dict(gene=gene, sample_id=tumour, chr="1", pos=str(pos), ref="G", alt="A", ttype=ttype,
                top_category=category, driver=driver, driver_statement="known_driver")


def maf_row(gene, tumour, pos, kind="Missense_Mutation", project="Breast-AdenoCa"):
    return dict(zip(MAF_FIELDS, (gene, "1", str(pos), str(pos), kind, "G", "A", tumour,
                                 f"g.chr1:{pos}G>A", project)))


def current_row(gene, tumour, pos, note="old", **values):
    return dict(zip(HELPERS, (gene, note, note, note)), **maf_row(gene, tumour, pos, **values))


class DriverLibraryTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def build(self, calls, maf, current, treatment=(), size=2):
        reference = {c["sample_id"] for c in calls if c["ttype"] != "Liver-HCC"}
        panel = rank_genes(calls, reference, size)
        rows = {(r["Tumor_Sample_Barcode"], maf_allele(r)): r for r in maf}
        return build_library(calls, reference, panel, set(treatment), rows, current, FIELDS)

    def test_only_small_coding_and_splice_calls_count_and_dcis_is_no_reference_tumour(self):
        rows = [call("A", "t1", 1), call("B", "t2", 2, driver="splice_sites", ttype="Breast-LobularCa"),
                call("C", "t1", 3, driver="promoters_core"), call("D", "t3", 4, category="CNA"),
                call("E", "t4", 5, ttype="Breast-DCIS")]
        path = self.root / "s3.tsv"
        path.write_text("\n".join("\t".join(r) for r in [list(rows[0]), *(list(r.values()) for r in rows)]) + "\n")
        calls, reference = load_driver_calls(path)
        self.assertEqual([c["gene"] for c in calls], ["A", "B", "E"])
        self.assertEqual(reference, {"t1", "t2", "t3"})
        self.assertEqual({gene for gene, _, _ in rank_genes(calls, reference, 2)}, {"A", "B"})

    def test_each_tumour_counts_once_and_other_cancers_only_break_ties(self):
        calls = [call("A", "t1", 1), call("A", "t2", 1), call("B", "t1", 2), call("B", "t1", 3),
                 call("C", "t2", 4), call("C", "l1", 4, ttype="Liver-HCC"), call("C", "l2", 4, ttype="Liver-HCC")]
        self.assertEqual(rank_genes(calls, {"t1", "t2"}, 2), [("A", 2, 2), ("C", 1, 3)])

    def test_an_unresolved_tie_for_the_last_place_stops(self):
        with self.assertRaisesRegex(ValueError, "tied"):
            rank_genes([call("A", "t1", 1), call("B", "t1", 2)], {"t1"}, 1)

    def test_library_keeps_matching_rows_adds_missing_ones_and_drops_the_rest(self):
        calls = [call("A", "t1", 1), call("A", "t2", 1), call("A", "t2", 2), call("B", "t3", 9), call("B", "t2", 9)]
        maf = [maf_row(c["gene"], c["sample_id"], c["pos"]) for c in calls]
        current = [current_row("OLD", "t1", 50), current_row("DRUG", "l1", 60, project="Liver-HCC"),
                   dict(current_row("A", "t2", 1), Project_Code="NA"), current_row("A", "t1", 1), current_row("A", "t1", 7)]
        library, audit, counts = self.build(calls, maf, current, treatment={"A", "DRUG"})
        # Order and tumours stay; A:1 is listed once although it has two rows. Treatment-only rows
        # are untouched, rows of general genes get the annotations of the MAF.
        self.assertEqual(library[0], current[1])
        self.assertEqual({f: library[1][f] for f in MAF_FIELDS}, maf[1])
        self.assertEqual([maf_allele(r)[:3] for r in library[2:]], [("A", "1", "2"), ("B", "1", "9")])
        new = library[3]
        self.assertEqual(new["Tumor_Sample_Barcode"], "t2")
        self.assertEqual([new[h] for h in HELPERS], ["B", "Breast-AdenoCa", "B|1|9|9|G|A|Missense_Mutation", "yes"])
        self.assertEqual(len(audit), 5)
        self.assertEqual((counts["tumour_gene_pairs"], counts["general_variants"], counts["general_variants_new"],
                          counts["treatment_only_variants"], counts["library_variants"]), (4, 3, 2, 1, 4))
        # Building again from the finished library changes nothing.
        self.assertEqual(self.build(calls, maf, library, treatment={"A", "DRUG"})[0], library)

    def test_silent_calls_are_left_out_but_may_not_be_the_only_support(self):
        calls = [call("A", "t1", 1), call("A", "t1", 2), call("B", "t2", 3)]
        maf = [maf_row("A", "t1", 1), maf_row("A", "t1", 2, kind="Silent"), maf_row("B", "t2", 3)]
        library, audit, _ = self.build(calls, maf, [])
        self.assertEqual([r["Start_position"] for r in library], ["1", "3"])
        self.assertEqual([r["decision"] for r in audit], ["included", "excluded_silent", "included"])
        maf[2]["Variant_Classification"] = "Silent"
        with self.assertRaisesRegex(ValueError, "silent"):
            self.build(calls, maf, [])

    def test_position_alone_is_no_match_and_every_gene_needs_a_variant(self):
        calls = [call("A", "t1", 1), call("B", "t2", 3)]
        maf = [maf_row("A", "t1", 1), maf_row("B", "t2", 3)]
        with self.assertRaisesRegex(ValueError, "No driver variant for .*DRUG"):
            self.build(calls, maf, [], treatment={"DRUG"})
        maf[1]["Tumor_Seq_Allele2"] = "T"
        with self.assertRaisesRegex(ValueError, "not in the MAF"):
            self.build(calls, maf, [])

    def test_maf_reader_takes_only_the_requested_genes_and_tumours(self):
        rows = [maf_row("A", "t1", 1), maf_row("A", "t9", 1), maf_row("AB", "t1", 2)]
        text = "\n".join("\t".join(r) for r in [MAF_FIELDS, *(list(r.values()) for r in rows)]) + "\n"
        (self.root / "x.maf").write_text(text)
        with gzip.open(self.root / "x.maf.gz", "wt") as handle:
            handle.write(text)
        for name in ("x.maf", "x.maf.gz"):
            self.assertEqual(list(load_source_rows(self.root / name, {"A"}, {"t1"}).values()), rows[:1])


class ActiveLibraryTest(unittest.TestCase):
    """The library, modules and clone script that are in the repository must fit together."""
    NEW = ["AKT1", "SF3B1", "TBX3", "ARHGAP35", "CBLB", "FOXA1", "KDM5C", "PIK3R1", "KMT2D", "PBRM1", "SMAD4"]
    RETIRED = {"CCND1", "CDKN2A", "FOXQ1", "LINC00290", "MCL1", "MECOM", "MYC", "PARK2", "PRKCI", "YWHAZ", "ZNF703"}
    # Breast tumours per general gene, out of the 114 in Table S3.
    TUMOURS = dict(TP53=46, PIK3CA=33, GATA3=15, MAP3K1=12, PTEN=9, CDH1=8, CBFB=7, KMT2C=6, NOTCH2=6,
                   AKT1=4, NCOR1=4, RB1=4, SF3B1=4, MAP2K4=3, NF1=3, TBX3=3, ARHGAP35=2, BRCA2=2, CBLB=2,
                   FOXA1=2, KDM5C=2, PIK3R1=2, ARID1A=1, KMT2D=1, PBRM1=1, SMAD4=1)

    @classmethod
    def setUpClass(cls):
        cls.library, cls.civic, other = (observations.load_variant_rows(RESOURCES / name) for name in (
            observations.DEFAULT_DRIVER_VARIANTS_NAME, observations.DEFAULT_CIVIC_DRIVER_VARIANTS_NAME,
            observations.DEFAULT_NON_DISRUPTIVE_VARIANTS_NAME))
        observations.add_tumour_counts(
            RESOURCES / "icgc_breast_cancer_variants_hg38.maf.gz", cls.library, cls.civic, other)
        cls.general = draw_pools()[Selection("general")]
        cls.treatment = set().union(*(genes for draw, genes in draw_pools().items() if not draw.general))

    def sampled(self, gene, selection, trend="unknown", drugs=()):
        """The source of a patient's variant, and the variants and weights it is drawn from."""
        draws = []

        def first(rows, weights):
            draws.append((rows, weights))
            return rows[:1]

        # CIViC variants are drawn with random.choices, library variants with a seeded random.Random.
        with mock.patch.object(observations.random, "choices", first), \
                mock.patch.object(observations.random.Random, "choices", lambda _, *args: first(*args)):
            _, source = observations.choose_patient_gene_variant(
                "p", gene, self.civic, {("p", gene): ("d2", trend)},
                {"p": [("d1", drug) for drug in drugs]}, self.library, {}, selection)
        (rows, weights), = draws
        variants = {row[observations.HGVS]: weight for row, weight in zip(rows, weights)}
        self.assertEqual((len(rows), len(weights)), (len(variants), len(variants)))
        return source, variants

    def test_every_gene_that_can_be_drawn_has_a_variant(self):
        self.assertEqual(set(self.library), self.general | self.treatment)
        sizes = {gene: len({row[observations.HGVS] for row in rows}) for gene, rows in self.library.items()}
        self.assertEqual((len(sizes), sum(sizes.values())), (35, 178))
        self.assertEqual(sum(sizes[gene] for gene in self.general), 158)
        self.assertEqual([sizes[gene] for gene in ("NF1", "ARID1A", "TP53")], [3, 1, 43])

    def test_gene_weights_are_tumour_counts(self):
        path = ROOT / "src/main/resources/modules/breast_cancer/tumor_driver_assignment.json"
        draws = json.loads(path.read_text())["states"]["Select_Driver_Gene"]["distributed_transition"]
        weights = {d["transition"].split("_")[1]: d["distribution"] for d in draws}
        self.assertEqual((len(draws), set(weights), sum(self.TUMOURS.values())), (26, set(self.TUMOURS), 183))
        for gene, tumours in self.TUMOURS.items():
            with self.subTest(gene=gene):
                self.assertAlmostEqual(weights[gene], tumours / 183, places=12)

    def test_retired_genes_are_gone_everywhere(self):
        ranked = clones.FOUNDER_TIER_GENES + clones.CONTEXT_FOUNDER_GENES + clones.FALLBACK_PRIORITY_GENES
        self.assertFalse(self.RETIRED & (set(ranked) | set(self.library) | self.general | self.treatment))
        # ARID1A has never been in these lists, so it ranks after all of them.
        self.assertFalse(self.general - set(ranked) - {"ARID1A"})

    def test_both_draws_use_the_same_variants_without_a_civic_match(self):
        shared = self.general & self.treatment
        self.assertEqual(len(shared), 10)
        for gene in sorted(shared):
            expected = {row[observations.HGVS]: max(row[observations.TUMOUR_COUNT], 1) for row in self.library[gene]}
            for draw, genes in draw_pools().items():
                if gene in genes:
                    with self.subTest(gene=gene, draw=draw):
                        self.assertEqual(self.sampled(gene, draw), ("driver", expected))

    def test_civic_matches_for_both_draws_but_not_after_a_release(self):
        pik3ca = {"H1047R": 16, "E545K": 7, "E542K": 1, "K111N": 1, "C420R": 1}
        cases = [
            ("PIK3CA", ("her2", "resistance", "1"), "increasing", ["Trastuzumab"], pik3ca),
            # Three of these variants have a row for each drug, but still count once.
            ("PIK3CA", ("her2", "resistance", "1"), "increasing", ["Trastuzumab", "Lapatinib"], pik3ca),
            ("TP53", ("endocrine", "resistance", "2"), "increasing", ["Tamoxifen"], {"R273H": 1}),
            ("AKT1", ("endocrine", "sensitivity", "2"), "decreasing", ["Fulvestrant"], {"E17K": 4}),
        ]
        for gene, draw, trend, drugs, expected in cases:
            names = {row[observations.HGVS]: row["civic_submitted_variant"] for row in self.civic[gene]}
            for selection in (Selection("general"), Selection("treatment_related", *draw)):
                with self.subTest(gene=gene, selection=selection, drugs=drugs):
                    self.assertIn(gene, draw_pools()[selection])
                    source, variants = self.sampled(gene, selection, trend, drugs)
                    self.assertEqual(source, "civic")
                    self.assertEqual({names[variant]: weight for variant, weight in variants.items()},
                                     {f"{gene} {change}": weight for change, weight in expected.items()})
            released = Selection("general", release_reason="t1_all_increasing")
            self.assertEqual(self.sampled(gene, released, trend, drugs)[0], "driver")

    def test_new_genes_rank_behind_known_founders_and_before_genes_of_a_treatment_draw(self):
        flags = dict.fromkeys(("lobular_like", "aggressive", "luminal_like"), False)

        def order(genes, treatment=()):
            return sorted(genes, key=lambda g: clones.founder_rank(g, flags, set(genes), set(treatment)))

        self.assertEqual(order(sorted(self.NEW)), self.NEW)
        self.assertEqual(order(["PBRM1", "AKT1", "NF1", "TP53", "NOTCH2"]), ["TP53", "NF1", "NOTCH2", "AKT1", "PBRM1"])
        # AKT1 can come from either draw. Only the endocrine draw moves it back.
        self.assertEqual(order(["AKT1", "PBRM1"], {"AKT1"}), ["PBRM1", "AKT1"])


if __name__ == "__main__":
    unittest.main()
