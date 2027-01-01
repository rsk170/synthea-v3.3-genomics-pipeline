"""Regression cases for actual assignment routes, clone trajectories and CIViC evidence."""
import csv
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1]
POST = SCRIPTS / "post_processing"
sys.path.insert(0, str(POST))
sys.path.insert(0, str(SCRIPTS / "utilities"))
import build_breast_cancer_clones as clones
import build_breast_cancer_clone_proportions as shares
import build_breast_cancer_enhanced_observations as variants
from breast_cancer_gene_selection import FILENAME, FIELDS, Selection, load_selections
from check_breast_cancer_trends import audit


class SelectionTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.path = self.folder / "observations.csv"
        self.draws = self.folder / FILENAME
        self.header = "patient_id,gene," + ",".join(FIELDS) + ",baseline_date\n"
        self.assigned = ("p,TP53,treatment_related,chemo,resistance,1,d0\n"
                         "p,CHEK2,treatment_related,chemo,resistance,2,d0\n"
                         "p,PIK3CA,general,,,,d0\n")
        self.draws.write_text(self.header + self.assigned)
        self.observations({"TP53": "increasing", "CHEK2": "increasing", "PIK3CA": "unknown"})

    def observations(self, trends):
        with self.path.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["PATIENT", "DATE", "DESCRIPTION", "VALUE", "ENCOUNTER"])
            for gene, trend in trends.items():
                writer.writerow(["p", "d0", clones.GENETIC_ASSESSMENT_DESCRIPTION,
                                 gene + " mutation positive", "e0"])
                labels = (trend, trend) if isinstance(trend, str) else trend
                for date, label in zip(("d1", "d2"), labels):
                    writer.writerow(["p", date, clones.POST_TREATMENT_PREFIX + gene, label, date])

    def test_both_resistance_draws_and_general_founder_through_both_commands(self):
        groups = self.folder / clones.DEFAULT_OUTPUT_NAME
        output = self.folder / shares.DEFAULT_OUTPUT_NAME

        def run(script, *args):
            subprocess.run([sys.executable, "-B", str(POST / script), *args],
                           check=True, capture_output=True, text=True)

        run("build_breast_cancer_clones.py", "--observations", self.path)
        run("build_breast_cancer_clone_proportions.py", "--clone-groups", groups)
        with output.open() as handle:
            founder, resistant = list(csv.DictReader(handle))
        self.assertEqual((founder["genes"], founder["clone_type"]), ("PIK3CA", "founding"))
        self.assertEqual(resistant["genes"], "CHEK2;TP53")
        for i in (0, 1):
            self.assertLess(float(resistant[f"t{i}_vaf_pct"]), float(resistant[f"t{i+1}_vaf_pct"]))
        copy = self.folder / "new" / "proportions.csv"
        groups.write_text("untouched")
        run("build_breast_cancer_clone_proportions.py", "--observations", self.path, "--output", copy)
        self.assertEqual(groups.read_text(), "untouched")
        self.assertEqual(output.read_bytes(), copy.read_bytes())
        report = audit(self.folder, clinical=False)
        self.assertFalse(report["failures"])
        self.assertEqual(report["counts"]["gene_visits"]["agrees"], 4)

    def test_treatment_unknown_is_not_a_general_draw(self):
        self.observations({"TP53": "unknown", "CHEK2": "increasing", "PIK3CA": "unknown"})
        patients = clones.load_patient_data(self.path)
        self.assertFalse(patients["p"]["selections"]["TP53"].general)
        self.assertEqual(clones.build_clone_rows(patients)[0]["genes"], "PIK3CA")

    def test_missing_duplicate_inconsistent_or_other_run_fails(self):
        for changed in ("", self.assigned * 2, self.assigned.replace("d0", "d9"),
                        self.assigned.replace("chemo,resistance,2", "chemo,resistance,1"),
                        self.assigned.replace("general,,,,", "general,her2,,,"),
                        self.assigned.replace("chemo,resistance,1", "chemo,sensitivity,1"),
                        self.assigned.replace("CHEK2", "PTEN")):
            with self.subTest(changed=changed):
                self.draws.write_text(self.header + changed)
                with self.assertRaises(ValueError):
                    clones.load_patient_data(self.path)
        self.draws.unlink()
        with self.assertRaises(FileNotFoundError):
            clones.load_patient_data(self.path)

    def test_no_invented_assignments_for_unexported_baseline_or_follow_up(self):
        self.path.write_text("PATIENT,DATE,DESCRIPTION,VALUE\n"
                             "p,d1,Post-treatment clone trend TP53,increasing\n"
                             "q,d0,Genetic variant assessment,TP53 mutation positive\n")
        self.draws.write_text(self.header + "q,TP53,general,,,,d0\n")
        self.assertEqual(clones.build_clone_rows(clones.load_patient_data(self.path)), [])

    def resolve(self, trends):
        self.observations(trends)
        patients = clones.load_patient_data(self.path)
        groups = self.folder / clones.DEFAULT_OUTPUT_NAME
        clones.write_rows(groups, clones.build_clone_rows(patients))
        data = shares.build_output_rows(shares.load_clone_groups(groups))
        shares.validate_rows(data)
        shares.write_rows(self.folder / shares.DEFAULT_OUTPUT_NAME, data)
        result = audit(self.folder, clinical=False)
        self.assertFalse(result["failures"])
        return patients["p"], data, result

    def test_general_response_kept_when_neutral_founder_available(self):
        self.draws.write_text(self.header + self.assigned + "p,KMT2C,general,,,,d0\n")
        patient, data, report = self.resolve({
            "TP53": "increasing", "CHEK2": "increasing",
            "PIK3CA": ("stable", "increasing"), "KMT2C": "unknown"})
        self.assertEqual(data[0]["genes"], "KMT2C")
        self.assertFalse(report["releases"])
        self.assertEqual(patient["gene_trends"]["PIK3CA"]["d2"], "increasing")
        self.assertEqual(report["counts"]["general_gene_visits"]["agrees"], 1)

    def test_release_one_general_for_whole_timeline_and_block_raw_civic_match(self):
        patient, data, report = self.resolve({
            "TP53": "increasing", "CHEK2": "increasing", "PIK3CA": ("stable", "increasing")})
        self.assertEqual(data[0]["genes"], "PIK3CA")
        self.assertEqual(data[1]["genes"], "CHEK2;TP53")
        released, = report["releases"]
        self.assertEqual(released["reason"], "t2_all_increasing")
        self.assertEqual(released["proposed"], {"d1": "stable", "d2": "increasing"})
        self.assertEqual(released["effective"], {"d1": "unknown", "d2": "unknown"})
        self.assertEqual(released["actual_direction"], {"d1": "decreasing", "d2": "decreasing"})
        self.assertEqual(report["counts"]["treatment_related_gene_visits"]["agrees"], 4)

        # Feed the unmodified observation trends to the variant selector. Check
        # both clinical and never-visible driver routes, including a shared allele.
        original = variants.load_latest_gene_trends(self.path)
        drug = {"p": [("d1", "Trastuzumab")]}
        row = dict(hgvs_genomic="same", icgc_breast_tumours=1)
        library = {g: [row] for g in patient["selections"]}
        civic = {"PIK3CA": [dict(row, drug_name="Trastuzumab", type="resistance")]}
        selection = patient["selections"]["PIK3CA"]
        choice = variants.choose_patient_gene_variant(
            "p", "PIK3CA", civic, original, drug, library, {}, selection)
        self.assertEqual(choice, (row, "driver"))
        for cache in ({}, {("p", "PIK3CA"): choice}):
            assigned = variants.assign_clone_drivers(
                self.folder / shares.DEFAULT_OUTPUT_NAME, 5, [], cache, civic, original,
                drug, library, {}, {("p", g): draw for g, draw in patient["selections"].items()})
            result = next(r for r in assigned if r["gene"] == "PIK3CA")
            self.assertEqual(result["trend_released"], "yes")
            self.assertEqual(result["variant_source"], "driver")
            self.assertEqual(result["proposed_latest_trend"], "increasing")
            self.assertEqual(result["effective_latest_trend"], "unknown")
            self.assertEqual(result["matched_drugs"], "")

    def test_release_ranking_both_directions_and_intermediate_conflict(self):
        self.draws.write_text(self.header + self.assigned + "p,GATA3,general,,,,d0\n")
        for direction in ("increasing", "decreasing"):
            for visits in ((direction,), (direction, direction), (direction, "unknown")):
                with self.subTest(visits=visits):
                    patient, _, report = self.resolve({
                        gene: visits for gene in ("GATA3", "TP53", "CHEK2", "PIK3CA")})
                    released, = report["releases"]
                    self.assertEqual(released["gene"], "PIK3CA")
                    self.assertFalse(patient["selections"]["GATA3"].released)
                    self.assertTrue(released["reason"].startswith("t1_all_" + direction))

    def test_release_audit_uses_each_patients_own_proposed_trends(self):
        self.resolve({"TP53": "increasing", "CHEK2": "increasing",
                      "PIK3CA": ("stable", "increasing")})
        # A second patient outside the export window has no baseline or draws.
        with self.path.open("a") as out:
            out.write("q,d2,Post-treatment clone trend TP53,decreasing,e1\n")
        released, = audit(self.folder, clinical=False)["releases"]
        self.assertEqual(released["patient_id"], "p")
        self.assertEqual(released["proposed"], {"d1": "stable", "d2": "increasing"})

    def test_two_matching_genes_remain_a_single_clone(self):
        self.draws.write_text(self.header + self.assigned.replace(
            "p,CHEK2,treatment_related,chemo,resistance,2,d0\n", ""))
        for labels in ("increasing", "decreasing", ("stable", "increasing")):
            _, rows, report = self.resolve({"TP53": labels, "PIK3CA": labels})
            self.assertEqual(len(rows), 1)
            self.assertFalse(report["releases"])
            self.assertEqual([rows[0][f"t{i}_vaf_pct"] for i in range(3)], ["100.00"] * 3)

    def test_missing_trend_is_not_an_unconstrained_gene(self):
        self.observations({"TP53": "increasing", "CHEK2": "increasing", "PIK3CA": ("unknown",)})
        with self.assertRaisesRegex(ValueError, "Missing or invalid trend"):
            clones.load_patient_data(self.path)

    def test_audit_detects_raw_reversal_even_if_shares_still_sum_to_100(self):
        _, rows, _ = self.resolve({
            "TP53": "increasing", "CHEK2": "increasing", "PIK3CA": "unknown"})
        for row in rows:
            row["t1_vaf_pct"], row["t2_vaf_pct"] = row["t2_vaf_pct"], row["t1_vaf_pct"]
        shares.write_rows(self.folder / shares.DEFAULT_OUTPUT_NAME, rows)
        report = audit(self.folder, clinical=False)
        self.assertEqual({(failure[2], failure[-1]) for failure in report["failures"]},
                         {("TP53", "opposite"), ("CHEK2", "opposite")})
        self.assertFalse(report["reporting_flags"])

    def test_audit_separates_draw_response_difference_from_clone_error(self):
        self.draws.write_text(self.header + "p,PIK3CA,treatment_related,her2,resistance,1,d0\n"
                              "p,GATA3,general,,,,d0\n")
        _, _, report = self.resolve({"PIK3CA": ("stable", "decreasing"), "GATA3": "unknown"})
        difference, = report["association_differences"]
        self.assertEqual(difference["gene"], "PIK3CA")
        self.assertEqual(difference["association"], "resistance")
        self.assertEqual(difference["trend"], "decreasing")

    def test_conflicting_trends_for_one_visit_are_rejected(self):
        with self.path.open("a") as out:
            out.write("p,d2,Post-treatment clone trend TP53,decreasing,d2\n")
        with self.assertRaisesRegex(ValueError, "Conflicting trends"):
            clones.load_patient_data(self.path)

    def test_erbb2_cannot_be_general_or_a_first_draw(self):
        for values in ("general,,,", "treatment_related,her2,sensitivity,1"):
            self.draws.write_text(self.header + "p,ERBB2," + values + ",d0\n")
            with self.assertRaisesRegex(ValueError, "invalid selection"):
                load_selections(self.draws, {("p", "ERBB2"): "d0"})


class MidpointTest(unittest.TestCase):
    @staticmethod
    def adjust(states, raw, start, end=None, reverse=False):
        group = [dict(clone_id=key, states=("present", *labels)) for key, labels in states.items()]
        return shares.adjust_midpoint_stable_clones(group[::-1] if reverse else group,
                                                    raw, start, end)

    def test_full_excess_and_tie_break(self):
        states = dict(a=("stable", "unknown"), b=("unknown", "unknown"), c=("unknown", "unknown"))
        start = dict(a=20, b=40, c=40)
        raw = dict(a=27, b=36.5, c=36.5)
        for reverse in (True, False):
            self.assertEqual(self.adjust(states, raw, start, start, reverse),
                             dict(a=22, b=41.5, c=36.5))

    def test_lower_edge_and_multiple_recipients(self):
        states = dict(a=("stable", "unknown"), b=("unknown", "increasing"),
                      c=("unknown", "unknown"))
        start = dict(a=20, b=50, c=30)
        end = dict(a=20, b=51, c=29)
        self.assertEqual(self.adjust(states, dict(a=10, b=50, c=40), start, end),
                         dict(a=18, b=42, c=40))
        self.assertEqual(self.adjust(states, dict(a=27, b=50, c=23), start, end),
                         dict(a=22, b=50.99, c=27.01))

    def test_midpoint_cannot_overshoot_increasing_endpoint(self):
        states = dict(a=("increasing", "increasing"), b=("stable", "increasing"),
                      c=("unknown", "unknown"))
        start = dict(a=2.63, b=3, c=94.37)
        end = dict(a=12.79, b=65, c=22.21)
        fixed = self.adjust(states, dict(a=13.06, b=4, c=82.94), start, end)
        self.assertEqual(fixed, dict(a=12.78, b=4, c=83.22))
        self.assertEqual(self.adjust(states, fixed, start, end), fixed)

    def test_decreasing_directions_and_precise_stable_band(self):
        states = dict(a=("decreasing", "decreasing"), b=("unknown", "unknown"))
        self.assertEqual(self.adjust(states, dict(a=12.79, b=87.21),
                                     dict(a=35, b=65), dict(a=12.79, b=87.21)),
                         dict(a=12.80, b=87.20))
        self.assertEqual(self.adjust(dict(a=("stable",), b=("unknown",)),
                                     dict(a=35.39, b=64.61), dict(a=38.47, b=61.53)),
                         dict(a=35.40, b=64.60))

    def test_infeasible_and_single_clone(self):
        states = dict(a=("increasing", "increasing"), b=("increasing", "increasing"))
        raw = dict(a=50, b=50)
        with self.assertWarnsRegex(UserWarning, "incompatible"):
            self.assertEqual(self.adjust(states, raw, raw, raw), raw)
        self.assertEqual(self.adjust(dict(a=("increasing",)), dict(a=100), dict(a=100)),
                         dict(a=100))


class ReportingTest(unittest.TestCase):
    def setUp(self):
        self.patient = {
            "selections": {"TP53": Selection("treatment_related", "chemo", "resistance", "1"),
                           "PIK3CA": Selection("general"), "KMT2C": Selection("general")},
            "gene_trends": {"TP53": {"d1": "increasing", "d2": "increasing"}},
        }
        self.times = {
            "d0": [(["PIK3CA"], 94.97), (["TP53"], 2.31), (["KMT2C"], 2.72)],
            "d1": [(["PIK3CA"], 82.68), (["TP53"], 14.30), (["KMT2C"], 3.02)],
            "d2": [(["PIK3CA"], 26.67), (["TP53"], 14.67), (["KMT2C"], 58.66)],
        }
        self.reported = {"d0": {"PIK3CA": 100}, "d1": {"PIK3CA": 84.19, "TP53": 15.81},
                         "d2": {"PIK3CA": 26.67, "TP53": 14.67, "KMT2C": 58.66}}

    def test_equal_redistribution_must_not_reverse_a_visible_increase(self):
        stats = Counter()
        variants.protect_visible_trends(self.patient, self.times, self.reported, stats)
        self.assertEqual(self.reported["d1"], {"PIK3CA": 85.7, "TP53": 14.3})
        self.assertEqual(self.reported["d0"], {"PIK3CA": 100})
        self.assertEqual(stats, {"redirected_clone_visits": 1})
        self.assertEqual(self.times["d1"][0][1], 82.68)

    def test_exact_threshold_and_no_earlier_or_later_backfill(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "fractions.csv"
            path.write_text(
                "patient_id,genes,t0_date,t0_vaf_pct,t1_date,t1_vaf_pct,t2_date,t2_vaf_pct\n"
                "p,TP53,d0,4.99,d1,5.00,d2,4.99\n"
                "p,PIK3CA,d0,95.01,d1,95.00,d2,95.01\n")
            self.patient["gene_trends"]["TP53"]["d2"] = "decreasing"
            shown, _ = variants.load_clone_vaf_map(path, 5, {"p": self.patient})
        values = [variants.lookup_gene_vaf({"PATIENT": "p", "DATE": date}, "TP53", shown)
                  for date in ("d0", "d1", "d2")]
        self.assertEqual(values, [None, 5.0, None])
        self.assertEqual(shown["p"]["d0"], {"PIK3CA": 100.0})

    def test_general_driver_with_a_response_also_gets_protection(self):
        self.patient["selections"]["TP53"] = Selection("general")
        variants.protect_visible_trends(self.patient, self.times, self.reported, Counter())
        self.assertEqual(self.reported["d1"]["TP53"], 14.30)

    def test_transfer_cannot_break_another_general_genes_response(self):
        self.patient["gene_trends"]["PIK3CA"] = {"d1": "decreasing", "d2": "decreasing"}
        self.times["d0"] = [(["PIK3CA"], 84.5), (["TP53"], 1), (["KMT2C"], 14.5)]
        self.reported["d0"] = {"PIK3CA": 85, "KMT2C": 15}
        stats = Counter()
        variants.protect_visible_trends(self.patient, self.times, self.reported, stats)
        self.assertEqual(self.reported["d1"]["PIK3CA"], 84.19)
        self.assertEqual(stats, {"unresolved_visible_trends": 1})

    def test_only_visible_clone_stays_at_100_even_if_stability_looks_broken(self):
        self.patient["gene_trends"]["TP53"] = {"d1": "stable"}
        times = {"d0": [(["TP53"], 97), (["PIK3CA"], 3)],
                 "d1": [(["TP53"], 94), (["PIK3CA"], 6)]}
        visible = {"d0": {"TP53": 100}, "d1": {"TP53": 94, "PIK3CA": 6}}
        stats = Counter()
        variants.protect_visible_trends(self.patient, times, visible, stats)
        self.assertEqual(stats, {"unresolved_visible_trends": 1})
        self.assertEqual(visible["d0"], {"TP53": 100})

    def test_unknown_treatment_cannot_absorb_excess_as_a_general_driver(self):
        self.patient["selections"]["PIK3CA"] = Selection("treatment_related", "her2", "resistance", "1")
        self.patient["gene_trends"]["PIK3CA"] = {"d1": "unknown", "d2": "unknown"}
        stats = Counter()
        variants.protect_visible_trends(self.patient, self.times, self.reported, stats)
        self.assertEqual(stats, {"unresolved_visible_trends": 1})
        self.assertEqual(self.reported["d1"]["TP53"], 15.81)

    def test_preserve_equal_shares_when_valid_and_exclude_single_clones(self):
        self.patient["gene_trends"]["TP53"]["d2"] = "decreasing"
        stats = Counter()
        variants.protect_visible_trends(self.patient, self.times, self.reported, stats)
        self.assertEqual(self.reported["d1"]["TP53"], 15.81)
        times = {date: [(["TP53"], 100)] for date in self.times}
        variants.protect_visible_trends(self.patient, times, {d: {"TP53": 100} for d in times}, stats)
        self.assertFalse(stats)

    def test_stable_clone_keeps_its_band_when_another_clone_crosses_threshold(self):
        self.patient["gene_trends"]["TP53"] = {"d1": "stable"}
        times = {"d0": [(["PIK3CA"], 59.33), (["TP53"], 38.78), (["KMT2C"], 1.89)],
                 "d1": [(["PIK3CA"], 14.96), (["TP53"], 35.68), (["KMT2C"], 49.36)]}
        visible = {"d0": {"PIK3CA": 60.27, "TP53": 39.73},
                   "d1": {"PIK3CA": 14.96, "TP53": 35.68, "KMT2C": 49.36}}
        variants.protect_visible_trends(self.patient, times, visible, Counter())
        self.assertEqual(visible["d0"], {"PIK3CA": 61.22, "TP53": 38.78})
        self.assertEqual(visible["d1"]["TP53"], 35.68)


class EvidenceTest(unittest.TestCase):
    def test_both_sources_can_use_civic_and_all_supporting_drugs_are_reported(self):
        driver = {"hgvs_genomic": "same", "icgc_breast_tumours": 1}
        civic = {"TP53": [dict(driver, drug_name=drug, type="resistance")
                          for drug in ("Tamoxifen", "Doxorubicin", "Fulvestrant")]}
        treatment = Selection("treatment_related", "chemo", "resistance", "1")
        meds = {"p": [("d0", "Tamoxifen"), ("d3", "Fulvestrant")]}

        def choose(draw, trend="increasing"):
            return variants.choose_patient_gene_variant(
                "p", "TP53", civic, {("p", "TP53"): ("d2", trend)},
                meds, {"TP53": [driver]}, {}, draw)

        self.assertEqual(choose(Selection("general"))[1], "civic")
        self.assertEqual(variants.medication_agreement(Selection("general"), "civic", "Tamoxifen"),
                         "not_applicable")
        for trend in ("stable", "unknown", "decreasing"):
            self.assertEqual(choose(Selection("general"), trend), (driver, "driver"))
        self.assertEqual(choose(treatment, "unknown"), (driver, "driver"))
        row, source = choose(treatment)
        self.assertEqual((source, row["matched_drugs"]), ("civic", "Tamoxifen"))
        self.assertEqual(variants.medication_agreement(treatment, source, row["matched_drugs"]),
                         "outside_group_only")
        meds["p"].extend([("d1", "Doxorubicin"), ("d1", "Tamoxifen")])
        row, source = choose(treatment)
        self.assertEqual(row["matched_drugs"], "Doxorubicin;Tamoxifen")
        self.assertEqual(variants.medication_agreement(treatment, source, row["matched_drugs"]),
                         "within_group")
        self.assertEqual(variants.medication_agreement(treatment, "civic", "Other"), "unmapped")
