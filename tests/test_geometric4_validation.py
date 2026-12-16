"""Protects: native Geometric4 acceptance. Oracle: PR #68 adversarial review regressions."""

import copy
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from collection_registry import Collection
from geometric4_archive import reconcile_distance_endpoints
from o4b_recovery import COORDINATES, OBSERVABLES, canonical_sha
from public_fixture_certificate import install


SCOPE = "Native unmodified PE prior, original-group holdout, sampled physical domain"
GROUP = "synthetic/posterior_samples"
CONDITIONALS = (
    "chi_eff_given_mass_ratio", "chi_p_given_mass_ratio", "chi_p_given_redshift",
    "mc_detector_given_chi_eff", "mc_detector_given_redshift", "mc_source_given_redshift",
    "redshift_given_chi_eff", "redshift_given_mc_detector", "secondary_spin_given_primary_spin",
)


class DistanceEndpointTest(unittest.TestCase):
    def test_interpolation_sliver_preserves_the_restoration(self):
        distance = {"dl_min": 5.0, "dl_max": 75.0, "dl": [5.0, 75.0], "log_pdf_dl": [-9.0, -2.0]}
        model = {"z_min": .001, "z_max": .01, "bounds": {"distance": distance}}
        aligned = reconcile_distance_endpoints(model, lambda z: [5.0 - 7e-12, 75.0 + 2e-12])
        lookup = aligned["bounds"]["distance"]
        self.assertLess(lookup["dl_min"], 5.0 - 7e-12)
        self.assertGreater(lookup["dl_max"], 75.0 + 2e-12)
        self.assertEqual((aligned["z_min"], aligned["z_max"]), (.001, .01))
        self.assertEqual((distance["dl_min"], distance["dl_max"]), (5.0, 75.0))
        self.assertEqual(lookup["dl"], distance["dl"])
        self.assertEqual(lookup["log_pdf_dl"], distance["log_pdf_dl"])

    def test_material_disagreement_is_refused(self):
        model = {"z_min": .001, "z_max": .01, "bounds": {"distance": {"dl_min": 5., "dl_max": 75.}}}
        with self.assertRaisesRegex(ValueError, "bounds disagree"):
            reconcile_distance_endpoints(model, lambda z: [4.9, 75.])


class Geometric4AcceptanceTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.event = "event-fixture"
        self.identity = "quasicircular/synthetic-geometric4"
        self.directory = self.root / "collections" / self.identity
        self.directory.mkdir(parents=True)
        self.fit_sha = "1" * 64
        reference = "c" * 64
        self.split = {"split_seed": 4, "group_label_seed": 1, "train_fraction": 0.4, "tune_fraction": 0.2,
                      "heldout_fraction": 0.4, "exact_original_weights": True,
                      "no_reference_resampling_for_information": True, "fitting_group_count": 2000}
        self.generation = {}
        self.file = {"host": "example.invalid", "path": "synthetic.h5",
                     "role": "native_joint_posterior", "sha256": "b" * 64}

        grid = {"dl": [1.0, 2.0], "log_pdf_dl": [0.0, 0.0]}
        grid_ref = self.write("grid.json", grid)
        grid_ref["filename"] = grid_ref.pop("path")
        grid_ref["canonical_sha256"] = canonical_sha(grid)
        self.model = {"coordinates": COORDINATES, "bounds": {"distance": {}},
                      "selection": self.split, "reference_sha256": reference}
        restored = dict(self.model, bounds={"distance": grid})
        model_digest = canonical_sha(restored)
        fit_ref = self.write("fit.json", {
            "event": self.event, "analysis_id": "analysis", "fit": self.model,
            "upstream_fit_sha256": self.fit_sha, "upstream_model_canonical_sha256": model_digest,
            "external_distance_grid": grid_ref,
            "relocation_witness": {"restored_model_canonical_sha256": model_digest},
            "source": {"source_sha256": self.file["sha256"], "source_group": GROUP},
        })
        install(self.root, fit_ref["sha256"], self.event, upstream_fit_sha256=self.fit_sha)
        self.proof = self.evidence(self.fit_sha, reference, self.split)
        self.proof.update(schema="nal-validation-v1", event=self.event, analysis_id="analysis",
                          fit_sha256=fit_ref["sha256"], coordinates=COORDINATES)
        self.entry = {"event": self.event, "analysis_id": "analysis", "source_id": "analysis",
                      "fit": fit_ref, "acceptance": {
                          "status": "accepted_for_declared_forward_priors_only", "scope": SCOPE}}

    def write(self, filename, data):
        path = self.directory / filename
        path.write_text(json.dumps(data))
        return {"path": filename, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}

    def evidence(self, fit_sha, reference, split):
        native = {"prior": "native", "modifier": "none", "status": "pass_scoped_validation", "reasons": [],
                  "source_original_group_ESS": dict.fromkeys(
                      ("full", "training", "tuning", "heldout", "actual_fitting_groups"), 2000),
                  "normalizers": [
                      {"seed": seed, "logZ_up_to_native_prior_event_constant": 0.0,
                       "integration_ESS": 2000, "relative_MCSE": 0.001} for seed in (1, 2)],
                  "normalizer_relative_difference": 0.0,
                  "tests": {key: {"KS": dict.fromkeys(OBSERVABLES, 0.01),
                                  "JS_bits": dict.fromkeys(OBSERVABLES, 0.01),
                                  "projected_KS": [0.01] * 32, "reasons": []}
                            for key in ("full", "heldout_original_groups")}}
        marginal = {"bank_js_bits": [0.01, 0.01], "split_reference_js_bits": [0.02] * 8}
        grids = {"12": marginal, "24": marginal}
        case = {"event": self.event, "fit_sha256": fit_sha, "reference_sha256": reference,
                "prior": "native", "modifier": "none", "split": split, "original_native_validation": native,
                "marginals_1d": dict.fromkeys(COORDINATES, grids),
                "marginals_2d": {"|".join(pair): grids for pair in combinations(COORDINATES, 2)}}
        cell = {"banks": [{"conditional_ks": 0.01}, {"conditional_ks": 0.01}],
                "split_reference_ks": [0.02] * 8}
        diagnostics = {name: {"bins": [copy.deepcopy(cell) for _ in range(3)]} for name in CONDITIONALS}
        return {"status": "pass", "scope": SCOPE, "upstream_fit_sha256": fit_sha, "reference_sha256": reference,
                "cases": [case], "conditional_native": {"event": self.event, "fit_sha256": fit_sha,
                                                       "bank_seeds": [1, 2], "diagnostics": diagnostics}}

    def load_fit(self, *, allow_scoped=True, allow_candidate=False):
        source = {"event": self.event, "analysis_id": "analysis", "analysis_label": GROUP, "authority": "LVK",
                  "waveform": {"name": "synthetic", "version": "v1"},
                  "release": {"id": "synthetic", "version": "v1", "review_status": "fixture", "evidence": []},
                  "files": [self.file], "settings": {"generation": self.generation}, "known_issues": [],
                  "provenance_gaps": [], "priors": {"description": "native", "measure": "synthetic",
                                                  "metadata_source": "synthetic"}}
        self.entry["validation"] = self.write("proof.json", self.proof)
        self.write("manifest.json", {
            "schema": "nal-collection-v1", "collection_id": self.identity, "family": "quasicircular",
            "coordinates": COORDINATES, "likelihood_backend": "native_geometric4_archive",
            "source_manifest": self.write("sources.json", {"schema": "nal-sources-v1", "analyses": [source]}),
            "requested_events": [self.event], "unresolved": [], "entries": [self.entry],
        })
        return Collection(self.root, self.identity).fit(
            self.event, allow_scoped=allow_scoped, allow_candidate=allow_candidate, grid_directory=self.directory)

    def add_repeat(self):
        self.generation["repeat-completed.json"] = "2" * 64
        proof = self.evidence("3" * 64, self.proof["reference_sha256"], dict(self.split, group_label_seed=2))
        proof["receipts"] = {"fit.json": proof["upstream_fit_sha256"],
                             "original_group_reference.npz": proof["reference_sha256"],
                             **dict.fromkeys(("source.json", "validation.json", "conditional.json", "pairwise.json"),
                                             "4" * 64)}
        self.proof["repeat_original_group_validation"] = proof
        return proof

    def test_conditional_scores_are_finite_unit_interval_numbers(self):
        self.load_fit()
        cell = self.proof["conditional_native"]["diagnostics"][CONDITIONALS[0]]["bins"][0]
        for bad in (float("nan"), float("inf"), -0.1, 1.1, True):
            for location in ("bank", "split reference"):
                with self.subTest(value=bad, location=location):
                    cell["banks"][0]["conditional_ks"] = bad if location == "bank" else 0.01
                    cell["split_reference_ks"][0] = bad if location == "split reference" else 0.02
                    with self.assertRaisesRegex(ValueError, "conditional KS"):
                        self.load_fit()

    def test_declared_independent_repeat_must_exist_and_pass(self):
        repeat = self.add_repeat()
        self.load_fit()
        repeat["status"] = "fail"
        with self.assertRaisesRegex(ValueError, "validation scope"):
            self.load_fit()
        del self.proof["repeat_original_group_validation"]
        with self.assertRaisesRegex(ValueError, "Missing required independent"):
            self.load_fit()

    def test_repeat_must_bind_the_exact_fit_and_use_a_distinct_split(self):
        repeat = self.add_repeat()
        repeat["cases"][0]["split"]["group_label_seed"] = self.split["group_label_seed"]
        with self.assertRaisesRegex(ValueError, "original-group assignment"):
            self.load_fit()
        repeat["cases"][0]["split"]["group_label_seed"] = 2
        repeat["receipts"]["fit.json"] = self.fit_sha
        with self.assertRaisesRegex(ValueError, "independent fit"):
            self.load_fit()

    def test_repeat_preserves_original_group_holdout_contract(self):
        repeat = self.add_repeat()
        split = repeat["cases"][0]["split"]
        split.update(train_fraction=0.5, heldout_fraction=0.3)
        with self.assertRaisesRegex(ValueError, "original-group assignment"):
            self.load_fit()
        split.update(train_fraction=0.4, heldout_fraction=0.4)
        for change in ({"train_fraction": 1, "tune_fraction": 0, "heldout_fraction": 0},
                       {"exact_original_weights": False}, {"no_reference_resampling_for_information": False},
                       {"fitting_group_count": 0}):
            with self.subTest(change=change):
                repeat["cases"][0]["split"] = dict(split, **change)
                with self.assertRaisesRegex(ValueError, "nonempty original-group holdout and exact weights"):
                    self.load_fit()

    def test_validation_proof_cannot_select_another_repeat_route(self):
        repeat = self.add_repeat()
        self.file["archive_member"] = "synthetic.h5"
        references = [self.proof["reference_sha256"], repeat["reference_sha256"]]
        self.proof["independent_group_reference_equivalence"] = {
            "reference_sha256": references, "identical_weights": True, "identical_other_coordinates": True,
            "group_partition_identical": True, "group_counts": [2000, 2000],
            "detector_mc_max_relative": 0.0, "detector_mc_allowed_relative": 4 * (2 ** -52),
        }
        self.load_fit()
        del self.proof["independent_group_reference_equivalence"]
        self.proof["alternate_waveform_comparison"] = {
            "first_status": "pass", "repeat_status": "pass", "alternate_group": GROUP,
            "alternate_source_sha256": self.file["sha256"],
            "repeat_reference_equivalence": {"byte_identical": True, "reference_sha256": references},
        }
        with self.assertRaisesRegex(ValueError, "source-declared comparison route"):
            self.load_fit()

    def test_repeat_identities_require_digests(self):
        repeat = self.add_repeat()
        repeat["upstream_fit_sha256"] = "invalid"
        repeat["receipts"]["fit.json"] = "invalid"
        repeat["cases"][0]["fit_sha256"] = "invalid"
        repeat["conditional_native"]["fit_sha256"] = "invalid"
        with self.assertRaisesRegex(ValueError, "exact coefficient and reference SHA256"):
            self.load_fit()

    def test_only_native_prior_acceptance_can_load(self):
        with self.assertRaisesRegex(ValueError, "explicitly acknowledge"):
            self.load_fit(allow_scoped=False)
        for label in ("accepted_for_declared_target", "candidate"):
            with self.subTest(label=label):
                self.entry["acceptance"]["status"] = label
                with self.assertRaisesRegex(ValueError, "native-prior acceptance"):
                    self.load_fit(allow_scoped=False, allow_candidate=True)
