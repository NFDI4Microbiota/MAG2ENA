import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from App.utils.taxonomy import resolve_species_taxon

with patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "App"), *sys.path]):
    from modules import submit


class WebTaxonomyTests(unittest.TestCase):
    def setUp(self):
        self.node = {
            "taxId": "1308", "rank": "species", "submittable": "true",
            "scientificName": "Streptococcus thermophilus",
            "otherNames": ["Streptococcus salivarius subsp. thermophilus:synonym"],
        }

    def test_batch_uses_unique_verified_synonym(self):
        result = resolve_species_taxon(
            "Streptococcus salivarius subsp. thermophilus",
            searcher=lambda _: [self.node, self.node], fetcher=lambda _: self.node,
        )
        self.assertEqual(result, {"tax_id": "1308", "scientific_name": self.node["scientificName"]})

    def test_batch_abstains_for_unverified_or_ambiguous_names(self):
        name = self.node["scientificName"]
        for query, records, current in [
            ("Streptococcus thermo", [self.node], self.node),
            (name, [self.node, dict(self.node, taxId="999")], self.node),
            (name, [self.node], {"_error": "timeout"}),
            (name, [self.node], dict(self.node, taxId="999")),
            (name, [self.node], dict(self.node, rank="strain")),
            (name, [self.node], dict(self.node, metagenome="true")),
            (name, [self.node], dict(self.node, submittable="false")),
        ]:
            with self.subTest(query=query, records=records, current=current):
                self.assertIsNone(resolve_species_taxon(query, searcher=lambda _: records,
                                                        fetcher=lambda _: current))

    def test_editor_and_worker_reject_swapped_pair(self):
        record = {"sample_name": "mag", "tax_id": "1308", "organism": "Akkermansia muciniphila"}
        fields = submit.load_fields_from_xml(submit.CHECKLIST_XML)
        with patch.object(submit, "_fetch_ena_taxon", return_value=self.node):
            errors = submit.validate_dataframe(pd.DataFrame([record]), fields)
        self.assertEqual(errors["field"].tolist(), ["organism"])
        self.assertIn("ORGANISM_TAX_ID_MISMATCH", errors.iloc[0]["expected"])
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(submit, "SUBMISSIONS_DIR", Path(tmp)),
            patch.object(submit.manager, "store_start"),
            patch.object(submit, "fetch_ena_taxon", return_value=self.node),
            patch.object(submit.requests, "post") as post,
            self.assertRaisesRegex(ValueError, "ORGANISM_TAX_ID_MISMATCH"),
        ):
            submit._submission_task_impl([record], {"portal": "Testing"}, {})
        post.assert_not_called()
