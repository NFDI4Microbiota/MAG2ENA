import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import requests

with patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "App"), *sys.path]):
    from modules import submit
    from utils import submission_receipt, tasks


class WebSubmissionAccountingTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.job = Mock(id="job", kwargs={"email": "researcher@example.org"})
        self.logs = self.root / self.job.id
        fields = submit.load_fields_from_xml(submit.CHECKLIST_XML)
        frame = submit.load_tsv_into_schema(submit.BASELINE_DIR / "metadata.tsv", fields)
        self.records = frame.iloc[:2].fillna("").to_dict("records")
        self.paths = {}
        for record, alias in zip(self.records, ["first", "second"]):
            record["sample_name"] = alias
            path = self.root / (alias + ".fasta.gz")
            with gzip.open(path, "wt") as handle:
                handle.write(">one\nACGT\n>two\nGGCC\n")
            self.paths[alias] = str(path)
        self.submission = dict(portal="Testing", study_accession="PRJEB123", ena_user="test_account",
                               ena_password="test_password")
        self.enterContext(patch.object(submit, "SUBMISSIONS_DIR", self.root))
        self.enterContext(patch.object(submit, "get_current_job", return_value=self.job))
        self.enterContext(patch.object(submit.manager, "store_start"))
        self.enterContext(patch.object(submit, "validate_submission_taxonomy_records", return_value=[]))
        post = self.enterContext(patch.object(submit.requests, "post"))
        post.return_value.json.return_value = {"_links": {"poll": {"href": "https://example.invalid/poll"}}}
        self.get = self.enterContext(patch.object(submit.requests, "get"))
        self.java = self.enterContext(patch.object(submit.subprocess, "run"))
        self.accepted = "The following analysis accession was assigned to the submission: ERZ123"
        self.java.return_value = subprocess.CompletedProcess([], 0, "", self.accepted)
        self.email = self.enterContext(patch.object(tasks, "send_job_email"))
        self.status = self.enterContext(patch.object(tasks.manager, "store_result"))

    def run_job(self, body, success=True, failed=False):
        self.get.return_value = Mock(status_code=200, text=(
            f'<RECEIPT success="{str(success).lower()}">{body}</RECEIPT>'
        ))
        if failed:
            with self.assertRaises(RuntimeError):
                submit.submission_task(self.records, self.submission, self.paths)
            tasks._on_failure(self.job, None)
            self.status.assert_called_once_with("job", tasks.TaskStatus.FAILURE)
            self.email.assert_called_once_with("researcher@example.org", "job", "failed")
        else:
            result = submit.submission_task(self.records, self.submission, self.paths)
            tasks._on_success(self.job, None, result)
            self.email.assert_called_once_with("researcher@example.org", "job", "success")
        result = json.loads((self.logs / "result.json").read_text())
        self.assertEqual(result["expected"], result["submitted"] + result["errors"])
        self.assertEqual(result["complete"], not failed)
        return result

    def test_partial_receipt_submits_only_acknowledged_requested_sample(self):
        result = self.run_job('<SAMPLE alias="first" accession="ERS1"/>'
                              '<SAMPLE alias="other" accession="ERS9"/>', failed=True)
        self.assertEqual(result["submitted"], 1)
        self.assertIn("second", (self.logs / "error.txt").read_text())
        self.java.assert_called_once()
        self.assertIn("-test", self.java.call_args.args[0])

    def test_rejected_receipt_accounts_for_every_sample(self):
        result = self.run_job("<MESSAGES><ERROR>Sample rejected</ERROR></MESSAGES>", False, True)
        self.java.assert_not_called()
        self.assertEqual((result["errors"], result["metadata_errors"]), (2, 1))
        self.assertIn("Sample rejected", (self.logs / "error.txt").read_text())

    def test_nonzero_exit_and_validation_only_both_fail(self):
        self.java.side_effect = [
            subprocess.CompletedProcess([], 1, self.accepted, "test_password backend failure"),
            subprocess.CompletedProcess([], 0, "Submission(s) validated successfully.", ""),
        ]
        result = self.run_job('<SAMPLE alias="first" accession="ERS1"/>'
                              '<SAMPLE alias="second" accession="ERS2"/>', failed=True)
        self.assertEqual(result["errors"], 2)
        log = (self.logs / "error.txt").read_text()
        self.assertIn("backend failure", log)
        self.assertNotIn("test_password", log)

    def test_recognized_existing_sample_and_new_registration_can_complete(self):
        result = self.run_job('<SAMPLE alias="first" accession="ERS1"/><MESSAGES><ERROR>'
                              'The sample already exists, alias: "second", accession: "ERS2"'
                              '</ERROR></MESSAGES>', False)
        self.assertEqual(result["submitted"], 2)

    def test_rejected_batch_with_unscoped_error_never_uploads(self):
        result = self.run_job('<SAMPLE alias="first" accession="ERS1"/>'
                              '<SAMPLE alias="second" accession="ERS2"/>'
                              '<MESSAGES><ERROR>Submission rejected</ERROR></MESSAGES>', False, True)
        self.java.assert_not_called()
        self.assertEqual(result["errors"], 2)

    def test_conflicting_accessions_and_unrelated_error_do_not_authorize_assembly(self):
        result = self.run_job('<SAMPLE alias="first" accession="ERS1"/>'
                              '<SAMPLE alias="first" accession="ERS9"/><MESSAGES><ERROR>'
                              'Invalid sample alias: "second", accession: "ERS2"</ERROR></MESSAGES>',
                              False, True)
        self.java.assert_not_called()
        self.assertEqual(result["metadata_errors"], 2)

    def test_poll_http_error_stops_before_assembly(self):
        self.get.return_value = Mock(status_code=403)
        self.get.return_value.raise_for_status.side_effect = requests.HTTPError("403 Forbidden")
        with self.assertRaises(requests.HTTPError):
            submit.submission_task(self.records, self.submission, self.paths)
        self.java.assert_not_called()
        self.get.assert_called_once()
        self.assertEqual(json.loads((self.logs / "result.json").read_text())["errors"], 2)

    def test_pending_receipt_times_out(self):
        self.get.return_value = Mock(status_code=202)
        with (patch.object(submission_receipt.time, "monotonic", side_effect=[0, 0, 6]),
              patch.object(submission_receipt.time, "sleep"),
              self.assertRaises(TimeoutError)):
            submission_receipt.poll_receipt("https://example.invalid/poll", ("test", "test"), timeout=5)
