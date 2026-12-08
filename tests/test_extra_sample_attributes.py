import io
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import polars as pl
from streamlit.testing.v1 import AppTest

import mag2ena

with patch.object(sys, "path", [str(mag2ena.PROJECT_DIR / "App"), *sys.path]):
    from modules import submit


class ExtraSampleAttributeTests(unittest.TestCase):
    def test_downloaded_template_marks_only_required_headers(self):
        fields = submit.load_fields_from_xml(submit.CHECKLIST_XML)
        with patch.object(submit.st, "download_button") as download:
            app = AppTest.from_string("from modules import submit\nsubmit.runUI()").run()
        self.assertFalse(app.exception)
        template = next(call.kwargs["data"] for call in download.call_args_list
                        if call.kwargs.get("file_name") == "metadata_template.tsv")
        expected = [f"{name} *" for name, field in fields.items() if field["mandatory"]] + ["host"]
        self.assertEqual(list(pd.read_csv(io.BytesIO(template), sep="\t").columns), expected)
        self.assertEqual(list(submit.load_tsv_into_schema(io.BytesIO(template), fields)), [*fields, "host"])
        bundled = (mag2ena.PROJECT_DIR / "template.tsv").read_text().splitlines()[0].split("\t")
        self.assertEqual(bundled, expected)
        baseline = (submit.BASELINE_DIR / "metadata.tsv").read_text().splitlines()[0].split("\t")
        self.assertEqual(baseline, expected)
        self.assertTrue(any("asterisks in place" in caption.value for caption in app.caption))

    def test_marked_and_plain_required_header_conflict_is_reported(self):
        with self.assertRaisesRegex(ValueError, "Duplicate metadata column: sample_name"):
            submit.load_tsv_into_schema(io.StringIO("sample_name\tsample_name*\na\tb\n"),
                                        {"sample_name": {"mandatory": True}})

    def test_create_and_fill_column_in_web_editor(self):
        app = AppTest.from_string("from modules import submit\nsubmit.runUI()")
        app.run()
        app.toggle(key="use_example_toggle").set_value(True).run()
        original = app.session_state["metadata_df"].copy()

        def add_column(name):
            app.text_input(key=f"new_column_name_{app.session_state['editor_key']}").input(name)
            next(button for button in app.button if button.label == "Add to table").click().run()
            self.assertFalse(app.exception)

        app.session_state["validated_df"] = original
        fields = submit.load_fields_from_xml(submit.CHECKLIST_XML)
        required = [name for name, field in fields.items() if field["mandatory"]]
        self.assertIn("assembly software", required)
        self.assertEqual(list(original.columns), [*required, "host"])
        self.assertEqual(len(original), 6)
        self.assertEqual(original["host"].dropna().tolist(), ["Homo sapiens"])
        self.assertEqual(set(original["sample_name"]), {
            p.name.removesuffix(".fasta.gz") for p in (submit.BASELINE_DIR / "fasta").glob("*.fasta.gz")
        })
        add_column(" study code ")
        with self.assertRaises(KeyError):
            app.session_state["validated_df"]
        added = app.session_state["metadata_df"]
        self.assertEqual(added.columns[-1], "study code")
        self.assertTrue(added["study code"].isna().all())
        pd.testing.assert_frame_equal(added.drop(columns="study code"), original)

        app.selectbox(key="fill_col").select("study code").run()
        app.text_input(key="fill_val_text").input("0012")
        app.button(key="btn_fill_apply").click().run()
        for invalid in ("HOST", "ENA-CHECKLIST", "_index", " "):
            add_column(invalid)
            self.assertTrue(app.error)
            self.assertEqual(list(app.session_state["metadata_df"].columns), list(added.columns))
        add_column("host tissue sampled")
        self.assertTrue(app.session_state["metadata_df"]["study code"].eq("0012").all())

    def test_web_and_cli_submit_extra_fields_per_sample(self):
        example = pd.read_csv(submit.EXAMPLES_DIR / "metadata.tsv", sep="\t", dtype=str)
        frame = example.iloc[[0] * 101].reset_index(drop=True)
        frame["sample_name"] = [f"mag_{i}" for i in frame.index]
        frame["host"] = ""
        frame.loc[100, "host"] = "Homo sapiens"
        frame["host note"] = ""
        frame.loc[100, "host note"] = "gut & intestine"
        frame["study code"] = "0012"
        frame["literal text *"] = "NA*"
        frame["ENA-CHECKLIST"] = "from input"
        fields = submit.load_fields_from_xml(submit.CHECKLIST_XML)
        headers = [f"{col} *" if fields.get(col, {}).get("mandatory") else col for col in frame]
        tsv = frame.to_csv(sep="\t", index=False, header=headers).encode()
        imported = submit.load_tsv_into_schema(io.BytesIO(tsv), fields)
        self.assertEqual(list(imported.columns), [
            *fields, "host", "host note", "study code", "literal text *",
        ])
        imported.loc[100, "host note"] = "gut & colon"
        records = pl.from_pandas(imported).to_dicts()

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "metadata.tsv"
            source.write_bytes(tsv)
            prepared = root / "prepared.tsv"
            self.assertEqual(mag2ena.main([
                "--metadata", str(source), "--prepared-metadata-out", str(prepared),
                "--prepare-only",
            ]), 0)
            cli_rows = pl.read_csv(prepared, separator="\t", infer_schema_length=0).to_dicts()
            cli_xml = mag2ena._build_metadata_xml(cli_rows, {}, "PRJEB1")

            with (
                patch.object(submit, "SUBMISSIONS_DIR", root),
                patch.object(submit.manager, "store_start"),
                patch.object(submit, "validate_submission_taxonomy_records", return_value=[]),
                patch.object(submit.requests, "post", side_effect=ConnectionError("offline")) as post,
                self.assertRaisesRegex(ConnectionError, "offline"),
            ):
                submit._submission_task_impl(records, {
                    "study_accession": "PRJEB1", "portal": "Testing",
                    "ena_user": "test", "ena_password": "test",
                }, {})
            web_xml = post.call_args.kwargs["files"]["file"][1]

        for xml, note in [(web_xml, "gut & colon"), (cli_xml, "gut & intestine")]:
            samples = ET.fromstring(xml).findall("./SAMPLE_SET/SAMPLE")
            self.assertEqual(len(samples), 101)
            for sample in samples:
                pairs = [(a.findtext("TAG"), a.findtext("VALUE"))
                         for a in sample.findall("./SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE")]
                attrs = dict(pairs)
                self.assertEqual(len(pairs), len(attrs))
                self.assertEqual(attrs["study code"], "0012")
                self.assertEqual(attrs["literal text *"], "NA*")
                self.assertFalse(any(f"{name} *" in attrs for name in fields))
                self.assertEqual(attrs["ENA-CHECKLIST"], "ERC000047")
                if sample.get("alias") == "mag_100":
                    self.assertEqual(attrs["host"], "Homo sapiens")
                    self.assertEqual(attrs["host note"], note)
                else:
                    self.assertNotIn("host", attrs)
                    self.assertNotIn("host note", attrs)

    def test_web_import_rejects_ambiguous_attribute_names(self):
        for header in ["host\thost", "host\t", "_index\thost"]:
            with self.subTest(header=header), self.assertRaises(ValueError):
                submit.load_tsv_into_schema(io.StringIO(header + "\nfirst\tsecond\n"), {})
