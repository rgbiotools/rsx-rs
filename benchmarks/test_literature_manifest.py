import tempfile
import unittest
from pathlib import Path

from benchmarks.check_literature_manifest import load_rows, validate
from benchmarks.run_literature_benchmarks import read_manifest

MANIFEST = Path(__file__).with_name("literature_datasets.tsv")


class LiteratureManifestTests(unittest.TestCase):
    def test_load_rows_skips_comment_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "literature_datasets.tsv"
            manifest.write_text(
                "dataset\tsource\taccession\tgenome\tbenchmark_role\tcommands\tnotes\n"
                "danio_albolineatus\tRADSex paper workflow\tPRJNA548074\tNA\tliterature panel\tprocess,depth\trow\n"
                "\n"
                "# note for operators\n"
                "# hippoglossus_stenolepis\tvalidation\tTBD\tNA\tvalidation\tprocess\tcommented\n"
            )

            rows = load_rows(manifest)

            self.assertEqual([row["dataset"] for row in rows], ["danio_albolineatus"])
            self.assertEqual(
                [dataset.name for dataset in read_manifest(manifest)], ["danio_albolineatus"]
            )

    def errors_with(self, line):
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "literature_datasets.tsv"
            manifest.write_text(MANIFEST.read_text() + line + "\n")
            return validate(manifest)

    def test_validate_accepts_the_shipped_manifest(self):
        self.assertEqual(validate(MANIFEST), [])

    def test_validate_rejects_a_placeholder_accession(self):
        columns = "\tvalidation\t{}\tNA\tvalidation\tprocess,distrib,signif,freq,depth\tnote"
        for start in ("", "# "):
            row = start + "xenopus_borealis" + columns
            for placeholder in ("[INSERT SRA for RAD data]", "TBD", ""):
                errors = self.errors_with(row.format(placeholder))
                self.assertEqual(
                    errors, [f"xenopus_borealis accession is not a BioProject: {placeholder!r}"]
                )
            self.assertEqual(self.errors_with(row.format("PRJNA319044")), [])

    def test_validate_accepts_a_sentence_as_comment(self):
        self.assertEqual(self.errors_with("# Datasets outside fish"), [])


if __name__ == "__main__":
    unittest.main()
