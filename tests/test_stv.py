import contextlib
import gzip
import io
from pathlib import Path
import tempfile
import unittest
from stv.report import normalized_name
from stv.compression import cen1_5_19_compressor
from stv.cli import main
from stv.core import Monomer, active_arrays, censat_regions, convert, dominant_hor


def mon(start, name, strand="+"):
    return Monomer("chr1", start, start + 10, name, strand)


class ConversionTests(unittest.TestCase):
    def test_compressed_dimers_and_reverse_foreign_names(self):
        row = ["chr1", "0", "100", "H.3-5_6/4_5_6/4_2-1", "0", "-", "0", "100", "0,0,0"]
        compressed = cen1_5_19_compressor([row])[0]
        self.assertEqual(compressed[3], "H.3-(5_6/4_){2}2-1")
        self.assertEqual(normalized_name(compressed), "H.1-2(_6/4_5){n}-3")
        row[3] = "H.3_S2C18H2-E.2_1"
        self.assertEqual(normalized_name(row), "H.1_S2C18H2-E.2_3")

    def test_dominant_live_hor(self):
        records = [mon(0, "A.1"), mon(10, "BL.1"), mon(20, "CL.1"), mon(30, "BL.2")]
        self.assertEqual([(h, len(r)) for h, r in active_arrays(records)], [("BL", 2)])

    def test_forward_reverse_and_partial(self):
        for strand, tokens, expected in [
            ("+", ["1", "2", "3", "1"], ["H.1-3", "H.1"]),
            ("-", ["3", "2", "1", "3"], ["H.3-1", "H.3"]),
        ]:
            rows = convert(
                [mon(i * 10, "H." + t, strand) for i, t in enumerate(tokens)], "H"
            )
            self.assertEqual([r[3] for r in rows], expected)
            self.assertEqual(rows[-1][1:3], ["30", "40"])

    def test_foreign_monomers_do_not_set_maximum(self):
        records = [mon(0, "H.1"), mon(10, "F.99"), mon(20, "SF"), mon(30, "H.2")]
        self.assertEqual(convert(records, "H")[0][3], "H.1_F.99_SF_2")
        self.assertEqual(convert(records, "absent"), [])

    def test_gap_and_strand_change(self):
        rows = convert(
            [
                mon(0, "H.1"),
                mon(200, "H.2"),
                mon(210, "H.2", "-"),
                mon(220, "H.1", "-"),
            ],
            "H",
        )
        self.assertEqual([r[3] for r in rows], ["H.1", "H.2", "H.2-1"])
        self.assertEqual([r[5] for r in rows], ["+", "+", "-"])

    def test_hybrid_boundary(self):
        rows = convert([mon(0, "H.1/2"), mon(10, "H.3"), mon(20, "H.1/3")], "H")
        self.assertEqual([r[3] for r in rows], ["H.1/2_3", "H.1/3"])

    def test_censat_includes_mixtures_and_slash_hors(self):
        labels = [
            "hor_1(S1H1)",
            "active_hor_2(S2H1L)",
            "hor_3(S1H1,H2)",
            "hor_4(S4C20H7/8)",
            "mixedAlpha(S1H1,S2H1)",
            "mixedAlpha_1(S1H1)",
            "dhor(S1H1d)",
            "dhor_1(S2H1d)",
            "ct_1",
        ]
        regions = list(censat_regions([["chr1", "0", "10", label] for label in labels]))
        self.assertEqual(
            [hor for _, hor in regions],
            [
                "S1H1",
                "S2H1L",
                "S1H1,H2",
                "S4C20H7/8",
                "S1H1,S2H1",
                "S1H1",
                "S1H1d",
                "S2H1d",
            ],
        )


class CliTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def run_cli(self, text, extra=()):
        source = self.root / "input.bed.gz"
        with gzip.open(source, "wt") as handle:
            handle.write(text)
        with contextlib.redirect_stderr(io.StringIO()):
            return main([str(source), "-o", str(self.root / "out"), *extra])

    def test_empty(self):
        self.assertEqual(self.run_cli("track name=test\n\n# comment\n"), 0)
        self.assertEqual((self.root / "out/stv.bed").read_text(), "")
        self.assertEqual((self.root / "out/stv_stats.table").read_text(), "stv\n")

    def test_statistics_and_reproducibility(self):
        text = "chr1\t0\t10\tHL.1\t0\t+\nchr24\t0\t10\tHL.1\t0\t+\n"
        self.assertEqual(self.run_cli(text), 0)
        self.assertEqual(
            (self.root / "out/stv_stats.tsv").read_text().count("total\t1"), 2
        )
        before = (self.root / "out/stv.bed").read_bytes()
        self.assertEqual(self.run_cli(text), 0)
        self.assertEqual((self.root / "out/stv.bed").read_bytes(), before)

    def test_censat_containment_and_inactive_hors(self):
        annotation = self.root / "censat.bed"
        annotation.write_text("chr1\t10\t40\thor_1(S1H1)\n")
        text = "".join(
            f"chr1\t{i}\t{i+10}\t{name}\t0\t+\n"
            for i, name in [
                (0, "S1H1.1"),
                (10, "S1H1.1"),
                (20, "SF"),
                (30, "S1H1.2"),
                (40, "S1H1.1"),
            ]
        )
        self.assertEqual(self.run_cli(text), 0)
        self.assertEqual((self.root / "out/stv_raw.bed").read_text(), "")
        self.assertEqual(self.run_cli(text, ["--censat", str(annotation)]), 0)
        self.assertEqual(
            (self.root / "out/stv_raw.bed").read_text().split("\t")[1:4],
            ["10", "40", "S1H1.1_SF_2"],
        )

    def test_unnumbered_censat_includes_active_and_inactive_hors(self):
        annotation = self.root / "censat.bed"
        annotation.write_text(
            "chr1\t0\t20\tactive_hor(S1H1L)\n" "chr1\t20\t40\thor(S3H2-F)\n"
        )
        text = (
            "chr1\t0\t10\tS1H1L.1\t0\t+\n"
            "chr1\t10\t20\tS1H1L.2\t0\t+\n"
            "chr1\t20\t30\tS3H2-F.1\t0\t+\n"
            "chr1\t30\t40\tS3H2-F.2\t0\t+\n"
        )
        self.assertEqual(self.run_cli(text), 0)
        self.assertEqual(
            [
                line.split()[3]
                for line in (self.root / "out/stv_raw.bed").read_text().splitlines()
            ],
            ["S1H1L.1-2"],
        )
        for arguments in (["--censat", str(annotation)], [str(annotation)]):
            with self.subTest(arguments=arguments):
                self.assertEqual(self.run_cli(text, arguments), 0)
                self.assertEqual(
                    [
                        line.split()[3]
                        for line in (self.root / "out/stv_raw.bed")
                        .read_text()
                        .splitlines()
                    ],
                    ["S1H1L.1-2", "S3H2-F.1-2"],
                )
                self.assertEqual(
                    (self.root / "out/HOR_coords.bed").read_text(),
                    annotation.read_text(),
                )

    def test_active_outputs_are_filtered_without_recalling_variants(self):
        from unittest.mock import patch
        import stv.cli

        annotation = self.root / "censat.bed"
        annotation.write_text(
            "chr1\t0\t30\thor(S3H2-F)\n" "chr1\t30\t50\tactive_hor(S1H1L)\n"
        )
        text = (
            "chr1\t0\t10\tS3H2-F.1\t0\t+\n"
            "chr1\t10\t20\tS1H1L.1\t0\t+\n"
            "chr1\t20\t30\tS3H2-F.2\t0\t+\n"
            "chr1\t30\t40\tS1H1L.1\t0\t+\n"
            "chr1\t40\t50\tS1H1L.2\t0\t+\n"
        )
        self.assertEqual(self.run_cli(text), 0)
        output = self.root / "out"
        self.assertFalse((output / "active_hor/stv.bed").exists())
        with patch("stv.cli.convert", wraps=stv.cli.convert) as caller:
            self.assertEqual(self.run_cli(text, ["-c", str(annotation)]), 0)
            self.assertEqual(caller.call_count, 2)
        for full, active in (
            ("stv.bed", "active_hor/stv.bed"),
            ("stv_raw.bed", "active_hor/stv_raw.bed"),
        ):
            lines = (output / full).read_text().splitlines(keepends=True)
            self.assertEqual(len(lines), 2)
            self.assertEqual((output / active).read_text(), lines[1])
        self.assertIn("#2:S1H1L.1-2", (output / "active_hor/stv.bed").read_text())
        self.assertEqual(
            (output / "active_hor/stv_stats.tsv").read_text(),
            "chr1:30-50\ntotal\t1\nS1H1L.1-2\t1\n",
        )
        self.assertEqual(
            (output / "active_hor/stv_stats.table").read_text(),
            "stv\tchr1\nS1H1L.1-2\t1\n",
        )

    def test_empty_active_subset(self):
        annotation = self.root / "censat.bed"
        annotation.write_text("chr1\t0\t10\thor(S3H2-F)\n")
        self.assertEqual(
            self.run_cli("chr1\t0\t10\tS3H2-F.1\t0\t+\n", ["-c", str(annotation)]), 0
        )
        for name in (
            "active_hor/stv.bed",
            "active_hor/stv_raw.bed",
            "active_hor/stv_stats.tsv",
        ):
            self.assertEqual((self.root / "out" / name).read_text(), "")
        self.assertEqual(
            (self.root / "out/active_hor/stv_stats.table").read_text(), "stv\n"
        )

    def test_mixture_targets_and_categories_follow_censat_labels(self):
        annotation = self.root / "censat.bed"
        regions = [
            ("active_hor(S1H1L)", ["S1H1L.1", "S1H1L.2"]),
            ("hor(S2C16H2-A,B)", ["S2C16H2-B.1", "S2C16H2-A.9", "S2C16H2-B.2"]),
            ("mixedAlpha(S3H1,S1H1L)", ["S1H1L.1", "S3H1.9", "S1H1L.2"]),
            ("hor(S4C20H7/8)", ["S4C20H7/8.1", "S4C20H7/8.2"]),
            ("hor(S5H1L)", ["S5H1L.1", "S5H1L.2"]),
            ("dhor(S1H1d)", ["S1H1d.1", "S1H1d.2"]),
        ]
        position, labels, monomers = 0, [], []
        for label, names in regions:
            start = position
            for name in names:
                monomers.append(f"chr1\t{position}\t{position+10}\t{name}\t0\t+\n")
                position += 10
            labels.append(f"chr1\t{start}\t{position}\t{label}\n")
        annotation.write_text("".join(labels))
        self.assertEqual(self.run_cli("".join(monomers), ["-c", str(annotation)]), 0)
        output = self.root / "out"
        names = [
            r.split()[3] for r in (output / "stv_raw.bed").read_text().splitlines()
        ]
        self.assertEqual(
            names,
            [
                "S1H1L.1-2",
                "S2C16H2-B.1_S2C16H2-A.9_2",
                "S1H1L.1_S3H1.9_2",
                "S4C20H7/8.1-2",
                "S5H1L.1-2",
                "S1H1d.1-2",
            ],
        )
        full = (output / "stv.bed").read_text().splitlines(keepends=True)
        for category, indices in {
            "active_hor": [0],
            "hor": [1, 3, 4],
            "mixedAlpha": [2],
            "dhor": [5],
        }.items():
            with self.subTest(category=category):
                self.assertEqual(
                    (output / category / "stv.bed").read_text(),
                    "".join(full[i] for i in indices),
                )
                self.assertEqual(len(list((output / category).iterdir())), 5)
                self.assertEqual(
                    (output / category / "HOR_coords.bed").read_text(),
                    "".join(labels[i] for i in indices),
                )
                self.assertIn(
                    f"total\t{len(indices)}\n",
                    (output / category / "stv_stats.tsv").read_text(),
                )
        self.assertEqual(
            (output / "HOR_coords.bed").read_text(), annotation.read_text()
        )
        self.assertFalse((output / "stv.active.bed").exists())
        self.assertEqual(
            {p.name for p in output.iterdir() if p.is_dir()},
            {"active_hor", "hor", "dhor", "mixedAlpha"},
        )

    def test_mixture_ties_and_sf_only(self):
        self.assertEqual(
            dominant_hor([mon(0, "SF"), mon(10, "B.1"), mon(20, "A.1")]), "B"
        )
        self.assertIsNone(dominant_hor([mon(0, "SF")]))
        annotation = self.root / "censat.bed"
        annotation.write_text("chr1\t0\t10\tmixedAlpha(S1H1,S2H1)\n")
        self.assertEqual(
            self.run_cli("chr1\t0\t10\tSF\t0\t+\n", ["-c", str(annotation)]), 0
        )
        self.assertEqual(
            (self.root / "out/mixedAlpha/HOR_coords.bed").read_text(),
            annotation.read_text(),
        )
        self.assertEqual((self.root / "out/hor/HOR_coords.bed").read_text(), "")
        for category in ("active_hor", "hor", "dhor", "mixedAlpha"):
            self.assertEqual((self.root / "out" / category / "stv.bed").read_text(), "")
            self.assertEqual(
                (self.root / "out" / category / "stv_stats.table").read_text(), "stv\n"
            )

    def test_no_category_dirs_keeps_top_level_reports(self):
        annotation = self.root / "censat.bed"
        annotation.write_text("chr1\t0\t10\tactive_hor(S1H1L)\n")
        text = "chr1\t0\t10\tS1H1L.1\t0\t+\n"
        self.assertEqual(
            self.run_cli(text, ["-c", str(annotation), "--no-category-dirs"]), 0
        )
        output = self.root / "out"
        expected = {
            "stv.bed",
            "stv_raw.bed",
            "stv_stats.tsv",
            "stv_stats.table",
            "HOR_coords.bed",
        }
        self.assertEqual({p.name for p in output.iterdir()}, expected)
        before = {name: (output / name).read_bytes() for name in expected}
        self.assertEqual(self.run_cli(text, ["-c", str(annotation)]), 0)
        for name, content in before.items():
            self.assertEqual((output / name).read_bytes(), content)
        # Disabling subsets on a rerun leaves existing directories untouched.
        sentinel = output / "active_hor/HOR_coords.bed"
        sentinel.write_text("existing report\n")
        self.assertEqual(
            self.run_cli(text, ["-c", str(annotation), "--no-category-dirs"]), 0
        )
        self.assertEqual(sentinel.read_text(), "existing report\n")

    def test_censat_colors_pool_array_names_not_the_whole_file(self):
        annotation = self.root / "censat.bed"
        annotation.write_text(
            "chr1\t0\t10\thor_1(S1H1)\n"
            "chr1\t10\t190\thor_2(S1H1)\n"
            "chr2\t0\t1000\thor(S2H1)\n"
            "chr3\t0\t10\tmixedAlpha(S1H1,S3H1)\n"
        )
        text = "chr1\t0\t10\tS1H1.1\t0\t+\n"
        text += "".join(
            f"chr1\t{i}\t{i+10}\tS1H1.{1 if j % 2 == 0 else 2}\t0\t+\n"
            for j, i in enumerate(range(10, 190, 10))
        )
        text += "".join(
            f"chr2\t{i}\t{i+10}\tS2H1.1\t0\t+\n" for i in range(0, 1000, 10)
        )
        text += "chr3\t0\t10\tS1H1.1\t0\t+\n"
        for common in (False, True):
            args = ["-c", str(annotation)] + (["--highlight-common"] if common else [])
            self.assertEqual(self.run_cli(text, args), 0)
            rows = [
                line.split()
                for line in (self.root / "out/stv.bed").read_text().splitlines()
            ]

            def muted(row):
                return all(150 <= int(value) <= 220 for value in row[8].split(","))

            # 1/10 is rare; 9/10 is common despite 100 variants of another HOR.
            self.assertEqual(muted(rows[0]), common)
            self.assertTrue(all(muted(row) == (not common) for row in rows[1:10]))
            self.assertEqual(len({row[8] for row in rows[1:10]}), 1)
            # A mixed array with the same dominant HOR has its own denominator.
            self.assertEqual(muted(rows[-1]), not common)
            mixed = (self.root / "out/mixedAlpha/stv.bed").read_text().split()[8]
            self.assertEqual(mixed, rows[-1][8])

    def test_invalid_input_preserves_output(self):
        self.assertEqual(self.run_cli("chr1\t0\t10\tHL.1\t0\t+\n"), 0)
        before = (self.root / "out/stv.bed").read_bytes()
        self.assertEqual(
            self.run_cli("chr1\t20\t30\tHL.1\t0\t+\nchr1\t0\t10\tHL.1\t0\t+\n"), 1
        )
        self.assertEqual((self.root / "out/stv.bed").read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
