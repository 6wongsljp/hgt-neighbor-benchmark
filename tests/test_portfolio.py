"""Focused regressions for portfolio v1 published-summary reanalysis (synthetic only)."""

import csv
import io
import sys
from pathlib import Path
import unittest
from decimal import Decimal

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from hgt_portfolio import portfolio as p

HEADER = ["method", "coacquisitions with known positions",
          "neighbor (max 0 intervening genes) percentage",
          "neighbor (max 1 intervening genes) percentage",
          "neighbor (max 2 intervening genes) percentage",
          "neighbor (max 3 intervening genes) percentage",
          "transfer threshold"]


def make_tsv(rows):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t")
    w.writerow(HEADER)
    for r in rows:
        w.writerow(r)
    return buf.getvalue()


def row(method, count, m0, m1, thr):
    return [method, str(count), str(m0), str(m1), "0.5", "0.6", str(thr)]


def full_row(method, count, m0, m1, thr, extra=""):
    # 29-col real header order: method, count, then max0 pct at idx3, max1 pct at idx9, threshold last
    cells = [""] * 29
    cells[0] = method
    cells[1] = str(count)
    cells[3] = str(m0)
    cells[9] = str(m1)
    cells[17] = "0.5"
    cells[23] = "0.6"
    cells[28] = str(thr)
    cells[2] = "1"
    cells[6] = "0.1"
    return cells


def full_tsv(rows):
    import csv as _csv
    import io as _io
    hdr = ["method", "coacquisitions with known positions",
           "neighbors (0 intervening genes)",
           "neighbor (max 0 intervening genes) percentage",
           "cotransfer and neighbor (max 0 intervening genes)",
           "cotransfer and neighbor (max 0 intervening genes) percentage",
           "expected percentage of neighboring coacquisitions (max 0 intervening genes)",
           "observed minus expected percentage of neighboring coacquisitions (max 0 intervening genes)",
           "neighbors (1 intervening genes)",
           "neighbor (max 1 intervening genes) percentage",
           "cotransfer and neighbor (max 1 intervening genes)",
           "cotransfer and neighbor (max 1 intervening genes) percentage",
           "expected percentage of neighboring coacquisitions (max 1 intervening genes)",
           "observed minus expected percentage of neighboring coacquisitions (max 1 intervening genes)",
           "neighbors (2 intervening genes)",
           "neighbor (max 2 intervening genes) percentage",
           "cotransfer and neighbor (max 2 intervening genes)",
           "cotransfer and neighbor (max 2 intervening genes) percentage",
           "expected percentage of neighboring coacquisitions (max 2 intervening genes)",
           "observed minus expected percentage of neighboring coacquisitions (max 2 intervening genes)",
           "neighbors (3 intervening genes)",
           "neighbor (max 3 intervening genes) percentage",
           "cotransfer and neighbor (max 3 intervening genes)",
           "cotransfer and neighbor (max 3 intervening genes) percentage",
           "expected percentage of neighboring coacquisitions (max 3 intervening genes)",
           "observed minus expected percentage of neighboring coacquisitions (max 3 intervening genes)",
           "cotransfers", "cotransfer percentage", "transfer threshold"]
    buf = _io.StringIO()
    w = _csv.writer(buf, delimiter="\t")
    w.writerow(hdr)
    for r in rows:
        w.writerow(r)
    return buf.getvalue()


class PortfolioRulesTest(unittest.TestCase):
    def test_conflict_withholds_touched_count(self):
        tsv = full_tsv([
            full_row("count.ml", 100, "1.0", "2.0", "0.5"),
            full_row("ale", 100, "0.5", "1.0", "0.5"),
            full_row("ale", 200, "0.5", "1.0", "0.11"),
            full_row("ale", 300, "0.5", "1.0", "0.11"),
            full_row("count.ml", 200, "1.0", "2.0", "0.9"),
            full_row("ale", 400, "0.5", "1.0", "0.7"),
            full_row("count.ml", 400, "1.0", "2.0", "0.7"),
        ])
        parsed = p.parse_summary_text(tsv)
        comp = p.build_comparison(parsed, endpoints=("max1",))
        self.assertEqual(len(comp["conflicts"]), 1)
        self.assertEqual(comp["quarantined"], [2, 3])
        got = [pt["count"] for pt in comp["endpoints"]["max1"]["points"]]
        # count 200 touched by disputed ale group -> withheld even though a clean row exists
        self.assertEqual(got, [100, 400])

    def test_no_match_reports_unsupported(self):
        tsv = full_tsv([
            full_row("count.ml", 100, "1.0", "2.0", "0.5"),
            full_row("ale", 200, "0.5", "1.0", "0.5"),
        ])
        comp = p.build_comparison(p.parse_summary_text(tsv), endpoints=("max1",))
        self.assertEqual(comp["endpoints"]["max1"]["points"], [])
        uns = comp["endpoints"]["max1"]["unsupported"]
        self.assertEqual(uns["no_ale_row"], [100])
        self.assertEqual(uns["no_count_ml_row"], [200])

    def test_invalid_missing_never_zero_filled(self):
        tsv = full_tsv([
            full_row("count.ml", 100, "1.0", "2.0", "0.5"),
            full_row("ale", 100, "", "1.0", "0.5"),  # missing max0
            full_row("count.ml", 0, "1.0", "2.0", "0.6"),  # invalid count
            full_row("ale", 500, "500.0", "1.0", "0.6"),  # invalid pct
        ])
        parsed = p.parse_summary_text(tsv)
        self.assertGreater(parsed["missing"], 0)
        self.assertGreater(parsed["invalid"], 0)
        comp = p.build_comparison(parsed, endpoints=("max0", "max1"))
        # Missing/invalid cells are reported, never zero-filled: max0 has no
        # usable ALE row at 100, while max1 still matches on its own valid cells.
        self.assertEqual(comp["endpoints"]["max0"]["points"], [])
        self.assertEqual(len(comp["endpoints"]["max1"]["points"]), 1)
        pt = comp["endpoints"]["max1"]["points"][0]
        self.assertEqual(pt["count"], 100)

    def test_percentage_point_arithmetic_not_percent_change(self):
        # 2.0 minus 0.5 must be 1.5 percentage points, not 300%.
        tsv = full_tsv([
            full_row("count.ml", 100, "1.0", "2.0", "0.5"),
            full_row("ale", 100, "0.5", "0.5", "0.5"),
        ])
        comp = p.build_comparison(p.parse_summary_text(tsv), endpoints=("max1",))
        pt = comp["endpoints"]["max1"]["points"][0]
        self.assertEqual(Decimal(pt["contrast_pp"]), Decimal("1.5"))

    def test_deterministic_svg(self):
        tsv = full_tsv([
            full_row("count.ml", 100, "1.0", "2.0", "0.5"),
            full_row("ale", 100, "0.5", "1.0", "0.5"),
        ])
        comp = p.build_comparison(p.parse_summary_text(tsv))
        self.assertEqual(p.render_svg(comp), p.render_svg(comp))

    def test_numeric_threshold_equivalence_without_method_conflation(self):
        tsv = full_tsv([
            full_row("count.ml", 100, "1.0", "2.0", "0.50"),
            full_row("count.ml", 200, "1.0", "2.0", "0.5"),  # same method+number -> conflict
            full_row("ale", 100, "0.5", "1.0", "0.5"),  # same number, other method -> fine
        ])
        comp = p.build_comparison(p.parse_summary_text(tsv), endpoints=("max1",))
        self.assertEqual(len(comp["conflicts"]), 1)
        key = list(comp["conflicts"])[0]
        self.assertEqual(key[0], "count ml")


class DemoCliProvenanceTest(unittest.TestCase):
    """End-to-end regression: run the CLI as the README shows and check labels.

    Uses the shipped synthetic fixtures, expects the same matches and
    contrasts as the fixture design (counts 100 and 200; rows 4-5
    quarantined), and proves reruns are byte-identical.
    """

    def _run_demo(self, out_dir, extra=()):
        import json as _json
        import os as _os
        import subprocess as _sp
        root = Path(__file__).resolve().parents[1]
        env = dict(_os.environ)
        env["PYTHONPATH"] = str(root / "src")
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        cmd = [_os.environ.get("PYTHON", sys.executable), "-m",
               "hgt_portfolio.portfolio",
               "--summary-tsv", str(root / "fixtures" / "synthetic_summary.tsv"),
               "--peak-tsv", str(root / "fixtures" / "synthetic_peak.tsv"),
               "--out-dir", str(out_dir)] + list(extra)
        r = _sp.run(cmd, capture_output=True, text=True, env=env, cwd=str(root))
        self.assertEqual(r.returncode, 0, msg=r.stderr)
        return _json.loads((out_dir / "portfolio.json").read_text())

    def test_demo_labels_matches_contrasts_and_determinism(self):
        import tempfile as _tf
        with _tf.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            payload = self._run_demo(tmp / "run1", ["--demo"])
            # Labels in JSON.
            self.assertTrue(payload["synthetic"])
            self.assertIn("SYNTHETIC DEMO", payload["provenance"])
            self.assertIn("synthetic_summary.tsv", payload["provenance"])
            self.assertIn("not a reanalysis of published summaries",
                          payload["scope"])
            self.assertNotIn("retrospective audit", payload["scope"])
            # Same expected synthetic matches and contrasts (unchanged rules).
            for ep, want in (("max1", {"100": "1.0", "200": "1.3"}),
                             ("max0", {"100": "0.5", "200": "0.8"})):
                pts = payload["endpoints"][ep]["points"]
                self.assertEqual([pt["count"] for pt in pts], [100, 200])
                self.assertEqual({str(pt["count"]): pt["contrast_pp"]
                                  for pt in pts}, want)
            self.assertEqual(payload["quarantined_rows"], [4, 5])
            self.assertEqual(payload["disputed_counts"], [300, 400])
            # Labels in Markdown, SVG and CSVs, each readable standalone.
            md = (tmp / "run1" / "report.md").read_text()
            self.assertIn("SYNTHETIC DEMO", md)
            self.assertIn("Provenance:", md)
            self.assertIn("not a reanalysis of published summaries", md)
            self.assertNotIn("retrospective audit", md.split("## Caveats")[0])
            svg = (tmp / "run1" / "figure.svg").read_text()
            self.assertIn("SYNTHETIC DEMO", svg)
            self.assertIn("synthetic_summary.tsv", svg)
            for ep in ("max0", "max1"):
                csv_text = (tmp / "run1" / f"portfolio-{ep}.csv").read_text()
                first, rest = csv_text.split("\n", 1)
                self.assertIn("SYNTHETIC DEMO", first)
                self.assertIn("synthetic_summary.tsv", first)
                self.assertTrue(rest.startswith("count,"))
            # Deterministic rerun: byte-identical outputs.
            self._run_demo(tmp / "run2", ["--demo"])
            for name in ("figure.svg", "portfolio-max0.csv",
                         "portfolio-max1.csv", "portfolio.json", "report.md"):
                self.assertEqual((tmp / "run1" / name).read_bytes(),
                                 (tmp / "run2" / name).read_bytes())

    def test_provenance_never_inferred_from_title(self):
        import tempfile as _tf
        with _tf.TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            # A user-supplied title claiming synthetic must not flip provenance.
            payload = self._run_demo(
                out, ["--title", "SYNTHETIC DEMO -- not real data"])
            self.assertFalse(payload["synthetic"])
            self.assertIn("unverified provenance", payload["provenance"])
            self.assertNotIn("SYNTHETIC DEMO", payload["provenance"])
            svg = (out / "figure.svg").read_text()
            # Provenance elements carry the honest label even though the
            # user-supplied title text itself echoes verbatim in <title>.
            desc = svg.split("<desc>", 1)[1].split("</desc>", 1)[0]
            self.assertIn("unverified provenance", desc)
            self.assertNotIn("SYNTHETIC DEMO", desc)
            prov_line = [ln for ln in svg.splitlines()
                         if 'y="42"' in ln][0]
            self.assertIn("unverified provenance", prov_line)


if __name__ == "__main__":
    unittest.main()
