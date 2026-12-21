"""Published-summary reanalysis for HGT portfolio v1 (stdlib only, 3.9+).

Retrospective audit and descriptive reanalysis of published method-level
summary tables. No observation-level statistics, no inference rerun, no
null, no intervals, no ranking, no biological-transfer claims.

Reads the two saved TSVs (summary + peak) either from the pinned snapshot
user-supplied local TSV paths. Peak table is provenance /
context only.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

SUMMARY_NAME = "summary_coacquisitions_by_threshold_and_neighbors.tsv"
PEAK_NAME = "peak_thresholds_across_methods.tsv"

EXPECTED_SUMMARY_ROWS = 122
EXPECTED_PEAK_ROWS = 10
EXPECTED_SUMMARY_COLS = 29
EXPECTED_PEAK_COLS = 3

COUNT_COL = "coacquisitions with known positions"
THRESHOLD_COL = "transfer threshold"
METHOD_COL = "method"
PCT_COLS = {
    "max0": "neighbor (max 0 intervening genes) percentage",
    "max1": "neighbor (max 1 intervening genes) percentage",
    "max2": "neighbor (max 2 intervening genes) percentage",
    "max3": "neighbor (max 3 intervening genes) percentage",
}

CITATION = (
    "Mishra & Lercher (2025), Mol. Biol. Evol., DOI 10.1093/molbev/msaf166; "
    "Zenodo record 15535009, v3. Public availability does not establish "
    "redistribution permission."
)

DEMO_PROVENANCE = (
    "SYNTHETIC DEMO — invented fixture data only, not real data: "
    "fixtures/synthetic_summary.tsv + fixtures/synthetic_peak.tsv. "
    "Not a reanalysis of published summaries."
)
LOCAL_INPUT_PROVENANCE = (
    "Local user-supplied input, unverified provenance: the supplied TSVs "
    "are not automatically a verified published table. Verify the source "
    "before citing as published."
)
DEMO_SCOPE = (
    "synthetic demo of the descriptive-comparison code path on invented "
    "fixture data; not a reanalysis of published summaries"
)
LOCAL_SCOPE = (
    "descriptive comparison of local user-supplied tables "
    "(unverified provenance; not automatically a verified published table)"
)


def canonical_method(label) -> str | None:
    s = str(label if label is not None else "").strip()
    if len(s) >= 2 and s.startswith('"') and s.endswith('"'):
        s = s[1:-1].strip()
    low = s.lower().replace("_", " ").replace("-", " ").replace(".", " ")
    low = " ".join(low.split())
    if low in ("count ml", "countml"):
        return "count.ml"
    if low == "ale":
        return "ale"
    return None


def method_group_key(label) -> str:
    """Grouping key for conflict detection: normalized but method-faithful."""
    s = str(label if label is not None else "").strip()
    if len(s) >= 2 and s.startswith('"') and s.endswith('"'):
        s = s[1:-1].strip()
    low = s.lower().replace("_", " ").replace("-", " ").replace(".", " ")
    return " ".join(low.split())


def parse_threshold(raw) -> Decimal | None:
    if raw is None:
        return None
    s = str(raw).strip()
    if len(s) >= 2 and s.startswith('"') and s.endswith('"'):
        s = s[1:-1].strip()
    if not s:
        return None
    try:
        d = Decimal(s)
    except InvalidOperation:
        return None
    if d.is_nan() or d.is_infinite():
        return None
    if not d.is_finite():
        return None
    return d


def parse_count(raw) -> tuple[str, int | None]:
    """Return ('ok'|'missing'|'invalid', value). Positive integers only."""
    if raw is None:
        return ("missing", None)
    s = str(raw).strip()
    if not s:
        return ("missing", None)
    # Reject decimals / exponents / non-digit forms (no coercion).
    if s.startswith("+"):
        s = s[1:]
    if not s.isdigit():
        return ("invalid", None)
    try:
        v = int(s)
    except ValueError:
        return ("invalid", None)
    if v <= 0:
        return ("invalid", None)
    return ("ok", v)


def parse_percent(raw) -> tuple[str, Decimal | None]:
    """Return ('ok'|'missing'|'invalid', value). Finite Decimal in 0..100."""
    if raw is None:
        return ("missing", None)
    s = str(raw).strip()
    if len(s) >= 2 and s.startswith('"') and s.endswith('"'):
        s = s[1:-1].strip()
    if not s:
        return ("missing", None)
    try:
        d = Decimal(s)
    except InvalidOperation:
        return ("invalid", None)
    if d.is_nan() or d.is_infinite():
        return ("invalid", None)
    try:
        f = float(d)
    except Exception:
        return ("invalid", None)
    if not math.isfinite(f):
        return ("invalid", None)
    if f < 0.0 or f > 100.0:
        return ("invalid", None)
    return ("ok", d)


def parse_summary_text(text: str) -> dict:
    """Parse and validate the summary TSV text. Never zero-fills."""
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    header = reader.fieldnames or []
    errors = []
    if len(header) != EXPECTED_SUMMARY_COLS:
        errors.append(f"summary header width {len(header)} != {EXPECTED_SUMMARY_COLS}")
    for col in (METHOD_COL, COUNT_COL, THRESHOLD_COL, *PCT_COLS.values()):
        if col not in header:
            errors.append(f"summary header missing {col!r}")
    rows = []
    missing = 0
    invalid = 0
    for i, rec in enumerate(reader):
        if len(rec) != len(header):
            errors.append(f"summary row {i}: width {len(rec)} != {len(header)}")
            invalid += 1
            continue
        ok_row = True
        ck, cv = parse_count(rec.get(COUNT_COL))
        if ck == "missing":
            missing += 1
            ok_row = False
        elif ck == "invalid":
            invalid += 1
            ok_row = False
        pcts = {}
        for ep, col in PCT_COLS.items():
            pk, pv = parse_percent(rec.get(col))
            if pk == "missing":
                missing += 1
                ok_row = False
            elif pk == "invalid":
                invalid += 1
                ok_row = False
            else:
                pcts[ep] = pv
        th = parse_threshold(rec.get(THRESHOLD_COL))
        if th is None:
            invalid += 1
            ok_row = False
        rows.append({
            "index": i,
            "method_raw": rec.get(METHOD_COL),
            "count": cv if ok_row or cv is not None else None,
            "count_status": ck,
            "threshold": th,
            "pcts": pcts,
            "row_ok": ok_row,
            "record": rec,
        })
    return {"header": header, "rows": rows, "errors": errors,
            "missing": missing, "invalid": invalid}


def find_conflicting_groups(parsed: dict) -> dict:
    """Group rows by (method, numeric threshold); groups of size>1 conflict.

    Numeric-equivalent thresholds (0.11 == 0.110) match; methods never merge.
    """
    groups: dict[tuple, list] = defaultdict(list)
    for r in parsed["rows"]:
        if r["threshold"] is None:
            continue
        groups[(method_group_key(r["method_raw"]), r["threshold"])].append(r["index"])
    return {k: sorted(v) for k, v in groups.items() if len(v) > 1}


def _resolve_arm(parsed: dict, canon: str) -> dict:
    return {r["index"]: r for r in parsed["rows"]
            if canonical_method(r["method_raw"]) == canon}


def build_comparison(parsed: dict, endpoints=("max1", "max0")) -> dict:
    """Two-arm same-count descriptive contrast for Count ML vs ALE.

    Quarantines every row in a conflicting group and withholds any count
    touched by a disputed group in either arm. Requires exactly one usable
    source row per arm at a count; other counts are unsupported.
    """
    conflicts = find_conflicting_groups(parsed)
    quarantined: set[int] = set()
    for idxs in conflicts.values():
        quarantined.update(idxs)
    by_index = {r["index"]: r for r in parsed["rows"]}
    disputed_counts: set[int] = set()
    for i in quarantined:
        r = by_index[i]
        if canonical_method(r["method_raw"]) in ("count.ml", "ale"):
            if r["count"] is not None:
                disputed_counts.add(r["count"])
    result: dict = {"conflicts": conflicts, "quarantined": sorted(quarantined),
                    "disputed_counts": sorted(disputed_counts), "endpoints": {}}
    for ep in endpoints:
        ml_map: dict[int, list] = defaultdict(list)
        ale_map: dict[int, list] = defaultdict(list)
        for r in parsed["rows"]:
            if r["index"] in quarantined:
                continue
            if r["threshold"] is None:
                continue
            if r["count_status"] != "ok" or r["count"] is None:
                continue
            c = canonical_method(r["method_raw"])
            if c not in ("count.ml", "ale"):
                continue
            if ep not in r["pcts"]:
                continue
            if r["count"] in disputed_counts:
                continue
            (ml_map if c == "count.ml" else ale_map)[r["count"]].append(r["index"])
        points = []
        unsupported: dict[str, list] = {"no_count_ml_row": [], "no_ale_row": [],
                                        "multi_row_arm": [], "withheld_disputed": []}
        for n in sorted(set(ml_map) | set(ale_map)):
            if n in disputed_counts:
                unsupported["withheld_disputed"].append(n)
                continue
            ml_ids = ml_map.get(n, [])
            ale_ids = ale_map.get(n, [])
            if len(ml_ids) != 1 or len(ale_ids) != 1:
                if not ml_ids:
                    unsupported["no_count_ml_row"].append(n)
                if not ale_ids:
                    unsupported["no_ale_row"].append(n)
                if len(ml_ids) > 1 or len(ale_ids) > 1:
                    unsupported["multi_row_arm"].append(n)
                continue
            ml_r = by_index[ml_ids[0]]
            ale_r = by_index[ale_ids[0]]
            ml_p = ml_r["pcts"][ep]
            ale_p = ale_r["pcts"][ep]
            contrast = ml_p - ale_p  # Decimal; percentage points
            points.append({"count": n, "count_ml_pct": str(ml_p),
                           "ale_pct": str(ale_p),
                           "contrast_pp": str(contrast),
                           "count_ml_row": ml_ids[0], "ale_row": ale_ids[0]})
        result["endpoints"][ep] = {"points": points, "unsupported": unsupported,
                                   "n": len(points)}
    return result


def load_snapshot(snapshot_path: Path, receipt_path: Path) -> dict:
    snap = json.loads(Path(snapshot_path).read_text())
    trans = json.loads(Path(receipt_path).read_text())
    members = trans.get("members", {})
    if set(snap) != {SUMMARY_NAME, PEAK_NAME}:
        raise SystemExit(f"unexpected snapshot member set: {sorted(snap)}")
    texts = {}
    for name in (SUMMARY_NAME, PEAK_NAME):
        v = snap[name]
        text = v if isinstance(v, str) else v["text"]
        expect = (members.get(name) or {}).get("expanded_sha256")
        got = hashlib.sha256(text.encode("utf-8")).hexdigest()
        if expect is None or got != expect:
            raise SystemExit(f"hash mismatch for {name}")
        texts[name] = text
    return texts


def render_svg(comparison: dict, title: str = "Published method-level summaries",
               provenance: str = LOCAL_INPUT_PROVENANCE) -> str:
    """Deterministic accessible SVG: log-x count vs reported percentage.

    Top panel: publisher's max-1 percentage (as labeled). Bottom panel:
    max-0 sensitivity. Points only; no trend lines, no uncertainty bars.
    Provenance is set explicitly by the caller (never inferred from title).
    """
    import xml.etree.ElementTree as ET  # noqa: local import clarity
    _ = ET
    W, H = 760, 560
    panels = []
    for ep, label in (("max1", "max 1 (as labeled)"), ("max0", "max 0 sensitivity")):
        pts = comparison["endpoints"].get(ep, {}).get("points", [])
        panels.append((ep, label, pts))
    # log-x bounds from data (fallback fixed)
    all_counts = [p["count"] for _, _, pts in panels for p in pts]
    lo = min(all_counts) if all_counts else 20
    hi = max(all_counts) if all_counts else 200000
    lx0, lx1 = math.log10(lo), math.log10(hi)

    def xpos(n, x0, x1):
        t = (math.log10(n) - lx0) / (lx1 - lx0) if lx1 > lx0 else 0.5
        return x0 + t * (x1 - x0)

    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" role="img">']
    parts.append(f"<title>{title}: reported count vs reported percentage (Count ML, ALE)</title>")
    parts.append(f"<desc>{provenance} "
                 "Numeric overlap only, not verified shared eligibility. Disputed rows withheld. "
                 "No inference, no ranking.</desc>")
    parts.append(f'<text x="24" y="26" font-size="16" font-family="sans-serif">{title}</text>')
    parts.append(f'<text x="24" y="42" font-size="11" font-family="sans-serif">{provenance}</text>')
    parts.append('<text x="24" y="58" font-size="11" font-family="sans-serif">Reported coacquisitions '
                 "with known positions (x, log scale) vs reported neighbor percentage (y). "
                 "Descriptive only.</text>")
    colors = {"count.ml": "#0B5FFF", "ale": "#E05300"}
    py0, ph = 86, 196
    for pi, (ep, label, pts) in enumerate(panels):
        y0 = py0 + pi * 230
        x0, x1 = 90, 720
        y1 = y0 + ph
        vals = [float(p["count_ml_pct" if False else "count_ml_pct"]) for p in pts]
        _ = vals
        allp = [float(p["count_ml_pct"]) for p in pts] + [float(p["ale_pct"]) for p in pts]
        if allp:
            mn, mx = min(allp), max(allp)
            pad = (mx - mn) * 0.15 or abs(mx) * 0.05 or 0.1
            mn -= pad
            mx += pad
        else:
            mn, mx = 0.0, 1.0

        def ypos(v, _mn=mn, _mx=mx, _y0=y0, _y1=y1):
            t = (v - _mn) / (_mx - _mn) if _mx > _mn else 0.5
            return _y1 - t * (_y1 - _y0)

        parts.append(f'<rect x="{x0}" y="{y0}" width="{x1-x0}" height="{y1-y0}" fill="white" stroke="black"/>')
        parts.append(f'<text x="{x0}" y="{y0-8}" font-size="12" font-family="sans-serif">Endpoint {label} '
                     f'— n={len(pts)}</text>')
        parts.append(f'<text x="24" y="{(y0+y1)//2}" font-size="11" font-family="sans-serif">pct</text>')
        # x ticks at data counts
        for p in pts:
            xp = xpos(p["count"], x0, x1)
            parts.append(f'<text x="{xp:.1f}" y="{y1+14}" font-size="8" text-anchor="middle" '
                         f'font-family="sans-serif">{p["count"]}</text>')
        # y ticks min/mid/max
        for v, tag in ((mn, "min"), ((mn + mx) / 2, "mid"), (mx, "max")):
            parts.append(f'<text x="{x0-6}" y="{ypos(v)+3:.1f}" font-size="8" text-anchor="end" '
                         f'font-family="sans-serif">{v:.3g}</text>')
        for p in pts:
            xp = xpos(p["count"], x0, x1)
            for arm, key in (("count.ml", "count_ml_pct"), ("ale", "ale_pct")):
                yp = ypos(float(p[key]))
                fill = colors["count.ml"] if arm == "count.ml" else colors["ale"]
                shape = "circle" if ep == "max1" else "square"
                if shape == "circle":
                    parts.append(f'<circle cx="{xp:.2f}" cy="{yp:.2f}" r="5" fill="{fill}">'
                                 f"<title>{arm} count {p['count']} pct {p[key]}</title></circle>")
                else:
                    parts.append(f'<rect x="{xp-4.5:.2f}" y="{yp-4.5:.2f}" width="9" height="9" fill="{fill}">'
                                 f"<title>{arm} count {p['count']} pct {p[key]}</title></rect>")
        # legend
        parts.append(f'<circle cx="{x0+10}" cy="{y1+32}" r="5" fill="{colors["count.ml"]}"/>')
        parts.append(f'<text x="{x0+20}" y="{y1+36}" font-size="11" font-family="sans-serif">Count ML</text>')
        parts.append(f'<circle cx="{x0+110}" cy="{y1+32}" r="5" fill="{colors["ale"]}"/>')
        parts.append(f'<text x="{x0+120}" y="{y1+36}" font-size="11" font-family="sans-serif">ALE</text>')
    parts.append('<text x="24" y="548" font-size="10" font-family="sans-serif">Note: rows in conflicting '
                 "(method, threshold) groups quarantined; counts they touch withheld. Equality of counts "
                 "is numeric overlap only.</text>")
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def write_outputs(parsed: dict, comparison: dict, out_dir: Path,
                  title: str, peak_rows: int, synthetic: bool = False,
                  provenance: str | None = None) -> dict:
    if provenance is None:
        provenance = DEMO_PROVENANCE if synthetic else LOCAL_INPUT_PROVENANCE
    scope = DEMO_SCOPE if synthetic else LOCAL_SCOPE
    out_dir.mkdir(parents=True, exist_ok=True)
    svg = render_svg(comparison, title=title, provenance=provenance)
    (out_dir / "figure.svg").write_text(svg)
    for ep, data in comparison["endpoints"].items():
        rows = [["count", "count_ml_pct", "ale_pct",
                 "published Count ML percentage minus published ALE percentage (percentage points)",
                 "count_ml_row", "ale_row"]]
        for p in data["points"]:
            rows.append([str(p["count"]), p["count_ml_pct"], p["ale_pct"],
                         p["contrast_pp"], str(p["count_ml_row"]), str(p["ale_row"])])
        with (out_dir / f"portfolio-{ep}.csv").open("w", newline="") as f:
            f.write(f"# provenance: {provenance}\n")
            csv.writer(f).writerows(rows)
    payload = {
        "scope": scope,
        "synthetic": synthetic,
        "provenance": provenance,
        "citation": CITATION,
        "summary_rows": len(parsed["rows"]),
        "peak_rows": peak_rows,
        "conflicting_groups": {f"{m} | {t}": v for (m, t), v in comparison["conflicts"].items()},
        "quarantined_rows": comparison["quarantined"],
        "disputed_counts": comparison["disputed_counts"],
        "endpoints": comparison["endpoints"],
        "parse_errors": parsed["errors"],
        "parse_missing": parsed["missing"],
        "parse_invalid": parsed["invalid"],
        "caveats": [
            "Published percentages shown as labeled; max1 is primary, max0 is a separately labeled sensitivity.",
            "Nothing derived from assumed cumulative bins; no publication semantics asserted from arithmetic.",
            "x-axis is the literal reported known-position count; equal counts are numeric overlap only.",
            "No tests, p-values, intervals, ranking, or biological-transfer claims.",
            "Peak table used for provenance/context only.",
        ],
    }
    (out_dir / "portfolio.json").write_text(json.dumps(payload, indent=2) + "\n")
    md = [f"# Portfolio v1 report{' (SYNTHETIC DEMO)' if synthetic else ''}",
          "", f"Provenance: {provenance}", "",
          f"Scope: {payload['scope']}.", "", f"Citation: {CITATION}", "",
          f"Summary rows: {len(parsed['rows'])}; peak rows: {peak_rows}.",
          f"Parse errors: {len(parsed['errors'])}; missing cells: {parsed['missing']}; "
          f"invalid cells: {parsed['invalid']}.",
          f"Conflicting groups: {len(comparison['conflicts'])}; "
          f"quarantined rows: {comparison['quarantined']}; "
          f"withheld disputed counts: {comparison['disputed_counts']}."]
    for ep, data in comparison["endpoints"].items():
        md.append(f"Endpoint {ep}: {data['n']} supported same-count points; "
                  f"unsupported: {data['unsupported']}.")
    md += ["", "## Caveats", ""]
    md += [f"- {c}" for c in payload["caveats"]]
    md += ["", "## Reproduce", "", "```sh",
           "PYTHONDONTWRITEBYTECODE=1 /usr/bin/python3 -m unittest discover -s tests -q",
           "```"]
    (out_dir / "report.md").write_text("\n".join(md) + "\n")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Published-summary reanalysis (descriptive only).")
    ap.add_argument("--summary-tsv", required=True)
    ap.add_argument("--peak-tsv", default=None)
    ap.add_argument("--out-dir", default="out-synthetic-demo")
    ap.add_argument("--title", default="Published method-level summaries (Count ML vs ALE)")
    ap.add_argument("--demo", action="store_true",
                    help="Synthetic/demo mode: label all outputs as invented fixture data. "
                         "Provenance is set only by this flag, never inferred from --title "
                         "or filenames.")
    args = ap.parse_args(argv)
    summary_text = Path(args.summary_tsv).read_text()
    peak_text = Path(args.peak_tsv).read_text() if args.peak_tsv else '"method"\t"threshold"\t"x"\n'
    parsed = parse_summary_text(summary_text)
    peak_rows = max(len(peak_text.splitlines()) - 1, 0)
    comparison = build_comparison(parsed)
    provenance = DEMO_PROVENANCE if args.demo else LOCAL_INPUT_PROVENANCE
    write_outputs(parsed, comparison, Path(args.out_dir), args.title, peak_rows,
                  synthetic=args.demo, provenance=provenance)
    print(json.dumps({"summary_rows": len(parsed["rows"]), "peak_rows": peak_rows,
                      "errors": parsed["errors"][:5],
                      "endpoints": {k: v["n"] for k, v in comparison["endpoints"].items()},
                      "quarantined": comparison["quarantined"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
