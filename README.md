# HGT Neighbor Benchmark

An offline Python tool for comparing reported genomic-neighbor percentages for Count ML and ALE at the same **reported co-acquisition count**. It generates an SVG, two CSVs, a JSON report, and a Markdown summary. The bundled demo uses synthetic data and needs no third-party packages.

## Quickstart

Requires Python 3.9 or newer.

```sh
git clone https://github.com/6wongsljp/hgt-neighbor-benchmark.git
cd hgt-neighbor-benchmark
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s tests -q
PYTHONPATH=src python3 -m hgt_portfolio.portfolio \
  --summary-tsv fixtures/synthetic_summary.tsv \
  --peak-tsv fixtures/synthetic_peak.tsv \
  --out-dir out-synthetic-demo --demo
open out-synthetic-demo/figure.svg  # macOS; or open the file in your browser
```

`--demo` labels the SVG, JSON, Markdown, and both CSVs as synthetic. The CSVs carry a provenance comment on the first line, before the header. Use `--demo` only for synthetic inputs.

## Reanalyze local study summaries

The study is Mishra & Lercher (2025), *Horizontal gene transfer inference: gene presence–absence outperforms gene trees*, [DOI: 10.1093/molbev/msaf166](https://doi.org/10.1093/molbev/msaf166). The source tables are in [Zenodo record 15535009, v3](https://zenodo.org/records/15535009), under `paper_comparative_study_of_hgt_inference_methods/data/compiled_results/`. Use `summary_coacquisitions_by_threshold_and_neighbors.tsv` and, optionally, `peak_thresholds_across_methods.tsv`. The CLI reads local files only; it does not download or extract the archive.

```sh
PYTHONPATH=src python3 -m hgt_portfolio.portfolio \
  --summary-tsv /path/to/summary_coacquisitions_by_threshold_and_neighbors.tsv \
  --peak-tsv /path/to/peak_thresholds_across_methods.tsv \
  --out-dir out-local
```

The tool preserves the publisher’s `max 1` and `max 0` percentage columns as labeled. It withholds conflicting method–threshold rows and any comparison count they touch, never pools thresholds, and requires exactly one usable row per method at a reported count. The difference is in **percentage points**. Local inputs are not automatically verified against the published source, and the optional peak table is context only.

## What the comparison can and cannot show

Equal reported counts do not establish equal underlying eligibility. Genomic adjacency is a plausibility proxy, not evidence that any particular transfer occurred. This release does not rerun inference, estimate uncertainty, compute a new null, or rank methods. See [methodology and limitations](METHODOLOGY.md) for the comparison rules and the open observation-level questions.

## License

The original code is available under the [MIT License](LICENSE). The repository contains original documentation and synthetic fixtures; no upstream code, study tables, or real-data figures are redistributed.
