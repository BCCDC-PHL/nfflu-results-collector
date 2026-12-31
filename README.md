# nfflu-results-collector

A Python module for collecting, aggregating, and summarizing results from [nf-flu](https://github.com/CFIA-NCFAD/nf-flu) influenza analysis pipeline runs.

## Overview

`nfflu-results-collector` extracts and merges data from various output files produced by nf-flu pipeline runs into a consolidated summary CSV file. The module handles multiple data types including:

- Sample metadata and identifiers
- Subtyping results (HA/NA)
- Nextclade phylogenetic classification
- Read mapping statistics (idxstats)
- Consensus sequence completeness
- HPAI cleavage site analysis
- GenoFLU genotyping results
- Software version provenance
- Mixture analysis reports

## Features

- **Automated Data Collection**: Extracts results from standardized nf-flu output directory structure
- **Multi-segment Analysis**: Processes all 8 influenza genome segments (PB2, PB1, PA, HA, NP, NA, M, NS)
- **Quality Metrics**: Calculates consensus completeness and tree-pass status per segment
- **Pluggable result sources**: each result type (subtype, nextclade, idxstats, ...) is a small, independently testable parser registered in `sources.py` -- adding a new one doesn't require touching the orchestration logic
- **Config-driven**: segment list, tree-pass threshold, output layout, and Nextclade behaviour all live in config (packaged defaults, optionally overridden by a YAML/JSON file and/or a caller-supplied dict); input paths live in `layouts.py`, shared with auto-nfflu
- **Declared output schema**: the summary CSV's column set and order (`nfflu_results_collector.schema.CANONICAL_COLUMNS`) is validated on every run; unexpected columns are never silently dropped. The Nextclade TSV has its own fixed schema (`schema.NEXTCLADE_RESULTS_COLUMNS`), so outputs from different runs stack directly
- **Range-checked values**: read counts, consensus completeness and tree-pass flags are checked against `schema.CHECKS`, logging a `column_failed_check` event without altering the value
- **Logging**: Comprehensive logging for debugging and tracking data collection progress
- **Mixture Reporting**: Optional mixture analysis report generation
- **Consensus Linking**: Creates symlinks to each sample's combined `{sample}.consensus.fasta` for downstream analysis

## Installation

### From Source

```bash
git clone https://github.com/BCCDC-PHL/nfflu-results-collector.git
cd nfflu-results-collector
pip install -e .
```

### Requirements

- Python >= 3.9
- pandas >= 2.0
- biopython >= 1.80
- pyyaml >= 6.0

## Usage

### Command Line Interface

Basic usage:

```bash
nfflu-results-collector \
  -d /path/to/nfflu/analysis/output \
  -o /path/to/output/summary.csv
```

With all options:

```bash
nfflu-results-collector \
  -d /path/to/nfflu/analysis/output \
  -o /path/to/output/summary.csv \
  -O /path/to/output/mixture_report.csv \
  -s /path/to/output/consensus_symlinks \
  -n /path/to/output/nextclade.tsv \
  -g /path/to/output/genoflu.tsv \
  -c /path/to/config.yaml \
  --auto-nfflu \
  --log-level DEBUG
```

### Arguments

- `-d, --analysis-dir`: **(Required)** Path to nf-flu analysis output directory
- `-o, --output-summary`: **(Required)** Path for output summary CSV file
- `--output-summary-json`: Optional path for a flat JSON array from the same validated summary DataFrame
- `-O, --output-mixture`: Path for optional mixture report CSV file
- `-s, --output-symlinks`: Directory path for creating consensus FASTA symlinks
- `-n, --output-nextclade`: Path for optional aggregated Nextclade TSV export, with a fixed column set (see [Nextclade TSV](#nextclade-tsv))
- `-g, --output-genoflu`: Path for optional combined GenoFLU TSV, with a fixed column set (see [GenoFLU TSV](#genoflu-tsv))
- `-a, --auto-nfflu`: Enable auto-nfflu mode (sample discovery from `start_samplesheet.csv`; merges in `pipeline_status.csv` if present)
- `-c, --config`: Path to a user config file (YAML or JSON) overriding packaged defaults -- see [Configuration](#configuration)
- `--log-level`: Logging verbosity (default: INFO; options: DEBUG, INFO, WARNING, ERROR)

### Python API

```python
from nfflu_results_collector.collector import Nfflu_Results_Collector

# Initialize collector (optionally with a config file and/or dict overrides)
collector = Nfflu_Results_Collector({'auto-nfflu': False}, config_path='config.yaml')

# Collect summary results. run_id/sample_ids are normally derived from
# analysis_dir, but a caller that already knows both (e.g. an orchestrator
# that just ran the pipeline) can pass them directly:
collector.collect_run_summary(
    analysis_dir='/path/to/nfflu/output',
    output_summary_file='/path/to/summary.csv',
    run_id='250101_M00123_0001_000000000-ABCDE',   # optional
    sample_ids=['SAMPLE-001', 'SAMPLE-002'],        # optional
)

# Optional: Collect mixture report
collector.collect_mixture_report(
    analysis_dir='/path/to/nfflu/output',
    output_mixture_file='/path/to/mixture.csv'
)

# Optional: Create symlinks to consensus sequences
collector.symlink_consensus_fastas(
    analysis_dir='/path/to/nfflu/output',
    output_dir='/path/to/symlinks'
)
```

## Input Directory Structure

The collector expects the nf-flu output directory to have the structure below,
which is what nf-flu 3.10 publishes: outputs grouped by pipeline stage, with the
sample name as a directory inside each stage.

```
analysis_output/
├── fastq/
│   └── {sample}*.merged.fastq.gz       # used for sample name extraction
├── mapping/
│   └── {sample}/
│       └── {sample}*.idxstats          # read mapping statistics
├── consensus/
│   └── bcftools/
│       └── {sample}.consensus.fasta
├── annotation/
│   └── {sample}/
│       └── {sample}.cleavage.tsv       # HPAI cleavage site
├── genoflu/
│   └── {sample}.genoflu.tsv            # GenoFLU genotyping
├── nextclade/
│   ├── {sample}/
│   │   └── *.nextclade.tsv
│   └── nextclade-dataset-versions.csv  # dataset name/version per sample (optional)
├── mixtures/
│   └── {sample}/
│       └── {sample}_mixtures.csv
├── subtyping_report/
│   └── subtype_results.csv             # subtyping results
├── pipeline_status.csv                 # per-pipeline-stage status, written by the
│                                        # orchestrator (e.g. auto-nfflu); optional,
│                                        # only merged in when auto-nfflu mode is on
└── pipeline_info/
    ├── samplesheet.fixed.csv           # nf-flu's samplesheet copy; its header
    │                                     # identifies the sequencing platform
    └── software_versions.yml           # software provenance
```

That directory normally sits in a run tree of the form
`analysis_output/<run_id>/<short|long>/<nf-flu output>`, which is where the
`Run` and `analysis_type` columns come from. The collector still runs against an
output directory kept anywhere else; `analysis_type` is left empty in that case.

Every path above is declared in `nfflu_results_collector/layouts.py`, which is
the only place a path appears. auto-nfflu imports the same module, so the two
cannot drift apart.

`layouts.py` holds a second layout, `sample`, which groups the same outputs by
sample (`{sample}/mapping/...`) with run-level output under `aggregate/`. Select
it with `"layout": "sample"` in the config; nothing else changes. Under
auto-nfflu the value comes from its `nfflu_output_layout` setting instead, so
both sides resolve the same paths.

`pipeline_status.csv` is the orchestrator's own output rather than nf-flu's, so
it sits at the top of the output directory under either layout.

The collector reads published output only, never Nextflow logs or work
directories. Whatever orchestrates the run publishes
`nextclade-dataset-versions.csv` at the path above; without it, dataset name and
version are reported as `'N/A'`.

## Output Format

### Summary CSV

The primary output is a CSV file with one row per sample. Its column set and
order (`nfflu_results_collector.schema.CANONICAL_COLUMNS`) is the contract
downstream ingestion reads -- it's pinned by a golden-output test
(`tests/test_golden_output.py`), so changing it takes a deliberate edit and a
reviewed golden diff. If `--auto-nfflu` is used and a `pipeline_status.csv` is
found, dynamically-named `status_*` columns (one per upstream pipeline) are
appended after the declared columns.

**Sample Identifiers:**
- `FastQID`: Full sample identifier from FASTQ filename
- `CID`: Client ID
- `Plate`: Plate identifier
- `Index`: Index number
- `Well`: Well position
- `Run`: Sequencing run identifier

**Run Context** (the same value on every row of a run):
- `platform`: `illumina` or `nanopore`, read from the header of
  `pipeline_info/samplesheet.fixed.csv` (nanopore samplesheets carry a
  `barcode` column)
- `analysis_type`: `short` or `long`, read from the analysis directory in the
  run tree. Empty, with an `analysis_type_not_recognized` warning, when the
  output directory sits outside that tree

**Subtyping:**
- `subtype_HA_NA_status`: Description of subtyping success
- `HA_subtype`: Hemagglutinin subtype (e.g., H1, H3)
- `NA_subtype`: Neuraminidase subtype (e.g., N1, N2)
- `subtype`: Combined subtype (e.g., H1N1)

**Nextclade:**
- `Nextclade_clade`: Phylogenetic clade
- `Nextclade_subclade`: Phylogenetic subclade
- `Nextclade_qc.overallScore`: Quality score
- `Nextclade_qc.overallStatus`: Quality status
- `nextclade_dataset_name`: Dataset used for classification
- `nextclade_dataset_version`: Dataset version

**Per-Segment Metrics** (for each of HA, NA, M, NP, NS, PA, PB1, PB2 -- this
display order, not genome order, is what the report has always used):
- `{segment}_reads_mapped`: Number of reads mapped to segment
- `{segment}_seq_length`: Reference sequence length
- `{segment}_consensus_completeness`: Percentage completeness (non-N bases)
- `{segment}_tree_pass`: Binary flag (1 if completeness > threshold, default 90%, else 0)

**HPAI Cleavage Site:**
- `HPAI_cleave_start`: Start position of cleavage site
- `HPAI_cleave_end`: End position of cleavage site
- `HPAI_cleavage_site_motif`: Amino acid sequence of cleavage site

**GenoFLU Genotyping:**
- `GenoFLU_Genotype`: Overall genotype classification
- `GenoFLU_{segment}`: Genotype for each segment

**Software Versions:**
- `genoflu_version`: GenoFLU version used
- `nextclade_version`: Nextclade version used
- `nfflu_version`: nf-flu pipeline version

### Mixture Report CSV

Optional output containing mixture analysis results:
- `FastQID`: Sample identifier
- `mixture_present`: Boolean indicating mixture detection
- `ha_mixture_present`: HA segment mixture detection
- `na_mixture_present`: NA segment mixture detection
- `ha_read_ratio`: Read ratio for HA segment
- `na_read_ratio`: Read ratio for NA segment

### Nextclade TSV

Optional output (`-n`) with one row per sample: the best-scoring HA call
across every Nextclade dataset the sample was run against (all HA/NA segments
when `nextclade.ha_only` is false). Different datasets write different
columns, so the output is reindexed to `schema.NEXTCLADE_RESULTS_COLUMNS` and
every run writes the same header, including runs with no calls. Columns keep
Nextclade's own names, in this order:

- Identity: `sample`, `seqName`, `segment`, `nextclade_dataset_name`, `nextclade_dataset_version`
- Nomenclature: `clade`, `subclade`, `proposedSubclade`, `short-clade`, `legacy-clade`
- Phenotype: `glycosylation`, `RBD` (H3 HA), `NAI` (NA), `cleavage_site`, `polybasic_cleavage_site` (H5)
- Core: QC, mutation and alignment columns shared by every dataset, plus
  `founderMuts[...]` for the `clade`, `legacy-clade` and `proposedSubclade` keys
- Software: `nextclade_version`, from nf-flu's `software_versions.yml`; empty if that file is missing

A column a dataset doesn't produce is empty. `index` and the
`relativeMutations['<reference strain>']` columns are dropped, because the
strain name in the column changes between dataset versions. Any other
undeclared column, such as one added by a new dataset version, is appended
after the schema with an `unexpected_nextclade_columns_found` warning; add it to
`schema.py` to make it permanent.

### GenoFLU TSV

Optional output (`-g`) with one row per sample that has a GenoFLU file. Columns are
GenoFLU's own, in its order, followed by `genoflu_version` from nf-flu's
`software_versions.yml` (`schema.GENOFLU_RESULTS_COLUMNS`). `sample` comes from the
file name. Runs with no GenoFLU output get a header-only file. The `GenoFLU_*`
columns in the summary CSV are read from the same per-sample files.

## Configuration

Configuration is layered: packaged defaults (`nfflu_results_collector/config/defaults.json`)
are deep-merged with an optional user file (`-c/--config`, YAML or JSON, selected
by extension), then deep-merged with any caller-supplied overrides (e.g. the dict
passed to `Nfflu_Results_Collector(...)`, or `--auto-nfflu` on the CLI).
`config-template.json` is a copy of the packaged defaults, kept in sync by a
test; copy it and override only the keys you need.

```yaml
# example config.yaml
tree_pass:
  threshold: 85           # default: 90
segments: [PB2, PB1, PA, HA, NP, NA, M, NS]
nextclade:
  ha_only: true           # default: true
layout: stage             # default: stage; "sample" for the per-sample layout
```

```python
collector = Nfflu_Results_Collector({
    'auto-nfflu': True,
    'nextclade': {'ha_only': False},
})
```

## Logging

The module uses Python's built-in logging framework, emitting structured
JSON messages. Set log level via command line:

```bash
nfflu-results-collector -d /path/to/data -o output.csv --log-level DEBUG
```

Log messages include:
- Sample collection progress
- File parsing status
- Missing data warnings
- Error details for failed operations

## Development

### Project Structure

```
nfflu-results-collector/
├── nfflu_results_collector/
│   ├── __init__.py
│   ├── __main__.py          # CLI entry point
│   ├── collector.py         # Thin orchestrator: resolves sample_ids/run_id,
│   │                         # runs registered sources, applies computed
│   │                         # columns, validates against the schema, writes CSV
│   ├── sources.py           # ResultSource registry: one parser per result
│   │                         # type (subtype, idxstats, completeness, ...)
│   ├── sample_id.py         # FastQID -> {CID, Plate, Index, Well} parsing
│   ├── schema.py            # CANONICAL_COLUMNS, NEXTCLADE_RESULTS_COLUMNS and GENOFLU_RESULTS_COLUMNS (the declared output contracts)
│   │                         # and order_and_validate()
│   ├── nextclade.py         # Nextclade-specific collection/filtering
│   ├── auto.py               # auto-nfflu sample discovery + pipeline_status.csv merge
│   ├── tools.py              # Shared utility functions
│   ├── config.py             # load_config(): layered defaults/file/overrides
│   └── config/
│       └── defaults.json     # Packaged default configuration
├── tests/
│   ├── fixture_builder.py    # Builds a synthetic nf-flu output directory
│   ├── regenerate_golden.py  # Maintenance script for the golden-output test
│   └── fixtures/golden_run_summary.csv
├── pyproject.toml            # Package metadata + dependencies
└── README.md
```

### Running tests

```bash
pip install -e ".[test]"
pytest
```

`tests/test_golden_output.py` is the most important test in the suite: it
byte-compares `collect_run_summary`'s output against a checked-in golden CSV,
guarding the declared output contract. If you intentionally change what columns
are produced, regenerate it deliberately and review the diff:

```bash
python -m tests.regenerate_golden
git diff tests/fixtures/golden_run_summary.csv
```

### Contributing

Contributions are welcome! Please:
1. Fork the repository
2. Create a feature branch
3. Make your changes with appropriate logging and tests
4. Test with real nf-flu output data
5. Submit a pull request

## License

[Specify license]

## Authors

- John Palmer (john.palmer@bccdc.ca)

## Links

- [nf-flu Pipeline](https://github.com/CFIA-NCFAD/nf-flu)
- [GitHub Repository](https://github.com/BCCDC-PHL/nfflu-results-collector)

## Optional summary JSON export

```bash
nfflu-results-collector -d /path/to/analysis -o summary.csv --output-summary-json summary.json
```

Python callers can pass `output_summary_json_file="summary.json"` to
`collect_run_summary`. The CSV argument remains required and its output is unchanged.
JSON retains canonical column order, extra fields (including dynamic `status_*`
columns), literal dots in names, numeric values and string identifiers. Missing and
non-finite values serialize as `null`; zero remains zero. Pandas writes up to 15
places of decimal precision. This is a presentation export, not a lossless encoding
of every floating-point bit.

JSON is serialized to a temporary file in the destination directory, then atomically
replaces the destination. Failed writes raise and leave the previous JSON intact.
CSV and JSON are separate writes; a JSON failure may occur after CSV is written.
With no samples, requested JSON is `[]` and CSV retains its existing no-write behavior.
The collector does not maintain a website index or publish files.
