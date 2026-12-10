#!/usr/bin/env python3
"""Assemble the validated WGS scientific reporting outputs."""

import argparse
import base64
import csv
import hashlib
import html
import json
import math
import os
import re
from pathlib import Path


FIGURES = {
    "variant": [
        "variant_composition",
        "maf_spectrum",
        "rare_mac_spectrum",
        "variant_missingness_spectrum",
        "hwe_spectrum",
        "chromosome_missingness",
        "panel_composition",
    ],
    "sample": [
        "f_miss",
        "snp_burden",
        "het_snp_ct",
        "hom_alt_snp_ct",
        "diploid_nonsnp_nonsymbolic_ct",
        "diploid_singleton_ct",
        "titv",
        "panel_f",
        "panel_het_rate",
        "missingness_vs_heterozygosity",
    ],
    "relatedness": [
        "kinship_distribution",
        "kinship_vs_ibs0",
        "relationship_degree",
        "heterozygosity_vs_degree",
        "panel_f_vs_median_kinship",
        "missingness_vs_degree",
    ],
    "pca": [
        "pca_scree",
        "pca_pc1_pc2",
        "pca_pc3_pc4",
        "pca_pc5_pc6",
        "pca_component_concentration",
        "pca_effective_contributors",
        "pca_qc_pearson_heatmap",
        "pca_qc_spearman_heatmap",
    ],
    "integrated": [
        "qc_pearson_heatmap",
        "qc_spearman_heatmap",
        "heterozygosity_kinship_connectivity",
        "missingness_vs_pca_contribution",
    ],
    "network": [
        "network_repeat",
        "network_first",
        "network_second",
        "network_third",
    ],
}


# Conservative aggregate-mode figure allowlist.
# No individual scatter plots, labelled networks,
# or sample-level concentration figures.

AGGREGATE_FIGURES = {
    "variant": set(FIGURES["variant"]),
    "pca": {"pca_scree"},
}


SECTIONS = [
    ("summary", "Executive summary"),
    ("provenance", "Analytical provenance"),
    ("variants", "Variant characterisation"),
    ("samples", "Sample characterisation"),
    ("relatedness", "Relatedness and networks"),
    ("concordance", "Genotype concordance"),
    ("pca", "PCA and population structure"),
    ("integrated", "Integrated sample QC"),
    ("validation", "Validation and limitations"),
    ("interpretation", "Scientific interpretation"),
]


CSS = """
:root {
    --navy: #17334b;
    --blue: #315f84;
    --ink: #243746;
    --muted: #64748b;
    --border: #dce4eb;
    --pale: #f3f6f9;
}
* { box-sizing: border-box; }
body {
    margin: 0;
    background: #edf2f6;
    color: var(--ink);
    font-family: Arial, Helvetica, sans-serif;
    font-size: 15px;
    line-height: 1.6;
}
main {
    max-width: 1440px;
    margin: 0 auto;
    background: white;
    padding: 32px;
}
header {
    background: var(--navy);
    color: white;
    padding: 32px;
    border-radius: 8px;
}
header h1 { margin: 0; font-size: 32px; }
header p { margin: 8px 0; }
h2 {
    color: var(--navy);
    border-bottom: 2px solid var(--border);
    padding-bottom: 10px;
}
h3 { color: var(--blue); }
section { margin: 40px 0; }
nav {
    background: var(--pale);
    padding: 20px;
    margin-top: 20px;
    border-radius: 8px;
}
nav a { color: var(--blue); text-decoration: none; }
nav ol {
    columns: 2;
    padding-left: 24px;
}
.cards {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(190px, 1fr));
    gap: 14px;
}
.card {
    padding: 18px;
    border: 1px solid var(--border);
    border-radius: 8px;
}
.card .value {
    font-size: 28px;
    font-weight: bold;
    color: var(--navy);
}
.card .label { color: var(--muted); font-size: 13px; }
.note {
    background: var(--pale);
    border-left: 3px solid var(--blue);
    padding: 14px 18px;
    margin: 18px 0;
}
.table-wrap {
    overflow-x: auto;
    margin: 18px 0;
}
table {
    width: 100%;
    border-collapse: collapse;
    font-size: 13px;
}
th, td {
    border-bottom: 1px solid var(--border);
    padding: 9px 11px;
    text-align: left;
    vertical-align: top;
}
th {
    background: var(--navy);
    color: white;
    font-weight: 600;
}
tbody tr:nth-child(even) { background: #f7f9fb; }
.figures {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(340px, 1fr));
    gap: 20px;
}
figure {
    margin: 0;
    padding: 12px;
    border: 1px solid var(--border);
    border-radius: 6px;
}
figure img { width: 100%; height: auto; }
figcaption {
    font-size: 13px;
    color: var(--muted);
    margin-top: 10px;
}
details { margin: 15px 0; }
summary { cursor: pointer; font-weight: bold; }
footer {
    color: var(--muted);
    font-size: 12px;
    border-top: 1px solid var(--border);
    padding-top: 20px;
}
@media (max-width: 700px) {
    main { padding: 15px; }
    nav ol { columns: 1; }
    .figures { grid-template-columns: 1fr; }
}
@media print {
    body { background: white; }
    main { padding: 0; }
    figure, .card, tr { break-inside: avoid; }
    h2, h3 { break-after: avoid; }
    .figures { grid-template-columns: repeat(2, 1fr); }
}
"""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def esc(value):
    return html.escape(str(value), quote=True)


def display(value):
    """Format numbers for display without changing source tables."""

    text = str(value)

    if text in ("NA", "", ".", "NaN", "nan"):
        return "NA"

    try:
        number = float(text)
    except (ValueError, TypeError):
        return text

    if not math.isfinite(number):
        return "NA"

    if number.is_integer():
        return f"{int(number):,}"

    if 0 < abs(number) < 0.0001:
        return f"{number:.4e}"

    return f"{number:.6g}"


def read_table(path):

    require(path.is_file(), f"Missing input: {path.name}")

    with path.open(newline="") as handle:

        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []

        require(
            bool(columns)
            and len(columns) == len(set(columns)),
            f"Invalid header: {path.name}",
        )

        rows = list(reader)

    require(
        all(
            None not in row
            and all(value is not None for value in row.values())
            for row in rows
        ),
        f"Malformed rows: {path.name}",
    )

    return columns, rows


def read_metrics(path):

    columns, rows = read_table(path)

    require(
        {"metric", "value"} <= set(columns),
        f"Invalid metric table: {path.name}",
    )

    result = {
        row["metric"]: row["value"]
        for row in rows
    }

    require(
        len(result) == len(rows),
        f"Duplicate metrics: {path.name}",
    )

    return result


def integer(value):

    number = float(value)

    require(
        math.isfinite(number)
        and number >= 0
        and number.is_integer(),
        f"Invalid count: {value}",
    )

    return int(number)


def render_table(columns, rows):

    result = [
        '<div class="table-wrap"><table><thead><tr>'
    ]

    result.extend(
        f"<th>{esc(column)}</th>"
        for column in columns
    )

    result.append("</tr></thead><tbody>")

    for row in rows:

        result.append("<tr>")

        for column in columns:

            value = row[column]

            # Preserve identifiers and textual component labels.
            if column in {
                "IID", "IID1", "IID2",
                "FID", "SID",
                "largest_contributor",
                "highest_degree_sample",
                "recorded_value",
            }:
                formatted = str(value)
            else:
                formatted = display(value)

            result.append(
                f"<td>{esc(formatted)}</td>"
            )

        result.append("</tr>")

    result.append("</tbody></table></div>")

    if not rows:
        result.append("<p>No records.</p>")

    return "".join(result)


def render_metrics(metrics, selected=None):

    keys = list(metrics) if selected is None else selected

    rows = [
        {"metric": key, "value": metrics[key]}
        for key in keys
    ]

    return render_table(["metric", "value"], rows)


def render_card(label, value):

    return (
        '<div class="card">'
        f'<div class="label">{esc(label)}</div>'
        f'<div class="value">{esc(value)}</div>'
        '</div>'
    )


def render_note(text):
    return f'<div class="note">{esc(text)}</div>'


def render_section(number, identifier, title, content):

    return (
        f'<section id="{esc(identifier)}">'
        f'<h2>{number:02d}. {esc(title)}</h2>'
        f'{content}</section>'
    )


def table_from(path, selected=None):

    columns, rows = read_table(path)

    if selected is not None:

        require(
            set(selected) <= set(columns),
            f"Missing selected columns: {path.name}",
        )

        columns = selected

    return render_table(columns, rows)


def pair_key(row):
    return tuple(sorted([row["IID1"], row["IID2"]]))


def pair_index(path):

    _, rows = read_table(path)

    indexed = {pair_key(row): row for row in rows}

    require(
        len(indexed) == len(rows),
        f"Duplicate candidate pairs: {path.name}",
    )

    require(
        all(a != b for a, b in indexed),
        f"Self-comparison: {path.name}",
    )

    return indexed


def sha256(data):
    return hashlib.sha256(data).hexdigest()


class ReportFigures:

    def __init__(self, directories, mode):

        self.directories = directories
        self.mode = mode
        self.manifest = []

    def section(self, name):

        output = ['<div class="figures">']

        allowed = (
            set(FIGURES[name])
            if self.mode == "internal"
            else AGGREGATE_FIGURES.get(name, set())
        )

        for stem in FIGURES[name]:

            if stem not in allowed:
                continue

            filename = f"{stem}.png"

            path = self.directories[name] / filename

            require(
                path.is_file(),
                f"Missing expected figure: {filename}",
            )

            data = path.read_bytes()

            require(
                data.startswith(b"\x89PNG\r\n\x1a\n"),
                f"Invalid PNG signature: {filename}",
            )

            encoded = base64.b64encode(data).decode("ascii")

            caption = stem.replace("_", " ")

            output.append(
                '<figure>'
                f'<img src="data:image/png;base64,{encoded}" '
                f'alt="{esc(caption)}" loading="lazy">'
                f'<figcaption>{esc(caption)}</figcaption>'
                '</figure>'
            )

            self.manifest.append({
                "section": name,
                "filename": filename,
                "sha256": sha256(data),
                "bytes": len(data),
            })

        output.append("</div>")

        return "".join(output)


def main():

    os.umask(0o077)

    parser = argparse.ArgumentParser()

    for name in [
        "sample",
        "variant",
        "relatedness",
        "concordance",
        "pca",
        "integrated",
        "network",
    ]:

        parser.add_argument(
            f"--{name}-results",
            required=True,
            type=Path,
        )

    parser.add_argument(
        "--outdir", required=True, type=Path
    )

    parser.add_argument(
        "--mode",
        choices=["internal", "aggregate"],
        required=True,
    )

    parser.add_argument("--cohort", required=True)
    parser.add_argument("--analysis-date", required=True)
    parser.add_argument("--genome-build", required=True)
    parser.add_argument("--analysis-revision", required=True)
    parser.add_argument("--reporting-revision", required=True)
    parser.add_argument("--plink-version", required=True)

    parser.add_argument("--nextflow-version", default="Unknown")
    parser.add_argument("--singularity-version", default="Unknown")
    parser.add_argument("--nf-prov-version", default="Unknown")

    parser.add_argument("--container-sha256", default="Unknown")
    parser.add_argument("--container-uri", default="Unknown")

    parser.add_argument("--maf", required=True, type=float)
    parser.add_argument("--geno", required=True, type=float)
    parser.add_argument("--ld-window", required=True)
    parser.add_argument("--ld-r2", required=True, type=float)

    parser.add_argument(
        "--expected-n", required=True, type=int
    )

    args = parser.parse_args()

    require(args.expected_n > 0, "Invalid expected sample count")

    for revision in (
        args.analysis_revision,
        args.reporting_revision,
    ):
        require(
            re.fullmatch(r"[0-9a-f]{40,64}", revision)
            is not None,
            "Expected full Git revision",
        )

    directories = {
        name: getattr(args, f"{name}_results")
        for name in [
            "sample", "variant", "relatedness",
            "concordance", "pca", "integrated", "network",
        ]
    }

    variant = read_metrics(
        directories["variant"] / "genome_variant_summary.tsv"
    )

    relatedness = read_metrics(
        directories["relatedness"] / "relatedness_summary.tsv"
    )

    integrated = read_metrics(
        directories["integrated"] / "integrated_qc_summary.tsv"
    )

    pca_validation = read_metrics(
        directories["pca"] / "pca_validation.tsv"
    )

    n = args.expected_n

    for name, metrics in [
        ("Relatedness", relatedness),
        ("Integrated QC", integrated),
        ("PCA", pca_validation),
    ]:

        require(
            integer(metrics["sample_records"]) == n,
            f"{name}: inconsistent sample count",
        )

    _, master = read_table(
        directories["integrated"] / "integrated_sample_qc.tsv"
    )

    sample_ids = {row["IID"] for row in master}

    require(
        len(master) == n and len(sample_ids) == n,
        "Integrated sample dimensions disagree",
    )

    total_variants = integer(variant["records"])

    panel_markers = integer(relatedness["panel_markers"])

    observed_pairs = integer(relatedness["observed_pairs"])

    require(
        observed_pairs == n * (n - 1) // 2,
        "Incomplete KING pairwise comparison set",
    )

    reviewed = integer(
        integrated["samples_with_review_indicators"]
    )

    repeat_count = integer(
        integrated["repeat_candidate_pairs"]
    )

    fully_tested = integer(
        integrated["repeat_pairs_tested_both_datasets"]
    )

    require(
        reviewed + integer(
            integrated["samples_without_review_indicators"]
        ) == n,
        "Review counts do not reconcile",
    )

    require(
        sum(int(row["N_REVIEW_INDICATORS"]) > 0
            for row in master) == reviewed,
        "Review summary disagrees with master table",
    )

    _, sample_summary = read_table(
        directories["sample"] / "sample_qc_summary.tsv"
    )

    sample_metrics = {
        row["metric"]: row for row in sample_summary
    }

    require(
        all(integer(row["n_total"]) == n
            for row in sample_summary),
        "Sample QC summary counts disagree",
    )

    mean_missingness = float(
        sample_metrics["F_MISS"]["mean"]
    )

    candidates = pair_index(
        directories["relatedness"] / "repeat_candidates.tsv"
    )

    genome = pair_index(
        directories["concordance"] / "genome_concordance.tsv"
    )

    panel = pair_index(
        directories["concordance"] / "panel_concordance.tsv"
    )

    require(
        len(candidates) == repeat_count,
        "Repeat candidate count disagrees",
    )

    tested_pairs = set(candidates) & set(genome) & set(panel)

    require(
        len(tested_pairs) == fully_tested,
        "Concordance completeness disagrees",
    )

    for indexed, expected_records in [
        (genome, total_variants),
        (panel, panel_markers),
    ]:

        require(
            all(a in sample_ids and b in sample_ids
                for a, b in indexed),
            "Unknown concordance sample",
        )

        require(
            all(integer(row["records"]) == expected_records
                for row in indexed.values()),
            "Concordance record counts disagree",
        )

    _, network_validation = read_table(
        directories["network"] / "network_validation.tsv"
    )

    require(
        len(network_validation) == 4
        and {row["network"] for row in network_validation}
        == {"repeat", "first", "second", "third"}
        and all(row["validation"] == "PASS"
                for row in network_validation),
        "Network validation incomplete",
    )

    figures = ReportFigures(directories, args.mode)

    internal = args.mode == "internal"

    content = {}

    # -----------------------------------------------------
    # 01. Executive summary
    # -----------------------------------------------------

    cards = [
        ("Sample records", f"{n:,}"),
        ("Autosomal variant records", f"{total_variants:,}"),
        ("LD-pruned SNPs", f"{panel_markers:,}"),
        ("Mean sample missingness", f"{mean_missingness:.3%}"),
        ("KING comparisons", f"{observed_pairs:,}"),
        ("Repeat candidate pairs", str(repeat_count)),
        ("Samples with review indicators", str(reviewed)),
        ("Repeat pairs tested on both datasets", str(fully_tested)),
    ]

    content["summary"] = (
        '<div class="cards">'
        + "".join(render_card(k, v) for k, v in cards)
        + '</div>'
        + render_note(
            "Review indicators are descriptive. This reporting "
            "module does not exclude samples or establish "
            "clinical, ancestry or pedigree classifications."
        )
    )

    # -----------------------------------------------------
    # 02. Provenance
    # -----------------------------------------------------

    provenance = {
        "cohort": args.cohort,
        "analysis_date": args.analysis_date,
        "genome_build": args.genome_build,
        "analysis_revision": args.analysis_revision,
        "reporting_revision": args.reporting_revision,
        "PLINK2": args.plink_version,
        "Nextflow": args.nextflow_version,
        "Singularity": args.singularity_version,
        "nf-prov": args.nf_prov_version,
        "container_sha256": args.container_sha256,
        "container_uri": args.container_uri,
        "panel_MAF_minimum": str(args.maf),
        "panel_genotype_missingness_maximum": str(args.geno),
        "LD_window": args.ld_window,
        "LD_r2_threshold": str(args.ld_r2),
        "principal_components":
            pca_validation["principal_components"],
        "report_mode": args.mode,
    }

    # Provenance values are rendered verbatim, not rounded.
    content["provenance"] = render_table(
        ["parameter", "recorded_value"],
        [
            {"parameter": k, "recorded_value": v}
            for k, v in provenance.items()
        ],
    )

    content["provenance"] += render_note(
        "Analytical provenance and reporting provenance are "
        "recorded separately. Standalone reporting results "
        "are not automatically covered by the original "
        "analytical workflow RO-Crate."
    )

    # -----------------------------------------------------
    # 03. Variant characterisation
    # -----------------------------------------------------

    content["variants"] = (
        "<h3>Genome-wide variant summary</h3>"
        + render_metrics(variant)
        + "<h3>Chromosome-level summary</h3>"
        + table_from(
            directories["variant"]
            / "chromosome_variant_summary.tsv",
            selected=[
                "chromosome",
                "records",
                "biallelic_acgt_snps",
                "multiallelic_records",
                "missing_genotypes",
                "mean_missing_fraction",
                "hwe_defined",
                "hwe_p_lt_1e4",
            ],
        )
        + figures.section("variant")
        + render_note(
            "Variant records are not equivalent to individual "
            "alternate alleles. The structure panel is a "
            "filtered subset of the input autosomal records."
        )
    )

    # -----------------------------------------------------
    # 04. Sample characterisation
    # -----------------------------------------------------

    sample_columns = [
        "metric",
        "description",
        "n_finite",
        "n_undefined",
        "mean",
        "median",
        "MAD",
        "n_high",
        "n_low",
        "n_zero_mad_deviation",
    ]

    # Avoid extrema and individual values in aggregate mode.
    content["samples"] = (
        render_table(sample_columns, sample_summary)
        + figures.section("sample")
        + render_note(
            "Robust Z-score deviations and zero-MAD deviations "
            "are separate descriptive review indicators. "
            "Undefined statistics are not replaced by zero."
        )
    )

    # -----------------------------------------------------
    # 05. Relatedness and networks
    # -----------------------------------------------------

    content["relatedness"] = (
        "<h3>KING pairwise comparisons</h3>"
        + render_metrics(
            relatedness,
            selected=[
                "sample_records",
                "panel_markers",
                "expected_pairs",
                "observed_pairs",
            ],
        )
        + "<h3>Mutually exclusive relationship classes</h3>"
        + table_from(
            directories["relatedness"] / "relationship_classes.tsv"
        )
        + "<h3>Cumulative relationship networks</h3>"
        + table_from(
            directories["relatedness"] / "network_summary.tsv"
        )
        + figures.section("relatedness")
        + figures.section("network")
    )

    if internal:

        content["relatedness"] += (
            "<h3>Network sensitivity</h3>"
            + table_from(
                directories["network"] / "network_sensitivity.tsv"
            )
        )

    content["relatedness"] += render_note(
        "KING relationship classes are screening categories. "
        "Connected components are not necessarily pedigrees. "
        "Network sensitivity removes existing incident edges "
        "without recalculating kinship."
    )

    # -----------------------------------------------------
    # 06. Genotype concordance
    # -----------------------------------------------------

    concordance_metrics = {
        "repeat_candidate_pairs": repeat_count,
        "genome_comparisons_available":
            len(set(candidates) & set(genome)),
        "panel_comparisons_available":
            len(set(candidates) & set(panel)),
        "pairs_with_both_comparisons": len(tested_pairs),
    }

    content["concordance"] = render_metrics(
        concordance_metrics
    )

    if internal:

        for name, indexed in [
            ("Full autosomal records", genome),
            ("LD-pruned SNP panel", panel),
        ]:

            rows = [
                indexed[pair]
                for pair in sorted(set(candidates) & set(indexed))
            ]

            content["concordance"] += (
                f"<h3>{esc(name)}</h3>"
                + render_table(
                    [
                        "IID1",
                        "IID2",
                        "records",
                        "jointly_called",
                        "concordant",
                        "discordant",
                        "missing_in_one",
                        "missing_in_both",
                        "concordance",
                        "joint_call_rate",
                    ],
                    rows,
                )
            )

    content["concordance"] += render_note(
        "Concordance excludes missing genotypes from its "
        "denominator. Only KING repeat candidates contribute "
        "to this section. Genotype identity does not by itself "
        "establish individual identity."
    )

    # -----------------------------------------------------
    # 07. PCA
    # -----------------------------------------------------

    pca_columns = [
        "PC",
        "eigenvalue",
    ]

    if internal:

        pca_columns.extend([
            "largest_contributor",
            "max_sample_contribution",
            "top4_contribution",
            "effective_contributing_samples",
            "repeat_candidate_contribution",
        ])

    content["pca"] = (
        table_from(
            directories["pca"] / "pca_component_summary.tsv",
            selected=pca_columns,
        )
        + figures.section("pca")
        + render_note(
            "PCA axes may reflect relatedness, technical "
            "variation or population structure. Squared "
            "eigenvector contributions are not percentages "
            "of total genetic variance explained."
        )
    )

    # -----------------------------------------------------
    # 08. Integrated sample QC
    # -----------------------------------------------------

    content["integrated"] = (
        render_metrics(integrated)
        + figures.section("integrated")
    )

    if internal:

        content["integrated"] += (
            "<h3>Sample records with review indicators</h3>"
            + table_from(
                directories["integrated"]
                / "sample_review_candidates.tsv"
            )
        )

    content["integrated"] += render_note(
        "The review indicator count is not a validated "
        "composite quality score. Correlated metrics must "
        "not be interpreted as independent evidence."
    )

    # -----------------------------------------------------
    # 09. Validation
    # -----------------------------------------------------

    content["validation"] = (
        "<h3>PCA numerical validation</h3>"
        + render_metrics(pca_validation)
        + "<h3>Network reconciliation</h3>"
        + table_from(
            directories["network"] / "network_validation.tsv"
        )
        + render_note(
            "The report generator reconciles selected "
            "sample, variant, candidate-pair and summary "
            "counts. It does not replace the analytical "
            "regression validators or rerun genotype QC."
        )
    )

    # -----------------------------------------------------
    # 10. Scientific interpretation
    # -----------------------------------------------------

    content["interpretation"] = """
    <h3>Proposed analytical progression</h3>
    <ol>
      <li>D0: characterise all available sample records.</li>
      <li>D1: review technical sample quality using independent
          authorised QC evidence.</li>
      <li>D2: resolve repeat candidates and unique individuals.</li>
      <li>D3: establish an appropriate unrelated analytical subset.</li>
    </ol>
    <p>These are proposed analytical stages, not automatic
       selection decisions made by this report.</p>
    <p>Population-reference PCA may subsequently be fitted
       using an appropriately selected reference subset.</p>
    """

    # -----------------------------------------------------
    # Assemble the self-contained document
    # -----------------------------------------------------

    expected_figures = (
        sum(map(len, FIGURES.values()))
        if internal
        else sum(map(len, AGGREGATE_FIGURES.values()))
    )

    require(
        len(figures.manifest) == expected_figures,
        "Unexpected embedded figure count",
    )

    title = "Novara WGS — Scientific QC report"

    notice = (
        "RESTRICTED: authorised sample-level review only."
        if internal
        else "Aggregate draft: disclosure review required before sharing."
    )

    navigation = "".join(
        f'<li><a href="#{esc(identifier)}">'
        f'{esc(label)}</a></li>'
        for identifier, label in SECTIONS
    )

    sections = "".join(
        render_section(
            index, identifier, label, content[identifier]
        )
        for index, (identifier, label)
        in enumerate(SECTIONS, 1)
    )

    document = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)}</title>
<style>{CSS}</style>
</head>
<body>
<main>
<header>
<h1>{esc(title)}</h1>
<p>{esc(args.cohort)} | {esc(args.genome_build)}
   | {esc(args.analysis_date)}</p>
<p>{esc(notice)}</p>
</header>
<nav><strong>Report contents</strong>
<ol>{navigation}</ol></nav>
{sections}
<footer>
<p>Generated by scientific_report.py.
All displayed results derive from supplied reporting tables.</p>
<p>Reporting revision: {esc(args.reporting_revision)}</p>
<p>{esc(notice)}</p>
</footer>
</main>
</body>
</html>
"""

    args.outdir.mkdir(parents=True, exist_ok=True)

    report_path = (
        args.outdir / f"scientific_report_{args.mode}.html"
    )

    data = document.encode("utf-8")

    report_path.write_bytes(data)
    report_path.chmod(0o600)

    manifest = {
        "mode": args.mode,
        "cohort": args.cohort,
        "sample_records": n,
        "variant_records": total_variants,
        "panel_markers": panel_markers,
        "embedded_figures": len(figures.manifest),
        "sections": [identifier for identifier, _ in SECTIONS],
        "provenance": provenance,
        "figures": figures.manifest,
        "report": {
            "filename": report_path.name,
            "sha256": sha256(data),
            "bytes": len(data),
        },
    }

    manifest_path = (
        args.outdir / f"report_manifest_{args.mode}.json"
    )

    manifest_path.write_text(
        json.dumps(manifest, indent=2) + "\n"
    )

    manifest_path.chmod(0o600)

    print(f"PASS\tSample records\t{n}")
    print(f"PASS\tVariant records\t{total_variants}")
    print(f"PASS\tPanel markers\t{panel_markers}")
    print(f"PASS\tKING pairs\t{observed_pairs}")
    print(f"PASS\tRepeat candidates\t{repeat_count}")
    print(f"PASS\tEmbedded figures\t{len(figures.manifest)}")
    print(f"PASS\tReport sections\t{len(SECTIONS)}")
    print(f"Report mode: {args.mode}")
    print(f"Report size: {len(data):,} bytes")
    print(f"Report SHA256: {sha256(data)}")
    print(f"Report written to: {report_path}")


if __name__ == "__main__":
    main()
