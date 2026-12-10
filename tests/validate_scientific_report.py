#!/usr/bin/env python3
"""Regression tests for the synthetic scientific HTML reports."""

import argparse
import base64
import hashlib
import json
import re
from pathlib import Path
from html.parser import HTMLParser


parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True, type=Path)
args = parser.parse_args()

checks = 0
failures = []


def check(condition, description):

    global checks
    checks += 1

    print(
        "PASS" if condition else "FAIL",
        description,
        sep="\t",
    )

    if not condition:
        failures.append(description)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


class Inspector(HTMLParser):

    def __init__(self):
        super().__init__(convert_charrefs=True)

        self.images = []
        self.sections = []
        self.links = []
        self.external_sources = []
        self.text = []
        self.attributes = []
        self.headers = []

        self.in_header = False

    def handle_starttag(self, tag, attrs):

        attrs = dict(attrs)

        if tag == "img":

            self.images.append(
                attrs.get("src", "")
            )

        if tag == "section":

            self.sections.append(
                attrs.get("id")
            )

        if tag == "a":

            self.links.append(
                attrs.get("href", "")
            )

        if tag == "th":
            self.in_header = True

        if tag in {
            "script", "iframe", "link",
            "object", "embed", "video",
            "audio", "source", "form",
        }:
            self.external_sources.append(tag)

        for key, value in attrs.items():

            if value is None:
                continue

            # Binary image data are checked separately.
            if (
                tag == "img"
                and key == "src"
                and value.startswith(
                    "data:image/png;base64,"
                )
            ):
                continue

            self.attributes.append(value)

            if key.startswith("on"):
                self.external_sources.append(key)

    def handle_endtag(self, tag):

        if tag == "th":
            self.in_header = False

    def handle_data(self, data):

        self.text.append(data)

        if self.in_header:
            self.headers.append(data.strip())

    def handle_comment(self, data):

        self.text.append(data)


EXPECTED_SECTIONS = [
    "summary",
    "provenance",
    "variants",
    "samples",
    "relatedness",
    "concordance",
    "pca",
    "integrated",
    "validation",
    "interpretation",
]

AGGREGATE_FIGURES = {
    "variant_composition.png",
    "maf_spectrum.png",
    "rare_mac_spectrum.png",
    "variant_missingness_spectrum.png",
    "hwe_spectrum.png",
    "chromosome_missingness.png",
    "panel_composition.png",
    "pca_scree.png",
}

EXPECTED_IDS = {
    f"S{i:04d}" for i in range(1, 101)
}

REPEAT_IDS = {
    "S0001", "S0002", "S0097", "S0098"
}

SENSITIVE_HEADERS = {
    "IID",
    "IID1",
    "IID2",
    "FID",
    "SID",
    "highest_degree_sample",
    "largest_contributor",
}

manifests = {}


for mode, expected_images in [
    ("internal", 39),
    ("aggregate", 8),
]:

    print(f"\n--- {mode.upper()} REPORT ---")

    report_path = (
        args.results
        / f"scientific_report_{mode}.html"
    )

    manifest_path = (
        args.results
        / f"report_manifest_{mode}.json"
    )

    check(
        report_path.is_file(),
        f"{mode}: HTML report exists",
    )

    check(
        manifest_path.is_file(),
        f"{mode}: manifest exists",
    )

    data = report_path.read_bytes()
    text = data.decode("utf-8")

    manifest = json.loads(
        manifest_path.read_text()
    )

    manifests[mode] = manifest

    inspector = Inspector()
    inspector.feed(text)
    inspector.close()

    textual_content = "\n".join(
        inspector.text + inspector.attributes
    )

    # 1. Document structure

    check(
        inspector.sections == EXPECTED_SECTIONS,
        f"{mode}: expected section order",
    )

    check(
        len(set(inspector.sections)) == 10,
        f"{mode}: unique section identifiers",
    )

    check(
        inspector.links == [
            f"#{section}"
            for section in EXPECTED_SECTIONS
        ],
        f"{mode}: internal navigation reconciles",
    )

    check(
        not inspector.external_sources,
        f"{mode}: no active external content",
    )

    check(
        all(link.startswith("#")
            for link in inspector.links),
        f"{mode}: no external hyperlinks",
    )

    # 2. Manifest reconciliation

    check(
        manifest["mode"] == mode,
        f"{mode}: manifest mode reconciles",
    )

    check(
        manifest["sections"] == EXPECTED_SECTIONS,
        f"{mode}: manifest sections reconcile",
    )

    check(
        manifest["report"]["filename"]
        == report_path.name,
        f"{mode}: manifest filename reconciles",
    )

    check(
        manifest["report"]["bytes"] == len(data),
        f"{mode}: report byte count reconciles",
    )

    check(
        manifest["report"]["sha256"] == sha256(data),
        f"{mode}: report SHA256 reconciles",
    )

    # 3. Expected synthetic analytical dimensions

    for metric, expected in [
        ("sample_records", 100),
        ("variant_records", 44220),
        ("panel_markers", 43902),
        ("embedded_figures", expected_images),
    ]:

        check(
            manifest[metric] == expected,
            f"{mode}: expected {metric}",
        )

    # 4. Embedded figures

    check(
        len(inspector.images) == expected_images,
        f"{mode}: expected embedded images",
    )

    check(
        len(manifest["figures"]) == expected_images,
        f"{mode}: expected figure manifest entries",
    )

    filenames = [
        figure["filename"]
        for figure in manifest["figures"]
    ]

    check(
        len(filenames) == len(set(filenames)),
        f"{mode}: unique figure filenames",
    )

    decoded_images = []

    for source, figure in zip(
        inspector.images,
        manifest["figures"],
    ):

        prefix = "data:image/png;base64,"

        check(
            source.startswith(prefix),
            f'{mode}: embedded {figure["filename"]}',
        )

        decoded = base64.b64decode(
            source[len(prefix):],
            validate=True,
        )

        decoded_images.append(decoded)

        check(
            decoded.startswith(
                b"\x89PNG\r\n\x1a\n"
            ),
            f'{mode}: PNG signature {figure["filename"]}',
        )

        check(
            len(decoded) == figure["bytes"],
            f'{mode}: image size {figure["filename"]}',
        )

        check(
            sha256(decoded) == figure["sha256"],
            f'{mode}: image SHA256 {figure["filename"]}',
        )

    # 5. Provenance

    provenance = manifest["provenance"]

    check(
        provenance["genome_build"] == "GRCh38",
        f"{mode}: expected genome build",
    )

    check(
        provenance["report_mode"] == mode,
        f"{mode}: provenance report mode",
    )

    for field in [
        "analysis_revision",
        "reporting_revision",
    ]:

        check(
            re.fullmatch(
                r"[0-9a-f]{40,64}",
                provenance[field],
            ) is not None,
            f"{mode}: valid {field}",
        )

        check(
            provenance[field] in textual_content,
            f"{mode}: displayed {field}",
        )

    check(
        re.fullmatch(
            r"[0-9a-f]{64}",
            provenance["container_sha256"],
        ) is not None,
        f"{mode}: valid container checksum",
    )

    # 6. Disclosure checks

    observed_ids = set(
        re.findall(
            r"(?<![A-Za-z0-9])S[0-9]{4}(?![A-Za-z0-9])",
            textual_content,
        )
    ) & EXPECTED_IDS

    if mode == "internal":

        check(
            REPEAT_IDS <= observed_ids,
            "Internal: engineered repeat IDs displayed",
        )

        check(
            "RESTRICTED:" in textual_content,
            "Internal: restricted-use notice present",
        )

    else:

        check(
            not observed_ids,
            "Aggregate: no synthetic IIDs in HTML text or attributes",
        )

        check(
            not (
                set(inspector.headers)
                & SENSITIVE_HEADERS
            ),
            "Aggregate: no sensitive table headers",
        )

        check(
            set(filenames) == AGGREGATE_FIGURES,
            "Aggregate: exact permitted figure set",
        )

        check(
            "disclosure review required" in textual_content,
            "Aggregate: disclosure-review notice present",
        )

        # A supplementary binary scan. This cannot detect
        # identifiers rendered as pixels or compressed metadata.
        check(
            not any(
                iid.encode("ascii") in image
                for iid in EXPECTED_IDS
                for image in decoded_images
            ),
            "Aggregate: no raw synthetic IID strings in PNG bytes",
        )

        check(
            not any(
                iid in json.dumps(manifest)
                for iid in EXPECTED_IDS
            ),
            "Aggregate: no synthetic IIDs in manifest",
        )

    check(
        "/facility/" not in textual_content
        and "/home/" not in textual_content,
        f"{mode}: no recognised internal path prefixes",
    )


# 7. Cross-report reconciliation

internal = manifests["internal"]
aggregate = manifests["aggregate"]

for metric in [
    "cohort",
    "sample_records",
    "variant_records",
    "panel_markers",
    "sections",
]:

    check(
        internal[metric] == aggregate[metric],
        f"Cross-report: {metric} reconciles",
    )

internal_prov = {
    key: value
    for key, value in internal["provenance"].items()
    if key != "report_mode"
}

aggregate_prov = {
    key: value
    for key, value in aggregate["provenance"].items()
    if key != "report_mode"
}

check(
    internal_prov == aggregate_prov,
    "Cross-report: analytical provenance reconciles",
)

internal_figures = {
    figure["filename"]: figure["sha256"]
    for figure in internal["figures"]
}

check(
    all(
        internal_figures.get(figure["filename"])
        == figure["sha256"]
        for figure in aggregate["figures"]
    ),
    "Cross-report: shared figure checksums reconcile",
)


print(f"\nTotal checks: {checks}")
print(f"Passed: {checks - len(failures)}")
print(f"Failed: {len(failures)}")

if failures:
    raise SystemExit(1)

print("\nALL SCIENTIFIC REPORT CHECKS PASSED")
