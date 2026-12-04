#!/usr/bin/env python3
"""
Convert Ensembl VEP tab-delimited output into a CSV table.

The script:
- Reads the VEP tab-delimited output format (not VCF/CSQ format).
- Preserves the original VEP columns.
- Splits key=value annotations from the Extra column into separate columns.
- Writes one row per VEP output record/transcript consequence.
- Does not classify variants as pathogenic or benign.
"""

import argparse
import csv
import sys
from pathlib import Path


def parse_extra(extra_value):
    """Convert VEP Extra field entries (KEY=VALUE;FLAG) into a dictionary."""
    annotations = {}
    if not extra_value or extra_value == "-":
        return annotations

    for item in extra_value.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            annotations[key] = value
        else:
            # Preserve flag-style annotations, if present.
            annotations[item] = "YES"

    return annotations


def convert_vep(input_path, output_path):
    base_headers = None
    extra_headers = []
    extra_header_set = set()
    records_written = 0

    with input_path.open("r", encoding="utf-8", newline="") as infile:
        reader = csv.reader(infile, delimiter="\t")

        for row in reader:
            if not row:
                continue

            if row[0].startswith("#Uploaded_variation"):
                base_headers = [column.lstrip("#") for column in row]
                continue

            if row[0].startswith("#"):
                continue

            if base_headers is None:
                raise ValueError(
                    "Could not find the VEP header beginning with "
                    "'#Uploaded_variation'. Confirm this is VEP tab output."
                )

            if len(row) != len(base_headers):
                print(
                    f"Skipping malformed row {reader.line_num}: "
                    f"expected {len(base_headers)} columns, found {len(row)}",
                    file=sys.stderr,
                )
                continue

            record = dict(zip(base_headers, row))
            extra_annotations = parse_extra(record.get("Extra", ""))

            for key in extra_annotations:
                if key not in extra_header_set and key not in base_headers:
                    extra_headers.append(key)
                    extra_header_set.add(key)

            record.update(extra_annotations)

            # Store rows until all Extra columns are known.
            records.append(record)
            records_written += 1

    if base_headers is None:
        raise ValueError("VEP header was not found in the input file.")

    output_headers = base_headers + extra_headers
    with output_path.open("w", encoding="utf-8", newline="") as outfile:
        writer = csv.DictWriter(
            outfile,
            fieldnames=output_headers,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(records)

    return records_written, output_headers


def main():
    parser = argparse.ArgumentParser(
        description="Convert VEP tab-delimited output into an annotated CSV."
    )
    parser.add_argument(
        "-i",
        "--input",
        default="vep_annotated_snp.txt",
        help="Input VEP tab-delimited file (default: vep_annotated_snp.txt)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="vep_complete_annotation.csv",
        help="Output CSV file (default: vep_complete_annotation.csv)",
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    output_path = Path(args.output)

    if not input_path.is_file():
        parser.error(f"Input file does not exist: {input_path}")

    global records
    records = []

    try:
        count, headers = convert_vep(input_path, output_path)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    print("VEP conversion completed.")
    print(f"Input: {input_path}")
    print(f"Output: {output_path}")
    print(f"Annotation records written: {count}")
    print(f"Columns in CSV: {len(headers)}")
    print(
        "Note: rows represent VEP transcript/consequence records; "
        "a genomic variant may appear more than once."
    )


if __name__ == "__main__":
    main()
