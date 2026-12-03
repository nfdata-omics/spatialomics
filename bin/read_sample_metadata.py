#!/usr/bin/env python3
"""Validate a sample metadata sheet and retain only rows for the spatial run."""

import argparse
import csv
import json
from pathlib import Path


def read_metadata(path, delimiter, sample_ids):
    seen = set()
    matched = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter=delimiter, strict=True)
        header = next(rows, [])
        if not header or header[0] != "sample_id":
            raise ValueError("the first column must be sample_id")
        if any(not name.strip() for name in header) or len(set(header)) != len(header):
            raise ValueError("column names must be non-empty and unique")

        for row in rows:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"line {rows.line_num}: expected {len(header)} fields, found {len(row)}")
            sample_id, *values = row
            if not sample_id.strip():
                raise ValueError(f"line {rows.line_num}: sample_id must be non-empty")
            if sample_id in seen:
                raise ValueError(f"line {rows.line_num}: duplicate sample_id {sample_id!r}")
            seen.add(sample_id)
            if sample_id in sample_ids:
                matched[sample_id] = dict(zip(header[1:], (value if value != "" else None for value in values)))

    missing = sample_ids.difference(matched)
    if missing:
        raise ValueError(f"missing rows for spatial samples: {', '.join(map(repr, sorted(missing)))}")
    return matched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sheet", type=Path)
    parser.add_argument("format", choices=("comma", "tab"))
    parser.add_argument("sample_ids", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        sample_ids = set(json.loads(args.sample_ids.read_text(encoding="utf-8")))
        matched = read_metadata(args.sheet, "\t" if args.format == "tab" else ",", sample_ids)
    except (ValueError, OSError, csv.Error) as error:
        raise SystemExit(f"Invalid --sample_metadata ({args.sheet}): {error}") from error
    args.output.write_text(json.dumps(matched), encoding="utf-8")


if __name__ == "__main__":
    main()
