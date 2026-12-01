"""Summarize one-device circle-label changes using the existing audit CSVs."""

import argparse
import csv
import statistics
from pathlib import Path


def index(rows, variant):
    return {
        (row["slug"], row["key"]): row
        for row in rows
        if row["variant"] == variant and row["role"] == "feature"
    }


def depth(row):
    return float(row["anchor_radial_mm"]) - float(row["rendered_radial_mm"])


def angular_shift(row):
    return float(row["angular_deviation_deg"])


def error(rows, compare, field):
    return round(statistics.median(
        abs(field(old) - field(new)) for old, new in zip(rows, compare)
    ), 3) if rows else ""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("before")
    parser.add_argument("after")
    args = parser.parse_args()
    with args.input.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    versions = [index(rows, variant) for variant in ("old", args.before, args.after)]
    old, before, after = versions
    if set(old) != set(before) or set(old) != set(after):
        raise ValueError("Expected all three versions to contain the same feature identities")

    result = []
    for slug in sorted({key[0] for key in old}) + ["ALL"]:
        keys = [key for key in old if slug == "ALL" or key[0] == slug]
        common = [key for key in keys if all(v[key]["region"] == "inside" for v in versions)]
        previous = [before[key] for key in common]
        current = [after[key] for key in common]
        baseline = [old[key] for key in common]
        inner = [after[key] for key in keys if after[key]["region"] == "inside"]
        result.append({
            "map": slug,
            "common_inner": len(common),
            "label_regions_differ_before": sum(old[k]["region"] != before[k]["region"] for k in keys),
            "label_regions_differ_after": sum(old[k]["region"] != after[k]["region"] for k in keys),
            "median_depth_error_before_mm": error(baseline, previous, depth),
            "median_depth_error_after_mm": error(baseline, current, depth),
            "median_angle_error_before_deg": error(baseline, previous, angular_shift),
            "median_angle_error_after_deg": error(baseline, current, angular_shift),
            "inside_after": len(inner),
            "single_segment_after": sum(row["leader_segments"] == "1" for row in inner),
            "outward_after": sum(depth(row) < -0.01 for row in inner),
            "nonradial_after": sum(float(row["first_leg_radial_dev_deg"] or 0) > 1 for row in inner),
            "multisegment_after": sum(int(row["leader_segments"] or 0) > 1 for row in inner),
        })
    with args.output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=result[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


if __name__ == "__main__":
    main()
