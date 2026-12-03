#!/usr/bin/env python3
# language: python

import csv
import json
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path


OUTDIR = Path("prepare_sample_metadata")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
VALIDATED_INPUTS = Path("validate_sarscov2_inputs/resolved_inputs.json")
VALIDATED_SAMPLE_SUMMARY = Path("validate_sarscov2_inputs/sample_summary.tsv")

SAMPLE_METADATA = OUTDIR / "sample_metadata.tsv"
PREPARED_SAMPLE_METADATA = OUTDIR / "prepared_sample_metadata.tsv"
LOCATION_SUMMARY = OUTDIR / "location_summary.tsv"
COLLECTION_DATE_SUMMARY = OUTDIR / "collection_date_summary.tsv"
SAMPLE_TIMELINE = OUTDIR / "sample_timeline.tsv"
METADATA_ISSUES = OUTDIR / "metadata_issues.csv"
METADATA_SUMMARY = OUTDIR / "metadata_summary.json"


DEFAULTS = {
    "SAMPLE_SHEET": "input/sample_sheet.csv",
    "READS_DIR": "input/reads",
}


issues = []


def add_issue(severity, source, item, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "item": str(item),
        "issue": issue
    })


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                text = str(value[nested_key]).strip()
                return text if text else default
        return default
    text = str(value).strip() if value is not None else ""
    return text if text else default


def load_inputs():
    resolved = {}

    if VALIDATED_INPUTS.exists():
        with VALIDATED_INPUTS.open("r", encoding="utf-8") as fh:
            resolved.update(json.load(fh))

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            raw = json.load(fh)
        for key, default in DEFAULTS.items():
            resolved.setdefault(key, get_input_value(raw, key, default))

    for key, default in DEFAULTS.items():
        resolved.setdefault(key, default)

    return resolved


def read_csv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        return reader.fieldnames or [], [
            {k: (v or "").strip() for k, v in row.items()}
            for row in reader
            if any((v or "").strip() for v in row.values())
        ]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def parse_datetime(value, sample):
    text = str(value or "").strip()
    if not text:
        add_issue("ERROR", "SAMPLE_SHEET", sample, "Collection date is empty.")
        return None, "", ""

    candidates = [
        "%Y-%m-%dT%H:%M:%S",
        "%Y-%m-%d %H:%M:%S",
        "%Y-%m-%d",
    ]

    for fmt in candidates:
        try:
            dt = datetime.strptime(text, fmt)
            return dt, dt.date().isoformat(), dt.isoformat()
        except ValueError:
            continue

    add_issue(
        "ERROR",
        "SAMPLE_SHEET",
        sample,
        f"Collection date is not parseable as ISO date/datetime: {text}"
    )
    return None, "", text


def parse_float(value, sample, label, low, high):
    try:
        number = float(str(value).strip())
    except ValueError:
        add_issue("ERROR", "SAMPLE_SHEET", sample, f"{label} is not numeric.")
        return ""

    if number < low or number > high:
        add_issue("ERROR", "SAMPLE_SHEET", sample, f"{label} is outside [{low}, {high}].")

    return number


def relative_path(path):
    return str(path).replace("\\", "/")


inputs = load_inputs()
sample_sheet = Path(inputs["SAMPLE_SHEET"])
reads_dir = Path(inputs["READS_DIR"])

if not sample_sheet.exists():
    raise SystemExit(f"Sample sheet does not exist: {sample_sheet}")

fields, rows = read_csv(sample_sheet)

required = [
    "name",
    "reads",
    "reads2",
    "date",
    "location_name",
    "coordinates_lat",
    "coordinates_long",
]

missing = [field for field in required if field not in fields]
if missing:
    raise SystemExit("Sample sheet missing columns: " + ", ".join(missing))

prepared = []
seen_samples = set()

for source_row, row in enumerate(rows, start=2):
    sample = row.get("name", "").strip()

    if not sample:
        add_issue("ERROR", "SAMPLE_SHEET", f"row {source_row}", "Sample name is empty.")
        continue

    if sample in seen_samples:
        add_issue("ERROR", "SAMPLE_SHEET", sample, "Duplicate sample name.")
    seen_samples.add(sample)

    dt, collection_date, collection_datetime = parse_datetime(row.get("date", ""), sample)

    location = row.get("location_name", "").strip()
    if not location:
        add_issue("ERROR", "SAMPLE_SHEET", sample, "Location name is empty.")

    lat = parse_float(row.get("coordinates_lat", ""), sample, "Latitude", -90, 90)
    lon = parse_float(row.get("coordinates_long", ""), sample, "Longitude", -180, 180)

    r1 = reads_dir / row.get("reads", "")
    r2 = reads_dir / row.get("reads2", "")

    if not r1.exists():
        add_issue("ERROR", "FASTQ", sample, f"R1 FASTQ does not exist: {r1}")
    if not r2.exists():
        add_issue("ERROR", "FASTQ", sample, f"R2 FASTQ does not exist: {r2}")

    prepared.append({
        "sample": sample,
        "r1": relative_path(r1),
        "r2": relative_path(r2),
        "collection_datetime": collection_datetime,
        "collection_date": collection_date,
        "location_name": location,
        "coordinates_lat": lat,
        "coordinates_long": lon,
        "source_row": source_row,
        "collection_timestamp": int(dt.timestamp()) if dt else "",
    })

prepared.sort(
    key=lambda row: (
        row["collection_timestamp"] if row["collection_timestamp"] != "" else 10**18,
        row["location_name"],
        row["sample"]
    )
)

for idx, row in enumerate(prepared, start=1):
    row["run_order"] = idx

metadata_fields = [
    "sample",
    "r1",
    "r2",
    "collection_datetime",
    "collection_date",
    "location_name",
    "coordinates_lat",
    "coordinates_long",
    "run_order",
    "source_row",
]

write_tsv(SAMPLE_METADATA, prepared, metadata_fields)
write_tsv(PREPARED_SAMPLE_METADATA, prepared, metadata_fields)

location_counter = Counter(row["location_name"] for row in prepared)
location_dates = defaultdict(set)
location_samples = defaultdict(list)

for row in prepared:
    location_dates[row["location_name"]].add(row["collection_date"])
    location_samples[row["location_name"]].append(row["sample"])

location_rows = []
for location in sorted(location_counter):
    location_rows.append({
        "location_name": location,
        "sample_count": location_counter[location],
        "collection_dates": ";".join(sorted(location_dates[location])),
        "samples": ";".join(location_samples[location]),
    })

write_tsv(
    LOCATION_SUMMARY,
    location_rows,
    ["location_name", "sample_count", "collection_dates", "samples"]
)

date_counter = Counter(row["collection_date"] for row in prepared)
date_locations = defaultdict(set)
date_samples = defaultdict(list)

for row in prepared:
    date_locations[row["collection_date"]].add(row["location_name"])
    date_samples[row["collection_date"]].append(row["sample"])

date_rows = []
for date in sorted(date_counter):
    date_rows.append({
        "collection_date": date,
        "sample_count": date_counter[date],
        "locations": ";".join(sorted(date_locations[date])),
        "samples": ";".join(date_samples[date]),
    })

write_tsv(
    COLLECTION_DATE_SUMMARY,
    date_rows,
    ["collection_date", "sample_count", "locations", "samples"]
)

timeline_rows = []
for row in prepared:
    timeline_rows.append({
        "run_order": row["run_order"],
        "sample": row["sample"],
        "collection_date": row["collection_date"],
        "collection_datetime": row["collection_datetime"],
        "location_name": row["location_name"],
        "coordinates_lat": row["coordinates_lat"],
        "coordinates_long": row["coordinates_long"],
    })

write_tsv(
    SAMPLE_TIMELINE,
    timeline_rows,
    [
        "run_order",
        "sample",
        "collection_date",
        "collection_datetime",
        "location_name",
        "coordinates_lat",
        "coordinates_long",
    ]
)

write_csv(
    METADATA_ISSUES,
    issues,
    ["severity", "source", "item", "issue"]
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "PASS" if error_count == 0 and warning_count == 0 else "WARNING" if error_count == 0 else "FAIL"

summary = {
    "status": status,
    "sample_count": len(prepared),
    "location_count": len(location_rows),
    "collection_date_count": len(date_rows),
    "errors": error_count,
    "warnings": warning_count,
    "input_sample_sheet": str(sample_sheet),
    "outputs": {
        "sample_metadata": str(SAMPLE_METADATA),
        "prepared_sample_metadata": str(PREPARED_SAMPLE_METADATA),
        "location_summary": str(LOCATION_SUMMARY),
        "collection_date_summary": str(COLLECTION_DATE_SUMMARY),
        "sample_timeline": str(SAMPLE_TIMELINE),
        "metadata_issues": str(METADATA_ISSUES),
    }
}

with METADATA_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Prepared SARS-CoV-2 wastewater sample metadata.")
print(f"Status: {status}")
print(f"Samples: {len(prepared)}")
print(f"Locations: {len(location_rows)}")
print(f"Collection dates: {len(date_rows)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Sample metadata preparation failed. See {METADATA_ISSUES}")