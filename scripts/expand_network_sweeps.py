#!/usr/bin/env python3

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List


MIB_BYTES = 1024 * 1024

RAW_REQUIRED_FIELDS = {
    "protocol",
    "security",
    "n",
    "sz",
    "len",
    "run_id",
    "offline_comm_avg_bytes",
    "online_comm_avg_bytes",
    "offline_comm_max_bytes",
    "online_comm_max_bytes",
    "offline_rounds_max",
    "online_rounds_max",
    "offline_cpu_avg_sec",
    "online_cpu_avg_sec",
    "offline_cpu_max_sec",
    "online_cpu_max_sec",
    "wall_clock_max_sec",
    "status",
}

PROJECTED_FIELDS = [
    "sweep",
    "setting_id",
    "protocol",
    "security",
    "n",
    "sz",
    "len",
    "run_id",
    "bandwidth_MiBps",
    "bandwidth_Mibitps",
    "rtt_ms",
    "offline_comm_avg_bytes",
    "online_comm_avg_bytes",
    "offline_comm_max_bytes",
    "online_comm_max_bytes",
    "offline_rounds_max",
    "online_rounds_max",
    "offline_cpu_avg_sec",
    "online_cpu_avg_sec",
    "offline_cpu_max_sec",
    "online_cpu_max_sec",
    "offline_transfer_sec",
    "online_transfer_sec",
    "offline_latency_sec",
    "online_latency_sec",
    "offline_time_sec",
    "online_time_sec",
    "total_time_sec",
    "wall_clock_max_sec",
    "status",
]


def format_number(value: float) -> str:
    return format(value, ".12g")


def load_settings(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        settings = list(csv.DictReader(handle))
    if not settings:
        raise ValueError(f"no network settings in {path}")
    required = {"sweep", "setting_id", "bandwidth_MiBps", "rtt_ms", "canonical"}
    missing = required - set(settings[0])
    if missing:
        raise ValueError(f"network settings missing columns: {sorted(missing)}")
    identifiers = [row["setting_id"] for row in settings]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError("network setting_id values must be unique")
    return settings


def read_raw_rows(input_dir: Path) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    for path in sorted(input_dir.glob("n*_sz*_len*.csv")):
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                continue
            missing = RAW_REQUIRED_FIELDS - set(reader.fieldnames)
            if missing:
                raise ValueError(f"{path} missing raw columns: {sorted(missing)}")
            rows.extend(reader)
    if not rows:
        raise ValueError(f"no raw benchmark rows found in {input_dir}")
    return rows


def project_row(raw: Dict[str, str], setting: Dict[str, str]) -> Dict[str, str]:
    result = {field: "" for field in PROJECTED_FIELDS}
    for field in (
        "protocol",
        "security",
        "n",
        "sz",
        "len",
        "run_id",
        "offline_comm_avg_bytes",
        "online_comm_avg_bytes",
        "offline_comm_max_bytes",
        "online_comm_max_bytes",
        "offline_rounds_max",
        "online_rounds_max",
        "offline_cpu_avg_sec",
        "online_cpu_avg_sec",
        "offline_cpu_max_sec",
        "online_cpu_max_sec",
        "wall_clock_max_sec",
        "status",
    ):
        result[field] = raw.get(field, "")

    bandwidth_mibps = float(setting["bandwidth_MiBps"])
    rtt_ms = float(setting["rtt_ms"])
    result["sweep"] = setting["sweep"]
    result["setting_id"] = setting["setting_id"]
    result["bandwidth_MiBps"] = format_number(bandwidth_mibps)
    result["bandwidth_Mibitps"] = format_number(bandwidth_mibps * 8.0)
    result["rtt_ms"] = format_number(rtt_ms)

    if raw.get("status") != "OK":
        return result

    bandwidth_bytes_sec = bandwidth_mibps * MIB_BYTES
    rtt_sec = rtt_ms / 1000.0
    offline_transfer = float(raw["offline_comm_max_bytes"]) / bandwidth_bytes_sec
    online_transfer = float(raw["online_comm_max_bytes"]) / bandwidth_bytes_sec
    offline_latency = float(raw["offline_rounds_max"]) * rtt_sec
    online_latency = float(raw["online_rounds_max"]) * rtt_sec
    offline_time = float(raw["offline_cpu_max_sec"]) + offline_transfer + offline_latency
    online_time = float(raw["online_cpu_max_sec"]) + online_transfer + online_latency

    values = {
        "offline_transfer_sec": offline_transfer,
        "online_transfer_sec": online_transfer,
        "offline_latency_sec": offline_latency,
        "online_latency_sec": online_latency,
        "offline_time_sec": offline_time,
        "online_time_sec": online_time,
        "total_time_sec": offline_time + online_time,
    }
    for field, value in values.items():
        result[field] = format_number(value)
    return result


def write_rows(path: Path, rows: Iterable[Dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=PROJECTED_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def expand(input_dir: Path, settings_path: Path, output_dir: Path) -> Dict[str, int]:
    raw_rows = read_raw_rows(input_dir)
    settings = load_settings(settings_path)
    by_sweep: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    canonical: List[Dict[str, str]] = []

    for raw in raw_rows:
        for setting in settings:
            projected = project_row(raw, setting)
            by_sweep[setting["sweep"]].append(projected)
            if setting["canonical"] == "1":
                canonical.append(projected)

    counts: Dict[str, int] = {}
    for sweep, rows in by_sweep.items():
        write_rows(output_dir / f"{sweep}_sweep.csv", rows)
        counts[sweep] = len(rows)
    write_rows(output_dir / "canonical_80MiBps_60ms.csv", canonical)
    counts["canonical"] = len(canonical)
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Expand raw shuffle measurements into MiB/s-based RTT and bandwidth sweeps."
    )
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--settings", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    counts = expand(args.input_dir, args.settings, args.output_dir)
    rendered = ", ".join(f"{name}={count}" for name, count in sorted(counts.items()))
    print(f"Projected rows: {rendered}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
