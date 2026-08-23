#!/usr/bin/env python3

import argparse
import csv
import os
import statistics
from typing import Dict, List, Optional


OURS_PROTOCOL = "keller_based_our_shuffle"
CANONICAL_BANDWIDTH_BYTES_SEC = 80 * 1024 * 1024
CANONICAL_RTT_SEC = 0.060


def parse_list(value: str) -> List[int]:
    if not value:
        return []
    return [int(item) for item in value.replace(";", ",").split(",") if item]


def read_rows(path: str) -> List[Dict[str, str]]:
    if not os.path.exists(path):
        return []
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def median(rows: List[Dict[str, str]], key: str) -> str:
    values = [float(row[key]) for row in rows if row.get(key, "")]
    return format(statistics.median(values), ".12g") if values else ""


def aggregate_protocol(rows: List[Dict[str, str]], protocol: str) -> Optional[Dict[str, str]]:
    candidates = [row for row in rows if row.get("protocol") == protocol]
    ok = [row for row in candidates if row.get("status") == "OK"]
    if not ok:
        return candidates[0] if candidates else None

    result = {
        "protocol": protocol,
        "status": "OK",
        "offline_comm": median(ok, "offline_comm_avg_bytes"),
        "online_comm": median(ok, "online_comm_avg_bytes"),
        "offline_round": median(ok, "offline_rounds_max"),
        "online_round": median(ok, "online_rounds_max"),
    }
    offline_times = []
    online_times = []
    for row in ok:
        offline_times.append(
            float(row["offline_cpu_max_sec"])
            + float(row["offline_comm_max_bytes"]) / CANONICAL_BANDWIDTH_BYTES_SEC
            + float(row["offline_rounds_max"]) * CANONICAL_RTT_SEC
        )
        online_times.append(
            float(row["online_cpu_max_sec"])
            + float(row["online_comm_max_bytes"]) / CANONICAL_BANDWIDTH_BYTES_SEC
            + float(row["online_rounds_max"]) * CANONICAL_RTT_SEC
        )
    result["offline_time_sec"] = format(statistics.median(offline_times), ".12g")
    result["online_time_sec"] = format(statistics.median(online_times), ".12g")
    result["total_time_sec"] = format(
        statistics.median([a + b for a, b in zip(offline_times, online_times)]), ".12g"
    )
    return result


def choose_baseline(rows: List[Dict[str, str]]) -> Optional[Dict[str, str]]:
    protocols = [row.get("protocol", "") for row in rows if row.get("protocol") != OURS_PROTOCOL]
    return aggregate_protocol(rows, protocols[0]) if protocols else None


def choose_ours(rows: List[Dict[str, str]]) -> Optional[Dict[str, str]]:
    return aggregate_protocol(rows, OURS_PROTOCOL)


def render_value(row: Optional[Dict[str, str]], key: str) -> str:
    if row is None:
        return "-"
    value = row.get(key, "")
    return value if value else "-"


def summary_rows(input_dir: str, cases: List[Dict[str, int]]) -> List[List[str]]:
    rendered: List[List[str]] = []
    for case in cases:
        n = case["n"]
        sz = case["sz"]
        length = case["len"]
        csv_path = os.path.join(input_dir, f"n{n}_sz{sz}_len{length}.csv")
        rows = read_rows(csv_path)
        selections = [
            ("baseline", choose_baseline(rows)),
            ("ours", choose_ours(rows)),
        ]
        for label, row in selections:
            status = render_value(row, "status") if rows else "MISSING"
            rendered.append([
                case["scale"],
                f"n={n}, sz={sz}",
                label,
                render_value(row, "protocol"),
                render_value(row, "offline_comm"),
                render_value(row, "online_comm"),
                render_value(row, "offline_round"),
                render_value(row, "online_round"),
                render_value(row, "offline_time_sec"),
                render_value(row, "online_time_sec"),
                render_value(row, "total_time_sec"),
                status,
            ])
    return rendered


def render_markdown(title: str, rows: List[List[str]]) -> str:
    headers = [
        "scale",
        "case",
        "protocol",
        "source",
        "offline_comm",
        "online_comm",
        "offline_round",
        "online_round",
        "offline_time_sec",
        "online_time_sec",
        "total_time_sec",
        "status",
    ]
    lines = [
        f"# {title}",
        "",
        "Modeled time uses 80 MiB/s bandwidth and 60 ms RTT; repeated raw runs are summarized by their median.",
        "",
        "|" + "|".join(headers) + "|",
    ]
    lines.append("|" + "|".join(["---"] * len(headers)) + "|")
    for row in rows:
        lines.append("|" + "|".join(row) + "|")
    lines.append("")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description="Summarize ShamirShuffle benchmark CSV files as Markdown.")
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--title", required=True)
    parser.add_argument("--size-cases", required=True)
    parser.add_argument("--size-fixed-parties", type=int, required=True)
    parser.add_argument("--party-cases", required=True)
    parser.add_argument("--party-fixed-size", type=int, required=True)
    parser.add_argument("--len", type=int, default=1)
    args = parser.parse_args()

    cases: List[Dict[str, int]] = []
    for sz in parse_list(args.size_cases):
        cases.append({"scale": "scale_sz", "n": args.size_fixed_parties, "sz": sz, "len": args.len})
    for n in parse_list(args.party_cases):
        cases.append({"scale": "scale_n", "n": n, "sz": args.party_fixed_size, "len": args.len})

    table = render_markdown(args.title, summary_rows(args.input_dir, cases))
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as handle:
        handle.write(table)
    print(table, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
