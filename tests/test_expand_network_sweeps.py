import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = PROJECT_ROOT / "scripts" / "expand_network_sweeps.py"
SPEC = importlib.util.spec_from_file_location("expand_network_sweeps", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class NetworkSweepModelTests(unittest.TestCase):
    def setUp(self):
        self.raw = {
            "protocol": "test",
            "security": "semi_honest",
            "n": "3",
            "sz": "16",
            "len": "1",
            "run_id": "1",
            "offline_comm_avg_bytes": "524288",
            "online_comm_avg_bytes": "524288",
            "offline_comm_max_bytes": "1048576",
            "online_comm_max_bytes": "1048576",
            "offline_rounds_max": "2",
            "online_rounds_max": "2",
            "offline_cpu_avg_sec": "2",
            "online_cpu_avg_sec": "2",
            "offline_cpu_max_sec": "3",
            "online_cpu_max_sec": "3",
            "wall_clock_max_sec": "4",
            "status": "OK",
        }

    def test_mib_conversion_and_latency_formula(self):
        setting = {
            "sweep": "test",
            "setting_id": "one",
            "bandwidth_MiBps": "1",
            "rtt_ms": "500",
            "canonical": "0",
        }
        row = MODULE.project_row(self.raw, setting)
        self.assertEqual(row["bandwidth_Mibitps"], "8")
        self.assertEqual(row["offline_transfer_sec"], "1")
        self.assertEqual(row["offline_latency_sec"], "1")
        self.assertEqual(row["offline_time_sec"], "5")
        self.assertEqual(row["total_time_sec"], "10")

    def test_config_has_requested_sweeps_and_shared_anchor(self):
        settings = MODULE.load_settings(PROJECT_ROOT / "config" / "network_sweeps.csv")
        rtt = [row for row in settings if row["sweep"] == "rtt"]
        bandwidth = [row for row in settings if row["sweep"] == "bandwidth"]
        self.assertEqual(len(rtt), 6)
        self.assertEqual(len(bandwidth), 5)
        anchors = [
            row
            for row in settings
            if row["bandwidth_MiBps"] == "80" and row["rtt_ms"] == "0.5"
        ]
        self.assertEqual(len(anchors), 2)
        projected = [MODULE.project_row(self.raw, row) for row in anchors]
        self.assertEqual(projected[0]["total_time_sec"], projected[1]["total_time_sec"])

    def test_failed_run_keeps_setting_but_not_modeled_time(self):
        raw = dict(self.raw)
        raw["status"] = "TIMEOUT"
        setting = {
            "sweep": "rtt",
            "setting_id": "rtt_60ms",
            "bandwidth_MiBps": "80",
            "rtt_ms": "60",
            "canonical": "1",
        }
        row = MODULE.project_row(raw, setting)
        self.assertEqual(row["status"], "TIMEOUT")
        self.assertEqual(row["total_time_sec"], "")

    def test_expand_writes_all_requested_rows(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            raw_dir = root / "raw"
            output_dir = root / "projected"
            raw_dir.mkdir()
            raw_path = raw_dir / "n3_sz16_len1.csv"
            with raw_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(self.raw))
                writer.writeheader()
                writer.writerow(self.raw)

            counts = MODULE.expand(
                raw_dir, PROJECT_ROOT / "config" / "network_sweeps.csv", output_dir
            )
            self.assertEqual(counts, {"rtt": 6, "bandwidth": 5, "canonical": 1})
            with (output_dir / "rtt_sweep.csv").open(newline="", encoding="utf-8") as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 6)


if __name__ == "__main__":
    unittest.main()
