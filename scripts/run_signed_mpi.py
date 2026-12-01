"""Launch a local MPI benchmark with a fresh session and per-rank Ed25519 keys."""
import argparse
import os
from pathlib import Path
import secrets
import signal
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-n", type=int, required=True)
    parser.add_argument("--timeout", type=int)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.n < 3 or not args.command:
        parser.error("supply at least three ranks and an executable")
    def terminate(signum, frame):
        raise SystemExit(128 + signum)

    signal.signal(signal.SIGTERM, terminate)
    command = ["mpiexec"]
    if args.timeout is not None:
        command.extend(["--timeout", str(args.timeout)])
    command.extend(["-n", str(args.n), *args.command])
    env = os.environ.copy()
    env["KSS_SESSION_ID"] = secrets.token_hex(32)
    if "KSS_BROADCAST_ROSTER" in env or "KSS_SIGNING_KEY" in env:
        if not (env.get("KSS_BROADCAST_ROSTER") and env.get("KSS_SIGNING_KEY")):
            parser.error("supply both KSS_BROADCAST_ROSTER and KSS_SIGNING_KEY")
        return subprocess.run(command, env=env).returncode
    # The launcher is the trusted setup for a single-user local experiment.
    with tempfile.TemporaryDirectory(prefix="kss-mpi-") as directory:
        root = Path(directory)
        roster = root / "public.pem"
        with roster.open("wb") as public:
            for rank in range(args.n):
                private = root / f"rank-{rank}.pem"
                subprocess.run(["openssl", "genpkey", "-algorithm", "Ed25519", "-out", private], check=True)
                subprocess.run(["openssl", "pkey", "-in", private, "-pubout"], stdout=public, check=True)
        env["KSS_BROADCAST_ROSTER"] = str(roster)
        env["KSS_SIGNING_KEY"] = str(root / "rank-{rank}.pem")
        return subprocess.run(command, env=env).returncode


if __name__ == "__main__":
    raise SystemExit(main())
