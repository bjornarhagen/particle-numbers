"""Verify the 419 tables. Use --details to replay the residual and cover audits."""
import hashlib
import importlib.util
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read_cut():
    table = BASE/"handoff.csv"
    if not table.is_file():
        table = BASE.parent/"417-inbound"/"handoff.csv"
    data = table.read_bytes()
    assert hashlib.sha256(data).hexdigest() == (
        "c6d2281860df7065ac20ae8bb122d827ea8847894c53a8d59daeac036c14936b")
    lines = data.decode("ascii").splitlines()
    assert lines[0] == "m,field,step_velocity" and len(lines) == 386
    assert data == ("\n".join(lines)+"\n").encode("ascii")
    records = [tuple(map(int, line.split(","))) for line in lines[1:]]
    for i, (m, f, u) in enumerate(records, -192):
        assert i == m and lines[i+193] == f"{m},{f},{u}"
        assert max(abs(f), abs(u)) <= 2*(5 << 96)
    _, values, derivatives = zip(*records)
    assert sum(values) > 0
    return list(values), list(derivatives)


def progress(first, *rest, **kwargs):
    print(first.replace("405", "419", 1), *rest, **kwargs)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    path = BASE/"audit405.py"
    if not path.is_file():
        path = BASE.parent/"405-slip"/"check.py"
    spec = importlib.util.spec_from_file_location("audit405", path)
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    assert (audit.M, audit.S, audit.G) == (192, 5 << 96, 1 << 96)
    print("419 checking the inward wave with input from 417", flush=True)
    audit.HERE = BASE
    audit.read_cut = read_cut
    audit.print = progress
    audit.main()
    print("419 finished the requested checks on the inward wave.")


if __name__ == "__main__":
    main()
