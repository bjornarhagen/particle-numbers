"""Follow the one-dip wave of 417 using the time steps and cover of 405."""
import csv
import hashlib
import importlib.util
from pathlib import Path


HERE = Path(__file__).resolve().parent
DIGEST = "c6d2281860df7065ac20ae8bb122d827ea8847894c53a8d59daeac036c14936b"


def source(name, study):
    path = HERE/name
    return path if path.is_file() else HERE.parent/study/name


def launch():
    payload = source("handoff.csv", "417-inbound").read_bytes()
    assert hashlib.sha256(payload).hexdigest() == DIGEST
    reader = csv.reader(payload.decode("ascii").splitlines())
    assert next(reader) == ["m", "field", "step_velocity"]
    field, speed = [], []
    for m, a, b in reader:
        assert int(m) == len(field)-192
        field.append(int(a))
        speed.append(int(b))
    assert len(field) == len(speed) == 385 and sum(field) > 0
    assert max(map(abs, field+speed)) <= 10*2**96
    return field, speed


def progress(message, *values, **options):
    print(message.replace("405", "419", 1), *values, **options)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    path = source("slip.py", "405-slip")
    spec = importlib.util.spec_from_file_location("slip405", path)
    driver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(driver)
    assert driver.G == 2**96 and driver.M == 192 and driver.S == 5*2**96
    print("419 starting from the verified 417 inward wave", flush=True)
    driver.HERE = HERE
    driver.launch = launch
    driver.print = progress
    driver.main()
    print("419 finished generating the four tables for the inward wave.")


if __name__ == "__main__":
    main()
