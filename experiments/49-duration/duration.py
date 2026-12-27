"""Repeat every half-gap-eight probe of 47 to time 800 in a larger domain."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os

import escape


def cases():
    for h, dt, _, _, gap, *test in escape.cases(escape.predictions(escape.HERE/"bands.csv")):
        if gap == 8:
            yield h, dt, 448, 800, gap, *test


def main():
    solver = escape.compile_solver()
    with (escape.HERE/"extended.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        # The solver stores the final count at the requested stopping time.
        writer.writerow((escape.KEY+" "+escape.FIELDS.replace("hits420", "hits800")).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row in pool.map(lambda key: escape.trial(solver, key), cases()):
                writer.writerow(row)
                file.flush()


if __name__ == "__main__":
    main()
