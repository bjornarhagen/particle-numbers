"""Can two clocks supply the capacity of the next digit? Run python run.py 76."""
from collections import defaultdict
import csv
from math import floor, pi, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
METHODS = ("round", "linear", "early", "reset", "adaptive")
KEY = "id stride window offset"
FORECAST = KEY+" j start end phase advance valid base "+" ".join(METHODS)
SCORE = (KEY+" rule resolved alpha total exact prefix error peak words legal recovered")
PAYLOAD = 10**40-1


def crossings(phase, advance):
    return floor(phase+advance)-floor(phase)


def forecast(alpha, phase, j):
    """Only phase indices −4 through j are available via the leading slice."""
    pos = phase[-1]
    return (floor(alpha+.5), crossings(phase[4]+j*alpha, alpha),
            crossings(phase[4]+j*(phase[4]-phase[0])/4, (phase[4]-phase[0])/4),
            crossings(pos, alpha), crossings(pos, (pos-phase[-5])/4))


def decode(bases, digits):
    value = 0
    for b, d in reversed(list(zip(bases, digits, strict=True))):
        if not 0 <= d < b:
            return None
        value = value*b+d
    return value


def word(actual, predicted):
    if min(actual) < 2 or prod(actual) <= PAYLOAD:
        return 0, 0, 0
    digits = []
    n = PAYLOAD
    for b in actual:
        n, d = divmod(n, b)
        digits.append(d)
    assert n == 0 and decode(actual, digits) == PAYLOAD
    value = decode(predicted, digits)
    return 1, int(value is not None), int(value == PAYLOAD)


def assess(key, trial, peaks, out, scores):
    offset = key[-1]
    alpha = float(trial["carrier"])/float(trial["sigma"])
    dense = (0. < float(trial["minstep"]) <= float(trial["maxstep"]) < .9*pi
             and float(trial["minimum"]) > .05)
    start = next(i for i, row in enumerate(peaks) if float(row["time"]) >= 20000)
    assert start >= 4
    data = peaks[start-4:start+145]
    assert len(data) == 149
    phase = [float(row["turns"])+offset for row in data]
    times = [float(row["time"]) for row in data]
    valid = [dense and 250 <= times[i]-times[i-1] <= 700 and
             float(data[i]["dip"]) >= 2e-7 and floor(phase[i])-floor(phase[i-1]) >= 2
             for i in range(1, len(data))]
    expected, actual = [], []
    for j in range(144):
        i = 4+j
        prediction = forecast(alpha, phase[:i+1], j)
        base = floor(phase[i+1])-floor(phase[i])
        expected.append(prediction)
        actual.append(base)
        out.writerow((*key, j, times[i], times[i+1], phase[i] % 1, phase[i+1]-phase[i],
                      int(valid[i]), base, *prediction))
    for method, predicted in zip(METHODS, zip(*expected, strict=True), strict=True):
        exact = error = peak = 0
        prefix = 144
        for i, (b, c) in enumerate(zip(actual, predicted, strict=True)):
            if b == c:
                exact += 1
            else:
                prefix = min(prefix, i)
            error += c-b
            peak = max(peak, abs(error))
        words = [word(actual[i:i+24], predicted[i:i+24]) for i in range(0, 144, 24)]
        scores.writerow((*key, method, int(all(valid)), alpha, sum(actual), exact, prefix, error,
                         peak, *map(sum, zip(*words, strict=True))))


def main():
    with (HERE/"trials.csv").open() as f:
        trials = list(csv.DictReader(f))
    measured = defaultdict(list)
    with (HERE/"peaks.csv").open() as f:
        for peak in csv.DictReader(f):
            key = tuple(int(peak[k]) for k in ("id", "stride", "window"))
            if float(trials[key[0]]["push"]):
                measured[key].append(peak)
    assert len(measured) == 54
    with (HERE/"forecasts.csv").open("w", newline="") as f, (HERE/"scores.csv").open("w", newline="") as g:
        out = csv.writer(f, lineterminator="\n")
        scores = csv.writer(g, lineterminator="\n")
        out.writerow(FORECAST.split())
        scores.writerow(SCORE.split())
        for key, peaks in measured.items():
            for offset in (0., .25):
                assess((*key, offset), trials[key[0]], peaks, out, scores)
    print("Computed 144 ray counts on each of 108 records")


if __name__ == "__main__":
    main()
