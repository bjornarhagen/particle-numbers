"""Check the shared-measurement proof with Lean and Mathlib 4.28.0, from source."""
from pathlib import Path
import argparse
import re
import subprocess

HERE = Path(__file__).resolve().parent
EARLIER = HERE.parents[1] / "experiments" / "677-reach" / "proof"
PRIOR = ("Revival", "Attainment", "Range677", "Statement677")
CURRENT = ("SharedGrid", "SharedClock", "SharedPacket", "SharedBuild", "SharedWaves")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def require(ok, reason):
    if not ok:
        raise SystemExit(reason)


def assemble():
    imports, statements, names = [], [], []
    seen = set()
    for stem in PRIOR + CURRENT:
        folder, prefix = (EARLIER, "Study677.") if stem in PRIOR else (HERE, "Shared.")
        text = (folder / (stem + ".lean")).read_text(encoding="utf-8")
        require(not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|run_tac|set_option)\b", text),
                "Unexpected proof command in " + stem)
        decls = re.findall(r"^theorem (\S+)", text, re.M)
        requests = re.findall(r"^#print axioms (\S+)", text, re.M)
        require(decls == requests, "Missing axiom request in " + stem)
        names.extend(prefix + name for name in decls)
        for line in text.splitlines():
            if line.startswith("import "):
                dep = line[7:].strip()
                if dep in seen:
                    continue
                require(dep.startswith("Mathlib."), "Unexpected import " + dep)
                if line not in imports:
                    imports.append(line)
            else:
                statements.append(line)
        seen.add(stem)
    require(len(set(names)) == len(names) == 129 and
            sum(n.startswith("Shared.") for n in names) == 67 and
            {"Shared.shared_waves", "Shared.no_predictor", "Shared.clock_iff"} <= set(names),
            "Unexpected set of declarations")
    return "\n".join(imports + [""] + statements) + "\n", names


def run(code):
    return subprocess.run(["lean", "--stdin", "-j", "2"], input=code, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative-control", action="store_true",
                        help="Also require rejection of the half-pi witness at pi.")
    args = parser.parse_args()
    version = subprocess.check_output(["lean", "--version"], text=True)
    print(version.strip(), flush=True)
    require(re.search(r"\bversion 4\.28\.0(?:,| )", version), "Expected Lean 4.28.0")
    code, names = assemble()
    proc = run(code)
    require(proc.returncode == 0 and "warning:" not in proc.stdout and "sorryAx" not in proc.stdout,
            proc.stdout or "Lean failed")
    reports = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", proc.stdout, re.M)
    require([n for n, _ in reports] == names, "Unexpected axiom reports\n" + proc.stdout)
    for name, axioms in reports:
        require(set(axioms.split(", ")) <= ALLOWED, "Unexpected axiom for " + name)
    print("Checked 129 theorem reports including 67 shared-measurement declarations.", flush=True)
    if args.negative_control:
        bad = run(code + "\nexample : Shared.SharedRange 1 Real.pi := Shared.half_pi 1\n")
        require(bad.returncode == 1 and "type mismatch" in bad.stdout.lower()
                and "SharedRange" in bad.stdout and "Real.pi" in bad.stdout,
                "Expected the wrong wait to fail with a type mismatch\n" + bad.stdout)
        print("Negative control passed. Lean rejected the wrong wait.")


if __name__ == "__main__":
    main()
