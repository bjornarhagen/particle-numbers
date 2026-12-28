"""Check the four proof bodies together from source. Requires Lean and Mathlib 4.28.0."""
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
MODULES = ("Revival", "Attainment", "Range677", "Statement677")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def require(ok, why):
    if not ok:
        raise SystemExit(why)


def lean(*args, data=None):
    run = subprocess.run(["lean", *args], input=data, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if run.returncode:
        sys.exit(run.stdout or "Lean failed")
    return run.stdout


def main():
    version = lean("--version")
    print(version.strip(), flush=True)
    require("version 4.28.0," in version or "version 4.28.0 " in version,
            "Expected Lean 4.28.0")
    imports, bodies = [], []
    for i, module in enumerate(MODULES):
        text = (HERE / (module + ".lean")).read_text(encoding="utf-8")
        require(not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|run_tac|set_option)\b", text),
                "Review unexpected proof command in " + module)
        for line in text.splitlines():
            if line.startswith("import "):
                dep = line[7:].strip()
                if dep in MODULES[:i]:
                    continue
                require(dep.startswith("Mathlib."), "Unexpected import " + dep)
                if line not in imports:
                    imports.append(line)
            else:
                bodies.append(line)
    data = "\n".join(imports + [""] + bodies) + "\n"
    names = re.findall(r"^theorem (\S+)", data, re.M)
    asks = re.findall(r"^#print axioms (\S+)", data, re.M)
    require(names == asks and len(set(names)) == len(names) == 62 and "study677" in names,
            "Missing declaration or axiom request")
    print("Checking", len(names), "declarations from source", flush=True)
    output = lean("-j", "2", "--stdin", data=data)
    require("warning:" not in output and "sorryAx" not in output, output)
    reports = re.findall(r"^'Study677\.([^']+)' depends on axioms: \[([^\]]*)\]$", output, re.M)
    require([name for name, _ in reports] == names, output)
    for name, raw in reports:
        require(set(raw.split(", ")) <= ALLOWED, "Unexpected axiom for " + name)
    print("Study677.study677 and all 62 declaration checks passed.")


if __name__ == "__main__":
    main()
