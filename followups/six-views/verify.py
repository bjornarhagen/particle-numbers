"""Check the three SixViews sources together, using Lean and Mathlib 4.28.0."""
import argparse
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
MODULES = ("Encounters", "Pooling", "FineReadout")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def assemble():
    headers, body, names, helpers = [], [], [], []
    for module in MODULES:
        text = (HERE / (module + ".lean")).read_text(encoding="utf-8")
        commands = text.replace("/- Every named theorem is checked for transitive axiom dependencies. -/", "")
        require(not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|run_tac|set_option)\b", commands),
                "Unexpected command in " + module)
        local = re.findall(r"^theorem (\S+)", text, re.M)
        require(local == re.findall(r"^#print axioms (\S+)", text, re.M), module)
        names.extend("SixViews." + n for n in local)
        helpers.extend("SixViews." + n for n in re.findall(r"^@\[simp\] theorem (\S+)", text, re.M))
        for line in text.splitlines():
            if line.startswith("import "):
                if line[7:] not in MODULES and line not in headers:
                    headers.append(line)
            else:
                body.append(line)
        body.append("end")  # close the module's noncomputable section
    require((len(names), len(helpers)) == (68, 9), "Check the theorem inventory")
    body.extend("#print axioms " + n for n in helpers)
    return "\n".join(headers + body) + "\n", names + helpers


def run(source):
    return subprocess.run(["lean", "--stdin", "-j", "2"], input=source, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative-control", action="store_true")
    args = parser.parse_args()
    version = subprocess.check_output(["lean", "--version"], text=True).strip()
    require("version 4.28.0," in version, "Expected Lean 4.28.0. Found " + version)
    source, expected = assemble()
    result = run(source)
    require(result.returncode == 0, result.stdout)
    found = []
    for line in result.stdout.splitlines():
        m = re.fullmatch(r"'([^']+)' (?:depends on axioms: \[([^\]]+)\]|does not depend on any axioms)", line)
        require(m is not None, line)
        found.append(m[1])
        if m[2]:
            require(set(m[2].split(", ")) <= ALLOWED, line)
    require(found == expected and len(set(found)) == len(found), "Axiom output mismatch")
    print("Checked 77 declarations including 9 simplification lemmas.")
    if args.negative_control:
        bad = run(source + """
open SixViews
example : balance (output plusOne plusOne 1 1) = 0 := by
  exact sharp.1
""")
        require(bad.returncode == 1 and bad.stdout.count("error:") == 1 and
                all(s in bad.stdout for s in ("Type mismatch", "sharp.left", "1 1) = 1", "1 1) = 0")),
                "Expected rejection of the wrong product.\n" + bad.stdout)
        print("Negative control passed. Lean rejected zero in place of one.")


if __name__ == "__main__":
    main()
