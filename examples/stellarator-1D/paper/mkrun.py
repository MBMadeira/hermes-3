#!/usr/bin/env python3
"""Make a run directory with a complete, edited copy of an input file.

    python3 mkrun.py RUN_DIR SOURCE [--restart FROM_RUN] [--newton] [--cvode]
                     [section:key=value ...] [section:key=] [key=value ...]

SOURCE is an example directory or an earlier run directory; its BOUT.inp is
copied to RUN_DIR/BOUT.inp with the assignments applied, so that the run
directory holds everything needed to run or restart it with
`hermes-3 -d RUN_DIR`:

  section:key=value   set key in [section] (added if missing; the section is
                      created if missing). Use section "" or no section for
                      top-level keys (nout, timestep).
  section:key=        remove key from [section]
  section:+key=value  append ", value" to a list-valued key (e.g. components)

--restart FROM_RUN copies the restart files of FROM_RUN, and the run is then
started with `restart` (see run_paper.sh). --newton replaces the [solver]
section by the Newton (PETSc backward Euler) settings used in the paper;
--cvode replaces it by CVODE with the band-block-diagonal preconditioner.
"""

import argparse
import glob
import os
import re
import shutil

NEWTON = """[solver]
type = beuler
equation_form = pseudo_transient
snes_type = newtonls
ksp_type = gmres
matrix_free_operator = true
pc_type = lu
lag_jacobian = 5
max_nonlinear_iterations = 10
max_snes_failures = 100
atol = 1e-11
rtol = 1e-8
"""

CVODE_BBD = """[solver]
mxstep = 100000
atol = 1e-7
rtol = 1e-5
cvode_precon_method = bbd
mudq = 21
mldq = 21
mukeep = 21
mlkeep = 21
"""


def split_sections(text):
    """List of (name, lines); the first entry is the top level, name ''"""
    sections = [["", []]]
    for line in text.splitlines():
        m = re.match(r"^\s*\[([^\]]*)\]", line)
        if m:
            sections.append([m.group(1).strip(), [line]])
        else:
            sections[-1][1].append(line)
    return sections


def join_sections(sections):
    return "\n".join(line for _, lines in sections for line in lines) + "\n"


def find_key(lines, key):
    """Index of the line that sets key, and the index after its continuation
    lines (values in parentheses may span several lines)"""
    pattern = re.compile(r"^\s*" + re.escape(key) + r"\s*=")
    for i, line in enumerate(lines):
        if pattern.match(line):
            end = i + 1
            value = line.split("#")[0]
            depth = value.count("(") - value.count(")")
            while depth > 0 and end < len(lines):
                depth += lines[end].split("#")[0].count("(") - lines[end].split("#")[0].count(")")
                end += 1
            return i, end
    return None, None


def apply(sections, assignment):
    target, value = assignment.split("=", 1)
    section, _, key = target.rpartition(":")
    append = key.startswith("+")
    key = key.lstrip("+").strip()
    section = section.strip()
    entry = next((s for s in sections if s[0] == section), None)
    if entry is None:
        if value == "":
            return
        if sections[-1][1] and sections[-1][1][-1].strip():
            sections[-1][1].append("")
        entry = [section, [f"[{section}]"]]
        sections.append(entry)
    lines = entry[1]
    start, end = find_key(lines, key)
    if value == "":
        if start is not None:
            del lines[start:end]
        return
    if append:
        if start is None:
            raise KeyError(f"{target}: nothing to append to")
        old = " ".join(line.split("#")[0].strip() for line in lines[start:end])
        old = old.split("=", 1)[1].strip()
        if old.startswith("(") and old.endswith(")"):
            new = old[:-1].rstrip().rstrip(",") + f", {value})"
        else:
            new = f"{old}, {value}"
        lines[start:end] = [f"{key} = {new}"]
        return
    if start is not None:
        lines[start:end] = [f"{key} = {value}"]
    else:
        # After the header (and after any leading comment lines of the top level)
        insert = 1 if section else 0
        lines.insert(insert, f"{key} = {value}")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("run_dir")
    parser.add_argument("source")
    parser.add_argument("--restart", default=None)
    parser.add_argument("--newton", action="store_true")
    parser.add_argument("--cvode", action="store_true")
    parser.add_argument("assignments", nargs="*")
    args = parser.parse_args()

    with open(os.path.join(args.source, "BOUT.inp")) as f:
        sections = split_sections(f.read())

    if args.newton or args.cvode:
        new = split_sections(NEWTON if args.newton else CVODE_BBD)[1]
        index = next((i for i, s in enumerate(sections) if s[0] == "solver"), None)
        if index is None:
            sections.insert(1, new)
        else:
            sections[index] = new
            sections[index][1].append("")

    for assignment in args.assignments:
        apply(sections, assignment)

    os.makedirs(args.run_dir, exist_ok=True)
    for old in glob.glob(os.path.join(args.run_dir, "BOUT.*.nc")):
        os.remove(old)
    with open(os.path.join(args.run_dir, "BOUT.inp"), "w") as f:
        f.write(join_sections(sections))

    flag = os.path.join(args.run_dir, "restart_from")
    if args.restart:
        files = sorted(glob.glob(os.path.join(args.restart, "BOUT.restart.*.nc")))
        if not files:
            raise RuntimeError(f"{args.restart}: no restart files")
        for name in files:
            shutil.copy(name, args.run_dir)
        with open(flag, "w") as f:
            f.write(args.restart + "\n")
    elif os.path.exists(flag):
        os.remove(flag)


if __name__ == "__main__":
    main()
