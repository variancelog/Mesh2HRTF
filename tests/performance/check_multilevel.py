#!/usr/bin/env python3
"""Exercise direct MLFMM, not its small-problem fallback. EUPL-1.2."""
import argparse
import json
from pathlib import Path
import re
import subprocess

from check import SOURCE, build, convergence, environment, execute, sphere_case


def compare(work, binaries, name, hz, edge, mixed, mirror, adaptive):
    expected = None
    reports = []
    for binary, threads, mode in binaries:
        folder = work / name / (mode + str(threads))
        sphere_case(folder, 4, .12, .2+.15j, mixed, mirror, (hz,),
                    14 if mixed else 4, edge)
        args = [str(binary), "-istart", "1", "-iend", "1", "-estimate_ram"]
        if adaptive:
            args.append("-adapt_fmmlength")
        estimate = subprocess.check_output(args, cwd=folder, text=True, timeout=120,
                                           env=environment(threads), stderr=subprocess.STDOUT)
        ints = int(re.search(r"Total Nr. of Integers: (\d+)", estimate)[1])
        log = execute(binary, folder, threads, adaptive=adaptive)
        output = (folder / "NC1-1.out").read_text()
        matrices = {}
        for kind in ("T", "S", "D"):
            counts = [int(n) for n in re.findall(
                rf"Nonzeros of {kind}_lev_\d+ [ .]+= (\d+)", output)]
            assert len(counts) >= 2 and min(counts)>0, (name,kind,counts)
            matrices[kind] = counts
        assert f"threads {threads}" in log
        fields = ["pBoundary", "vBoundary", "pEvalGrid", "vEvalGrid"]
        values = [(folder / "be.out/be.1" / f).read_bytes() for f in fields]
        actual = (values, convergence(folder), matrices)
        if expected is None:
            expected, csr_ints = actual, ints
        else:
            assert actual == expected, (name, mode, threads)
            assert 0 < ints < csr_ints
        reports.append(dict(layout=mode, threads=threads, integer_units=ints,
                            levels=matrices, convergence=actual[1]))
    print(name, "passed", flush=True)
    return reports


def series(work, binaries):
    """Reuse the same tree across three solves, returning to the first frequency."""
    expected = None
    reports = []
    for binary, threads, mode in binaries:
        folder = work / "series" / (mode + str(threads))
        sphere_case(folder, 4, .12, .2+.15j, mirror=True,
                    frequencies=(6500, 8000, 6500), resolution=4, cluster_size=.068)
        execute(binary, folder, threads, steps=3, adaptive=True)
        text = (folder / "NC1-3.out").read_text()
        assert text.count("Nonzeros of T_lev_1") == 3
        fields = ("pBoundary", "vBoundary", "pEvalGrid", "vEvalGrid")
        records = [[(folder / f"be.out/be.{step}" / f).read_bytes() for f in fields]
                   for step in range(1, 4)]
        assert records[0] == records[2]
        history = convergence(folder, 3)
        if expected is None:
            expected = records, history
        else:
            assert (records, history) == expected
        reports.append(dict(layout=mode, threads=threads, convergence=history))
    print("Multilevel repeated frequencies passed", flush=True)
    return reports


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--cxx", default="g++")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions are required")
    work = args.work_dir.resolve()
    work.mkdir(parents=True)
    binaries = []
    for name in ("offsets", "cluster"):
        probe = work / name
        subprocess.run([args.cxx, "-std=c++11", "-O2", "-I", str(SOURCE),
                        str(Path(__file__).with_name(name + "_probe.cpp")), "-o", str(probe)],
                       check=True)
        subprocess.run([str(probe)], check=True)
    for mode, compact in (("csr", 0), ("compact", 1)):
        flag = f"-DNUMCALC_COMPACT_TS={compact}"
        probe = work / ("probe-" + mode)
        subprocess.run([args.cxx, "-std=c++11", "-O2", flag, "-I", str(SOURCE),
                        str(Path(__file__).with_name("columns_probe.cpp")), "-o", str(probe)],
                       check=True)
        subprocess.run([str(probe)], check=True)
        binary = build(SOURCE, work / mode, args.cxx, 1, flag)
        for threads in ([1] if not compact else [1, 8]):
            binaries.append((binary, threads, mode))
    cases = [("sphere", 8000, .068, False, False, True),
             ("mirror", 6500, .068, False, True, True),
             ("mixed", 5000, .075, True, False, False)]
    report = {case[0]: compare(work, binaries, *case) for case in cases}
    report["series"] = series(work, binaries)
    (work/"report.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
