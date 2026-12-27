#!/usr/bin/env python3
"""Exercise direct MLFMM, not its small-problem fallback. EUPL-1.2."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

from check import SOURCE, build, convergence, environment, execute, export_reference, sphere_case


# The last expanded layout before the column, offset and tree changes.
REFERENCE = "05ea287d6555f0cabeaa4778d4c502bb2643ce77"


def instrument(src):
    """Use identical test-only hooks on both sides. Production sources stay intact."""
    p = src / "NC_CommonFunctions.cpp"
    text = p.read_text()
    hooks = Path(__file__).with_name("cgs_audit.h").read_text()
    store = "for(i=0; i<numRowsOfCoefficientMatrix_; i++) zrhs[i] = zX_j[i];"
    edits = {"BeginCGS:": hooks + "\nBeginCGS:", store: "explicit_residual();\n" + store}
    for x, y in (("zP_j", "zV_j"), ("zUQ_j", "zAUQ_j")):
        call = f"NC_MatrixVectorMultiplication({x}, {y}, workspace);"
        edits[call] = call + f" record({y});"
    for target, replacement in edits.items():
        assert text.count(target) == 1, target
        text = text.replace(target, replacement)
    p.write_text(text)


def products(folder, steps=1):
    norms = list(map(float, (folder / "residuals.txt").read_text().split()))
    assert len(norms) == steps and all(math.isfinite(x) and 0 <= x < 1e-9 for x in norms), norms
    data = (folder / "products.bin").read_bytes()
    output = (folder / f"NC1-{steps}.out").read_text()
    rows = int(re.search(r"Number of equations = (\d+)", output)[1])
    # Two products per iteration, followed by the candidate and its product.
    vectors = sum(2 * (int(j) + 1) + 2 for j, _ in convergence(folder, steps))
    assert len(data) == 16 * rows * vectors
    return dict(products_sha256=hashlib.sha256(data).hexdigest(),
                product_values=len(data) // 16, explicit_residuals=norms)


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
        complexes = int(re.search(r"Total Nr. of Cmplxdble: (\d+)", estimate)[1])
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
        audit = products(folder)
        actual = (values, convergence(folder), matrices, audit)
        if expected is None:
            expected = actual
        else:
            assert actual == expected, (name, mode, threads)
        if mode == "csr":
            csr_ints, csr_complex = ints, complexes
        elif mode == "ts":
            ts_ints = ints
            assert 0 < ints < csr_ints
        elif mode == "d":
            assert csr_ints - ints == sum(matrices["D"])
        elif mode.startswith("near"):
            rows = int(re.search(r"Number of equations = (\d+)", output)[1])
            scratch = rows if mode.endswith("ilu") else 0
            unique = int(re.search(r"Near column IDs: (\d+)", estimate)[1])
            nnz = int(re.search(r"Nearfield (\d+)", estimate)[1])
            assert 0 < unique < nnz
            assert ts_ints - ints + scratch == sum(matrices["D"]) + nnz - unique - 2*rows
            assert complexes == csr_complex + scratch
        elif mode in ("compact", "pair-s", "pair-t", "pair-ts", "row-ilu", "paired-ilu"):
            scratch = (int(re.search(r"Number of equations = (\d+)", output)[1])
                       if mode.endswith("ilu") else 0)
            assert 0 < ints < ts_ints and ts_ints - ints + scratch == sum(matrices["D"])
            assert complexes == csr_complex + scratch
        reports.append(dict(layout=mode, threads=threads, integer_units=ints,
                            complex_units=complexes, levels=matrices, convergence=actual[1], **audit))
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
        audit = products(folder, 3)
        if expected is None:
            expected = records, history, audit
        else:
            assert (records, history, audit) == expected
        reports.append(dict(layout=mode, threads=threads, convergence=history, **audit))
    print("Multilevel repeated frequencies passed", flush=True)
    return reports


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--reference-source", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions are required")
    work = args.work_dir.resolve()
    work.mkdir(parents=True)
    reference = (args.reference_source.resolve() if args.reference_source else
                 export_reference(work / "reference-source", REFERENCE))
    legacy = build(reference, work / "legacy", args.cxx, 1, instrument=instrument)
    binaries = [(legacy, 1, "legacy")]
    for name in ("offsets", "cluster", "row_ilu", "frequency_seed", "right_basis"):
        probe = work / name
        subprocess.run([args.cxx, "-std=c++11", "-O2", "-ffp-contract=off", "-I", str(SOURCE),
                        str(Path(__file__).with_name(name + "_probe.cpp")), "-o", str(probe)],
                       check=True)
        subprocess.run([str(probe)], check=True)
    modes = [("csr", 0, 0, 0), ("ts", 1, 0, 0), ("d", 0, 1, 0),
             ("compact", 1, 1, 0), ("pair-s", 1, 1, 1), ("pair-t", 1, 1, 2),
             ("pair-ts", 1, 1, 3), ("row-ilu", 1, 1, 0), ("paired-ilu", 1, 1, 3),
             ("near", 1, 1, 0), ("near-paired-ilu", 1, 1, 3)]
    for mode, ts, d, pairing in modes:
        flags = [f"-DNUMCALC_COMPACT_TS={ts}", f"-DNUMCALC_COMPACT_D={d}",
                 f"-DNUMCALC_COMPACT_N={int(mode.startswith('near'))}",
                 f"-DNUMCALC_PAIR_ROWS={pairing}", f"-DNUMCALC_ROW_ILU={int(mode.endswith('ilu'))}"]
        for name in ("columns", "translation", "row_pairs", "near_columns"):
            probe = work / (name + "-" + mode)
            subprocess.run([args.cxx, "-std=c++11", "-O2", "-ffp-contract=off", *flags, "-I", str(SOURCE),
                            str(Path(__file__).with_name(name + "_probe.cpp")), "-o", str(probe)],
                           check=True)
            subprocess.run([str(probe)], check=True)
        binary = build(SOURCE, work / mode, args.cxx, 1, " ".join(flags), instrument)
        for threads in ([1, 8] if d else [1]):
            binaries.append((binary, threads, mode))
    cases = [("sphere", 8000, .068, False, False, True),
             ("mirror", 6500, .068, False, True, True),
             ("mixed", 5000, .075, True, False, False)]
    report = {case[0]: compare(work, binaries, *case) for case in cases}
    report["series"] = series(work, binaries)
    report["reference_commit"] = None if args.reference_source else REFERENCE
    (work/"report.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
