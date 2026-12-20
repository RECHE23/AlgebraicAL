"""The integer layer head to head: a table of medians per operation and size, one column per library, and the ratio
of AlgebraicAL's time to GMP's (below 1, AlgebraicAL is faster).

    python benchmarks/compete/report.py build/compete/integer.json [--markdown]

The run is benchmarks/compete/integer_runner's (sciforge.bench's JSON); the statistics come from sciforge.bench
(SciForge's python/ on PYTHONPATH, as `make compete` sets it).
"""
import argparse
import sys

try:
    from sciforge.bench import fmt, load_run, median_iqr
except ImportError:  # pragma: no cover - SciForge's python/ is not on the path
    print("report: sciforge.bench not importable (put SciForge's python/ on PYTHONPATH)", file=sys.stderr)
    sys.exit(2)

ORDER = ["algebraical", "gmp", "flint", "boost"]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run", help="integer_runner's run (JSON)")
    parser.add_argument("--markdown", action="store_true", help="print a Markdown table")
    arguments = parser.parse_args()
    run = load_run(arguments.run)
    medians = {}
    rows = []
    for case in run.cases:
        library = case.extra["library"]
        row = (case.extra["operation"], int(case.extra["limbs"]))
        if row not in rows:
            rows.append(row)
        medians[(row, library)] = median_iqr(case.samples)[0]
    libraries = [name for name in ORDER if any(key[1] == name for key in medians)]
    header = ["operation", "limbs"] + libraries + (["vs gmp"] if "gmp" in libraries else [])
    lines = []
    for row in rows:
        cells = [row[0], str(row[1]) if row[1] else ""]
        for library in libraries:
            value = medians.get((row, library))
            cells.append(fmt(value).strip() if value is not None else "—")
        if "gmp" in libraries:
            ours, theirs = medians.get((row, "algebraical")), medians.get((row, "gmp"))
            cells.append(f"{ours / theirs:.2f}" if ours and theirs else "—")
        lines.append(cells)
    if run.meta:
        print("  " + ", ".join(f"{key}={value}" for key, value in sorted(run.meta.items())))
    if arguments.markdown:
        print("| " + " | ".join(header) + " |")
        print("| " + " | ".join(["---"] * 2 + ["---:"] * (len(header) - 2)) + " |")
        for cells in lines:
            print("| " + " | ".join(cells) + " |")
        return
    widths = [max(len(header[k]), *(len(cells[k]) for cells in lines)) for k in range(len(header))]
    print("  ".join(header[k].rjust(widths[k]) for k in range(len(header))))
    for cells in lines:
        print("  ".join(cells[k].rjust(widths[k]) for k in range(len(header))))


if __name__ == "__main__":
    main()
