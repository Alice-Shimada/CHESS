"""Check Figure 5, Tables 6-9 and Appendix D. Python 3.9+, standard library.
Run python3 experiments/audit_revision.py after the Wolfram drivers and RSS
wrapper. Add --diffexp for the optional second method, or --controlled-only
for Figure 5 and Tables 6-7 alone. Reads expected/experiment_results.json
and out/*.json. Writes PGFPlots coordinates and table rows under out/.
Missing rows, stale package hashes or discrepancies outside tolerance fail.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


REF = read(HERE / "expected/experiment_results.json")
PATCH = REF["patch_check"]["sha256"]


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def close(value, expected, label, tol=1e-8):
    # Historical values are rounded. A purely relative tolerance keeps a
    # bogus zero from passing even for discrepancies of order 10^-72.
    require(math.isclose(value, float(expected), rel_tol=tol, abs_tol=0),
            f"{label}: {value} differs from {expected}")


def rows(name, count):
    data = read(OUT / f"{name}.json")
    digest = REF["diffexp_sha256"] if name == "DiffExp" else PATCH["Chess.wl"]
    require(data["package_sha256"] == digest, f"{name}: stale package")
    require(len(data["rows"]) == count, f"{name}: expected {count} rows")
    return data["rows"]


def write(name, lines):
    (OUT / name).write_text("\n".join(lines) + "\n", encoding="utf8")


def endpoints():
    ref = REF["controlled_endpoints"]
    data = rows("endpoint", 21)
    plot = []
    for i, case in enumerate(("Left", "Right", "Both")):
        coordinates = []
        for j, expected in enumerate(ref["rows"]):
            row = data[6*i+j]
            m = expected[0]
            require(row["case"] == case and row["m"] == m and
                    row["regularized"] is True and row["status"] == "complete",
                    f"{case} m={m}: missing regularized solution")
            close(row["error"], expected[i+1], f"{case} m={m}")
            coordinates.append(f"({m},{-math.log10(row['error']):.4f})")
        plot.extend([r"\addplot+ coordinates {" + " ".join(coordinates) + "};",
                     r"\addlegendentry{" + case + " endpoint" + ("s" if i == 2 else "") + "}"])
        row = data[18+i]
        control = ref["ordinary_m24"][case]
        require(row["case"] == case and row["m"] == 24 and row["regularized"] is False
                and row["status"] == control["status"], f"{case}: ordinary control")
        if case == "Left":
            close(row["error"], control["error"], "left control")
        else:
            require("error" not in row and "SpectralPropagate" in row["diagnostics"],
                    f"{case}: failure must include a diagnostic and no error")
    write("figure5.tex", plot)
    print("Figure 5: 18 regularized grids, ordinary controls complete / failed / failed")


def stability():
    lines = []
    residuals = []
    for row, (m, *expected) in zip(rows("stability", 6), REF["scalar_stability"]["rows"]):
        require(row["m"] == m, "Table 6 grid order")
        values = row["K"][:2] + row["L"][:2]
        for value, target in zip(values, expected):
            close(value, target, f"Table 6 m={m}", 1e-10)
        for key in ("K", "L"):
            residual = row[key][2]
            require(0 <= residual < 1e-80, f"{key} inverse product, m={m}")
            residuals.append(residual)
        a, b, c, d = values
        lines.append(f"{m} & {a:.6f} & {b:.0f} & {c:.6f} & {d:.2f}" + r" \\")
    write("table6.tex", lines)
    print(f"Table 6: 24 values, largest inverse product residual {max(residuals):.3e}")


def warm(row, expected, label):
    times = row["seconds"]
    require(len(times) == 5 and all(math.isfinite(t) and t > 0 for t in times), label)
    close(row["median"], median(times), label)
    close(row["error"], expected, label)


def scaling():
    lines = []
    for row, (m, n, k, times, published, error) in zip(rows("scaling", 7), REF["scaling"]["rows"]):
        require((row["m"], row["N"], row["K"]) == (m, n, k), "Table 7 settings")
        warm(row, error, f"Table 7 ({m},{n},{k})")
        close(median(times), published, "published Table 7 median")
        # Regenerate times from this machine. Never compare seconds across hosts.
        mantissa, exponent = f"{row['error']:.2e}".split("e")
        lines.append(f"{m} & {n} & {k} & {row['median']:.6f} & "
                     + rf"\({mantissa}\times10^{{{int(exponent)}}}\) \\")
    write("table7.tex", lines)
    print("Table 7: 7 endpoint errors, 35 warm times, 7 local and published medians")


def triangle():
    for row, expected in zip(rows("triangle", 2), REF["triangle_warm"]["rows"]):
        require(row["m"] == expected["m"], "Table 9 grid")
        warm(row, expected["error"], "Table 9")
        close(median(expected["seconds"]), expected["median"], "published Table 9 median")
        require(row["range"] == [min(row["seconds"]), max(row["seconds"])], "Table 9 range")
    print("Table 9: both AMFlow discrepancies, warm medians and ranges")

    ref = REF["triangle_sensitivity"]
    data = rows("sensitivity", 4)
    settings = [(m, e) for m in ref["degrees"] for e in ref["step_exponents"]]
    for row, setting in zip(data, settings):
        require((row["m"], row["step_exponent"]) == setting and len(row["norms"]) == 5,
                "Appendix D settings")
        for r, norm in enumerate(row["norms"]):
            close(norm, ref["norms"][r], f"Appendix D {setting}, order {r}", 1e-10)
            close(norm, data[0]["norms"][r], "sensitivity consistency", 1e-10)
    print("Appendix D: four settings agree", data[0]["norms"])


def discrepancy(row, expected, state):
    for file, field in [("F120", "reference_file_sha256"), (state, "file_sha256")]:
        digest = hashlib.sha256((OUT / f"{file}.wxf").read_bytes()).hexdigest()
        require(digest == row[field], f"changed PBB state: {file}")
    require(row["reference_hash"] == REF["F120_archive"]["rounded_matrix_hash"], "F120")
    require(row["requested"] > 0 and row["subkernels_after_call"] >= 0, "kernel counts")
    require(math.isfinite(row["seconds"]) and row["seconds"] > 0, "invalid time")
    close(row["error"], expected, "PBB discrepancy")
    close(row["digits"], -math.log10(row["error"]), "PBB digits")


def pbb(diffexp):
    for row, (m, _, error, _) in zip(rows("scan", 5), REF["pbb_accuracy_scan"]["rows"]):
        require(row["m"] == m, "scan order")
        discrepancy(row, error, f"scan-{m}")
    print("PBB: F120 fingerprint and five scan discrepancies")
    ref = REF["pbb_accuracy_aligned"]
    close(median(ref["CHESS_warm_seconds"]), ref["CHESS_warm_median_seconds"], "published median")
    for method in (["CHESS", "DiffExp"] if diffexp else ["CHESS"]):
        phases = ["first", "warm1", "warm2", "warm3"] if method == "CHESS" else ["first"]
        data = rows(method, len(phases))
        rss = read(OUT / f"{method}-rss.json")["peak_summed_rss_MiB"]
        require(set(rss) == set(phases), "RSS phases")
        for row, phase in zip(data, phases):
            require(row["phase"] == phase and 0 < rss[phase] < math.inf, "phase/RSS")
            discrepancy(row, ref["first_complete_calls"][method]["discrepancy"], f"{method}-{phase}")
            require(row["digits"] >= ref["common_target_digits"], "missed PBB target")
        print(f"Table 8: {method} first {data[0]['digits']:.2f} digits, {data[0]['seconds']:.6f} s")
        if len(data) > 1:
            print("CHESS warm median (s)", median(row["seconds"] for row in data[1:]))
    if not diffexp:
        print("Optional DiffExp check skipped")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--controlled-only", action="store_true")
    mode.add_argument("--diffexp", action="store_true")
    args = parser.parse_args()
    for name, digest in PATCH.items():
        if args.controlled_only and (name.startswith("data/") or name.endswith("pbb.json")):
            continue
        require(hashlib.sha256((HERE.parent / name).read_bytes()).hexdigest() == digest,
                f"changed input: {name}")
    endpoints()
    stability()
    scaling()
    if not args.controlled_only:
        triangle()
        pbb(args.diffexp)
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
        raise SystemExit(f"FAIL: {exc}")
