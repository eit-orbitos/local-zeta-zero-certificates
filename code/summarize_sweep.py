"""Validate the matched observations; graph coverage and costs on a fixed cohort."""
import csv
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
METHODS = ("midpoint", "chord", "hermite")


def load_models(name, denominators):
    data = defaultdict(dict)
    with (ROOT / "records" / name).open() as stream:
        for row in csv.DictReader(stream):
            width, index = Fraction(row["width"]), int(row["index"])
            method, status = row["method"], row["status"]
            assert method in METHODS and status in {"certified", "unresolved"}
            assert 1 <= index <= 1000 and 1 / width in denominators
            assert Fraction(row["left"]) < Fraction(row["right"])
            group = data[width, index]
            assert method not in group
            if group:
                prior = next(iter(group.values()))
                assert (row["left"], row["right"]) == (prior["left"], prior["right"])
            cells, values, slopes = (int(row[k]) for k in ("cells", "values", "slopes"))
            if status == "certified":
                assert values == (2*cells-1 if method == "midpoint" else cells+1)
                assert slopes == (0 if method == "chord" else values)
            group[method] = row
    assert len(data) == 1000*len(denominators)
    assert all(set(g) == set(METHODS) for g in data.values())
    return data


def cost(row):
    return int(row["values"]) + int(row["slopes"])


def main():
    rows = []
    for filename, cap, ds in [
        ("first_1000_gaps.csv", "1/1024", [8192, 4096, 2048, 1024]),
        ("first_1000_gaps_wide.csv", "1/32", [8192, 4096, 2048, 1024, 256, 64, 32]),
    ]:
        data = load_models(filename, ds)
        fixed = set(range(1, 1001))
        by_width = {}
        for d in ds:
            w = Fraction(1, d)
            ids = {i for i in range(1, 1001)
                   if all(r["status"] == "certified" for r in data[w,i].values())}
            by_width[w] = ids
            fixed &= ids
        for w, ids in by_width.items():
            totals = {m: sum(cost(data[w,i][m]) for i in ids) for m in METHODS}
            delta = [cost(data[w,i]["hermite"])-cost(data[w,i]["chord"]) for i in ids]
            rows.append(dict(cap=cap, width=str(w), common_success=len(ids), **totals,
                             hermite_lower=sum(x<0 for x in delta), tied=delta.count(0),
                             chord_lower=sum(x>0 for x in delta)))
        if cap == "1/32":
            x = list(range(len(ds)))
            fig, (top, lower) = plt.subplots(2, 1, figsize=(7.7,3.45), sharex=True,
                                             gridspec_kw={"height_ratios":[1,1.35]}, layout="constrained")
            top.plot(x, [len(ids) for ids in by_width.values()], marker="o", color="#1c5266")
            top.set_ylabel("Intervals certified"); top.set_ylim(500, 1060)
            for m, color in zip(METHODS, ["#974623","#167567","#493d80"]):
                lower.plot(x, [sum(cost(data[w,i][m]) for i in fixed)/len(fixed)
                               for w in by_width], marker="o", label=m.title(), color=color)
            lower.set_ylabel("Mean scalar calls"); lower.set_xlabel("Target horizontal half-width")
            lower.set_xticks(x, [f"1/{d}" for d in ds]); lower.legend(loc="upper left", ncol=3, fontsize=8)
            for ax in (top,lower):
                ax.grid(axis="y", alpha=.2)
                ax.spines[["right","top"]].set_visible(False)
            fig.savefig(ROOT / "figures/width_sweep.pdf")
            fig.savefig(ROOT / "figures/width_sweep.png", dpi=180)
            plt.close(fig)
            print("Common cohort at every wide-run target:", len(fixed))
    with (ROOT / "records/sweep_summary.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
