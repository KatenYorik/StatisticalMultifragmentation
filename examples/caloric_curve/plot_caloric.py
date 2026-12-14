import argparse
import csv
import math
import pathlib
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SERIES = ["#257de0", "#f47230", "#00b894"]
INK = "#191919"
INK_SECONDARY = "#666666"
GRID = "#e5e5e5"


def read_rows(path):
    with open(path, encoding="utf-8") as stream:
        lines = [line for line in stream if not line.startswith("#")]
    return list(csv.DictReader(lines))


def read_header(path):
    with open(path, encoding="utf-8") as stream:
        return [line[1:].strip() for line in stream if line.startswith("#")]


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return math.nan


def column(rows, key):
    return [number(row.get(key)) for row in rows]


def parse_model(argument):
    if "=" in argument:
        label, path = argument.split("=", 1)
    else:
        path = argument
        label = pathlib.Path(path).stem
    return label, pathlib.Path(path)


def plot_aladin(axes, path):
    rows = read_rows(path)
    styles = {
        "AuAu600": dict(label="ALADIN, Au + Au 600 A МэВ", marker="o", color=INK, mfc=INK),
        "light_ions_30_84": dict(label="ALADIN, C, O + Ag, Au 30–84 A МэВ", marker="s", color=INK_SECONDARY,
                                 mfc="white"),
    }
    for name, style in styles.items():
        selected = [row for row in rows if row["set"] == name]
        x = column(selected, "E_per_A")
        y = column(selected, "T_HeLi")
        low = [t - lo if not math.isnan(lo) else 0. for t, lo in zip(y, column(selected, "T_lo"))]
        high = [hi - t if not math.isnan(hi) else 0. for t, hi in zip(y, column(selected, "T_hi"))]
        axes.errorbar(x, y, yerr=[low, high], linestyle="none", marker=style["marker"], markersize=5,
                      color=style["color"], mfc=style["mfc"], mec=style["color"], elinewidth=1, capsize=0,
                      label=style["label"], zorder=3)


def main():
    parser = argparse.ArgumentParser(description="Caloric curve of StatisticalMultifragmentation against ALADIN data.")
    parser.add_argument("models", nargs="+", help="caloric_curve output: path or label=path (up to three)")
    parser.add_argument("--heli", action="store_true", help="also plot T_HeLi of the model (dashed)")
    parser.add_argument("--aladin", type=pathlib.Path,
                        default=pathlib.Path(__file__).resolve().parent / "data" / "aladin_pochodzalla1995.csv")
    parser.add_argument("-o", "--output", default="caloric_curve.png")
    args = parser.parse_args()
    if len(args.models) > len(SERIES):
        parser.error(f"at most {len(SERIES)} model curves")

    figure, axes = plt.subplots(figsize=(6.4, 4.6), dpi=150)
    plot_aladin(axes, args.aladin)

    headers = []
    for color, argument in zip(SERIES, args.models):
        label, path = parse_model(argument)
        rows = read_rows(path)
        headers.append(read_header(path))
        x = column(rows, "E_per_A")
        axes.plot(x, column(rows, "T"), color=color, linewidth=1.8, marker="o", markersize=4,
                  label=f"{label}: T разбиения", zorder=4)
        if args.heli:
            axes.errorbar(x, column(rows, "T_HeLi"), yerr=column(rows, "T_HeLi_err"), color=color, linewidth=1.8,
                          linestyle="--", elinewidth=1, capsize=0, label=f"{label}: T_HeLi модели", zorder=4)

    first = headers[0] if headers and headers[0] else [""]
    source = re.search(r"\(\d+, \d+\)", first[0])
    events = re.search(r"(\d+) events per point", first[0])
    title = "Калорическая кривая"
    if source:
        title += f" источника (A, Z) = {source.group(0)}"
    axes.set_title(title, color=INK, fontsize=11)
    axes.set_xlabel("E*/A, МэВ", color=INK)
    axes.set_ylabel("T, МэВ", color=INK)
    axes.set_xlim(left=0)
    axes.set_ylim(bottom=0)
    axes.grid(True, color=GRID, linewidth=0.8)
    axes.set_axisbelow(True)
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        axes.spines[side].set_color(INK_SECONDARY)
    axes.tick_params(colors=INK_SECONDARY)
    handles, labels = axes.get_legend_handles_labels()
    order = sorted(range(len(labels)), key=lambda i: labels[i].startswith("ALADIN"))
    axes.legend([handles[i] for i in order], [labels[i] for i in order], frameon=False, fontsize=8, loc="upper left")

    caveat = ["ALADIN: T_HeLi = 16/ln(2.18 R) по холодным выходам (Pochodzalla et al., PRL 75 (1995) 1040)."]
    model = "Модель: T разбиения — температура канала"
    if events:
        model += f", {events.group(1)} событий на точку"
    caveat.append(model + ".")
    if args.heli:
        provenance = " ".join(first[2:3])
        caveat.append("T_HeLi модели — по продуктам девозбуждения Geant4 (Ферми AN)." if "final products" in provenance
                      else "T_HeLi модели — по первичным фрагментам, без девозбуждения.")
    figure.text(0.01, 0.01, "\n".join(caveat), fontsize=7, color=INK_SECONDARY, ha="left", va="bottom")
    figure.tight_layout(rect=(0, 0.025 * (len(caveat) + 1), 1, 1))
    figure.savefig(args.output)
    print(args.output)


if __name__ == "__main__":
    main()
