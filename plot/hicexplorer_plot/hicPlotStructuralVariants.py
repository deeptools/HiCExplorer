"""The figures and the report of hicPlotStructuralVariants.

The C++ binary computes everything: the selection and the order of the events,
the resolution of every panel, the 80 x 80 crops of log10 balanced values with
their colour limits, the genome wide matrix, the geometry of the circos plot
and of the karyogram, the counts and the text of every table. This module only
lays that out with matplotlib and writes the files; it computes nothing
beyond positions on the page.

Reused from hicPlotMatrix: as_colour_input (float32 data to float64 for the
colour mapping), draw_tiles (the genome matrix is a one tile spec of the same
form as hicPlotMatrix's) and the colormap handling (matplotlib.colormaps, bad
cells drawn in a fixed colour).

Data (see cpp/tools/hicPlotStructuralVariants.cpp):
    outFolder, sampleName, matrix, version, dpi
    crops        .npy (2 * events, 80, 80) float32, panel A then B of each event
    title_page   {header, rows, events, event_pages, skipped}
    circos       {arcs, ticks, labels, chords, inner, dots}  (degrees, unit circle)
    genome_matrix {tile_spec, resolution, size, chromosomes, marks, mark_radius}
    karyogram    {chromosomes, ticks, dots, size_classes, types}
    summary      {layers, types, size_classes, counts[layer][type][size]}
    events       [{id, file, page, title, layer, panel_a, panel_b, vmin, vmax,
                   evidence, stats, schematic}]
    temporary_files

The pages of report.pdf are, in order, the title page, genome_circos,
genome_matrix, karyogram, summary and the event pages; every page except the
title page is also written alone (events/<id>.pdf, genome_*.pdf, ...). PDF
creation dates are left out so that equal data give equal files.
"""

import os
import textwrap

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib as mpl  # noqa: E402
import matplotlib.patheffects as patheffects  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import colormaps as cm  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.patches import Circle, PathPatch, Rectangle, Wedge  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from mpl_toolkits.axes_grid1 import make_axes_locatable  # noqa: E402
from matplotlib.ticker import FuncFormatter, MaxNLocator  # noqa: E402

from hicexplorer_plot.hicPlotMatrix import as_colour_input, draw_tiles  # noqa: E402

# Okabe and Ito palette (colour-blind safe), black and grey.
LAYER_COLOURS = {"both": "#D55E00", "read_only": "#000000", "matrix_only": "#8E3FA8"}
LAYER_LABELS = {"both": "read junction and matrix", "read_only": "read junction only",
                "matrix_only": "matrix only"}
TYPE_COLOURS = {"interchromosomal": "#7F7F7F", "deletion": "#0072B2", "duplication": "#009E73",
                "inversion": "#E69F00", "insertion": "#999999", "other": "#56B4E9"}
BLOCK_COLOURS = {"flank": "#BDBDBD", "segment": "#E69F00", "copy": "#D55E00", "inserted": "#009E73",
                 "inverted": "#56B4E9"}
PAGE = (11.69, 8.27)
HALO = [patheffects.withStroke(linewidth=3.2, foreground="white")]


def _grey_colormap():
    cmap = cm["Greys"].copy()
    cmap.set_bad("#FFFFFF")
    return cmap


def _colormap():
    cmap = cm["YlOrRd"].copy()
    cmap.set_bad("#C8C8C8")
    return cmap


def _mb(value, _position=None):
    return ("%.3f" % value).rstrip("0").rstrip(".")


class _Output:
    """Writes every figure alone and into report.pdf."""

    def __init__(self, data):
        self.folder = data["outFolder"]
        self.dpi = data["dpi"]
        os.makedirs(os.path.join(self.folder, "events"), exist_ok=True)
        self.report = PdfPages(os.path.join(self.folder, "report.pdf"),
                               metadata={"CreationDate": None, "Title": "hicPlotStructuralVariants report"})

    def page(self, figure, name=None):
        if name is not None:
            figure.savefig(os.path.join(self.folder, name), dpi=self.dpi,
                           metadata={"CreationDate": None})
        self.report.savefig(figure, dpi=self.dpi)
        plt.close(figure)

    def close(self):
        self.report.close()


def _new_page():
    return plt.figure(figsize=PAGE)


def _wrap(text, width=120):
    """Line breaks for a caption so that it stays inside the page margins."""
    return "\n".join(textwrap.wrap(text, width))


def _short(name):
    return name[3:] if name.startswith("chr") else name


# ---------------------------------------------------------------------------
# Title page

def title_page(data):
    figure = _new_page()
    page = data["title_page"]
    figure.text(0.06, 0.93, "Structural variants", fontsize=20, va="top")
    lines = [
        ("Sample", data["sampleName"] or "NA"),
        ("Matrix", data["matrix"]),
        ("Tool", "hicPlotStructuralVariants " + data["version"]),
        ("Events shown", "{} on the genome pages, {} with an event page".format(page["events"], page["event_pages"])),
    ]
    y = 0.84
    for label, value in lines:
        figure.text(0.06, y, label, fontsize=10.5, weight="bold", va="top")
        figure.text(0.22, y, "\n".join(textwrap.wrap(value, 95)) or "NA", fontsize=10.5, va="top")
        y -= 0.035 * (1 + len(textwrap.wrap(value, 95)) - 1) + 0.01
    rows = page["rows"]
    top = y - 0.04
    axis = figure.add_axes([0.06, 0.26, 0.44, top - 0.26])
    axis.axis("off")
    axis.set_title("Events shown by type, size class and layer", fontsize=10, loc="left")
    if rows:
        table = axis.table(cellText=rows, colLabels=page["header"], loc="upper left", cellLoc="left",
                           colWidths=[0.24, 0.26, 0.1, 0.12, 0.14, 0.1])
        table.auto_set_font_size(False)
        table.set_fontsize(8)
        table.scale(1, 1.2)
        for (row, _column), cell in table.get_celld().items():
            cell.set_linewidth(0.4)
            if row == 0 or row == len(rows):
                cell.set_text_props(weight="bold")
    axis2 = figure.add_axes([0.53, 0.26, 0.44, top - 0.26])
    axis2.axis("off")
    axis2.set_title("Small variants (support >= {:g} molecules; {} in total)".format(
        page["small_min_support"], page["small_total"]), fontsize=10, loc="left")
    if page["small_rows"]:
        table = axis2.table(cellText=page["small_rows"], colLabels=page["small_header"], loc="upper left",
                            cellLoc="left", colWidths=[0.1, 0.15, 0.15, 0.09, 0.28, 0.23])
        table.auto_set_font_size(False)
        table.set_fontsize(8)
        table.scale(1, 1.2)
        for cell in table.get_celld().values():
            cell.set_linewidth(0.4)
        if page["small_total"] > len(page["small_rows"]):
            figure.text(0.53, 0.228, "{} more not listed.".format(page["small_total"] - len(page["small_rows"])),
                        fontsize=8)
    figure.text(0.06, 0.21, _wrap(page["caption"], 150), fontsize=8.5, va="top")
    figure.text(0.06, 0.13, _wrap("Size classes: interchromosomal, < 1 kb, 1 kb to 100 kb, 100 kb to 1 Mb, "
                                  "1 Mb to 10 Mb, >= 10 Mb. " + page["filter"], 150), fontsize=8.5, va="top")
    return figure


# ---------------------------------------------------------------------------
# Genome wide pages

def _layer_legend(axis, loc="lower left"):
    handles = [Line2D([0], [0], color=LAYER_COLOURS[k], lw=2.5, label=LAYER_LABELS[k])
               for k in ("both", "read_only", "matrix_only")]
    legend = axis.legend(handles=handles, loc=loc, fontsize=8.5, frameon=False)
    axis.add_artist(legend)


def circos_page(data):
    spec = data["circos"]
    figure = _new_page()
    axis = figure.add_axes([0.05, 0.07, 0.9, 0.88])
    axis.set_aspect("equal")
    axis.axis("off")
    axis.set_xlim(-1.45, 1.45)
    axis.set_ylim(-1.35, 1.35)
    for index, arc in enumerate(spec["arcs"]):
        axis.add_patch(Wedge((0, 0), 1.0, arc["theta1"], arc["theta2"], width=0.045,
                             facecolor="#6E6E6E" if index % 2 else "#B0B0B0", edgecolor="none"))
    for tick in spec["ticks"]:
        angle = np.deg2rad(tick["angle"])
        long_tick = bool(tick["label"])
        r1 = 1.035 if long_tick else 1.022
        axis.plot([np.cos(angle), r1 * np.cos(angle)], [np.sin(angle), r1 * np.sin(angle)],
                  color="#444444", lw=0.5)
        if long_tick:
            axis.text(1.065 * np.cos(angle), 1.065 * np.sin(angle), tick["label"], fontsize=5,
                      ha="center", va="center", color="#444444")
    for label in spec["labels"]:
        angle = np.deg2rad(label["angle"])
        axis.text(1.16 * np.cos(angle), 1.16 * np.sin(angle), _short(label["name"]), fontsize=9,
                  ha="center", va="center")
    for tick in spec["inner"]:
        angle = np.deg2rad(tick["angle"])
        axis.plot([0.915 * np.cos(angle), 0.945 * np.cos(angle)], [0.915 * np.sin(angle), 0.945 * np.sin(angle)],
                  color=TYPE_COLOURS[tick["type"]], lw=1.0)
    codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3]
    for chord in reversed(spec["chords"]):
        p = chord["points"]
        patch = PathPatch(Path([(p[0], p[1]), (p[2], p[3]), (p[4], p[5])], codes), fill=False,
                          edgecolor=LAYER_COLOURS[chord["layer"]], lw=chord["width"], alpha=0.7)
        axis.add_patch(patch)
    for dot in spec["dots"]:
        angle = np.deg2rad(dot["angle"])
        axis.plot([0.97 * np.cos(angle)], [0.97 * np.sin(angle)], "o", color="black", ms=4 if dot["label"] else 2.5)
    for dot in spec["dots"]:
        if not dot["label"]:
            continue
        angle = np.deg2rad(dot["angle"])
        label_angle = np.deg2rad(dot["label_angle"])
        right = np.cos(label_angle) >= 0
        axis.annotate(dot["label"], (0.97 * np.cos(angle), 0.97 * np.sin(angle)),
                      (1.33 * np.cos(label_angle), 1.33 * np.sin(label_angle)), fontsize=8,
                      ha="left" if right else "right", va="center",
                      arrowprops={"arrowstyle": "-", "lw": 0.6, "color": "black"})
    _layer_legend(axis)
    handles = [Line2D([0], [0], color=TYPE_COLOURS[k], lw=2, label=k) for k in
               ("deletion", "duplication", "inversion", "insertion", "other")]
    axis.legend(handles=handles, loc="lower right", fontsize=8.5, frameon=False,
                title="Ticks inside the ring (cis, < 1 Mb)", title_fontsize=8.5)
    note = _wrap("Chords: interchromosomal and cis events of at least 1 Mb; line width grows with read support. "
                 + data["caption"], 150)
    figure.text(0.5, 0.012, note, fontsize=8.5, ha="center", va="bottom")
    figure.suptitle("Genome wide events", fontsize=13, y=0.985)
    return figure


def genome_matrix_page(data):
    spec = data["genome_matrix"]
    figure = _new_page()
    axis = figure.add_axes([0.1, 0.12, 0.72, 0.8])
    cax = figure.add_axes([0.84, 0.12, 0.015, 0.8])
    tile = spec["tile_spec"]
    image = draw_tiles(axis, tile, tile["vmin"], tile["vmax"], _grey_colormap(), None,
                       set(data.get("temporary_files", [])))
    axis.set_aspect("equal")
    size = spec["size"]
    axis.set_xlim(0, size)
    axis.set_ylim(size, 0)
    centres = [(c["start"] + c["end"]) / 2.0 for c in spec["chromosomes"]]
    names = [_short(c["name"]) for c in spec["chromosomes"]]
    for chrom in spec["chromosomes"]:
        axis.axvline(chrom["start"], color="black", lw=0.3)
        axis.axhline(chrom["start"], color="black", lw=0.3)
    axis.set_xticks(centres)
    axis.set_xticklabels(names, fontsize=7)
    axis.set_yticks(centres)
    axis.set_yticklabels(names, fontsize=7)
    axis.tick_params(length=2)
    radius = spec["mark_radius"]
    halo = [patheffects.withStroke(linewidth=4.2, foreground="white")]
    for mark in reversed(spec["marks"]):
        for x, y in ((mark["x"], mark["y"]), (mark["y"], mark["x"])):
            axis.add_patch(Circle((x, y), radius * mark["size"], fill=False, edgecolor=LAYER_COLOURS[mark["layer"]],
                                  lw=2.2, path_effects=halo))
    colourbar = figure.colorbar(image, cax=cax)
    colourbar.set_label("log10 balanced contacts, {} bins".format(spec["resolution"]), fontsize=9)
    colourbar.ax.tick_params(labelsize=8)
    handles = [Line2D([0], [0], color=LAYER_COLOURS[k], lw=2.5, label=LAYER_LABELS[k])
               for k in ("both", "read_only", "matrix_only")]
    figure.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.06), ncol=3, fontsize=8.5,
                  frameon=False)
    figure.text(0.5, 0.012, _wrap(data["caption"], 150), fontsize=8.5, ha="center", va="bottom")
    figure.suptitle("Genome wide contact matrix, {}".format(spec["resolution"]), fontsize=13, y=0.97)
    return figure


def karyogram_page(data):
    spec = data["karyogram"]
    figure = _new_page()
    axis = figure.add_axes([0.07, 0.1, 0.9, 0.8])
    chromosomes = spec["chromosomes"]
    row = {c["name"]: i for i, c in enumerate(chromosomes)}
    longest = max([c["length"] for c in chromosomes] + [1.0])
    for i, chrom in enumerate(chromosomes):
        axis.add_patch(Rectangle((0, i - 0.12), chrom["length"], 0.24, facecolor="#D9D9D9",
                                 edgecolor="#444444", lw=0.5))
    heights = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7]
    for tick in spec["ticks"]:
        i = row[tick["chrom"]]
        axis.plot([tick["position"]] * 2, [i - 0.12, i - 0.12 - heights[tick["size_class"]]],
                  color=TYPE_COLOURS[tick["type"]], lw=1.0)
        axis.plot([tick["position"]], [i - 0.12 - heights[tick["size_class"]]], "o", ms=3.2,
                  color=LAYER_COLOURS[tick["layer"]], mew=0)
    for k, dot in enumerate(spec["dots"]):
        i = row[dot["chrom"]]
        axis.plot([dot["position"]], [i], "o", color="black", ms=4)
        if not dot["label"]:
            continue
        axis.annotate(dot["label"], (dot["position"], i), (dot["position"] + 0.04 * longest, i + 0.38),
                      fontsize=8, ha="left", va="center", arrowprops={"arrowstyle": "-", "lw": 0.6})
    axis.set_ylim(len(chromosomes) - 0.4, -1.0)
    axis.set_xlim(-0.01 * longest, 1.12 * longest)
    axis.set_yticks(range(len(chromosomes)))
    axis.set_yticklabels([_short(c["name"]) for c in chromosomes], fontsize=8.5)
    axis.set_xlabel("Position (Mb)", fontsize=10)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    handles = [Line2D([0], [0], color=TYPE_COLOURS[t], lw=2, label=t) for t in spec["types"]]
    first = axis.legend(handles=handles, loc="lower right", fontsize=8.5, frameon=False, title="Type",
                        title_fontsize=8.5)
    axis.add_artist(first)
    layer_handles = [Line2D([0], [0], color=LAYER_COLOURS[k], ls="none", marker="o", ms=5, label=LAYER_LABELS[k])
                     for k in ("both", "read_only", "matrix_only")]
    axis.add_artist(axis.legend(handles=layer_handles, loc="upper right", bbox_to_anchor=(1.0, 0.72), fontsize=8.5, frameon=False,
                                title="Dot at the tick tip: layer", title_fontsize=8.5))
    size_handles = [Line2D([0], [0], color="black", ls="none", marker="|", markersize=4 + 3 * k, label=name)
                    for k, name in enumerate(spec["size_classes"])]
    axis.legend(handles=size_handles, loc="center right", fontsize=8.5, frameon=False,
                title="Tick height: size class (short to tall)", title_fontsize=8.5)
    figure.text(0.5, 0.012, _wrap(data["caption"], 150), fontsize=8.5, ha="center", va="bottom")
    figure.suptitle("Karyogram of events (one tick per breakpoint)", fontsize=13, y=0.97)
    return figure


def summary_page(data):
    spec = data["summary"]
    figure = _new_page()
    sizes = spec["size_classes"]
    grid = figure.add_gridspec(1, 3, left=0.06, right=0.98, top=0.82, bottom=0.2, wspace=0.28)
    top = max([max(sum(spec["counts"][k][t][s] for t in range(len(spec["types"]))) for s in range(len(sizes)))
               for k in range(len(spec["layers"]))] + [1])
    for k, layer in enumerate(spec["layers"]):
        axis = figure.add_subplot(grid[0, k])
        bottom = np.zeros(len(sizes))
        for t, name in enumerate(spec["types"]):
            values = np.array(spec["counts"][k][t], dtype=float)
            axis.bar(range(len(sizes)), values, bottom=bottom, color=TYPE_COLOURS[name], edgecolor="white",
                     lw=0.4, label=name)
            bottom += values
        axis.set_ylim(0, top * 1.1)
        axis.yaxis.set_major_locator(MaxNLocator(integer=True))
        axis.set_xticks(range(len(sizes)))
        axis.set_xticklabels(sizes, rotation=40, ha="right", fontsize=8)
        axis.tick_params(axis="y", labelsize=8)
        axis.set_title(LAYER_LABELS[layer], fontsize=10.5, color=LAYER_COLOURS[layer])
        axis.set_ylabel("Events" if k == 0 else "", fontsize=10)
        for side in ("top", "right"):
            axis.spines[side].set_visible(False)
    handles = [Patch(color=TYPE_COLOURS[t], label=t) for t in spec["types"]]
    figure.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.04), ncol=len(handles), fontsize=9,
                  frameon=False)
    figure.text(0.5, 0.012, _wrap(data["caption"], 150), fontsize=8.5, ha="center", va="bottom")
    figure.suptitle("Events by type, size class and layer", fontsize=13, y=0.96)
    return figure


# ---------------------------------------------------------------------------
# Event pages

def _matrix_panel(figure, axis, panel, crop, event, label, cmap):
    extent = panel["extent"]
    image = axis.imshow(as_colour_input(np.asarray(crop)), extent=(extent[0], extent[1], extent[3], extent[2]),
                        origin="upper", cmap=cmap, vmin=event["vmin"], vmax=event["vmax"],
                        interpolation="nearest", aspect="equal")
    axis.set_xlim(extent[0], extent[1])
    axis.set_ylim(extent[3], extent[2])
    if panel["diagonal"]:
        low, high = max(extent[0], extent[2]), min(extent[1], extent[3])
        if high > low:
            axis.plot([low, high], [low, high], color="#555555", lw=0.6, ls=":")
    rect = panel["rect"]
    if rect is not None:
        axis.add_patch(Rectangle((rect[0], rect[1]), rect[2], rect[3], fill=False, edgecolor="black",
                                 lw=1.0, ls="--"))
    circle = panel["circle"]
    axis.add_patch(Circle((circle[0], circle[1]), circle[2], fill=False, edgecolor="#0072B2", lw=1.8,
                          path_effects=HALO))
    axis.xaxis.set_major_locator(MaxNLocator(4))
    axis.yaxis.set_major_locator(MaxNLocator(4))
    axis.xaxis.set_major_formatter(FuncFormatter(_mb))
    axis.yaxis.set_major_formatter(FuncFormatter(_mb))
    axis.tick_params(labelsize=8, length=2.5)
    axis.set_xlabel(panel["xlabel"], fontsize=8.5)
    axis.set_ylabel(panel["ylabel"], fontsize=8.5)
    axis.set_title("{}  {} bins".format(label, panel["resolution"]), fontsize=10, loc="left")
    return image


def _evidence_panel(axis, rows):
    axis.axis("off")
    axis.set_title("C  Evidence", fontsize=10.5, loc="left")
    y = 1.0
    for label, value in rows:
        wrapped = textwrap.wrap(value, 21, break_long_words=True) or [""]
        axis.text(0.0, y, label, fontsize=9, weight="bold", va="top", transform=axis.transAxes)
        axis.text(0.50, y, "\n".join(wrapped), fontsize=9, va="top", transform=axis.transAxes)
        y -= 0.052 * len(wrapped) + 0.018


def _stats_panel(axis, stats):
    axis.axis("off")
    axis.set_title("Matrix evidence by resolution", fontsize=9.5, loc="left")
    table = axis.table(cellText=stats["rows"], colLabels=stats["header"], loc="upper left", cellLoc="left")
    table.auto_set_font_size(False)
    table.set_fontsize(8.5)
    table.scale(1, 1.2)
    table.auto_set_column_width(list(range(len(stats["header"]))))
    for cell in table.get_celld().values():
        cell.set_linewidth(0.4)


def _schematic_panel(axis, schematic):
    axis.axis("off")
    axis.set_title("D  Event on the reference", fontsize=9.5, loc="left")
    total = max(sum(b["length"] for b in schematic["reference"]),
                sum(b["length"] for b in schematic["sample"]))
    axis.set_xlim(-0.02 * total, 1.02 * total)
    axis.set_ylim(-1.2, 2.0)

    def draw(row, blocks, y, deleted_at=None):
        x = 0.0
        for block in blocks:
            hatch = "//" if block["kind"] == "copy" else None
            axis.add_patch(Rectangle((x, y), block["length"], 0.42, facecolor=BLOCK_COLOURS.get(block["kind"], "#E69F00"),
                                     edgecolor="black", lw=0.5, hatch=hatch))
            x += block["length"]
        return x

    draw("reference", schematic["reference"], 1.0)
    draw("sample", schematic["sample"], 0.0)
    axis.text(-0.02 * total, 1.21, "Reference", fontsize=8, ha="right", va="center")
    axis.text(-0.02 * total, 0.21, "Sample", fontsize=8, ha="right", va="center")
    flank = schematic["reference"][0]["length"]
    length = schematic["reference"][1]["length"]
    axis.text(flank + length / 2.0, 1.55, schematic["segment_length_label"], fontsize=8.5, ha="center")
    axis.text(flank, 0.86, schematic["segment_start_label"], fontsize=7.5, ha="center", va="top")
    axis.text(flank + length, 0.86, schematic["segment_end_label"], fontsize=7.5, ha="center", va="top")
    kind = schematic["kind"]
    if kind == "deletion":
        axis.add_patch(Rectangle((flank, 0.0), length, 0.42, fill=False, edgecolor="black", lw=0.6, ls="--"))
        axis.text(flank + length / 2.0, 0.21, "deleted", fontsize=7.5, ha="center", va="center")
    elif kind == "duplication":
        axis.text(flank + length * 1.5, 0.21, "copy", fontsize=7.5, ha="center", va="center",
                  bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5})
    axis.text(0.0, -0.45, "\n".join(textwrap.wrap(schematic["note"], 95)), fontsize=8, va="top")


def _profile_panels(figure, spec_a, spec_b, profiles):
    """D: summed balanced contacts of the window on each side of a breakend."""
    first = profiles["first"]
    second = profiles["second"]
    for axis, p in ((spec_a, first), (spec_b, second)):
        axis.plot(p["x"], p["kept"], color="#0072B2", lw=1.5, label=p["kept_label"])
        axis.plot(p["x"], p["other"], color="#7F7F7F", lw=1.5, label=p["other_label"])
        axis.axvline(p["marker"], color="#D55E00", lw=1.1, ls=":")
        axis.set_xlabel(p["xlabel"], fontsize=8.5)
        axis.set_ylabel("summed balanced contacts", fontsize=8.5)
        axis.xaxis.set_major_locator(MaxNLocator(4))
        axis.xaxis.set_major_formatter(FuncFormatter(_mb))
        axis.tick_params(labelsize=8, length=2.5)
        axis.set_title(p["title"], fontsize=8.5, loc="left")
        axis.legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2)
        for side in ("top", "right"):
            axis.spines[side].set_visible(False)
        axis.margins(x=0)
    spec_a.annotate("D  Contacts across the breakpoint ({} bins)".format(profiles["resolution"]),
                    (0, 1.25), xycoords="axes fraction", fontsize=10.5)


def _derivative_panel(axis, derivative):
    """E: the joined sequence, each block drawn in the direction it is read."""
    axis.axis("off")
    axis.set_title("E  Derivative", fontsize=10.5, loc="left")
    axis.set_xlim(0, 10)
    axis.set_ylim(-0.2, 5.0)
    for index, key in enumerate(("first", "second")):
        block = derivative[key]
        x0 = 0.4 + 4.6 * index
        y = 3.4
        forward = block["direction"] > 0
        axis.add_patch(Rectangle((x0, y), 4.4, 0.7, facecolor="#BDBDBD", edgecolor="black", lw=0.6))
        axis.annotate("", xy=(x0 + 4.2 if forward else x0 + 0.2, y + 0.35),
                      xytext=(x0 + 0.2 if forward else x0 + 4.2, y + 0.35),
                      arrowprops={"arrowstyle": "-|>", "lw": 1.2, "color": "black"})
        axis.text(x0 + 2.2, y + 1.0, block["label"], fontsize=9, ha="center")
        axis.text(x0 + 2.2, y - 0.25, block["kept"], fontsize=8, ha="center", va="top")
    axis.plot([4.9, 4.9], [3.2, 4.3], color="#D55E00", lw=2)
    axis.text(4.9, 4.45, "junction", fontsize=8.5, ha="center", color="#D55E00")
    text = "\n".join("\n".join(textwrap.wrap(line, 48, subsequent_indent="  ")) for line in derivative["lines"])
    axis.text(0.0, 2.1, text, fontsize=8.5, va="top")


def event_page(event, crops):
    figure = _new_page()
    cmap = _colormap()
    schematic = event["schematic"]
    stats = event["stats"]
    profiles = event.get("profiles")
    derivative = event.get("derivative")
    figure.suptitle("\n".join(textwrap.wrap(event["title"], 120)), fontsize=11, y=0.985)
    if profiles is not None:
        heights = [1.5, 1.0, 0.5] if stats is not None else [1.5, 1.0]
        grid = figure.add_gridspec(len(heights), 3, width_ratios=[1, 1.12, 0.9], height_ratios=heights,
                                   left=0.07, right=0.98, top=0.9, bottom=0.06 if stats is not None else 0.16,
                                   wspace=0.42, hspace=0.42)
    else:
        lower = stats is not None or schematic is not None
        grid = figure.add_gridspec(2 if lower else 1, 3, width_ratios=[1, 1.12, 0.9],
                                   height_ratios=[2.4, 1] if lower else [1],
                                   left=0.07, right=0.98, top=0.9, bottom=0.07 if lower else 0.3,
                                   wspace=0.42, hspace=0.3)
    axis_a = figure.add_subplot(grid[0, 0])
    axis_b = figure.add_subplot(grid[0, 1])
    axis_a.set_anchor("N")
    axis_b.set_anchor("N")
    slot_a, slot_b = event["panel_a"]["slot"], event["panel_b"]["slot"]
    _matrix_panel(figure, axis_a, event["panel_a"], crops[slot_a], event, "A", cmap)
    image = _matrix_panel(figure, axis_b, event["panel_b"], crops[slot_b], event, "B", cmap)
    divider = make_axes_locatable(axis_b)
    divider.set_anchor("N")
    cax = divider.append_axes("right", size="4%", pad=0.12)
    colourbar = figure.colorbar(image, cax=cax)
    colourbar.set_label("log10 balanced contacts", fontsize=8.5)
    colourbar.ax.tick_params(labelsize=8)
    _evidence_panel(figure.add_subplot(grid[0, 2]), event["evidence"])
    if profiles is not None:
        _profile_panels(figure, figure.add_subplot(grid[1, 0]), figure.add_subplot(grid[1, 1]), profiles)
        _derivative_panel(figure.add_subplot(grid[1, 2]), derivative)
        if stats is not None:
            _stats_panel(figure.add_subplot(grid[2, 0:3]), stats)
    elif stats is not None and schematic is not None:
        _stats_panel(figure.add_subplot(grid[1, 0:2]), stats)
        _schematic_panel(figure.add_subplot(grid[1, 2]), schematic)
    elif stats is not None:
        _stats_panel(figure.add_subplot(grid[1, 0:3]), stats)
    elif schematic is not None:
        _schematic_panel(figure.add_subplot(grid[1, 0:3]), schematic)
    figure.text(0.07, 0.006, "Circle: breakpoint. Dashed rectangle: quadrant whose contacts the breakpoint "
                             "predicts. Grey: masked bins or outside the chromosome. Page {}.".format(event["page"]),
                fontsize=8)
    return figure


def draw(data):
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["font.family"] = "DejaVu Sans"
    out = _Output(data)
    try:
        out.page(title_page(data))
        out.page(circos_page(data), "genome_circos.pdf")
        out.page(genome_matrix_page(data), "genome_matrix.pdf")
        out.page(karyogram_page(data), "karyogram.pdf")
        out.page(summary_page(data), "summary.pdf")
        crops = np.load(data["crops"]) if data["crops"] else None
        for event in data["events"]:
            out.page(event_page(event, crops), os.path.join("events", event["file"]))
    finally:
        out.close()
    return 0
