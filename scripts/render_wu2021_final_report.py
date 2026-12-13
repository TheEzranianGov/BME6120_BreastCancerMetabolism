#!/usr/bin/env python
"""Render a six-page report from the committed Wu 2021 analysis outputs."""

from __future__ import annotations

import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "wu2021_preliminary_metabolic_spatial"
REPORT_DIR = ROOT / "reports"
FOLLOWUP_DIR = ROOT / "results" / "wu2021_final_report"
PDF_PATH = REPORT_DIR / "wu2021_final_report.pdf"
FIGURE_PATH = REPORT_DIR / "wu2021_final_figure.png"
BOOTSTRAP_PATH = FOLLOWUP_DIR / "spatial_gradient_block_bootstrap.csv"

PROGRAMS = ["Hypoxia", "Glycolysis", "OXPHOS", "Proliferation"]
DISTANCE_BINS = np.array([0, 150, 300, 500, 800, 1200, 5000], dtype=float)
BIN_MIDS = np.array([75, 225, 400, 650, 1000, 1500], dtype=float)
BLOCK_SIZES_UM = [300, 500, 700]
BLOCK_OFFSETS = [(0, 0), (0.5, 0), (0, 0.5), (0.5, 0.5)]
BOOTSTRAP_REPLICATES = 500
RANDOM_SEED = 20261209

NAVY = "#18324B"
BLUE = "#3C78A8"
ORANGE = "#D58435"
TEAL = "#328A83"
RED = "#B5534A"
GREY = "#5E6A71"
LIGHT = "#E8EEF2"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "text.color": NAVY,
        "axes.labelcolor": NAVY,
        "axes.edgecolor": "#AAB5BC",
        "xtick.color": GREY,
        "ytick.color": GREY,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


def _spatial_blocks(frame: pd.DataFrame, width_um: float, shift_x: float, shift_y: float):
    # Space Ranger's reported 55-µm spot diameter and full-resolution factor.
    um_per_pixel = 55.0 / 176.6961
    x = frame["x"].to_numpy(dtype=float) * um_per_pixel
    y = frame["y"].to_numpy(dtype=float) * um_per_pixel
    keys = np.column_stack(
        (
            np.floor((x + shift_x) / width_um),
            np.floor((y + shift_y) / width_um),
        )
    )
    _, inverse = np.unique(keys, axis=0, return_inverse=True)
    return [np.flatnonzero(inverse == i) for i in range(inverse.max() + 1)]


def spatial_correlation_bootstrap(frame: pd.DataFrame) -> pd.DataFrame:
    """Resample spatial tiles, not individual spots, for within-section sensitivity."""
    rng = np.random.default_rng(RANDOM_SEED)
    distance = frame["dist_um"].to_numpy(dtype=float)
    rows = []
    for width_um in BLOCK_SIZES_UM:
        for offset_x, offset_y in BLOCK_OFFSETS:
            groups = _spatial_blocks(
                frame,
                width_um,
                offset_x * width_um,
                offset_y * width_um,
            )
            for program in PROGRAMS:
                values = frame[program].to_numpy(dtype=float)
                rho = float(spearmanr(distance, values).statistic)
                boot = np.empty(BOOTSTRAP_REPLICATES, dtype=float)
                for replicate in range(BOOTSTRAP_REPLICATES):
                    picked = rng.integers(0, len(groups), size=len(groups))
                    indices = np.concatenate([groups[index] for index in picked])
                    boot[replicate] = spearmanr(
                        distance[indices], values[indices]
                    ).statistic
                low, high = np.nanpercentile(boot, [2.5, 97.5])
                rows.append(
                    {
                        "program": program,
                        "block_um": width_um,
                        "shift_x_fraction": offset_x,
                        "shift_y_fraction": offset_y,
                        "n_spots": len(frame),
                        "n_blocks": len(groups),
                        "rho": rho,
                        "ci_low": low,
                        "ci_high": high,
                        "replicates": BOOTSTRAP_REPLICATES,
                    }
                )
    return pd.DataFrame(rows)


def binned_spatial_bootstrap(frame: pd.DataFrame):
    """Block-bootstrap means in distance bins for the plotted one-section gradient."""
    bins = pd.cut(
        frame["dist_um"].to_numpy(dtype=float),
        DISTANCE_BINS,
        right=True,
        include_lowest=True,
    ).codes
    values = frame[PROGRAMS].to_numpy(dtype=float)
    block_size = 500.0
    groups = _spatial_blocks(frame, block_size, 0.0, 0.0)
    n_bins = len(DISTANCE_BINS) - 1
    block_counts = np.zeros((len(groups), n_bins), dtype=float)
    block_sums = np.zeros((len(groups), n_bins, len(PROGRAMS)), dtype=float)
    for block_id, indices in enumerate(groups):
        for bin_id in range(n_bins):
            selected = indices[bins[indices] == bin_id]
            block_counts[block_id, bin_id] = len(selected)
            if len(selected):
                block_sums[block_id, bin_id] = values[selected].sum(axis=0)

    rng = np.random.default_rng(RANDOM_SEED + 1)
    boot = np.full(
        (BOOTSTRAP_REPLICATES, n_bins, len(PROGRAMS)), np.nan, dtype=float
    )
    for replicate in range(BOOTSTRAP_REPLICATES):
        picked = rng.integers(0, len(groups), size=len(groups))
        multiplicity = np.bincount(picked, minlength=len(groups))
        counts = multiplicity @ block_counts
        sums = np.tensordot(multiplicity, block_sums, axes=(0, 0))
        boot[replicate] = np.divide(
            sums,
            counts[:, None],
            out=np.full_like(sums, np.nan),
            where=counts[:, None] > 0,
        )

    means = np.full((n_bins, len(PROGRAMS)), np.nan, dtype=float)
    for bin_id in range(n_bins):
        selected = bins == bin_id
        if selected.any():
            means[bin_id] = values[selected].mean(axis=0)
    lows = np.nanpercentile(boot, 2.5, axis=0)
    highs = np.nanpercentile(boot, 97.5, axis=0)
    x = np.array(
        [
            frame.loc[bins == bin_id, "dist_um"].mean()
            if np.any(bins == bin_id)
            else BIN_MIDS[bin_id]
            for bin_id in range(n_bins)
        ]
    )
    return x, means, lows, highs


def _summary_tables():
    coupling = pd.read_csv(RESULTS / "coupling_scRNA_vs_visium.csv")
    cell_state = pd.read_csv(
        RESULTS / "metabolic_program_by_cellstate.csv", index_col=0
    )
    gradient = pd.read_csv(RESULTS / "necrosis_gradient_1142243F.csv")
    disjoint = pd.read_csv(RESULTS / "hypoxia_emt_disjoint_check.csv")

    bootstrap = spatial_correlation_bootstrap(gradient)
    FOLLOWUP_DIR.mkdir(parents=True, exist_ok=True)
    bootstrap.to_csv(BOOTSTRAP_PATH, index=False)
    return coupling, cell_state, gradient, disjoint, bootstrap


def _median(coupling, pair, assay):
    values = coupling.loc[
        (coupling["pair"] == pair) & (coupling["assay"] == assay), "rho"
    ]
    return float(values.median()), int(values.count()), int((values > 0).sum())


def _format_rho(value):
    return f"{value:+.2f}"


def make_figure(coupling, cell_state, gradient):
    fig = plt.figure(figsize=(8.5, 11), facecolor="white")
    fig.text(
        0.075,
        0.955,
        "FIGURE 1  |  CELL-STATE METABOLIC PROGRAMS AND SPATIAL PATTERNS",
        fontsize=12,
        fontweight="bold",
        color=NAVY,
    )
    fig.text(
        0.075,
        0.932,
        "Expression-based scores are exploratory proxies, not measurements of metabolic flux.",
        fontsize=8.5,
        color=GREY,
    )

    ax_a = fig.add_axes([0.09, 0.565, 0.37, 0.30])
    states = [
        ("Cancer Cycling", "Cycling cancer"),
        ("Cancer Basal SC", "Basal cancer"),
        ("Cancer LumA SC", "LumA cancer"),
        ("Myeloid_c1_LAM1_FABP5", "LAM1"),
        ("Myeloid_c2_LAM2_APOE", "LAM2"),
    ]
    programs = [
        ("Hypoxia (H)", "Hypoxia"),
        ("Glycolysis (H)", "Glycolysis"),
        ("OXPHOS (H)", "OXPHOS"),
        ("Serine/1C (cur)", "Serine/1C"),
        ("Lipid uptake/storage (cur)", "Lipid uptake"),
    ]
    matrix = cell_state.loc[
        [state for state, _ in states], [program for program, _ in programs]
    ].to_numpy(dtype=float)
    image = ax_a.imshow(
        matrix,
        cmap="RdBu_r",
        norm=TwoSlopeNorm(vmin=-1.5, vcenter=0, vmax=1.5),
        aspect="auto",
    )
    ax_a.set_xticks(range(len(programs)))
    ax_a.set_xticklabels([label for _, label in programs], rotation=35, ha="right")
    ax_a.set_yticks(range(len(states)))
    ax_a.set_yticklabels([label for _, label in states])
    ax_a.set_title("A  Cell-state pseudobulk scores", loc="left", fontweight="bold")
    ax_a.set_xlabel("Mean gene z-score across eligible groups")
    cbar = fig.colorbar(image, ax=ax_a, fraction=0.045, pad=0.035)
    cbar.ax.tick_params(labelsize=6)

    ax_b = fig.add_axes([0.09, 0.17, 0.37, 0.30])
    pair_order = [
        "Hypoxia vs EMT",
        "OXPHOS vs EMT",
        "Hypoxia vs Proliferation",
        "OXPHOS vs Proliferation",
    ]
    assay_order = [
        ("scRNA-seq (cells)", BLUE, "o"),
        ("Visium (cancer spots)", ORANGE, "^"),
    ]
    rng = np.random.default_rng(1)
    for pair_index, pair in enumerate(pair_order):
        for assay_index, (assay, color, marker) in enumerate(assay_order):
            values = coupling.loc[
                (coupling["pair"] == pair) & (coupling["assay"] == assay), "rho"
            ].to_numpy(dtype=float)
            center = pair_index + (-0.16 if assay_index == 0 else 0.16)
            jitter = rng.uniform(-0.045, 0.045, size=len(values))
            ax_b.scatter(
                center + jitter,
                values,
                s=17,
                marker=marker,
                color=color,
                alpha=0.78,
                edgecolors="white",
                linewidths=0.25,
                label=assay if pair_index == 0 else None,
                zorder=3,
            )
            median = np.median(values)
            ax_b.hlines(median, center - 0.105, center + 0.105, color=NAVY, lw=1.5)
    ax_b.axhline(0, color="#8B969C", lw=0.8, ls="--", zorder=0)
    ax_b.set_xticks(range(len(pair_order)))
    ax_b.set_xticklabels(
        ["Hypoxia /\nEMT", "OXPHOS /\nEMT", "Hypoxia /\nprolif.", "OXPHOS /\nprolif."]
    )
    ax_b.set_ylabel("Spearman ρ per tumour or section")
    ax_b.set_ylim(-0.72, 0.72)
    ax_b.set_title("B  Unit-level coupling", loc="left", fontweight="bold")
    ax_b.legend(frameon=False, loc="lower left", fontsize=7, ncol=1)

    ax_c = fig.add_axes([0.54, 0.225, 0.39, 0.60])
    x, means, lows, highs = binned_spatial_bootstrap(gradient)
    colors = {
        "Hypoxia": RED,
        "Glycolysis": "#7D68A6",
        "OXPHOS": TEAL,
        "Proliferation": BLUE,
    }
    for program_index, program in enumerate(PROGRAMS):
        color = colors[program]
        y = means[:, program_index]
        yerr = np.vstack(
            (y - lows[:, program_index], highs[:, program_index] - y)
        )
        ax_c.errorbar(
            x,
            y,
            yerr=yerr,
            color=color,
            marker="o",
            markersize=3.5,
            linewidth=1.5,
            capsize=2,
            label=program,
        )
    ax_c.axhline(0, color="#8B969C", lw=0.8, ls="--")
    ax_c.axvspan(0, 500, color=LIGHT, alpha=0.65, zorder=0)
    ax_c.set_xlabel("Distance to nearest necrosis (µm)")
    ax_c.set_ylabel("Depth-adjusted spot score")
    ax_c.set_title("C  One TNBC section (n = 3,627 spots)", loc="left", fontweight="bold")
    ax_c.legend(frameon=False, fontsize=7, loc="lower left")
    ax_c.text(
        0.98,
        0.02,
        "Error bars: 95% spatial-tile bootstrap intervals\n(500-µm tiles; within this section only)",
        transform=ax_c.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.5,
        color=GREY,
    )
    fig.text(
        0.075,
        0.075,
        "A: Scores are relative gene-set z-scores from 594 cell-state × patient groups, not flux. "
        "B: Each point is one tumour (n=19) or Visium section (n=6); bars mark medians. "
        "C: Spots are pathologist-labelled “invasive cancer + stroma + lymphocytes”; "
        "spatial tiles reduce, but do not eliminate, dependence. The direction is exploratory "
        "and is not a tumour-level replication.",
        fontsize=7.1,
        color=GREY,
        wrap=True,
        va="top",
    )
    return fig


def _page_header(fig, page, section, title):
    fig.text(
        0.07,
        0.968,
        f"BME 6120  |  WU ET AL. 2021  |  {section.upper()}",
        fontsize=7.5,
        color=TEAL,
        fontweight="bold",
    )
    fig.text(0.07, 0.932, title, fontsize=17, color=NAVY, fontweight="bold")
    fig.add_artist(
        plt.Line2D([0.07, 0.93], [0.915, 0.915], color=LIGHT, lw=1.2)
    )
    fig.add_artist(
        plt.Line2D([0.07, 0.93], [0.055, 0.055], color=LIGHT, lw=0.8)
    )
    fig.text(
        0.07,
        0.034,
        "Preliminary re-analysis of processed public counts; see provenance and limitations on page 6.",
        fontsize=6.7,
        color=GREY,
    )
    fig.text(
        0.93,
        0.034,
        f"{page} / 6",
        fontsize=7,
        color=GREY,
        ha="right",
    )


def _draw_column(fig, x, y, width, blocks, font_size=9.1, bottom=0.09):
    width_inches = width * 8.5
    chars = max(34, int(width_inches * 72 / (font_size * 0.53)))
    line_height = font_size * 1.28 / (72 * 11)
    for kind, content in blocks:
        if kind == "heading":
            wrapped = textwrap.wrap(content, width=chars, break_long_words=False)
            if not wrapped:
                continue
            fig.text(
                x,
                y,
                "\n".join(wrapped),
                fontsize=10.4,
                color=TEAL,
                fontweight="bold",
                va="top",
                linespacing=1.12,
            )
            y -= line_height * len(wrapped) * 1.36
        else:
            if kind == "bullet":
                wrapped = textwrap.wrap(
                    content,
                    width=chars,
                    initial_indent="• ",
                    subsequent_indent="  ",
                    break_long_words=False,
                )
            else:
                wrapped = textwrap.wrap(
                    content,
                    width=chars,
                    break_long_words=False,
                )
            if not wrapped:
                y -= line_height * 0.6
                continue
            fig.text(
                x,
                y,
                "\n".join(wrapped),
                fontsize=font_size,
                color=NAVY,
                va="top",
                linespacing=1.18,
            )
            y -= line_height * len(wrapped) * 1.18
            y -= line_height * 0.75
    if y < bottom:
        print(f"Layout warning: column ends at y={y:.3f}, below {bottom:.3f}")
    return y


def _new_text_page(page, section, title):
    fig = plt.figure(figsize=(8.5, 11), facecolor="white")
    _page_header(fig, page, section, title)
    return fig


def _draw_table(fig, bbox, columns, rows, font_size=7.4):
    ax = fig.add_axes(bbox)
    ax.axis("off")
    table = ax.table(
        cellText=rows,
        colLabels=columns,
        cellLoc="center",
        colLoc="center",
        loc="center",
        bbox=[0, 0, 1, 1],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(font_size)
    table.scale(1, 1.24)
    for (row, _), cell in table.get_celld().items():
        cell.set_edgecolor("#D5DDE2")
        cell.set_linewidth(0.45)
        if row == 0:
            cell.set_facecolor(NAVY)
            cell.get_text().set_color("white")
            cell.get_text().set_fontweight("bold")
        elif row % 2:
            cell.set_facecolor("#F4F7F9")
        else:
            cell.set_facecolor("white")
    return ax


def _page_one(pdf):
    fig = _new_text_page(1, "Project overview", "Metabolic programs in the Wu breast atlas")
    fig.text(
        0.07,
        0.888,
        "A focused revisit of processed counts and a spatially anchored metabolic extension",
        fontsize=9.2,
        color=GREY,
    )
    left = [
        ("heading", "Executive summary"),
        (
            "body",
            "This report selects one tractable extension from the broader ideation work: "
            "how hypoxia-, EMT-, oxidative-phosphorylation- and proliferation-associated "
            "transcripts covary across breast-tumour cells and Visium spots. Existing "
            "outputs show weak positive hypoxia–EMT correlations in 19 tumours and six "
            "sections, and negative OXPHOS–EMT correlations. A new spatial-tile "
            "sensitivity analysis supports a distance-associated score gradient in one "
            "TNBC section, but it does not establish a general tumour-wide metabolic "
            "zonation. We therefore retain the cross-assay transcript associations as "
            "preliminary findings, not as flux, causal oxygen biology, or a direct "
            "re-test of Wu’s GM3/GM4 modules.",
        ),
        ("heading", "Question carried forward"),
        (
            "body",
            "Do expression programs associated with hypoxia and EMT, or OXPHOS and "
            "proliferation, show reproducible relationships across dissociated cancer "
            "cells and intact tissue? Are the observed patterns consistent with a "
            "necrosis-associated spatial gradient?",
        ),
        ("heading", "Original study"),
        (
            "body",
            "Wu et al. profiled 26 primary breast tumours (11 ER+, 10 triple-negative "
            "and 5 HER2+), defined cell states and malignant-cell programs, and combined "
            "single-cell RNA, CITE-seq, Visium, bulk RNA-seq and clinical analyses [1]. "
            "The original paper’s broader cell-state and ecotype conclusions remain the "
            "scientific context; this report revisits only a limited subset.",
        ),
    ]
    right = [
        ("heading", "Data used here"),
        (
            "body",
            "The supplied analysis used the filtered GSE176078 count matrix and the "
            "six public Visium sections in Zenodo record 4739739. It did not use "
            "FASTQ reads, the four-tumour CITE-seq panel, matched bulk RNA-seq, or "
            "external metabolomic/proteomic measurements. The processed GEO matrix "
            "contains 100,064 cells, below the 130,246 reported in the paper; this "
            "difference is unresolved and limits claims of full-cohort reproduction.",
        ),
        ("heading", "What is included"),
        (
            "bullet",
            "Pseudobulk expression programs across cell-state × patient groups.",
        ),
        (
            "bullet",
            "A within-patient correction for library size and detected genes before "
            "summarizing tumour-level program correlations.",
        ),
        (
            "bullet",
            "Cross-assay correlations summarized at the tumour/section level, plus a "
            "distance-to-necrosis profile in one annotated section.",
        ),
        ("heading", "What is not claimed"),
        (
            "body",
            "No new ambient-RNA or doublet correction, consensus malignant-cell "
            "calling, spatial deconvolution, metabolite flux inference, protein "
            "prediction, causal mechanism, survival association, or treatment "
            "prediction was performed. These are future analyses, not results here.",
        ),
        ("heading", "Why this scope"),
        (
            "body",
            "This choice uses the open processed counts already represented in the "
            "project outputs and asks a focused, falsifiable question. Raw-read "
            "reprocessing requires controlled-access EGA material; composition-aware "
            "spatial analysis and external metabolite/protein calibration are the "
            "next validation steps.",
        ),
    ]
    _draw_column(fig, 0.07, 0.858, 0.405, left, font_size=8.8, bottom=0.07)
    _draw_column(fig, 0.525, 0.858, 0.405, right, font_size=8.8, bottom=0.07)
    pdf.savefig(fig)
    plt.close(fig)


def _page_two(pdf, cell_state, coupling, disjoint):
    fig = _new_text_page(2, "Revisit | 1 of 2", "What the revisit can—and cannot—establish")
    left = [
        ("heading", "Cell-state expression landscape"),
        (
            "body",
            "The supplied workflow aggregated counts into 1,059 cell-state × patient "
            "groups. Groups with at least 20 cells yielded 594 eligible pseudobulks; "
            "state-level scores were retained when observed in at least three "
            "patients. Per-gene z-scores were averaged within Hallmark/KEGG or small "
            "curated sets. This summarizes relative expression across states, not "
            "absolute pathway activity.",
        ),
        (
            "body",
            f"In the saved table, LAM1 and LAM2 have lipid-uptake/storage scores "
            f"{cell_state.loc['Myeloid_c1_LAM1_FABP5', 'Lipid uptake/storage (cur)']:.2f} "
            f"and {cell_state.loc['Myeloid_c2_LAM2_APOE', 'Lipid uptake/storage (cur)']:.2f}; "
            f"their cholesterol-efflux scores are "
            f"{cell_state.loc['Myeloid_c1_LAM1_FABP5', 'Cholesterol efflux (cur)']:.2f} "
            f"and {cell_state.loc['Myeloid_c2_LAM2_APOE', 'Cholesterol efflux (cur)']:.2f}. "
            f"Cycling cancer cells score {cell_state.loc['Cancer Cycling', 'OXPHOS (H)']:.2f} "
            f"for OXPHOS and "
            f"{cell_state.loc['Cancer Cycling', 'Serine/1C (cur)']:.2f} for serine/one-carbon.",
        ),
        ("heading", "Interpretation"),
        (
            "body",
            "These contrasts are useful for choosing hypotheses—lipid-handling "
            "myeloid states and biosynthetic cancer states—but z-scores are "
            "identity-dominated. A high score is not a measured metabolite, flux, "
            "or causal cell function. The adenosine score is not selected because "
            "only one of its four curated genes was detected in the source workflow.",
        ),
    ]
    right = [
        ("heading", "A large depth confound"),
        (
            "body",
            "The raw hypoxia score correlated with log UMI within tumours "
            "(median Spearman ρ = 0.61). Uncorrected program scores were broadly "
            "positively correlated. To reduce capture-depth confounding, scores "
            "were residualized against log UMI and detected genes within each "
            "tumour before association testing.",
        ),
        ("heading", "Independent units"),
        (
            "body",
            "Correlations are summarized per tumour (19 with at least 150 cancer "
            "cells) and per Visium section (n = 6), not per cell or spot. Medians "
            "and sign counts are descriptive, not population-level tests.",
        ),
        ("heading", "Revisit decision"),
        (
            "body",
            "Retain the depth-confound demonstration, pseudobulk landscape and "
            "unit-level associations. This is not a modern-pipeline audit: filtered "
            "GEO counts were used as supplied, without ambient-RNA correction or "
            "raw-read re-quantification.",
        ),
        ("heading", "Key conclusion"),
        (
            "body",
            "Correcting for capture depth changes interpretation: residualized "
            "values support only modest relationships. We emphasize effect "
            "direction and consistency across biological units, not cell-level "
            "p-values.",
        ),
    ]
    _draw_column(fig, 0.07, 0.885, 0.405, left, font_size=8.55, bottom=0.42)
    _draw_column(fig, 0.525, 0.885, 0.405, right, font_size=8.55, bottom=0.42)

    rows = []
    comparisons = [
        "Hypoxia vs EMT",
        "OXPHOS vs EMT",
        "Hypoxia vs Proliferation",
        "OXPHOS vs Proliferation",
    ]
    for pair in comparisons:
        sc_rho, sc_n, sc_pos = _median(coupling, pair, "scRNA-seq (cells)")
        vi_rho, vi_n, vi_pos = _median(coupling, pair, "Visium (cancer spots)")
        rows.append(
            [
                pair.replace("Proliferation", "proliferation"),
                f"{_format_rho(sc_rho)}; {sc_pos}/{sc_n} +",
                f"{_format_rho(vi_rho)}; {vi_pos}/{vi_n} +",
            ]
        )
    _draw_table(
        fig,
        [0.07, 0.115, 0.86, 0.255],
        ["Program pair", "scRNA: median ρ; positive units", "Visium: median ρ; positive units"],
        rows,
        font_size=7.0,
    )
    fig.text(
        0.07,
        0.088,
        f"Disjoint-gene sensitivity: median hypoxia–EMT ρ = "
        f"{disjoint['hyp_vs_emt'].median():+.2f} (positive in "
        f"{(disjoint['hyp_vs_emt'] > 0).sum()}/{len(disjoint)} tumours); "
        f"median OXPHOS–EMT ρ = {disjoint['oxphos_vs_emt'].median():+.2f} "
        f"(negative in {(disjoint['oxphos_vs_emt'] < 0).sum()}/{len(disjoint)}).",
        fontsize=7.1,
        color=GREY,
    )
    pdf.savefig(fig)
    plt.close(fig)


def _page_three(pdf, coupling, disjoint):
    fig = _new_text_page(3, "Extension | 1 of 2", "Metabolic expression is not a two-pole axis")
    left = [
        ("heading", "Selected extension"),
        (
            "body",
            "We keep the most defensible question from the ideation phase: how "
            "hypoxia/EMT-associated expression relates to OXPHOS and proliferation "
            "in cancer cells and in annotated tissue. This is a focused analysis of "
            "transcript scores, chosen because both filtered scRNA counts and "
            "Visium spots are already represented in the project outputs.",
        ),
        ("heading", "Cross-assay findings"),
        (
            "body",
            "Hypoxia–EMT correlations are positive in all 19 tumour summaries "
            f"(median ρ = {_median(coupling, 'Hypoxia vs EMT', 'scRNA-seq (cells)')[0]:+.2f}) "
            "and all six sections "
            f"(median ρ = {_median(coupling, 'Hypoxia vs EMT', 'Visium (cancer spots)')[0]:+.2f}). "
            "OXPHOS–EMT correlations are negative in all 19 tumours and all six "
            "sections, with medians "
            f"{_median(coupling, 'OXPHOS vs EMT', 'scRNA-seq (cells)')[0]:+.2f} "
            "and "
            f"{_median(coupling, 'OXPHOS vs EMT', 'Visium (cancer spots)')[0]:+.2f}.",
        ),
        (
            "body",
            "Removing shared hypoxia/EMT genes in the separate sensitivity output "
            f"preserves these directions (medians {disjoint['hyp_vs_emt'].median():+.2f} "
            f"and {disjoint['oxphos_vs_emt'].median():+.2f}). This reduces concern "
            "that the hypoxia–EMT relationship is only shared-gene arithmetic; it "
            "does not establish an independent biological mechanism.",
        ),
    ]
    right = [
        ("heading", "The proposed metabolic axis is only partly supported"),
        (
            "body",
            "The hypoxia–proliferation median is negative and close to zero in both "
            "assays. OXPHOS–proliferation is positive in 16/19 tumour summaries and "
            "6/6 sections, but its median is only +0.05 in scRNA and +0.17 in "
            "Visium. Directional consistency is not the same as a large effect. "
            "The evidence does not justify describing two mutually exclusive "
            "hypoxic/glycolytic and oxidative/proliferative zones.",
        ),
        ("heading", "Do not equate this with GM3/GM4"),
        (
            "body",
            "The association tests use Hallmark hypoxia, EMT and OXPHOS sets plus an "
            "11-gene proliferation score. They do not re-score Wu’s original GM3/GM4 "
            "modules, nor test their spatial exclusivity directly. The correct "
            "conclusion is cross-assay association among related expression "
            "programs—not validation of the original GM modules.",
        ),
        ("heading", "What we include in the final narrative"),
        (
            "bullet",
            "Modest, directionally consistent hypoxia–EMT association.",
        ),
        (
            "bullet",
            "Inverse OXPHOS–EMT association, with per-unit scatter shown.",
        ),
        (
            "bullet",
            "The weak OXPHOS–proliferation result as a caution against overfitting "
            "a simple glycolysis/OXPHOS switch.",
        ),
        ("heading", "What remains a proposal"),
        (
            "body",
            "Flux tools (Compass, METAFlux or scFEA), measured-metabolite "
            "calibration, metabolite-mediated communication, and protein-level "
            "validation are not part of this analysis. Literature reviews motivate "
            "CAMP breast metabolomics and CPTAC proteomics as independent validation "
            "resources [5, 6].",
        ),
    ]
    _draw_column(fig, 0.07, 0.885, 0.405, left, font_size=8.9, bottom=0.075)
    _draw_column(fig, 0.525, 0.885, 0.405, right, font_size=8.9, bottom=0.075)
    pdf.savefig(fig)
    plt.close(fig)


def _page_four(pdf, gradient, bootstrap):
    fig = _new_text_page(4, "Extension | 2 of 2", "A necrosis-distance pattern, with strict limits")
    ci500 = bootstrap.loc[bootstrap["block_um"] == 500]
    summary = ci500.groupby("program").agg(
        rho=("rho", "first"),
        ci_low=("ci_low", "min"),
        ci_high=("ci_high", "max"),
    )
    left = [
        ("heading", "Spatial follow-up"),
        (
            "body",
            f"In TNBC section 1142243F, {len(gradient):,} spots labelled “invasive "
            "cancer + stroma + lymphocytes” were scored after adjustment for log "
            "UMI and detected genes. Euclidean distance was measured to the nearest "
            "pathologist-annotated necrosis spot. Per-spot Spearman correlations "
            "were −0.25 for hypoxia, −0.25 for glycolysis, −0.18 for OXPHOS, and "
            "+0.02 for proliferation.",
        ),
        (
            "body",
            "A new sensitivity analysis resampled spatial tiles rather than individual "
            "spots. At 500-µm tile width, 500 bootstrap replicates were run for four "
            "grid origins; the 300- and 700-µm widths were also checked. The "
            "hypoxia, glycolysis and OXPHOS correlations remained negative across "
            "tile widths/origins, whereas the proliferation interval crossed zero.",
        ),
        ("heading", "Read the gradient cautiously"),
        (
            "body",
            "The score means also fall with distance for OXPHOS, not only hypoxia "
            "and glycolysis. That pattern is not the predicted clean oxygenated "
            "OXPHOS-high versus hypoxic glycolytic split. Scores are from mixed "
            "spots, the gradient comes from one section, and distance is straight-line "
            "rather than tissue-constrained. Spatial resampling addresses local "
            "dependence only approximately; it does not create independent tumours.",
        ),
    ]
    right = [
        ("heading", "Spatial bootstrap summary"),
        (
            "body",
            "The table gives the observed within-section rho and the envelope of "
            "95% percentile intervals across four shifted 500-µm tile grids. These "
            "are descriptive sensitivity intervals, not a tumour-population "
            "confidence interval or corrected hypothesis test.",
        ),
        ("heading", "Recommended next steps"),
        (
            "bullet",
            "Re-score Visium with a reference-based deconvolution method such as "
            "RCTD or cell2location, then isolate cancer-cell-specific programs [4].",
        ),
        (
            "bullet",
            "Repeat necrosis and tumour-boundary gradients across all six sections, "
            "with tissue masks and block-aware inference.",
        ),
        (
            "bullet",
            "Calibrate transcript scores against measured breast metabolomics "
            "(CAMP/GSE37751) and proteomics (CPTAC) before describing metabolic "
            "states [5, 6].",
        ),
        ("heading", "Submission conclusion"),
        (
            "body",
            "The result worth carrying forward is a reproducible association "
            "between hypoxia-related and EMT-related expression, with an inverse "
            "OXPHOS–EMT relationship. The necrosis gradient is a promising "
            "single-section observation, not confirmation of spatial metabolic "
            "zonation. The final claim should remain at the level of expression "
            "patterns until cell composition and measured metabolites are tested.",
        ),
    ]
    _draw_column(fig, 0.07, 0.885, 0.405, left, font_size=8.75, bottom=0.08)
    _draw_column(fig, 0.525, 0.885, 0.405, right, font_size=8.75, bottom=0.39)

    rows = []
    for program in PROGRAMS:
        row = summary.loc[program]
        rows.append(
            [
                program,
                f"{row.rho:+.2f}",
                f"[{row.ci_low:+.2f}, {row.ci_high:+.2f}]",
            ]
        )
    _draw_table(
        fig,
        [0.525, 0.155, 0.405, 0.205],
        ["Program", "Observed ρ", "500-µm interval envelope"],
        rows,
        font_size=7.0,
    )
    pdf.savefig(fig)
    plt.close(fig)


def _page_six(pdf):
    fig = _new_text_page(6, "References and reproducibility", "Sources, code, and report limits")
    references = [
        "[1] Wu SZ et al. A single-cell and spatially resolved atlas of human breast "
        "cancers. Nature Genetics 53, 1334–1347 (2021). "
        "https://doi.org/10.1038/s41588-021-00911-1.",
        "[2] Heumos L et al. Best practices for single-cell analysis across modalities. "
        "Nature Reviews Genetics 24, 550–572 (2023). "
        "https://doi.org/10.1038/s41576-023-00586-w.",
        "[3] Xiao Z, Dai Z, Locasale JW. Metabolic landscape of the tumor "
        "microenvironment at single cell resolution. Nature Communications 10, "
        "3763 (2019). "
        "https://doi.org/10.1038/s41467-019-11738-0.",
        "[4] Li et al. Benchmarking spatial and single-cell transcriptomics integration "
        "methods for transcript distribution prediction and cell type deconvolution. "
        "Nature Methods (2022). https://doi.org/10.1038/s41592-022-01480-9.",
        "[5] Benedetti E et al. A multimodal atlas of tumour metabolism reveals the "
        "architecture of gene–metabolite covariation. Nature Metabolism 5, "
        "1029–1044 (2023). "
        "https://doi.org/10.1038/s42255-023-00817-8.",
        "[6] Gong Y et al. Metabolic-Pathway-Based Subtyping of Triple-Negative "
        "Breast Cancer Reveals Potential Therapeutic Targets. Cell Metabolism 33, "
        "51–64.e9 (2021). "
        "https://doi.org/10.1016/j.cmet.2020.10.012.",
    ]
    left = [
        ("heading", "Selected references"),
        *[("body", reference) for reference in references[:3]],
        ("heading", "Data sources"),
        (
            "body",
            "Wu et al. processed single-cell and bulk counts: GEO GSE176078. Visium "
            "count matrices, positions and annotations: Zenodo record 4739739 "
            "(10.5281/zenodo.4739739). Raw reads are controlled access (EGA "
            "EGAS00001005173) and were not used here.",
        ),
        ("heading", "Literature synthesis"),
        (
            "body",
            "The project repository contains separate literature reviews on breast "
            "spatial organization, metabolism/proteomics, and newer pipelines/atlases. "
            "Novelty statements in those reviews are search-bounded and provisional; "
            "this report makes no claim that the proposed follow-up has not been "
            "published elsewhere.",
        ),
    ]
    right = [
        ("heading", "Selected references, continued"),
        *[("body", reference) for reference in references[3:]],
        ("heading", "Reproducibility"),
        (
            "body",
            "The main analysis script is "
            "scripts/wu2021_prelim_metabolic_spatial.py. The cell-by-cell execution "
            "record is docs/analysis_walkthrough.md; prior outputs are in "
            "results/wu2021_preliminary_metabolic_spatial/. This report’s spatial "
            "tile bootstrap is reproducible with "
            "scripts/render_wu2021_final_report.py and writes its summary to "
            "results/wu2021_final_report/spatial_gradient_block_bootstrap.csv.",
        ),
        ("heading", "Provenance and limitation"),
        (
            "body",
            "The final PDF consolidates the saved analysis outputs and adds a "
            "targeted spatial-block sensitivity analysis on the saved spot-level "
            "table. The large download-and-analysis pipeline was not rerun end-to-end "
            "in this codespace. The report therefore describes these as preliminary "
            "session results, not an independent reproduction from FASTQ data.",
        ),
        (
            "body",
            "No clinical prediction, causal mechanism, or treatment recommendation "
            "is inferred. The 100,064-versus-130,246 cell-count discrepancy remains "
            "unresolved and is treated as a provenance limitation, not a claim of "
            "complete cohort reproduction.",
        ),
    ]
    _draw_column(fig, 0.07, 0.885, 0.405, left, font_size=8.7, bottom=0.075)
    _draw_column(fig, 0.525, 0.885, 0.405, right, font_size=8.7, bottom=0.075)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    coupling, cell_state, gradient, disjoint, bootstrap = _summary_tables()
    figure = make_figure(coupling, cell_state, gradient)
    figure.savefig(FIGURE_PATH, dpi=300, bbox_inches="tight")

    with PdfPages(PDF_PATH) as pdf:
        _page_one(pdf)
        _page_two(pdf, cell_state, coupling, disjoint)
        _page_three(pdf, coupling, disjoint)
        _page_four(pdf, gradient, bootstrap)
        pdf.savefig(figure)
        _page_six(pdf)
    plt.close(figure)
    print(f"PDF: {PDF_PATH}")
    print(f"Figure: {FIGURE_PATH}")
    print(f"Spatial sensitivity: {BOOTSTRAP_PATH}")
    print(f"Pages: 6")


if __name__ == "__main__":
    main()
