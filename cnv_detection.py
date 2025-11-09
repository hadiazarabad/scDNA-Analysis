from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from prepare_data import (
    COUNTS_FILE, LOGRATIO_FILE,
    CNVData
)

RESULTS_DIR = Path("results")
RESULTS_DIR.mkdir(exist_ok=True)

def load_data():
    data = pd.read_csv(COUNTS_FILE)
    coords = data[["chromosome", "start", "end"]].copy()
    cell_columns = [col for col in data.columns if col not in {"chromosome", "start", "end"}]
    read_counts = data[cell_columns].copy()
    return coords, read_counts

def load_copykat_logratio(expected_columns: list[str]) -> pd.DataFrame:
    log_ratio = pd.read_csv(LOGRATIO_FILE)
    log_ratio.columns = expected_columns
    return log_ratio

def normalize_coverage(read_counts: pd.DataFrame) -> pd.DataFrame:
    normalized = read_counts.replace(0, np.nan)
    for cell in normalized.columns:
        median_depth = normalized[cell].median()
        if median_depth > 0:
            normalized[cell] = normalized[cell] / median_depth
    log2_norm = np.log2(normalized)
    log2_norm = log2_norm.replace([np.inf, -np.inf], np.nan)
    return log2_norm

def simple_cbs_segmentation(signal: np.ndarray, min_segment_size: int = 3):
    if len(signal) < min_segment_size * 2:
        return [(0, len(signal), np.nanmean(signal))]
    valid_mask = ~np.isnan(signal)
    if valid_mask.sum() < min_segment_size * 2:
        return [(0, len(signal), np.nanmean(signal))]
    signal_clean = signal[valid_mask]
    positions = np.where(valid_mask)[0]
    segments: list[tuple[int, int, float]] = []

    def segment_recursive(start_idx: int, end_idx: int, start_pos: int, end_pos: int) -> None:
        if end_idx - start_idx < min_segment_size * 2:
            segments.append((start_pos, end_pos, np.mean(signal_clean[start_idx:end_idx])))
            return
        best_split, best_t = None, 0.0
        for split_idx in range(start_idx + min_segment_size, end_idx - min_segment_size):
            left = signal_clean[start_idx:split_idx]
            right = signal_clean[split_idx:end_idx]
            if len(left) > 1 and len(right) > 1:
                t_stat, p_val = stats.ttest_ind(left, right, equal_var=False)
                if abs(t_stat) > best_t and p_val < 0.01:
                    best_t = abs(t_stat)
                    best_split = split_idx
        if best_split is not None:
            split_pos = positions[best_split]
            segment_recursive(start_idx, best_split, start_pos, split_pos)
            segment_recursive(best_split, end_idx, split_pos, end_pos)
        else:
            segments.append((start_pos, end_pos, np.mean(signal_clean[start_idx:end_idx])))
    segment_recursive(0, len(signal_clean), positions[0], positions[-1] + 1)
    return segments

def detect_cnvs(
    coords: pd.DataFrame,
    normalized: pd.DataFrame,
    threshold: float = 0.3
):
    segments = []
    for cell in normalized.columns:
        signal = normalized[cell].values
        for chrom in coords["chromosome"].unique():
            chrom_mask = coords["chromosome"] == chrom
            chrom_signal = signal[chrom_mask]
            if chrom_signal.size < 5:
                continue
            chrom_coords = coords[chrom_mask].reset_index(drop=True)
            for start_idx, end_idx, mean_val in simple_cbs_segmentation(chrom_signal, min_segment_size=2):
                if np.isnan(mean_val):
                    continue
                cnv_type = "neutral"
                if mean_val > threshold:
                    cnv_type = "amplification"
                elif mean_val < -threshold:
                    cnv_type = "deletion"
                segments.append({
                    "cell": cell,
                    "chromosome": chrom,
                    "start": chrom_coords.loc[start_idx, "start"],
                    "end": chrom_coords.loc[min(end_idx - 1, len(chrom_coords) - 1), "end"],
                    "log2_ratio": mean_val,
                    "cnv_type": cnv_type,
                    "n_bins": end_idx - start_idx,
                })
    seg_df = pd.DataFrame(segments)
    calls = seg_df[seg_df["cnv_type"] != "neutral"].copy()
    return seg_df, calls

def visualize_cnv_heatmap(coords: pd.DataFrame, normalized: pd.DataFrame) -> None:
    sns.set_theme(style="white")
    heatmap_data = normalized.T
    chrom_changes = coords["chromosome"].ne(coords["chromosome"].shift()).cumsum()
    chrom_boundaries = chrom_changes[chrom_changes.diff() != 0].index.tolist()
    fig, ax = plt.subplots(figsize=(14, 7))
    sns.heatmap(
        heatmap_data, cmap="RdBu_r", center=0, vmin=-1.2, vmax=1.2,
        xticklabels=False, yticklabels=True, cbar_kws={"label": "Log2 ratio"}, ax=ax
    )
    for boundary in chrom_boundaries[1:]:
        ax.axvline(boundary, color="black", linewidth=0.8, alpha=0.4)
    chrom_positions, chrom_labels = [], []
    for chrom in coords["chromosome"].unique():
        chrom_mask = coords["chromosome"] == chrom
        if chrom_mask.any():
            idx = coords.index[chrom_mask]
            chrom_positions.append((idx[0] + idx[-1]) / 2)
            chrom_labels.append(chrom)
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xticks(chrom_positions)
    ax2.set_xticklabels(chrom_labels)
    ax2.tick_params(axis="x", length=0)
    ax.set_xlabel("Genomic bins")
    ax.set_ylabel("Cell")
    ax.set_title("Copy number profiles across cells", fontsize=14)
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / "cnv_heatmap.png", dpi=300)
    plt.close(fig)

def visualize_single_cell_profile(
    coords: pd.DataFrame, 
    normalized: pd.DataFrame,
    log_ratio: pd.DataFrame, cell: str
):
    x = np.arange(len(coords))
    signal = normalized[cell].values
    reference = log_ratio[cell].values
    fig, ax = plt.subplots(figsize=(14, 4))
    ax.scatter(x, signal, s=8, alpha=0.6, c="#636363", label="Pipeline log2 ratio")
    ax.plot(x, reference, color="#2b8cbe", linewidth=1.5, alpha=0.8, label="CopyKAT log2 ratio")
    chrom_boundaries = coords["chromosome"].ne(coords["chromosome"].shift()).to_numpy().nonzero()[0]
    for boundary in chrom_boundaries[1:]:
        ax.axvline(boundary, color="black", alpha=0.2, linewidth=0.8)
    chrom_positions, chrom_labels = [], []
    for chrom in coords["chromosome"].unique():
        chrom_mask = coords["chromosome"] == chrom
        idx = coords.index[chrom_mask]
        chrom_positions.append((idx[0] + idx[-1]) / 2)
        chrom_labels.append(chrom)
    ax.set_xticks(chrom_positions)
    ax.set_xticklabels(chrom_labels)
    ax.set_ylabel("Log2 ratio")
    ax.set_xlabel("Chromosome")
    ax.set_ylim(-1.5, 1.5)
    ax.set_title(f"Single-cell CNV profile – {cell}")
    ax.legend(loc="upper right")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / "cell_cnv_profile.png", dpi=300)
    plt.close(fig)

def plot_copykat_scatter(normalized: pd.DataFrame, log_ratio: pd.DataFrame, cell: str) -> None:
    mask = ~normalized[cell].isna() & ~log_ratio[cell].isna()
    x = log_ratio.loc[mask, cell]
    y = normalized.loc[mask, cell]
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    sns.regplot(x=x, y=y, scatter_kws={"s": 25, "alpha": 0.6}, line_kws={"color": "#c51b7d"}, ax=ax)
    ax.set_xlabel("CopyKAT log2 ratio")
    ax.set_ylabel("Pipeline log2 ratio")
    pearson = stats.pearsonr(x, y)[0]
    spearman = stats.spearmanr(x, y)[0]
    ax.set_title(f"Benchmark vs CopyKAT – {cell}\nPearson {pearson:.2f}, Spearman {spearman:.2f}")
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / "copykat_vs_pipeline_scatter.png", dpi=300)
    plt.close(fig)

def calculate_statistics(cnv_segments: pd.DataFrame, normalized: pd.DataFrame) -> None:
    lines = ["=" * 60, "CNV Detection Statistics", "=" * 60, "", "CNVs per Cell:"]
    for cell in normalized.columns:
        cell_cnvs = cnv_segments[cnv_segments["cell"] == cell]
        amps = (cell_cnvs["cnv_type"] == "amplification").sum()
        dels = (cell_cnvs["cnv_type"] == "deletion").sum()
        lines.append(f"  {cell}: {len(cell_cnvs)} total ({amps} amplifications, {dels} deletions)")
    lines.extend([
        "",
        "Overall Statistics:",
        f"  Total CNV segments: {len(cnv_segments)}",
        f"  Amplifications: {(cnv_segments['cnv_type'] == 'amplification').sum()}",
        f"  Deletions: {(cnv_segments['cnv_type'] == 'deletion').sum()}",
    ])
    if not cnv_segments.empty:
        sizes = cnv_segments["end"] - cnv_segments["start"]
        lines.extend([
            "",
            "CNV Size Distribution:",
            f"  Mean size: {sizes.mean():.0f} bp",
            f"  Median size: {sizes.median():.0f} bp",
            f"  Min size: {sizes.min():.0f} bp",
            f"  Max size: {sizes.max():.0f} bp",
        ])
    lines.append("=" * 60)
    (RESULTS_DIR / "cnv_statistics.txt").write_text("\n".join(lines))

def benchmark_against_copykat(normalized: pd.DataFrame, log_ratio: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for cell in normalized.columns:
        mask = ~normalized[cell].isna() & ~log_ratio[cell].isna()
        if mask.sum() >= 10:
            pearson = stats.pearsonr(normalized.loc[mask, cell], log_ratio.loc[mask, cell])[0]
            spearman = stats.spearmanr(normalized.loc[mask, cell], log_ratio.loc[mask, cell])[0]
        else:
            pearson = np.nan
            spearman = np.nan
        rows.append({"cell": cell, "pearson": pearson, "spearman": spearman, "n_bins": mask.sum()})
    bench = pd.DataFrame(rows)
    bench.to_csv(RESULTS_DIR / "benchmark_correlations.csv", index=False)
    return bench

CNVData().prepare_datasets()
coords, read_counts = load_data()
log_ratio = load_copykat_logratio(read_counts.columns.tolist())
normalized = normalize_coverage(read_counts)
segments, calls = detect_cnvs(coords, normalized, threshold=0.25)
segments.to_csv(RESULTS_DIR / "cnv_segments.csv", index=False)
calls.to_csv(RESULTS_DIR / "cnv_calls.csv", index=False)
visualize_cnv_heatmap(coords, normalized)
benchmark = benchmark_against_copykat(normalized, log_ratio)
top_cell = benchmark.sort_values("pearson", ascending=False).iloc[0]["cell"]
visualize_single_cell_profile(coords, normalized, log_ratio, top_cell)
plot_copykat_scatter(normalized, log_ratio, top_cell)
calculate_statistics(calls, normalized)
