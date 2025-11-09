from pathlib import Path
import numpy as np
import pandas as pd
import requests

DATA_DIR = Path("data")
RAW_FILE = DATA_DIR / "copykat_cna_results.txt"
COUNTS_FILE = DATA_DIR / "copykat_counts_subset.csv"
LOGRATIO_FILE = DATA_DIR / "copykat_logratio_subset.csv"
COPYKAT_URL = "https://raw.githubusercontent.com/navinlabcode/copykat/master/test_output/test_copykat_CNA_results.txt"
MAX_CELLS = 30
BINS_PER_CHROM = 200  # keep dataset lightweight
SCALE_FACTOR = 50.0   # convert log2 ratios to pseudo-counts

class CNVData:
    def __init__(
        self, 
        raw_file: Path = RAW_FILE, 
        counts_file: Path = COUNTS_FILE, 
        logratio_file: Path = LOGRATIO_FILE,
        data_dir: Path = DATA_DIR,
        CNA_url: str = COPYKAT_URL,
        max_cells: int = MAX_CELLS,
        bins_per_chrom: int = BINS_PER_CHROM,
        scale_factor: float = SCALE_FACTOR
    ):
        """
        params
            raw_file: Path to the raw CNA matrix (default: data/copykat_cna_results.txt)
            counts_file: Path to the counts subset (default: data/copykat_counts_subset.csv)
            logratio_file: Path to the logratio subset (default: data/copykat_logratio_subset.csv)
            data_dir: Path to the data directory (default: data/)
            CNA_url: URL to the CNA matrix (default: https://raw.githubusercontent.com/navinlabcode/copykat/master/test_output/test_copykat_CNA_results.txt)
            max_cells: Maximum number of cells to keep (default: 30)
            bins_per_chrom: Number of bins per chromosome (default: 200)
            scale_factor: Scale factor to convert log2 ratios to pseudo-counts (default: 50.0)
        """
        self.raw_file = raw_file
        self.counts_file = counts_file
        self.logratio_file = logratio_file
        self.data_dir = data_dir
        self.CNA_url = CNA_url
        self.max_cells = max_cells
        self.bins_per_chrom = bins_per_chrom
        self.scale_factor = scale_factor

    def _download_raw(self) -> None:
        self.data_dir.mkdir(exist_ok=True)
        if self.raw_file.exists(): return
        with requests.get(self.CNA_url, stream=True, timeout=120) as response:
            response.raise_for_status()
            with self.raw_file.open("wb") as handle:
                for chunk in response.iter_content(chunk_size=1_048_576):
                    handle.write(chunk)

    def _select_bins(self, df: pd.DataFrame) -> pd.Index:
        selected_indices = []
        for chrom in df["chrom"].unique():
            chrom_indices = df.index[df["chrom"] == chrom]
            selected_indices.extend(chrom_indices[:self.bins_per_chrom])
            if len(selected_indices) >= self.bins_per_chrom * 3: break# ~3 chromosomes worth of bins
        return pd.Index(selected_indices)

    def _prepare_subset(self) -> None:
        if self.counts_file.exists() and self.logratio_file.exists(): return
        df = pd.read_csv(self.raw_file, sep="\t")
        cell_columns = df.columns[3:]

        if len(cell_columns) > self.max_cells:
            cell_columns = cell_columns[:MAX_CELLS]
        subset_idx = self._select_bins(df)
        df_subset = df.loc[subset_idx].reset_index(drop=True)
        bin_diff = df_subset["chrompos"].diff()
        bin_size = int(bin_diff[bin_diff > 0].median()) or 100000
        log_ratio = df_subset[cell_columns]
        pseudo_counts = np.power(2.0, log_ratio) * SCALE_FACTOR
        pseudo_counts = np.round(pseudo_counts).clip(lower=0).astype(int)
        output = pd.concat([
            df_subset["chrom"].astype(str).rename("chromosome"),
            df_subset["abspos"].rename("start"),
            (df_subset["abspos"] + bin_size).rename("end"),
            pd.DataFrame(pseudo_counts.values, columns=cell_columns)
        ], axis=1)

        output.to_csv(self.counts_file, index=False)
        log_ratio.reset_index(drop=True).to_csv(self.logratio_file, index=False)

    def prepare_datasets(self) -> None:
        self.data_dir.mkdir(exist_ok=True)
        self._download_raw()
        self._prepare_subset()

cnv_data = CNVData()
cnv_data.prepare_datasets()
print("Finished")

