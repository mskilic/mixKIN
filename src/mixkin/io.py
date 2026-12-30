from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd


@dataclass
class DatasetData:
    sample_ids: List[str]
    populations: List[str]
    snp_ids: List[str]
    genotypes: np.ndarray
    chromosomes: Optional[List[str]] = None
    positions: Optional[np.ndarray] = None


def _normalize_chrom(c: str) -> str:
    s = str(c).strip().lower()
    if s.startswith("chr"):
        s = s[3:]
    return s


def _compute_chrom_keep_mask(
    chromosomes: List[str],
    autosomes: int = 22,
    target_chr: Optional[str] = None,
) -> np.ndarray:
    norm_chroms = [_normalize_chrom(c) for c in chromosomes]

    if target_chr:
        allowed = {_normalize_chrom(tok) for tok in target_chr.split(",") if tok.strip()}
        keep_mask = np.array([c in allowed for c in norm_chroms], dtype=bool)
        if not np.any(keep_mask) and autosomes >= 1:
            x_num = str(autosomes + 1)
            y_num = str(autosomes + 2)
            fallback = set(allowed)
            if "x" in allowed or x_num in allowed:
                fallback.update({"x", x_num})
            if "y" in allowed or y_num in allowed:
                fallback.update({"y", y_num})
            keep_mask = np.array([c in fallback for c in norm_chroms], dtype=bool)
        if not np.any(keep_mask):
            raise ValueError(f"No SNPs found matching chromosome filter: '{target_chr}'")
    else:
        if autosomes < 1:
            raise ValueError("--autosomes must be a positive integer")
        allowed = {str(i) for i in range(1, autosomes + 1)}
        keep_mask = np.array([c in allowed for c in norm_chroms], dtype=bool)
        if not np.any(keep_mask):
            raise ValueError(f"No SNPs found on autosomes 1-{autosomes} (or chr1-chr{autosomes})")

    return keep_mask


def _read_eigenstrat(
    prefix: str,
    autosomes: Optional[int] = None,
    target_chr: Optional[str] = None,
    keep_sample_ids: Optional[set[str]] = None,
    keep_populations: Optional[set[str]] = None,
    load_snp_ids: bool = True,
) -> DatasetData:
    ind_path = Path(f"{prefix}.ind")
    snp_path = Path(f"{prefix}.snp")
    geno_path = Path(f"{prefix}.geno")

    ind_df = pd.read_csv(ind_path, sep=r"\s+", header=None, names=["id", "sex", "pop"], dtype=str)
    all_sample_ids = ind_df["id"].tolist()
    all_populations = ind_df["pop"].tolist()
    del ind_df

    if load_snp_ids:
        snp_df = pd.read_csv(
            snp_path,
            sep=r"\s+",
            header=None,
            usecols=[0, 1, 3],
            names=["snp", "chr", "pos"],
            dtype={"snp": str, "chr": str},
        )
        all_snp_ids = snp_df["snp"].tolist()
    else:
        snp_df = pd.read_csv(
            snp_path,
            sep=r"\s+",
            header=None,
            usecols=[1, 3],
            names=["chr", "pos"],
            dtype={"chr": str},
        )
        all_snp_ids = []

    all_chromosomes = snp_df["chr"].tolist()
    all_positions = pd.to_numeric(snp_df["pos"], errors="coerce").fillna(0).to_numpy(dtype=np.int64)
    del snp_df

    n_ind_total = len(all_sample_ids)
    n_snp_total = len(all_chromosomes)

    if autosomes is not None or target_chr is not None:
        snp_mask = _compute_chrom_keep_mask(
            all_chromosomes,
            autosomes=22 if autosomes is None else autosomes,
            target_chr=target_chr,
        )
    else:
        snp_mask = np.ones(n_snp_total, dtype=bool)

    if keep_sample_ids is not None or keep_populations is not None:
        ids_set = keep_sample_ids or set()
        pops_set = keep_populations or set()
        sample_idx = np.array(
            [
                i
                for i, (sid, pop) in enumerate(zip(all_sample_ids, all_populations))
                if sid in ids_set or pop in pops_set
            ],
            dtype=np.int64,
        )
    else:
        sample_idx = np.arange(n_ind_total, dtype=np.int64)

    subset_samples = sample_idx.size < n_ind_total
    sample_ids = [all_sample_ids[i] for i in sample_idx] if subset_samples else all_sample_ids
    populations = [all_populations[i] for i in sample_idx] if subset_samples else all_populations

    subset_snps = not bool(np.all(snp_mask))
    if load_snp_ids:
        snp_ids = [s for s, k in zip(all_snp_ids, snp_mask) if k] if subset_snps else all_snp_ids
    else:
        snp_ids = []
    chromosomes = [c for c, k in zip(all_chromosomes, snp_mask) if k] if subset_snps else all_chromosomes
    positions = all_positions[snp_mask] if subset_snps else all_positions
    del all_snp_ids, all_chromosomes, all_positions

    n_ind_kept = len(sample_ids)
    n_snp_kept = len(chromosomes)

    with open(geno_path, "rb") as handle:
        head_bytes = handle.read(100)

    head_str = head_bytes.split(b"\x00")[0].decode("ascii", errors="ignore").strip()
    head_parts = head_str.split()

    if head_parts and head_parts[0] == "TGENO":
        raise ValueError(
            "Transposed binary EIGENSTRAT (TGENO) format is not supported. "
            "Please convert to standard EIGENSTRAT, binary ANCESTRYMAP, or PLINK format."
        )

    genotypes = np.empty((n_snp_kept, n_ind_kept), dtype=np.int8)
    if n_ind_kept == 0 or n_snp_kept == 0:
        return DatasetData(
            sample_ids=sample_ids,
            populations=populations,
            snp_ids=snp_ids,
            genotypes=genotypes,
            chromosomes=chromosomes,
            positions=positions,
        )

    if len(head_parts) >= 3 and head_parts[0] == "GENO":
        hdr_n_ind = int(head_parts[1])
        hdr_n_snp = int(head_parts[2])
        if hdr_n_ind != n_ind_total:
            raise ValueError(
                f"Binary ANCESTRYMAP header individual count ({hdr_n_ind}) does not match .ind file ({n_ind_total})"
            )
        if hdr_n_snp != n_snp_total:
            raise ValueError(
                f"Binary ANCESTRYMAP header SNP count ({hdr_n_snp}) does not match .snp file ({n_snp_total})"
            )

        row_len = max(48, (n_ind_total + 3) // 4)
        bytes_needed = (n_ind_total + 3) // 4
        lut = np.array([2, 1, 0, -1], dtype=np.int8)
        chunk_size = 50_000
        out_pos = 0

        with open(geno_path, "rb") as handle:
            handle.seek(row_len)
            for start_snp in range(0, n_snp_total, chunk_size):
                cur_n = min(chunk_size, n_snp_total - start_snp)
                raw_bytes = handle.read(cur_n * row_len)
                if len(raw_bytes) < cur_n * row_len:
                    raise ValueError(
                        f"Binary ANCESTRYMAP file truncated: expected {cur_n * row_len} data bytes, got {len(raw_bytes)}"
                    )
                chunk_mask = snp_mask[start_snp : start_snp + cur_n]
                n_chunk_kept = int(np.sum(chunk_mask))
                if n_chunk_kept == 0:
                    continue
                raw = np.frombuffer(raw_bytes, dtype=np.uint8).reshape(cur_n, row_len)
                if not np.all(chunk_mask):
                    raw = raw[chunk_mask, :bytes_needed]
                else:
                    raw = raw[:, :bytes_needed]
                unpacked = np.unpackbits(raw, axis=1)[:, : (2 * n_ind_total)]
                geno_code = (2 * unpacked[:, ::2] + unpacked[:, 1::2]).astype(np.uint8)
                if subset_samples:
                    geno_code = geno_code[:, sample_idx]
                genotypes[out_pos : out_pos + n_chunk_kept, :] = lut[geno_code]
                out_pos += n_chunk_kept
    else:
        ascii_lut = np.full(256, -1, dtype=np.int8)
        ascii_lut[ord("0")] = 2
        ascii_lut[ord("1")] = 1
        ascii_lut[ord("2")] = 0
        ascii_lut[ord("9")] = -1

        snp_idx = 0
        out_pos = 0
        with open(geno_path, "rb") as handle:
            for line in handle:
                row = line.strip()
                if not row:
                    continue
                if len(row) != n_ind_total:
                    raise ValueError(f"EIGENSTRAT row length mismatch: expected {n_ind_total}, got {len(row)}")
                if snp_idx < n_snp_total and snp_mask[snp_idx]:
                    arr = np.frombuffer(row, dtype=np.uint8)
                    if subset_samples:
                        arr = arr[sample_idx]
                    genotypes[out_pos, :] = ascii_lut[arr]
                    out_pos += 1
                snp_idx += 1

        if snp_idx != n_snp_total:
            raise ValueError(
                f"EIGENSTRAT SNP count mismatch: .snp has {n_snp_total} SNPs, .geno has {snp_idx} rows"
            )

    return DatasetData(
        sample_ids=sample_ids,
        populations=populations,
        snp_ids=snp_ids,
        genotypes=genotypes,
        chromosomes=chromosomes,
        positions=positions,
    )


def _read_plink(
    prefix: str,
    autosomes: Optional[int] = None,
    target_chr: Optional[str] = None,
    keep_sample_ids: Optional[set[str]] = None,
    keep_populations: Optional[set[str]] = None,
    load_snp_ids: bool = True,
) -> DatasetData:
    bed = Path(f"{prefix}.bed")
    bim = Path(f"{prefix}.bim")
    fam = Path(f"{prefix}.fam")

    fam_df = pd.read_csv(fam, sep=r"\s+", header=None, usecols=[0, 1], names=["pop", "iid"], dtype=str)
    all_populations = fam_df["pop"].tolist()
    all_sample_ids = fam_df["iid"].tolist()
    del fam_df

    if load_snp_ids:
        bim_df = pd.read_csv(
            bim,
            sep=r"\s+",
            header=None,
            usecols=[0, 1, 3],
            names=["chr", "snp", "pos"],
            dtype={"chr": str, "snp": str},
        )
        all_snp_ids = bim_df["snp"].tolist()
    else:
        bim_df = pd.read_csv(
            bim,
            sep=r"\s+",
            header=None,
            usecols=[0, 3],
            names=["chr", "pos"],
            dtype={"chr": str},
        )
        all_snp_ids = []

    all_chromosomes = bim_df["chr"].tolist()
    all_positions = pd.to_numeric(bim_df["pos"], errors="coerce").fillna(0).to_numpy(dtype=np.int64)
    del bim_df

    n_ind_total = len(all_sample_ids)
    n_snp_total = len(all_chromosomes)

    if autosomes is not None or target_chr is not None:
        snp_mask = _compute_chrom_keep_mask(
            all_chromosomes,
            autosomes=22 if autosomes is None else autosomes,
            target_chr=target_chr,
        )
    else:
        snp_mask = np.ones(n_snp_total, dtype=bool)

    if keep_sample_ids is not None or keep_populations is not None:
        ids_set = keep_sample_ids or set()
        pops_set = keep_populations or set()
        sample_idx = np.array(
            [
                i
                for i, (sid, pop) in enumerate(zip(all_sample_ids, all_populations))
                if sid in ids_set or pop in pops_set
            ],
            dtype=np.int64,
        )
    else:
        sample_idx = np.arange(n_ind_total, dtype=np.int64)

    subset_samples = sample_idx.size < n_ind_total
    sample_ids = [all_sample_ids[i] for i in sample_idx] if subset_samples else all_sample_ids
    populations = [all_populations[i] for i in sample_idx] if subset_samples else all_populations

    subset_snps = not bool(np.all(snp_mask))
    if load_snp_ids:
        snp_ids = [s for s, k in zip(all_snp_ids, snp_mask) if k] if subset_snps else all_snp_ids
    else:
        snp_ids = []
    chromosomes = [c for c, k in zip(all_chromosomes, snp_mask) if k] if subset_snps else all_chromosomes
    positions = all_positions[snp_mask] if subset_snps else all_positions
    del all_snp_ids, all_chromosomes, all_positions

    n_ind_kept = len(sample_ids)
    n_snp_kept = len(chromosomes)
    bytes_per_snp = (n_ind_total + 3) // 4
    lut = np.array([0, -1, 1, 2], dtype=np.int8)
    genotypes = np.empty((n_snp_kept, n_ind_kept), dtype=np.int8)
    if n_ind_kept == 0 or n_snp_kept == 0:
        return DatasetData(
            sample_ids=sample_ids,
            populations=populations,
            snp_ids=snp_ids,
            genotypes=genotypes,
            chromosomes=chromosomes,
            positions=positions,
        )
    chunk_size = 50_000
    out_pos = 0

    with open(bed, "rb") as handle:
        magic = handle.read(3)
        if len(magic) < 3 or magic[0] != 0x6C or magic[1] != 0x1B or magic[2] != 0x01:
            raise ValueError(f"Invalid or unsupported PLINK .bed file: {bed}")

        for start_snp in range(0, n_snp_total, chunk_size):
            cur_n = min(chunk_size, n_snp_total - start_snp)
            raw_bytes = handle.read(cur_n * bytes_per_snp)
            if len(raw_bytes) < cur_n * bytes_per_snp:
                raise ValueError(
                    f"PLINK .bed file truncated: expected {cur_n * bytes_per_snp} chunk bytes, got {len(raw_bytes)}"
                )
            chunk_mask = snp_mask[start_snp : start_snp + cur_n]
            n_chunk_kept = int(np.sum(chunk_mask))
            if n_chunk_kept == 0:
                continue
            raw = np.frombuffer(raw_bytes, dtype=np.uint8).reshape(cur_n, bytes_per_snp)
            if not np.all(chunk_mask):
                raw = raw[chunk_mask, :]
            geno_code = np.empty((n_chunk_kept, bytes_per_snp * 4), dtype=np.uint8)
            for i in range(4):
                geno_code[:, i::4] = (raw >> (2 * i)) & 0b11
            if subset_samples:
                geno_code_sub = geno_code[:, sample_idx]
            else:
                geno_code_sub = geno_code[:, :n_ind_total]
            genotypes[out_pos : out_pos + n_chunk_kept, :] = lut[geno_code_sub]
            out_pos += n_chunk_kept

    return DatasetData(
        sample_ids=sample_ids,
        populations=populations,
        snp_ids=snp_ids,
        genotypes=genotypes,
        chromosomes=chromosomes,
        positions=positions,
    )


def read_dataset(
    prefix: str,
    dataset_type: str,
    autosomes: Optional[int] = None,
    target_chr: Optional[str] = None,
    keep_sample_ids: Optional[set[str]] = None,
    keep_populations: Optional[set[str]] = None,
    load_snp_ids: bool = True,
) -> DatasetData:
    if dataset_type == "eigenstrat":
        return _read_eigenstrat(
            prefix,
            autosomes=autosomes,
            target_chr=target_chr,
            keep_sample_ids=keep_sample_ids,
            keep_populations=keep_populations,
            load_snp_ids=load_snp_ids,
        )
    if dataset_type == "plink":
        return _read_plink(
            prefix,
            autosomes=autosomes,
            target_chr=target_chr,
            keep_sample_ids=keep_sample_ids,
            keep_populations=keep_populations,
            load_snp_ids=load_snp_ids,
        )
    raise ValueError(f"Unsupported dataset type: {dataset_type}")


def filter_dataset_chromosomes(
    ds: DatasetData,
    autosomes: int = 22,
    target_chr: Optional[str] = None,
) -> DatasetData:
    if ds.chromosomes is None:
        return ds

    keep_mask = _compute_chrom_keep_mask(ds.chromosomes, autosomes=autosomes, target_chr=target_chr)

    if np.all(keep_mask):
        return ds

    snp_ids = [s for s, k in zip(ds.snp_ids, keep_mask) if k]
    chromosomes = [c for c, k in zip(ds.chromosomes, keep_mask) if k]
    positions = ds.positions[keep_mask] if ds.positions is not None else None
    genotypes = ds.genotypes[keep_mask, :]

    return DatasetData(
        sample_ids=ds.sample_ids,
        populations=ds.populations,
        snp_ids=snp_ids,
        genotypes=genotypes,
        chromosomes=chromosomes,
        positions=positions,
    )


def read_id_file(path: Optional[str]) -> Optional[List[str]]:
    if not path:
        return None
    values = pd.read_csv(path, header=None).iloc[:, 0].astype(str).tolist()
    return [v for v in values if v]


def read_q_file(path: str) -> tuple[pd.DataFrame, list[str]]:
    q = pd.read_csv(path, sep=None, engine="python")
    
    col_names = list(q.columns)
    id_col = col_names[0]
    rename = {id_col: "ID"}
    q = q.rename(columns=rename)
    
    source_pops = list(q.columns)[1:]

    q["ID"] = q["ID"].astype(str)
    raw_vals = q[source_pops].apply(pd.to_numeric, errors="coerce").fillna(0.0)

    out_of_bounds = (raw_vals < 0.0) | (raw_vals > 1.0)
    if out_of_bounds.any().any():
        num_oob = int(out_of_bounds.any(axis=1).sum())
        print(f"Warning: Found {num_oob} individual(s) with ancestry proportions outside [0, 1]. Values have been clipped to [0, 1].")

    clipped_vals = raw_vals.clip(0.0, 1.0)
    totals = clipped_vals.sum(axis=1)

    not_sum_one = ~np.isclose(totals, 1.0, atol=1e-3)
    if not_sum_one.any():
        num_not_one = int(not_sum_one.sum())
        print(f"Warning: Found {num_not_one} individual(s) whose ancestry proportions do not sum to 1. Proportions have been normalized to sum to 1.")

    valid = totals > 0
    clipped_vals.loc[valid] = clipped_vals.loc[valid].div(totals[valid], axis=0)
    q[source_pops] = clipped_vals
    return q, source_pops


def read_source_freq_file(path: str, source_pops: List[str]) -> pd.DataFrame:
    with open(path, "r", encoding="utf-8") as handle:
        first_line = handle.readline().strip()

    if "," in first_line:
        sep = ","
        header_cols = [c.strip() for c in first_line.split(",")]
    else:
        sep = r"\s+"
        header_cols = first_line.split()

    if not header_cols:
        raise ValueError(f"Source frequency file '{path}' is empty")

    id_col = "ID" if "ID" in header_cols else header_cols[0]
    missing = [p for p in source_pops if p not in header_cols]
    if missing:
        raise ValueError(f"Source frequency file is missing columns: {', '.join(missing)}")

    usecols = [id_col, *source_pops]
    df = pd.read_csv(path, sep=sep, usecols=usecols, dtype={id_col: str})
    if id_col != "ID":
        df = df.rename(columns={id_col: "ID"})

    df = df[["ID", *source_pops]]
    for pop in source_pops:
        df[pop] = pd.to_numeric(df[pop], errors="coerce")
    return df


