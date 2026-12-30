from __future__ import annotations

from itertools import combinations
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


RELATION_THRESHOLDS = [
    (0.03125, "Unrelated"),
    (0.08838835, "Third"),
    (0.1767767, "Second"),
    (0.3535534, "First"),
]


def classify_relationship(theta: float) -> str:
    if np.isnan(theta):
        return "NA"
    if theta < RELATION_THRESHOLDS[0][0]:
        return "Unrelated"
    if theta < RELATION_THRESHOLDS[1][0]:
        return "Third"
    if theta < RELATION_THRESHOLDS[2][0]:
        return "Second"
    if theta < RELATION_THRESHOLDS[3][0]:
        return "First"
    return "Identical/MZT"


def classify_relationship_interval(theta: float, se: float) -> str:
    if np.isnan(theta) or np.isnan(se):
        return "NA"
    upper_rel = classify_relationship(theta + 2.0 * se)
    lower_rel = classify_relationship(theta - 2.0 * se)
    if upper_rel == lower_rel:
        return upper_rel
    return f"{upper_rel}-{lower_rel}"


def _binomial_se_floor(theta: float, epmr: float, overlap_n: int) -> float:
    if overlap_n <= 0 or np.isnan(theta) or np.isnan(epmr) or epmr <= 0.0:
        return np.nan
    theta_eff = min(max(float(theta), 0.0), 0.5)
    q_bar = min(max((1.0 - theta_eff) * float(epmr), 0.0), 1.0)
    var_pmr = (q_bar * (1.0 - q_bar)) / float(overlap_n)
    return float(np.sqrt(max(var_pmr, 0.0)) / float(epmr))


def _assign_jackknife_blocks(
    chromosomes: List[str] | None,
    positions: np.ndarray | None,
    valid_mask: np.ndarray,
    block_size_bp: int = 10_000_000,
) -> Tuple[np.ndarray, int]:
    n_valid = int(np.sum(valid_mask))
    if chromosomes is None or positions is None or n_valid == 0:
        return np.arange(n_valid, dtype=np.int64), n_valid

    chrom_v = np.asarray(chromosomes, dtype=object)[valid_mask]
    pos_v = np.asarray(positions, dtype=np.int64)[valid_mask]
    bin_v = pos_v // block_size_bp

    block_keys = pd.MultiIndex.from_arrays([chrom_v, bin_v])
    block_ids, unique_blocks = pd.factorize(block_keys)
    return block_ids.astype(np.int64), len(unique_blocks)


def _valid_geno_mask(arr: np.ndarray) -> np.ndarray:
    if np.issubdtype(arr.dtype, np.integer):
        return arr >= 0
    return ~np.isnan(arr)


def _source_callrate(genotypes: np.ndarray, sample_indices: np.ndarray) -> np.ndarray:
    if sample_indices.size == 0:
        return np.zeros(genotypes.shape[0], dtype=float)
    subset = genotypes[:, sample_indices]
    return np.mean(_valid_geno_mask(subset), axis=1)


def estimate_source_freqs(
    genotypes: np.ndarray,
    sample_ids: List[str],
    populations: List[str],
    source_pops: List[str],
) -> Tuple[pd.DataFrame, Dict[str, int], Dict[str, np.ndarray]]:
    pop_arr = np.array(populations, dtype=object)
    source_sizes: Dict[str, int] = {}
    callrates: Dict[str, np.ndarray] = {}
    freq_cols: Dict[str, np.ndarray] = {}
    is_int = np.issubdtype(genotypes.dtype, np.integer)

    for pop in source_pops:
        idx = np.where(pop_arr == pop)[0]
        if idx.size == 0:
            raise ValueError(f"No samples found for source population '{pop}'")
        n_pop = int(idx.size)
        source_sizes[pop] = n_pop
        source_gt = genotypes[:, idx]
        if is_int:
            valid = source_gt >= 0
            counts = np.sum(valid, axis=1, dtype=np.int64)
            allele_sums = np.sum(np.where(valid, source_gt, 0), axis=1, dtype=np.int64)
        else:
            valid = ~np.isnan(source_gt)
            counts = np.sum(valid, axis=1, dtype=np.int64)
            allele_sums = np.nansum(source_gt, axis=1)
        callrates[pop] = counts.astype(float) / float(n_pop)
        with np.errstate(divide="ignore", invalid="ignore"):
            freq_cols[pop] = np.where(counts > 0, allele_sums.astype(float) / (2.0 * counts.astype(float)), np.nan)

    df = pd.DataFrame(freq_cols)
    return df, source_sizes, callrates


def _correction_factor(size: float, ploidy: str, avg_callrate: float) -> float:
    effective_n = max(size * avg_callrate, 1.01)
    ploidy_factor = 2.0 if str(ploidy).lower() == "diploid" else 1.0
    scale = ploidy_factor * effective_n
    if scale <= 1.0:
        return 1.0
    return scale / (scale - 1.0)


def _correction_factor_array(size: float, ploidy: str, avg_callrate: np.ndarray) -> np.ndarray:
    effective_n = np.maximum(size * avg_callrate, 1.01)
    ploidy_factor = 2.0 if str(ploidy).lower() == "diploid" else 1.0
    scale = ploidy_factor * effective_n
    return np.where(scale <= 1.0, 1.0, scale / (scale - 1.0))


def compute_median_pmr(genotypes: np.ndarray, sample_indices: List[int]) -> float:
    pmr_values = []
    gt = genotypes[:, sample_indices]
    is_int = np.issubdtype(gt.dtype, np.integer)
    for i1, i2 in combinations(range(len(sample_indices)), 2):
        g1 = gt[:, i1]
        g2 = gt[:, i2]
        overlap = (g1 >= 0) & (g2 >= 0) if is_int else (~np.isnan(g1)) & (~np.isnan(g2))
        overlap_n = int(np.sum(overlap))
        if overlap_n == 0:
            continue
        g1_o = g1[overlap]
        g2_o = g2[overlap]
        mismatches = np.zeros(overlap_n, dtype=float)
        mismatches[np.abs(g1_o - g2_o) == 2] = 1.0
        mismatches[(g1_o == 1) | (g2_o == 1)] = 0.5
        pmr_values.append(float(np.mean(mismatches)))
    
    if not pmr_values:
        raise ValueError("No overlapping SNPs found among source population pairs to compute median PMR.")
    return float(np.median(pmr_values))


def run_kinship(
    query_ids: List[str],
    sample_ids: List[str],
    query_genotypes: np.ndarray,
    query_sample_indices: List[int],
    query_snp_ids: List[str],
    source_freqs: pd.DataFrame,
    source_pops: List[str],
    q_df: pd.DataFrame,
    source_sizes: Dict[str, float],
    source_ploidies: Dict[str, str],
    source_callrates: Dict[str, np.ndarray],
    epmr_mode: str = "all",
    fixed_epmr: float | None = None,
    chromosomes: List[str] | None = None,
    positions: np.ndarray | None = None,
    calc_se: bool = True,
    block_size_bp: int = 10_000_000,
    include_relationship: bool = True,
) -> pd.DataFrame:
    source_mat = source_freqs[source_pops].to_numpy(dtype=float)
    valid_source = np.all(~np.isnan(source_mat), axis=1)

    if query_sample_indices != list(range(query_genotypes.shape[1])):
        gt = query_genotypes[valid_source][:, query_sample_indices]
    else:
        gt = query_genotypes[valid_source, :]
    is_int = np.issubdtype(gt.dtype, np.integer)

    source_mat = source_mat[valid_source, :]
    n_valid_snps = int(gt.shape[0])

    if n_valid_snps == 0:
        raise ValueError("No SNPs left after filtering for source-population frequency availability")

    q = q_df.set_index("ID").reindex(query_ids)
    if q[source_pops].isna().any().any():
        missing_ids = q[q[source_pops].isna().any(axis=1)].index.tolist()
        raise ValueError(f"Missing ancestry proportions for individuals: {', '.join(missing_ids)}")

    avg_callrates: Dict[str, float] = {}
    valid_callrates: Dict[str, np.ndarray] = {}
    pop_sizes: Dict[str, float] = {}
    pop_ploidies: Dict[str, str] = {}
    within: Dict[str, np.ndarray] = {}
    within_raw: Dict[str, np.ndarray] = {}
    between: Dict[Tuple[str, str], np.ndarray] = {}
    within_mean: Dict[str, float] = {}
    between_mean: Dict[Tuple[str, str], float] = {}

    if fixed_epmr is None:
        for p_idx, pop in enumerate(source_pops):
            pop_sizes[pop] = float(source_sizes.get(pop, 20.0))  # fallback to 20.0 if not provided
            pop_ploidies[pop] = str(source_ploidies.get(pop, "pseudohaploid"))
            if pop in source_callrates:
                cr_valid = source_callrates[pop][valid_source]
                avg_callrates[pop] = float(np.nanmean(cr_valid))
                if epmr_mode == "overlap":
                    valid_callrates[pop] = cr_valid
            else:
                avg_callrates[pop] = float(np.mean(~np.isnan(source_mat[:, p_idx])))

        for p_idx, pop in enumerate(source_pops):
            p = source_mat[:, p_idx]
            raw_w = 2.0 * p * (1.0 - p)
            if epmr_mode == "overlap" and pop in valid_callrates:
                within_raw[pop] = raw_w
            else:
                corr = _correction_factor(
                    size=pop_sizes[pop],
                    ploidy=pop_ploidies[pop],
                    avg_callrate=avg_callrates[pop],
                )
                w_arr = corr * raw_w
                within[pop] = w_arr
                within_mean[pop] = float(np.mean(w_arr))

        for a_idx, a in enumerate(source_pops):
            for b_idx, b in enumerate(source_pops):
                if a_idx == b_idx:
                    continue
                pa = source_mat[:, a_idx]
                pb = source_mat[:, b_idx]
                b_arr = pa * (1.0 - pb) + (1.0 - pa) * pb
                between[(a, b)] = b_arr
                between_mean[(a, b)] = float(np.mean(b_arr))

    del source_mat

    block_ids = np.empty(0, dtype=np.int64)
    n_blocks = 0
    n_all_j = np.empty(0, dtype=float)
    within_block: Dict[str, np.ndarray] = {}
    between_block: Dict[Tuple[str, str], np.ndarray] = {}

    if calc_se:
        block_ids, n_blocks = _assign_jackknife_blocks(
            chromosomes=chromosomes,
            positions=positions,
            valid_mask=valid_source,
            block_size_bp=block_size_bp,
        )
        if fixed_epmr is None and epmr_mode == "all":
            n_all_j = np.bincount(block_ids, minlength=n_blocks).astype(float)
            for pop in source_pops:
                within_block[pop] = np.bincount(block_ids, weights=within[pop], minlength=n_blocks)
            for key, val in between.items():
                between_block[key] = np.bincount(block_ids, weights=val, minlength=n_blocks)

    if fixed_epmr is None and epmr_mode == "all":
        within.clear()
        between.clear()

    rows = []
    sample_index = {sid: i for i, sid in enumerate(query_ids)}

    for id1, id2 in combinations(query_ids, 2):
        i1 = sample_index[id1]
        i2 = sample_index[id2]

        g1 = gt[:, i1]
        g2 = gt[:, i2]
        overlap = (g1 >= 0) & (g2 >= 0) if is_int else (~np.isnan(g1)) & (~np.isnan(g2))
        overlap_n = int(np.sum(overlap))
        if overlap_n == 0:
            row = {
                "ID1": id1,
                "ID2": id2,
                "Theta": np.nan,
                "PMR": np.nan,
                "EPMR": np.nan,
                "OverlappingSNPs": 0,
            }
            if include_relationship:
                row["Relationship"] = "NA"
            if calc_se:
                row["SE"] = np.nan
                if include_relationship:
                    row["Relationship_CI"] = "NA"
            rows.append(row)
            continue

        g1_o = g1[overlap]
        g2_o = g2[overlap]

        mismatches = np.zeros(overlap_n, dtype=float)
        mismatches[np.abs(g1_o - g2_o) == 2] = 1.0
        mismatches[(g1_o == 1) | (g2_o == 1)] = 0.5
        
        total_mm = float(np.sum(mismatches))
        pmr = total_mm / float(overlap_n)

        q1 = q.loc[id1, source_pops].to_numpy(dtype=float)
        q2 = q.loc[id2, source_pops].to_numpy(dtype=float)

        if fixed_epmr is not None:
            epmr = fixed_epmr
        elif epmr_mode == "all":
            epmr_val = 0.0
            for a_idx, a in enumerate(source_pops):
                epmr_val += float(q1[a_idx] * q2[a_idx]) * within_mean[a]
            for a_idx, a in enumerate(source_pops):
                for b_idx, b in enumerate(source_pops):
                    if a_idx == b_idx:
                        continue
                    epmr_val += float(q1[a_idx] * q2[b_idx]) * between_mean[(a, b)]
            epmr = float(epmr_val)
        else:
            epmr_val = 0.0
            for a_idx, a in enumerate(source_pops):
                q_prod = float(q1[a_idx] * q2[a_idx])
                if q_prod == 0.0:
                    continue
                if a in valid_callrates:
                    avg_cr_o = float(np.nanmean(valid_callrates[a][overlap]))
                    corr_o = _correction_factor(
                        size=pop_sizes[a],
                        ploidy=pop_ploidies[a],
                        avg_callrate=avg_cr_o,
                    )
                    epmr_val += q_prod * corr_o * float(np.mean(within_raw[a][overlap]))
                else:
                    epmr_val += q_prod * float(np.mean(within[a][overlap]))
            for a_idx, a in enumerate(source_pops):
                for b_idx, b in enumerate(source_pops):
                    if a_idx == b_idx:
                        continue
                    q_prod = float(q1[a_idx] * q2[b_idx])
                    if q_prod == 0.0:
                        continue
                    epmr_val += q_prod * float(np.mean(between[(a, b)][overlap]))
            epmr = float(epmr_val)
            
        theta = 1.0 - (pmr / epmr) if epmr > 0 else np.nan

        row = {
            "ID1": id1,
            "ID2": id2,
            "Theta": theta,
            "PMR": pmr,
            "EPMR": epmr,
            "OverlappingSNPs": overlap_n,
        }
        if include_relationship:
            row["Relationship"] = classify_relationship(theta)

        if calc_se:
            se = np.nan
            if not np.isnan(theta) and epmr > 0 and n_blocks >= 2:
                blocks_o = block_ids[overlap]
                m_j = np.bincount(blocks_o, minlength=n_blocks)
                active = (m_j > 0) & (m_j < overlap_n)
                n_act = int(np.sum(active))

                if n_act >= 2:
                    m_act = m_j[active].astype(float)
                    rem_n = float(overlap_n) - m_act
                    mm_j = np.bincount(blocks_o, weights=mismatches, minlength=n_blocks)[active]
                    pmr_minus_j = (total_mm - mm_j) / rem_n

                    if fixed_epmr is not None:
                        epmr_minus_j = np.full(n_act, fixed_epmr, dtype=float)
                    elif epmr_mode == "overlap":
                        epmr_minus_j = np.zeros(n_act, dtype=float)
                        for a_idx, a in enumerate(source_pops):
                            q_prod = float(q1[a_idx] * q2[a_idx])
                            if q_prod == 0.0:
                                continue
                            if a in valid_callrates:
                                cr_o = valid_callrates[a][overlap]
                                cr_valid_mask = ~np.isnan(cr_o)
                                if np.all(cr_valid_mask):
                                    total_cr_o = float(np.sum(cr_o))
                                    cr_j = np.bincount(blocks_o, weights=cr_o, minlength=n_blocks)[active]
                                    avg_cr_minus_j = (total_cr_o - cr_j) / rem_n
                                else:
                                    cr_clean = np.where(cr_valid_mask, cr_o, 0.0)
                                    total_cr_o = float(np.sum(cr_clean))
                                    cr_j = np.bincount(blocks_o, weights=cr_clean, minlength=n_blocks)[active]
                                    cr_cnt_total = float(np.sum(cr_valid_mask))
                                    cr_cnt_j = np.bincount(blocks_o, weights=cr_valid_mask.astype(float), minlength=n_blocks)[active]
                                    rem_cr_cnt = cr_cnt_total - cr_cnt_j
                                    avg_cr_minus_j = np.where(rem_cr_cnt > 0, (total_cr_o - cr_j) / rem_cr_cnt, avg_callrates[a])

                                corr_minus_j = _correction_factor_array(
                                    size=pop_sizes[a],
                                    ploidy=pop_ploidies[a],
                                    avg_callrate=avg_cr_minus_j,
                                )
                                w_o = within_raw[a][overlap]
                                total_w_o = float(np.sum(w_o))
                                w_j = np.bincount(blocks_o, weights=w_o, minlength=n_blocks)[active]
                                epmr_minus_j += q_prod * corr_minus_j * ((total_w_o - w_j) / rem_n)
                            else:
                                w_o = within[a][overlap]
                                total_w_o = float(np.sum(w_o))
                                w_j = np.bincount(blocks_o, weights=w_o, minlength=n_blocks)[active]
                                epmr_minus_j += q_prod * ((total_w_o - w_j) / rem_n)

                        for a_idx, a in enumerate(source_pops):
                            for b_idx, b in enumerate(source_pops):
                                if a_idx == b_idx:
                                    continue
                                q_prod = float(q1[a_idx] * q2[b_idx])
                                if q_prod == 0.0:
                                    continue
                                b_o = between[(a, b)][overlap]
                                total_b_o = float(np.sum(b_o))
                                b_j = np.bincount(blocks_o, weights=b_o, minlength=n_blocks)[active]
                                epmr_minus_j += q_prod * ((total_b_o - b_j) / rem_n)
                    else:
                        total_epmr_all = epmr * float(n_valid_snps)
                        epmr_all_j = np.zeros(n_blocks, dtype=float)
                        for a_idx, a in enumerate(source_pops):
                            epmr_all_j += (q1[a_idx] * q2[a_idx]) * within_block[a]
                        for a_idx, a in enumerate(source_pops):
                            for b_idx, b in enumerate(source_pops):
                                if a_idx == b_idx:
                                    continue
                                epmr_all_j += (q1[a_idx] * q2[b_idx]) * between_block[(a, b)]
                        rem_all_n = float(n_valid_snps) - n_all_j[active]
                        epmr_minus_j = np.where(
                            rem_all_n > 0,
                            (total_epmr_all - epmr_all_j[active]) / rem_all_n,
                            epmr,
                        )

                    if np.all(epmr_minus_j > 0):
                        theta_minus_j = 1.0 - (pmr_minus_j / epmr_minus_j)
                        h_j = float(overlap_n) / m_act
                        w_j = m_act / float(overlap_n)
                        pseudo_j = h_j * theta - (h_j - 1.0) * theta_minus_j
                        theta_jk = float(np.sum(w_j * pseudo_j))
                        var_jk = float(np.sum(((pseudo_j - theta_jk) ** 2) / (h_j - 1.0)) / float(n_act))
                        se = float(np.sqrt(max(var_jk, 0.0)))

            se_binom = _binomial_se_floor(theta=theta, epmr=epmr, overlap_n=overlap_n)
            if not np.isnan(se_binom):
                se = se_binom if np.isnan(se) else max(se, se_binom)

            row["SE"] = se
            if include_relationship:
                row["Relationship_CI"] = classify_relationship_interval(theta, se)

        rows.append(row)

    return pd.DataFrame(rows)
