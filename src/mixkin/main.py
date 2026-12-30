from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import pandas as pd

from .io import (
    _normalize_chrom,
    filter_dataset_chromosomes,
    read_dataset,
    read_id_file,
    read_q_file,
    read_source_freq_file,
)
from .model import estimate_source_freqs, run_kinship


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="MixKin: admixture-aware kinship estimation")

    parser.add_argument("-i", "--input", required=True, help="Input file prefix")
    parser.add_argument("-q", "--ancestry-prop", required=False, help="Ancestry proportions file (Q-matrix)")
    parser.add_argument("-t", "--target-pop", help="Target population label (required if -q is omitted)")
    parser.add_argument("-s", "--source-pop", help="Source population label (defaults to target-pop if -q is omitted)")
    parser.add_argument("-e", "--epmr", help="EPMR calculation override ('median' or float). Only valid if -q is omitted or Q-file has one source population.")
    parser.add_argument("-p", "--source-freq", help="Source frequency file")
    parser.add_argument("-o", "--out", default="mixkin.out", help="Output file name")
    parser.add_argument("-y", "--ploidy", default=None, help="Ploidy values (1, 2, or comma-separated sequence; default: 1)")
    parser.add_argument("-v", "--overlap", action="store_true", help="Calculate EPMR and finite-sample correction using only overlapping SNPs")
    parser.add_argument("-x", "--no-se", action="store_true", help="Disable block jackknife SE and CI relationship calculation")
    parser.add_argument("-b", "--block-size", type=float, default=10.0, help="Block size in Mb for block jackknife SE calculation (default: 10)")
    parser.add_argument("-a", "--autosomes", type=int, default=22, help="Number of autosomes to include by default (default: 22, keeps 1-22 / chr1-chr22)")
    parser.add_argument("-c", "--chr", help="Calculate kinship on specific chromosome(s) only (e.g., 'X', '1', 'chr1', or 'chr1,chr2')")

    parser.add_argument("-n", "--nind", help="Number of individuals for each source population (comma-separated)")
    parser.add_argument("-g", "--geno-rate", help="Average genotyping rate for each source population (comma-separated)")
    
    return parser.parse_args()


def _detect_dataset_type(prefix: str) -> str:
    has_plink = Path(f"{prefix}.bed").is_file() and Path(f"{prefix}.bim").is_file() and Path(f"{prefix}.fam").is_file()
    has_eigenstrat = Path(f"{prefix}.geno").is_file() and Path(f"{prefix}.snp").is_file() and Path(f"{prefix}.ind").is_file()
    
    if has_plink and has_eigenstrat:
        print("Both PLINK and EIGENSTRAT formats detected. Proceeding with PLINK.")
        return "plink"
    elif has_plink:
        return "plink"
    elif has_eigenstrat:
        return "eigenstrat"
    else:
        sys.exit(f"Error: Could not find valid PLINK or EIGENSTRAT files for prefix '{prefix}'")

def _is_x_chromosome(target_chr: str | None, autosomes: int) -> bool:
    if not target_chr:
        return False
    tokens = {_normalize_chrom(tok) for tok in target_chr.split(",") if tok.strip()}
    x_tokens = {"x", str(autosomes + 1)}
    return bool(tokens & x_tokens)


def check_file_exists(filepath: str | None, name: str):
    if filepath is not None:
        if not Path(filepath).is_file():
            sys.exit(f"Error: {name} file '{filepath}' does not exist.")

def print_banner():
    banner = """
======================================================================
mixKIN (v.1.2.0)
======================================================================"""
    print(banner, flush=True)

def main() -> int:
    print_banner()
    args = parse_args()
    
    if not math.isfinite(args.block_size) or args.block_size <= 0:
        sys.exit("Error: -b/--block-size must be a finite positive number (in Mb).")
    block_size_bp = int(round(args.block_size * 1_000_000))
    if block_size_bp < 1:
        sys.exit("Error: -b/--block-size is too small (must be at least 1 bp).")

    dataset_type = _detect_dataset_type(args.input)
    check_file_exists(args.source_freq, "--source-freq")
    external_freq = bool(args.source_freq)

    if args.ancestry_prop:
        check_file_exists(args.ancestry_prop, "--ancestry-prop")
        q_df, source_pops = read_q_file(args.ancestry_prop)
        query_ids_from_q = q_df["ID"].tolist()
        keep_ids = set(query_ids_from_q)
        need_source_samples = (not external_freq) or bool(args.epmr and args.epmr.lower() == "median")
        keep_pops = set(source_pops) if need_source_samples else set()
    else:
        if not args.target_pop:
            sys.exit("Error: -t/--target-pop is required when -q/--ancestry-prop is omitted.")
        source_pop = args.source_pop if args.source_pop else args.target_pop
        source_pops = [source_pop]
        keep_ids = set()
        need_source_samples = (not external_freq) or bool(args.epmr and args.epmr.lower() == "median")
        keep_pops = {args.target_pop, source_pop} if need_source_samples else {args.target_pop}

    if args.epmr and (args.ancestry_prop and len(source_pops) > 1):
        sys.exit("Error: -e/--epmr can only be used when -q is omitted or Q-file contains exactly one source population.")

    is_x_chr = _is_x_chromosome(args.chr, args.autosomes)

    try:
        ds = read_dataset(
            args.input,
            dataset_type,
            autosomes=args.autosomes,
            target_chr=args.chr,
            keep_sample_ids=keep_ids,
            keep_populations=keep_pops,
            load_snp_ids=external_freq,
        )
    except ValueError as exc:
        sys.exit(f"Error: {exc}")

    if not args.ancestry_prop:
        query_ids_from_q = [sid for sid, pop in zip(ds.sample_ids, ds.populations) if pop == args.target_pop]
        if not query_ids_from_q:
            sys.exit(f"Error: No individuals found for target population '{args.target_pop}'")
        q_df = pd.DataFrame({"ID": query_ids_from_q, source_pops[0]: 1.0})

    if args.ploidy is None:
        if not args.epmr:
            print(
                "Warning: -y/--ploidy not specified; defaulting to pseudohaploid (1). "
                "Use -y 2 for diploid source references."
            )
        ploidy_arg = "1"
    else:
        ploidy_arg = args.ploidy.strip()
    ploidy_map = {}
    if ploidy_arg == "1":
        for p in source_pops: ploidy_map[p] = "pseudohaploid"
    elif ploidy_arg == "2":
        for p in source_pops: ploidy_map[p] = "diploid"
    else:
        parts = [p.strip() for p in ploidy_arg.split(",")]
        if len(parts) != len(source_pops):
            sys.exit(f"Error: Number of ploidy values ({len(parts)}) does not match number of source populations ({len(source_pops)}).")
        for pop, p_val in zip(source_pops, parts):
            if p_val == "1":
                ploidy_map[pop] = "pseudohaploid"
            elif p_val == "2":
                ploidy_map[pop] = "diploid"
            else:
                sys.exit(f"Error: Invalid ploidy value '{p_val}'. Must be 1 or 2.")

    if is_x_chr:
        print(
            "Note: X-chromosome analysis detected. Relationship and Relationship_CI columns "
            "will be omitted because expected X-chromosome kinship coefficients depend on sex."
        )
        if not args.epmr and any(p == "diploid" for p in ploidy_map.values()):
            print(
                "Warning: Diploid ploidy (-y 2) is set for X-chromosome analysis. Because hemizygous males "
                "carry only one X chromosome, treating male reference samples as diploid can overestimate "
                "the effective allele count and slightly underestimate the finite-sample correction factor "
                "(especially for small mixed-sex reference panels)."
            )

    manual_source_sizes = {}
    if args.nind or args.geno_rate:
        if not (args.nind and args.geno_rate):
            sys.exit("Error: Both -n/--nind and -g/--geno-rate must be provided together.")
        
        nind_parts = [p.strip() for p in args.nind.split(",")]
        geno_parts = [p.strip() for p in args.geno_rate.split(",")]
        if len(nind_parts) != len(source_pops):
            sys.exit(f"Error: Number of --nind values ({len(nind_parts)}) does not match source populations ({len(source_pops)}).")
        if len(geno_parts) != len(source_pops):
            sys.exit(f"Error: Number of --geno-rate values ({len(geno_parts)}) does not match source populations ({len(source_pops)}).")
        for pop, n_str, g_str in zip(source_pops, nind_parts, geno_parts):
            manual_source_sizes[pop] = float(n_str) * float(g_str)
    elif external_freq:
        sys.exit("Error: -n/--nind and -g/--geno-rate are required when using an external frequency file.")

    fixed_epmr = None
    if args.epmr:
        if args.epmr.lower() == "median":
            source_idx = [i for i, pop in enumerate(ds.populations) if pop == source_pops[0]]
            if len(source_idx) < 2:
                sys.exit(f"Error: Source population '{source_pops[0]}' has fewer than 2 individuals. Cannot compute median EPMR.")
            from .model import compute_median_pmr
            try:
                fixed_epmr = compute_median_pmr(ds.genotypes, source_idx)
            except ValueError as exc:
                sys.exit(f"Error: {exc}")
        else:
            try:
                fixed_epmr = float(args.epmr)
            except ValueError:
                sys.exit("Error: -e/--epmr must be 'median' or a numeric float value.")

    query_ids_from_q = q_df["ID"].tolist()
    ds_sample_ids_set = set(ds.sample_ids)
    query_ids = [sid for sid in query_ids_from_q if sid in ds_sample_ids_set]
    missing_query_ids = sorted(set(query_ids_from_q) - ds_sample_ids_set)
    if missing_query_ids:
        print(f"Warning: The following individuals from Q-file were not found in the dataset: {', '.join(missing_query_ids)}")

    if not query_ids:
        sys.exit("Error: No individuals found in dataset to analyze.")
    if len(query_ids) < 2:
        sys.exit("Error: At least two individuals are required to calculate kinship.")

    query_idx = [ds.sample_ids.index(x) for x in query_ids]

    if not external_freq:
        missing_pops = [p for p in source_pops if p not in ds.populations]
        if missing_pops:
            sys.exit(f"Error: Source populations not found in the dataset: {', '.join(missing_pops)}")

        try:
            source_freqs, source_sizes, source_callrates = estimate_source_freqs(
                genotypes=ds.genotypes,
                sample_ids=ds.sample_ids,
                populations=ds.populations,
                source_pops=source_pops,
            )
        except ValueError as exc:
            sys.exit(f"Error: {exc}")

        if manual_source_sizes:
            print("Warning: -n/--nind and -g/--geno-rate were provided but will be ignored. Since allele frequencies are estimated internally from the dataset, sizes are automatically estimated as well.")

        source_freqs = source_freqs[source_pops]

    else:
        try:
            source_freq_df = read_source_freq_file(args.source_freq, source_pops)
        except ValueError as exc:
            sys.exit(f"Error: {exc}")
        source_freqs = source_freq_df.set_index("ID").reindex(ds.snp_ids)[source_pops].reset_index(drop=True)
        del source_freq_df
        source_sizes = manual_source_sizes
        source_callrates = {}
        
    epmr_mode = "overlap" if args.overlap else "all"

    query_genotypes = ds.genotypes[:, query_idx]
    ds.genotypes = query_genotypes
    compact_query_idx = list(range(len(query_ids)))

    try:
        results = run_kinship(
            query_ids=query_ids,
            sample_ids=query_ids,
            query_genotypes=query_genotypes,
            query_sample_indices=compact_query_idx,
            query_snp_ids=ds.snp_ids,
            source_freqs=source_freqs,
            source_pops=source_pops,
            q_df=q_df,
            source_sizes=source_sizes,
            source_ploidies=ploidy_map,
            source_callrates=source_callrates,
            epmr_mode=epmr_mode,
            fixed_epmr=fixed_epmr,
            chromosomes=ds.chromosomes,
            positions=ds.positions,
            calc_se=not args.no_se,
            block_size_bp=block_size_bp,
            include_relationship=not is_x_chr,
        )
    except ValueError as exc:
        sys.exit(f"Error: {exc}")

    out_path = Path(args.out)
    results.to_csv(out_path, sep="\t", index=False)
    print(f"mixKIN finished. Wrote {len(results)} pairs to {out_path}")
    return 0
