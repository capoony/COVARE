#!/usr/bin/env python3
"""Build exact HaplotypePCA allele-frequency and metadata inputs from SLiM outputs.

HaplotypePCA README input contract:
  AF matrix:  CHROM  POS  [SNP_ID]  Sample1  Sample2 ...
  Metadata:   Sample  Generation  Treatment  Replicate

For each unique (K, Ne, s, r, starting AF, regime) condition this writes:
  *.AF.tsv        exact HaplotypePCA SNP x sample matrix
  *.metadata.tsv  matching metadata, one row per sample
  *.truth.tsv     simulation-only trajectory ground truth

The SLiM script freezes the generation-0 marker panel. Lost loci therefore
remain AF=0 and fixed loci AF=1, so no biological event is converted to NA.
"""
from __future__ import annotations
import argparse
import re
from pathlib import Path
import pandas as pd

PAT = re.compile(
    r"^haplotypes_K(?P<K>\d+)_Ne(?P<Ne>[^_]+)_s(?P<s>[^_]+)_r(?P<r>[^_]+)_af(?P<af>[^_]+)_"
    r"(?P<regime>[^_]+)_rep(?P<rep>\d+)_generation_(?P<gen>\d+)\.txt$"
)
TRUTH_PAT = re.compile(
    r"^haplotypes_K(?P<K>\d+)_Ne(?P<Ne>[^_]+)_s(?P<s>[^_]+)_r(?P<r>[^_]+)_af(?P<af>[^_]+)_"
    r"(?P<regime>[^_]+)_rep(?P<rep>\d+)_generation_(?P<gen>\d+)_trajectory_groundtruth\.txt$"
)
KEYCOLS = ["CHROM", "POS", "SNP_ID"]


def cond_key(d):
    return (d["K"], d["Ne"], d["s"], d["r"], d["af"], d["regime"])


def cond_label(key):
    K, Ne, s, r, af, regime = key
    return f"K{K}_Ne{Ne}_s{s}_r{r}_af{af}_{regime}"


def sample_name(d):
    return (
        f"haplotypes_K{d['K']}_Ne{d['Ne']}_s{d['s']}_r{d['r']}_af{d['af']}_"
        f"{d['regime']}_rep{d['rep']}_generation_{d['gen']}"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, help="directory containing SLiM outputs")
    ap.add_argument("--outdir", type=Path, default=None)
    args = ap.parse_args()
    indir = args.results
    outdir = args.outdir or indir / "HaplotypePCA_input"
    outdir.mkdir(parents=True, exist_ok=True)

    groups = {}
    for f in sorted(indir.glob("haplotypes_K*_generation_*.txt")):
        m = PAT.match(f.name)
        if m:
            d = m.groupdict()
            groups.setdefault(cond_key(d), []).append((f, d))

    if not groups:
        raise SystemExit(f"No SLiM AF files found in {indir}")

    for key, items in sorted(groups.items()):
        label = cond_label(key)
        base_index = None
        matrix = None
        metadata = []

        items.sort(key=lambda x: (int(x[1]["rep"]), int(x[1]["gen"])))
        for f, d in items:
            x = pd.read_csv(f, sep="\t")
            if list(x.columns[:3]) != KEYCOLS or x.shape[1] != 4:
                raise ValueError(
                    f"Unexpected AF layout in {f}. Expected CHROM POS SNP_ID <sample>; "
                    f"got {list(x.columns)}"
                )
            sample = x.columns[3]
            expected_sample = sample_name(d)
            if sample != expected_sample:
                raise ValueError(f"Sample-name mismatch in {f}: {sample} != {expected_sample}")
            if not pd.api.types.is_numeric_dtype(x.iloc[:, 3]):
                raise ValueError(f"Non-numeric AF column in {f}")
            if ((x.iloc[:, 3] < 0) | (x.iloc[:, 3] > 1)).any():
                raise ValueError(f"AF outside [0,1] in {f}")
            if x.duplicated(KEYCOLS).any():
                dup = x.loc[x.duplicated(KEYCOLS, keep=False), KEYCOLS].head()
                raise ValueError(f"Duplicate CHROM/POS/SNP_ID rows in {f}:\n{dup}")

            idx = pd.MultiIndex.from_frame(x[KEYCOLS])
            if matrix is None:
                matrix = x[KEYCOLS].copy()
                base_index = idx
            elif not idx.equals(base_index):
                missing = len(base_index.difference(idx))
                extra = len(idx.difference(base_index))
                raise ValueError(
                    f"Locus panel differs in {f} (missing={missing}, extra={extra}). "
                    "Generation-0 marker panel must remain frozen."
                )

            matrix[sample] = x.iloc[:, 3].astype(float).to_numpy()
            metadata.append({
                # The first four columns are exactly the README minimum.
                "Sample": sample,
                "Generation": int(d["gen"]),
                "Treatment": d["regime"],
                "Replicate": int(d["rep"]),
                # Additional columns are harmless and useful for validation.
                "K": int(d["K"]),
                "Ne": int(float(d["Ne"])),
                "SelectionCoeff": float(d["s"]),
                "RecombRate": float(d["r"]),
                "StartAF": float(d["af"]),
                "Condition": label,
            })

        # HaplotypePCA can use SNP_ID to disambiguate rows sharing a position.
        matrix = matrix.sort_values(["CHROM", "POS", "SNP_ID"], kind="stable").reset_index(drop=True)
        md = pd.DataFrame(metadata)
        if list(matrix.columns[3:]) != list(md["Sample"]):
            raise AssertionError("Metadata order does not match AF sample-column order")

        af_path = outdir / f"{label}.AF.tsv"
        md_path = outdir / f"{label}.metadata.tsv"
        matrix.to_csv(af_path, sep="\t", index=False)
        md.to_csv(md_path, sep="\t", index=False)

        truth_rows = []
        truth_glob = (
            f"haplotypes_K{key[0]}_Ne{key[1]}_s{key[2]}_r{key[3]}_af{key[4]}_{key[5]}_"
            "rep*_generation_*_trajectory_groundtruth.txt"
        )
        for tf in sorted(indir.glob(truth_glob)):
            tm = TRUTH_PAT.match(tf.name)
            if not tm:
                continue
            td = tm.groupdict()
            t = pd.read_csv(tf, sep="\t")
            if t.empty:
                continue
            truth_rows.append({
                "Sample": sample_name(td),
                "Replicate": int(td["rep"]),
                "Generation": int(td["gen"]),
                "K_initial": int(td["K"]),
                "K_eff_true": float(t["K_EFF"].iloc[0]),
                "SelectedAF": float(t["TOTAL_SELECTED_AF"].iloc[0]),
                "N_trajectories_alive": int((t["AF"] > 0).sum()),
            })
        if truth_rows:
            truth = pd.DataFrame(truth_rows).sort_values(["Replicate", "Generation"])
            truth.to_csv(outdir / f"{label}.truth.tsv", sep="\t", index=False)

        print(f"{label}: {matrix.shape[0]} SNP rows x {len(md)} samples")
        print(f"  HaplotypePCA AF:       {af_path}")
        print(f"  HaplotypePCA metadata: {md_path}")
        print(f"  AF header: CHROM POS SNP_ID <samples...>")


if __name__ == "__main__":
    main()
