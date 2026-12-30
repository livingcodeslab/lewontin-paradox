#!/usr/bin/env python3
"""Rebuild exact-pair core-masked denominators from window files.

Assembly identities, not non-unique species keys, determine the benchmark
species: the frozen GC pair is mapped through variant_classes/full.tsv to its
species label, and all window directions mapped to that explicit species by
the VGP assembly-pair table are re-compartmentalized with the two_compartment.R
rule.  This resolves the Canis lupus / Canis lupus baileyi key collision.
"""
from __future__ import annotations
import os, re, json, hashlib
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = HERE


def key_of(s):
    if pd.isna(s):
        return None
    w = [t for t in re.split(r"[ _]+", re.sub(r"[()]", "", str(s).strip().lower())) if t]
    return w[0] + "_" + w[1] if len(w) >= 2 else None


def clean_name(s):
    return re.sub(r"\s*\([^)]*\)", "", str(s)).strip().lower()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    frozen = pd.read_csv(os.path.join(OUT, "stage2_empirical_gc_89.tsv"), sep="\t")
    full = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/full.tsv"), sep="\t")
    allv = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/all.tsv"), sep="\t")
    prov_path = os.path.join(OUT, "stage2_empirical_gc_provenance.json")
    prov = json.load(open(prov_path))
    src = prov["core_denominator_audit"]["source_dir"]

    pair_species = full.groupby("pair_id").species.agg(lambda s: sorted(set(s)))
    # Map every VGP window direction to its explicit species via unordered
    # assembly pair in all.tsv (same mapping used by analysis/two_compartment.R).
    smap = allv[["asm_query", "asm_target", "species"]].drop_duplicates()
    win_files = sorted([fn for fn in os.listdir(src) if fn.endswith(".win")])
    file_species = {}
    for fn in win_files:
        a, b = fn[:-4].split("_vs_")
        m = smap[((smap.asm_query == a) & (smap.asm_target == b)) |
                 ((smap.asm_query == b) & (smap.asm_target == a))]
        sp = sorted(m.species.unique())
        if len(sp) == 1:
            file_species[fn] = sp[0]
        elif len(sp) > 1:
            raise AssertionError(("ambiguous window species", fn, sp))

    cols = ["seq", "start", "end", "aligned", "AT", "CG", "AG", "CT",
            "AC", "GT", "cpg", "cpgAT", "cpgCG"]
    directions = []
    for _, r in frozen.iterrows():
        gc_pair = str(r.gc_pair_id)
        sp = pair_species.get(gc_pair)
        if sp is None or len(sp) != 1:
            raise AssertionError(("GC pair does not map to unique species", gc_pair, sp))
        resolved_species = sp[0]
        if clean_name(resolved_species) != clean_name(r.species_label):
            raise AssertionError(("frozen label/assembly mismatch", r.species_key,
                                  r.species_label, resolved_species))
        sel = sorted([fn for fn, s0 in file_species.items()
                      if clean_name(s0) == clean_name(resolved_species)])
        if not sel:
            raise AssertionError(("no exact-species window files", resolved_species))
        for fn in sel:
            path = os.path.join(src, fn)
            w = pd.read_csv(path, sep="\t", header=None, names=cols)
            w["mm"] = w[["AT", "CG", "AG", "CT", "AC", "GT"]].sum(axis=1)
            w["dens"] = w.mm / np.maximum(1, w.aligned)
            w["ts"] = (w.AG + w.CT) / np.maximum(1, w.mm)
            d0 = w.loc[w.aligned > 10000, "dens"].median()
            if not np.isfinite(d0) or d0 == 0:
                raise AssertionError(("invalid d0", fn, d0))
            ts0 = w.loc[(w.dens <= 2 * d0) & (w.mm > 0), "ts"].median()
            if not np.isfinite(ts0):
                ts0 = 0.5
            hi = w.dens > 2 * d0
            comp = pd.Series(np.where(~hi, "core", np.where(w.ts >= ts0 - 0.05, "fringe", "junk")),
                             index=w.index).fillna("core")
            core = comp == "core"
            directions.append(dict(
                species_key=str(r.species_key), window_file=fn,
                pair_id=fn[:-4],
                aligned_total=int(w.aligned.sum()),
                aligned_core=int(w.loc[core, "aligned"].sum()),
                core_mm=int(w.loc[core, "mm"].sum()),
                pi_core=float(w.loc[core, "mm"].sum() / w.loc[core, "aligned"].sum()),
                f_core=float(w.loc[core, "aligned"].sum() / w.aligned.sum()),
                n_windows=int(len(w)), n_core_windows=int(core.sum()),
                file_bytes=int(os.path.getsize(path))))
    coredir = pd.DataFrame(directions).sort_values(["species_key", "window_file"]).reset_index(drop=True)
    if len(coredir) != 187 or coredir.species_key.nunique() != 89:
        raise AssertionError(("unexpected core direction counts", len(coredir), coredir.species_key.nunique()))

    cden_rows = []
    for k, g in coredir.groupby("species_key"):
        fr = frozen[frozen.species_key == k]
        assert len(fr) == 1
        label = str(fr.species_label.iloc[0])
        cden_rows.append(dict(
            species_key=k, species_label=label, n_core_directions=len(g),
            core_aligned_min=int(g.aligned_core.min()),
            core_aligned_max=int(g.aligned_core.max()),
            core_aligned_mean=float(g.aligned_core.mean()),
            pi_core_mean=float(g.pi_core.mean()),
            pi_core_min=float(g.pi_core.min()),
            pi_core_max=float(g.pi_core.max()),
            aligned_total_mean=float(g.aligned_total.mean()),
            f_core_mean=float(g.f_core.mean()),
            clean=clean_name(label)))
    coreden = pd.DataFrame(cden_rows).sort_values("species_key").reset_index(drop=True)
    coredir.to_csv(os.path.join(OUT, "stage2_empirical_core_directions.tsv"), sep="\t",
                   index=False, float_format="%.12g")
    coreden.to_csv(os.path.join(OUT, "stage2_empirical_core_denominators.tsv"), sep="\t",
                   index=False, float_format="%.12g")

    # Refresh provenance hashes/metadata for the exact selected files.
    hashes = {fn: sha256(os.path.join(src, fn))
              for fn in sorted(coredir.window_file.unique())}
    cda = prov.setdefault("core_denominator_audit", {})
    cda["source_dir"] = src
    cda["method"] = ("replicated two_compartment.R: per-window dens=mm/aligned, "
                     "ts=(AG+CT)/mm; d0 median dens aligned>10000; ts0 median ts "
                     "dens<=2d0 & mm>0; core=dens<=2d0; per-direction "
                     "core_aligned/core_mm/pi_core; species benchmark "
                     "pi_core/aligned/f_core = mean across directions; species "
                     "resolved from frozen GC assembly pair via "
                     "variant_classes/full.tsv and window directions matched by "
                     "explicit VGP assembly-pair species mapping")
    cda["n_species"] = int(coredir.species_key.nunique())
    cda["n_directions"] = int(len(coredir))
    cda["n_unique_window_files"] = int(coredir.window_file.nunique())
    cda["window_files_sha256"] = hashes
    cda["species_file_bytes_total"] = int(coredir.file_bytes.sum())
    # Benchmark comparison against two_compartment_1mb.tsv (same-species aggregation)
    tc = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"), sep="\t")
    tc["clean"] = tc.species.map(clean_name)
    m = coreden.merge(tc[["clean", "pi_core", "f_core", "aligned"]], on="clean", how="left")
    if m.pi_core.isna().any():
        raise AssertionError(("two_compartment match missing", m[m.pi_core.isna()].species_key.tolist()))
    cda["max_benchmark_pi_core_rel_diff"] = float(np.max(np.abs(m.pi_core_mean - m.pi_core) / m.pi_core))
    cda["max_benchmark_aligned_rel_diff"] = float(np.max(np.abs(m.aligned_total_mean - m.aligned) / m.aligned))
    cda["max_benchmark_f_core_abs_diff"] = float(np.max(np.abs(m.f_core_mean - m.f_core)))
    cda["duplicate_keys"] = sorted([str(k) for k, v in frozen.species_key.value_counts().items() if v > 1])
    cda.pop("benchmark_pi_core_outside_directional_pi_snv_range_legacy_mapping", None)
    cda["benchmark_pi_core_outside_directional_pi_snv_range_note"] = (
        "computed in empirical_audit.py with explicit assembly-species matching; "
        "the legacy 80 count from the nonunique-key join is removed")
    json.dump(prov, open(prov_path, "w"), indent=2)
    print("core rebuild:", len(coredir), "directions", len(coreden), "species;",
          "pi_core max rel diff vs two_compartment",
          cda["max_benchmark_pi_core_rel_diff"])
    ci = coreden[coreden.species_key == 'canis_lupus_baileyi'].iloc[0]
    print("canis_lupus_baileyi core:", int(ci.core_aligned_min), int(ci.core_aligned_max))


if __name__ == "__main__":
    main()
