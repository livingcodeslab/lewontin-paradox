# Vendored alignment-source record

Retrieved 2026-12-14 from
<https://github.com/unavailable-2374/VGP-alignment/tree/main/pri_alt_same_sample>.

The files here are copies of the upstream record and are the
authoritative description of how the source alignment wave was produced.
Trailing whitespace was stripped from `scripts/sweepga_help.txt` only, to
satisfy `git diff --check`; no other content changed.
`README.upstream.md` is the upstream README, renamed only to avoid
colliding with this repository's own README.

| file | content |
|---|---|
| `README.upstream.md` | upstream description of pairing, FastGA alignment and SweepGA filtering |
| `pairs.tsv` | one row per canonical alignment file (1,056 rows) |
| `sibling_assemblies.tsv` | every sibling assembly examined, with keep/reason |
| `scripts/` | selection and alignment scripts as run upstream |

Checksums of the vendored copies:

```
02b2c9347f6fbf49862f0cb4608596f21c3603e3527d884e192411b43266399d  README.upstream.md
a7f64e886484d931a16f6be82d4af1d08fcb3e22229fa3528e5cf126c1d021b8  pairs.tsv
2f21b193ddc1e671c8dec2887e068f8b59ef55522b72dadb18730feb5889fe0e  sibling_assemblies.tsv
efe5068ea6c29ee4d2c16011bd0fd1ba2fa49bd1203a8c0d114bcd6844384faf  scripts/fastga_index.sh
01b5d3dc4f615fa1a7661e4d729f22eeb5104b157fd7a757451840a49b167c47  scripts/fastga_pair.sh
f3ce0dfe75a42ea62d17a6d3aef4bd77bd38871907b92be63aead951ff339265  scripts/find_alt_haplotypes.py
e2d0c93ded3928f86876d82639920509c63cc1b7a2d2819534b3552882419e04  scripts/sweepga_help.txt
72b318092609df1833a526fba7f2379b1616ea4ea1fe23ba37dd37ba00258bdc  scripts/sweepga_samplehap.sh
```

This record resolves the aligner identity that
`results/vgp500/v1/PROVENANCE.md` left unconfirmed. See
`docs/alignment-provenance.md` for how the two filtered branches in this
repository relate to the upstream canonical files.

## Producer confirmations (2026-12-15)

The aligner author confirmed: FastGA at upstream commit
`5671357153851ea67b612d0400ba646947bd647e`, default parameters, with the
command `FastGA -T24 -k -P/tmp -pafx A B`. The producer also confirmed
that the `cmaes/` location
(`s3://genomeark/working/staging/all_vs_all_alignments/pri_alt/cmaes/`)
is stable enough to cite for now.

The census re-filter in `results/vgp500/v1` was run with SweepGA 0.2.0
(`origin/main` commit `59ecb30`); it reproduces the earlier 0.1.1
(`018e4ce`) filtering record-for-record (see
`results/vgp500/v1/swdef_audit/sweepga_v020_reproduction.tsv` and
`docs/alignment-provenance.md`).
