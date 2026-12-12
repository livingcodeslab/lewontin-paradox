# Shared assembly lookup for the window and tract passes.
SHUO="${SHUO:-/mnt/nvme2n1/shuoc/alt_genomes_copy}"
CACHE="${CACHE:-/moosefs/erikg/vgp/pri_alt/asm_ncbi}"
ALT_CACHE="${ALT_CACHE:-/moosefs/erikg/vgp/pri_alt/asm_alt}"
FREEZE_BGZF="${FREEZE_BGZF:-/moosefs/erikg/vgp/derived/freeze1-bgzf/objects}"
FREEZE_RAW="${FREEZE_RAW:-/moosefs/erikg/vgp/freeze1/objects}"
find_asm() {
  local acc=$1 p stem d9
  for p in "$SHUO/$acc.fna.gz" "$ALT_CACHE/$acc.fna.gz" \
           "$CACHE/$acc.fna.gz" "$CACHE/$acc.genomic.fna.gz" \
           "$CACHE/$acc.genomic.fna"; do
    [[ -s "$p" ]] && { printf '%s\n' "$p"; return 0; }
  done
  # A few cache entries are zero-length placeholders; the immutable Freeze-1
  # objects are complete. Accession-shard the object path.
  stem=${acc#*_}; d9=${stem%%.*}
  if [[ $d9 =~ ^([0-9]{3})([0-9]{3})([0-9]{3})$ ]]; then
    for p in "$FREEZE_BGZF/${acc%%_*}/${BASH_REMATCH[1]}/${BASH_REMATCH[2]}/${BASH_REMATCH[3]}/$acc/$acc.fa.gz" \
             "$FREEZE_RAW/${acc%%_*}/${BASH_REMATCH[1]}/${BASH_REMATCH[2]}/${BASH_REMATCH[3]}/$acc/$acc.fa.gz"; do
      [[ -s "$p" ]] && { printf '%s\n' "$p"; return 0; }
    done
  fi
  return 1
}
