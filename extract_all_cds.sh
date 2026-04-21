#!/usr/bin/env bash
# =============================================================================
# extract_all_cds.sh
#
# Extracts ALL CDS features from every .gbk file in a directory and writes
# them to a single CSV. No filtering — do that in R.
#
# ── EDIT THESE TWO LINES ─────────────────────────────────────────────────────
GBK_DIR="/path/to/your/gbk_files"   # directory containing your .gbk files
OUTPUT="all_cds.csv"                 # output CSV path/filename
# ─────────────────────────────────────────────────────────────────────────────
set -euo pipefail

[[ -d "$GBK_DIR" ]] || { echo "ERROR: '$GBK_DIR' is not a directory." >&2; exit 1; }

# Write header
printf 'sample_id,gene,locus_tag,start,end,strand,length_bp,product\n' > "$OUTPUT"

shopt -s nullglob
gbk_files=("$GBK_DIR"/*.gbk "$GBK_DIR"/*.gb)
shopt -u nullglob

[[ ${#gbk_files[@]} -eq 0 ]] && {
  echo "ERROR: No .gbk/.gb files found in '$GBK_DIR'" >&2; exit 1
}
echo "Found ${#gbk_files[@]} GBK file(s) — processing..."

for gbk in "${gbk_files[@]}"; do
  sample_id=$(basename "$gbk" | sed 's/\.\(gbk\|gb\)$//')
  echo "  $sample_id"

  awk -v sample_id="$sample_id" '
    function min(a,b){ return a < b ? a : b }
    function max(a,b){ return a > b ? a : b }
    function trim(x){
      sub(/^[ \t\r\n]+/, "", x)
      sub(/[ \t\r\n]+$/, "", x)
      return x
    }
    function parse_loc(loc,    strand,tmp,n,i,part,a,b1,b2,s,e){
      strand = (loc ~ /^complement\(/) ? "-" : "+"
      gsub(/^complement\(/, "", loc); gsub(/\)$/, "", loc)
      gsub(/^join\(/,        "", loc); gsub(/\)$/, "", loc)
      n = split(loc, tmp, /,/)
      s = 0; e = 0
      for (i = 1; i <= n; i++){
        part = tmp[i]; gsub(/[<>]/, "", part)
        if (part ~ /\.\./) {
          split(part, a, /\.\./)
          b1 = a[1]+0; b2 = a[2]+0
        } else { b1 = part+0; b2 = part+0 }
        if (s == 0){ s = b1; e = b2 }
        else       { s = min(s,b1); e = max(e,b2) }
      }
      g_start  = s
      g_end    = e
      g_strand = strand
    }
    function flush_feat(    prod){
      if (!have || feat_type != "CDS"){ have = 0; return }
      have = 0
      parse_loc(feat_loc)
      prod = feat_prod
      gsub(/,/, ";", prod)   # protect commas in product text
      printf "%s,%s,%s,%d,%d,%s,%d,%s\n",
        sample_id,
        feat_gene,
        feat_locus,
        g_start,
        g_end,
        g_strand,
        g_end - g_start + 1,
        prod
    }
    BEGIN{ in_feat = 0; have = 0 }
    /^FEATURES[ \t]+Location\/Qualifiers/ { in_feat = 1; next }
    in_feat && /^ORIGIN/                  { in_feat = 0; flush_feat(); next }
    in_feat && /^     [A-Za-z_]/ {
      flush_feat()
      have      = 1
      feat_type = trim(substr($0,  6, 15))
      feat_loc  = trim(substr($0, 22))
      feat_gene = ""; feat_locus = ""; feat_prod = ""
      next
    }
    in_feat && have && /^                     \// {
      line = $0
      if      (line ~ /\/gene="/)      { sub(/^.*\/gene="/,      "", line); sub(/".*$/, "", line); feat_gene  = trim(line) }
      else if (line ~ /\/locus_tag="/) { sub(/^.*\/locus_tag="/, "", line); sub(/".*$/, "", line); feat_locus = trim(line) }
      else if (line ~ /\/product="/)   { sub(/^.*\/product="/,   "", line); sub(/".*$/, "", line); feat_prod  = trim(line) }
      next
    }
    END{ flush_feat() }
  ' "$gbk" >> "$OUTPUT"

done

n_rows=$(( $(wc -l < "$OUTPUT") - 1 ))
echo ""
echo "Done. $n_rows CDS rows written to: $OUTPUT"
