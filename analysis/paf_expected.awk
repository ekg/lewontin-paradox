# paf_expected.awk -- extract per-direction expected counts from a pair's
# .complete.json (a single-line JSON document).
#
# Emits one line per direction recorded in `per_direction`:
#   <direction>\t<mismatches>\t<matches>\t<target_cols>
#
# Using this list rather than globbing *.1to1.paf.gz matters: some pairs carry a
# leftover `alt_as_query` PAF from an earlier direction-key convention, which
# duplicates `b_as_query` and is NOT part of the committed artifacts. Only the
# directions named here are authoritative.
function num(blk, field,    i, k, rest, v) {
  k = "\"" field "\":"
  i = index(blk, k)
  if (i == 0) return ""
  rest = substr(blk, i + length(k))
  match(rest, /^[ \t]*-?[0-9]+/)
  v = substr(rest, RSTART, RLENGTH)
  gsub(/[ \t]/, "", v)
  return v
}
{
  line = $0
  i = index(line, "\"per_direction\"")
  if (i == 0) exit 1
  s = substr(line, i)
  while (match(s, /"[A-Za-z0-9_]+_as_query"[ \t]*:[ \t]*\{/)) {
    name = substr(s, RSTART, RLENGTH)
    gsub(/["{ \t]/, "", name)
    sub(/:$/, "", name)
    rest = substr(s, RSTART + RLENGTH)
    j = index(rest, "}")
    if (j == 0) break
    blk = substr(rest, 1, j)
    s = substr(rest, j + 1)
    printf "%s\t%s\t%s\t%s\n", name, num(blk, "mismatches"), num(blk, "matches"), num(blk, "target_cols")
  }
}
