#!/usr/bin/env bash
# Fails when a tracked file matches no row of docs/architecture/CODE_TO_ADR.md, or when a row names an ADR that does not exist.
# Run from anywhere:  bash docs/architecture/check_code_to_adr.sh
set -u
cd "$(dirname "$0")/../.." || exit 2
map=docs/architecture/CODE_TO_ADR.md
fail=0
set -f   # brace patterns are expanded by eval below, but never against the file system

rows=$(sed -n '/<!-- map:begin -->/,/<!-- map:end -->/p' "$map" | grep '^| `' | sed -E 's/^\| `([^`]*)` \| ([^|]*) \|.*/\1\t\2/')

# patterns (brace-expanded once) and every ADR number named in the table
patterns=()
pat_hits=()
adrs=""
while IFS=$'\t' read -r glob nums; do
  [ -z "$glob" ] && continue
  case "$glob" in
    *"**"*|*"*/*"*)
      echo "CODE_TO_ADR disallows overly broad '/' glob: $glob"
      fail=1
      ;;
  esac
  for g in $(eval "echo $glob"); do
    patterns+=("$g")
    pat_hits+=(0)
  done
  adrs="$adrs,$nums"
done <<< "$rows"

for n in $(printf '%s\n' "$adrs" | tr ',' '\n' | tr -d ' ' | grep -E '^[0-9]+$' | sort -un); do
  f=$(printf 'docs/architecture/adr/%04d-*.md' "$n")
  set +f; ls $f >/dev/null 2>&1 || { echo "CODE_TO_ADR names ADR $n but $f does not exist"; fail=1; }; set -f
done

if command -v jj >/dev/null 2>&1 && jj file list >/dev/null 2>&1; then
  files=$(jj file list | tr '\\' '/')
elif git ls-files >/dev/null 2>&1 && [ -n "$(git ls-files | head -1)" ]; then
  files=$(git ls-files)
else
  files=$(find . -type f -not -name '.git' -not -path './.git/*' -not -path './.jj/*' -not -path '*/target/*' -not -path './dist/*' -not -path './runs/*' | sed 's|^\./||')
fi

missing=0
total=0
n_pats=${#patterns[@]}
while IFS= read -r f; do
  [ -z "$f" ] && continue
  total=$((total+1))
  hit=0
  for ((i=0; i<n_pats; i++)); do
    g=${patterns[$i]}
    # shellcheck disable=SC2053
    if [[ $f == $g ]]; then
      hit=1
      pat_hits[$i]=$((pat_hits[$i]+1))
    fi
  done
  if [ $hit = 0 ]; then echo "no row for: $f"; missing=$((missing+1)); fi
done <<< "$files"

dead=0
for ((i=0; i<n_pats; i++)); do
  if [ "${pat_hits[$i]}" = 0 ]; then
    echo "dead row (matches 0 tracked files): ${patterns[$i]}"
    dead=$((dead+1))
  fi
done

[ $missing -gt 0 ] && fail=1
[ $dead -gt 0 ] && fail=1
echo "$total files checked, $missing without a row, $dead dead pattern(s), ${#patterns[@]} patterns"
exit $fail
