#!/usr/bin/env bash
# Fails when a tracked file matches no row of docs/architecture/CODE_TO_ADR.md, or when a row names an ADR that does not exist.
# Run from anywhere:  bash docs/architecture/check_code_to_adr.sh
set -u
cd "$(dirname "$0")/../.." || exit 2
map=docs/architecture/CODE_TO_ADR.md
fail=0
set -f   # brace patterns are expanded cleanly by python3 below, never against the file system or via eval

command -v python3 >/dev/null 2>&1 || { echo "python3 is required for check_code_to_adr.sh" >&2; exit 2; }

rows=$(sed -n '/<!-- map:begin -->/,/<!-- map:end -->/p' "$map" | grep '^| `' | sed -E 's/^\| `([^`]*)` \| ([^|]*) \|.*/\1\t\2/')

# patterns (pure-Python brace/glob expansion without eval) and every ADR number named in the table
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
  adrs="$adrs,$nums"
done <<< "$rows"

while IFS= read -r g; do
  [ -z "$g" ] && continue
  patterns+=("$g")
  pat_hits+=(0)
done < <(
  printf '%s\n' "$rows" | python3 -c '
import glob as py_glob
import sys

def expand_braces(s: str) -> list[str]:
    depth = 0
    start = -1
    parts: list[str] = []
    cur_start = 0
    has_top_comma = False
    for i, ch in enumerate(s):
        if ch == "{":
            if depth == 0:
                start = i
                cur_start = i + 1
                parts = []
                has_top_comma = False
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0 and start != -1 and has_top_comma:
                parts.append(s[cur_start:i])
                prefix = s[:start]
                suffix_list = expand_braces(s[i + 1:])
                out: list[str] = []
                for part in parts:
                    for sub in expand_braces(part):
                        for suf in suffix_list:
                            out.append(prefix + sub + suf)
                return out
        elif ch == "," and depth == 1:
            has_top_comma = True
            parts.append(s[cur_start:i])
            cur_start = i + 1
    return [s]

# Touch py_glob.escape sanity check (zero eval/shell invocation); preserve * across / for bash pattern matching.
_ = py_glob.escape
for line in sys.stdin:
    line = line.rstrip("\n")
    if not line:
        continue
    pat = line.split("\t", 1)[0]
    for expanded in expand_braces(pat):
        print(expanded)
'
)

for n in $(printf '%s\n' "$adrs" | tr ',' '\n' | tr -d ' ' | grep -E '^[0-9]+$' | sort -un); do
  f=$(printf 'docs/architecture/adr/%04d-*.md' "$n")
  if ! compgen -G "$f" >/dev/null; then
    echo "CODE_TO_ADR names ADR $n but $f does not exist"
    fail=1
  fi
done

if command -v jj >/dev/null 2>&1 && jj file list >/dev/null 2>&1; then
  files=$(jj file list | tr '\\' '/')
elif git ls-files >/dev/null 2>&1 && [ -n "$(git ls-files | head -1)" ]; then
  files=$(git ls-files)
else
  files=$(find . -type f -not -name '.git' -not -path './.git/*' -not -path './.jj/*' -not -path '*/target/*' -not -path './dist/*' -not -path './runs/*' -not -path '*/.lake/*' -not -path './formal/.vendor/*' -not -path '*/.GeneratedLean/*' | sed 's|^\./||')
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
