set -e

folder="instance/random/rand2"
# options=("ASSMIN" "ASSDMAX") # "ASSMIN" "ASSDMAX")
options=("CSEQ" "ONECMAX" "ONECDMAX" "GCSEQ" "ONEGCMAX" "ONEGCDMAX")

for file in "$folder"/*; do
  for opt in "${options[@]}"; do
    out="out/${opt}2.txt"
    # out="fds"
    echo "Running: julia harmonic.jl \"$file\" \"$out\" \"$opt\""
    julia harmonic.jl "$file" "$out" "$opt"
  done
done