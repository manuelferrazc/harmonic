set -e

# folder="instance/random/rand2"
# options=("ASSMIN" "ASSDMAX") # "ASSMIN" "ASSDMAX")
options=("ASS" "ASS2" "CSEQ" "ONECMAX")
options2=("ASS" "ASS2" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX")
# options=("ASS" "ASS2" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX" "ONECDMAX" "GCSEQ" "ONEGCMAX" "ONEGCDMAX")

for i in 1 2 3 4 5
do
  for file in "instance/MyTests/RAND${i}"/*; do
    for opt in "${options[@]}"; do
      julia harmonic.jl "$file" "outCut1/${opt}.txt" "$opt" 0 0 cut1
      julia harmonic.jl "$file" "outCut2/${opt}.txt" "$opt" 0 0
    done
    for opt in "${options2[@]}"; do
      julia harmonic.jl "$file" "out/${opt}.txt" "$opt"
    done
  done
done
