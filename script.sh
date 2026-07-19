set -e

options=("MAX" "DMAX")
# options2=("ASS" "ASS2" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX")
# options=("ASS" "ASS2" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX" "ONECDMAX" "GCSEQ" "ONEGCMAX" "ONEGCDMAX")

fracs=(0.5 0.2 0.5)
skips=(10 1000)

for i in 1
do
  for file in "instance/MyTests/RAND${i}"/*; do
    for opt in "${options[@]}"; do
      julia harmonic.jl $file "checkcut1/${i}_${opt}_lp" $opt -m 6.5 -t 3600 -c 1
      julia harmonic.jl $file "checkcut1/${i}_${opt}_gr" $opt -m 6.5 -t 3600 -c 1 -s greedy
    #   julia harmonic.jl "$file" "outCut2/${opt}_${i}.txt" "$opt" 0 0
    done
    # for opt in "${options[@]}"; do
    # for frac in "${fracs[@]}"; do
    #   for skip in "${skips[@]}"; do
    #     julia harmonic.jl "$file" "outMultiParameters/${opt}_${i}_0_1_${skip}_${frac}_1_.txt" ASS 0 1 "$skip" "$frac" 1
    #   # julia harmonicCut.jl "$file" "relCut1/${opt}_${i}.txt" "$opt" 0 0 cut1
    #   done
    # done
  done
done

# for i in 2 3
# do
#   for file in "instance/MyTests/RAND${i}"/*; do
#     julia harmonic.jl $file fds2min ASS -m 8 -t 2700 -v 30
#     # for opt in "${options[@]}"; do
#     #   julia harmonic.jl "$file" "outCut1/${opt}_${i}.txt" "$opt" 0 0 cut1
#     #   julia harmonic.jl "$file" "outCut2/${opt}_${i}.txt" "$opt" 0 0
#     # done
#     # for opt in "${options[@]}"; do
#     # for frac in "${fracs[@]}"; do
#     #   for skip in "${skips[@]}"; do
#     #     julia harmonic.jl "$file" "outMultiParameters/${opt}_${i}_0_1_${skip}_${frac}_1_.txt" ASS 0 1 "$skip" "$frac" 1
#     #   # julia harmonicCut.jl "$file" "relCut1/${opt}_${i}.txt" "$opt" 0 0 cut1
#     #   done
#     # done
#   done
# done
