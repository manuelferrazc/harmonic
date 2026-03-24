set -e

# folder="instance/random/rand2"
# options=("ASSMIN" "ASSDMAX") # "ASSMIN" "ASSDMAX")
# options=("ASS" "ASS2" "ONECMAX")
options=("ASS2") #ONEGCDMAX
  # "ASS" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX" "ONECDMAX" "GCSEQ" "ONEGCMAX" "ONEGCDMAX")

# for file in "instance/random/rand1"/*; do
#   for opt in "${options[@]}"; do
#     out="outrel/${opt}1.txt"
#     echo "Running: julia harmonic.jl \"$file\" \"$out\" \"$opt\""
#     julia harmonic.jl "$file" "$out" "$opt"
#   done
# done

# for file in "instance/random/rand3"/*; do
#   for opt in "${options[@]}"; do
#     out="outrel/${opt}3.txt"
#     echo "Running: julia harmonic.jl \"$file\" \"$out\" \"$opt\""
#     julia harmonic.jl "$file" "$out" "$opt"
#   done
# done

# for file in "instance/random/rand4"/*; do
#   for opt in "${options[@]}"; do
#     out="outrel/${opt}4.txt"
#     echo "Running: julia harmonic.jl \"$file\" \"$out\" \"$opt\""
#     julia harmonic.jl "$file" "$out" "$opt"
#   done
# done

for file in "instance/random/rand1"/*; do
  for opt in "${options[@]}"; do
    # out="outrel/${opt}1.txt"
    # echo "Running: julia harmonic.jl \"$file\" \"$out\" \"$opt\""
    julia harmonicCut.jl "$file" "outrel/${opt}1.txt" "$opt"
    # julia harmonic.jl "$file" "out/${opt}1.txt" "$opt"
    # julia harmonic.jl "$file" "out/${opt}1.txt" "$opt"
    # julia harmonic.jl "$file" "out/${opt}1.txt" "$opt"

    # julia harmonicCut.jl "$file" outrelcut/${opt}00 "$opt" 0 0
    # julia harmonicCut.jl "$file" outrelcut/${opt}01 "$opt" 0 1
    # julia harmonicCut.jl "$file" outrelcut/${opt}10 "$opt" 1 0
    # julia harmonicCut.jl "$file" outrelcut/${opt}11 "$opt" 1 1
  done
done

