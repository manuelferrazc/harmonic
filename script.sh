set -e

# folder="instance/random/rand2"
# options=("ASSMIN" "ASSDMAX") # "ASSMIN" "ASSDMAX")
options=("ASS" "ASS2" "CSEQ" "ONECMAX")
# ASS ASS2 CSEQ ONECMAX
# options=("ASS" "ASS2" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX" "ONECDMAX" "GCSEQ" "ONEGCMAX" "ONEGCDMAX")


for file in "instance/MyTests"/*; do
  for opt in "${options[@]}"; do
    # out="outrel/${opt}1.txt"
    # echo "Running: julia harmonic.jl \"$file\" \"$out\" \"$opt\""
    # julia harmonic.jl "$file" "out2/${opt}.txt" "$opt"
    # julia harmonic.jl "$file" "out/${opt}1.txt" "$opt"
    # julia harmonic.jl "$file" "out/${opt}1.txt" "$opt"
    # julia harmonic.jl "$file" "out/${opt}1.txt" "$opt"

    # julia harmonicCut.jl "$file" outrelcut2/${opt}00 "$opt" 0 0
    # julia harmonicCut.jl "$file" justcut2/${opt}01 "$opt" 0 1
    # julia harmonicCut.jl "$file" bothcuts/${opt}01 "$opt" 0 1 cu
    # julia harmonicCut.jl "$file" outrelcut2/${opt}10 "$opt" 1 0
    # julia harmonicCut.jl "$file" outrelcut2/${opt}11 "$opt" 1 1

    julia harmonic.jl "$file" "outCut1/${opt}01.txt" "$opt" 0 1
    julia harmonic.jl "$file" "outCut1/${opt}00.txt" "$opt" 0 0
  done
done

