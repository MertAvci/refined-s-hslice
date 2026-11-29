#!/bin/zsh
# Sensitivity test for Spc4lean/Skeleton.lean: break one input at a time; each must make a theorem fail.
SP=$(mktemp -d); cd ~/spc4-lab/lean/spc4lean
run() {
  cp Spc4lean/Skeleton.lean $SP/M.lean
  ~/spc4-lab/venv/bin/python -I -c "
import sys; p='$SP/M.lean'; s=open(p).read(); a,b=sys.argv[1],sys.argv[2]
assert s.count(a)>=1, a; open(p,'w').write(s.replace(a,b,1))" "$2" "$3"
  n=$(lake env lean $SP/M.lean 2>&1 | grep -c "error")
  echo "$1: $n error(s) $([ $n -gt 0 ] && echo CAUGHT || echo 'NOT CAUGHT')"
}
run "friend value on the mirror (S1 trap)" "val16 : O.sc O.k16f = -2" "val16 : O.sc (O.mirror O.k16f) = -2"
run "transfer side flipped for r=+1" "O.HSliceCP n K → O.HSliceCP (n + 1) K'" "O.HSliceCP n K → O.HSliceCPb (n + 1) K'"
run "torus bound weakened by 2" "O.scp b ≤ 1 - 2 * (p : Int)" "O.scp b ≤ 3 - 2 * (p : Int)"
run "cobordism inequality reversed" "O.scp b₀ + O.chi S ≤ O.scp b₁" "O.scp b₁ + O.chi S ≤ O.scp b₀"
run "genus: Euler characteristic of the surface off by g" "O.chi P = 1 - 2 * (g : Int) - 2 * (p : Int)" "O.chi P = 1 - 3 * (g : Int) - 2 * (p : Int)"
run "genus: Euler characteristic of the cobordism off by g" "O.chi S = -2 * (g : Int) - 2 * (p : Int)" "O.chi S = -3 * (g : Int) - 2 * (p : Int)"
rm -rf $SP
