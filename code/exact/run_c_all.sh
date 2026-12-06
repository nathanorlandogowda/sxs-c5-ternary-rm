for w in 28 29 31; do
  for nm in N18 N24 g2_w27_reps.txt:0 g2_w27_reps.txt:1 g2_w27_reps.txt:2; do
    tag=$(echo $nm | tr ':.' '__')
    python -I dump_g1.py $w $nm g1dump/${w}_$tag.txt
    ./g0search $w g1dump/${w}_$tag.txt | grep -v "^   f="
  done
done
echo DONE
