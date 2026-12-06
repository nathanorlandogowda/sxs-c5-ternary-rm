for nm in N24 g2_w27_reps.txt:0 g2_w27_reps.txt:1 g2_w27_reps.txt:2; do
  tag=$(echo $nm | tr ':.' '__')
  python -I dump_g1.py 30 $nm g1dump/30_$tag.txt
  ./g0search_all 30 g1dump/30_$tag.txt g1dump/w30words_$tag.txt | grep -v "^   f="
done
echo DONE
