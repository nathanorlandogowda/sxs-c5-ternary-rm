for f in g1dump/w30words_N24.txt g1dump/w30words_g2_w27_reps_txt_0.txt g1dump/w30words_g2_w27_reps_txt_2.txt; do
  echo "== $f"; python -I d6check.py 5 1 $f; python -I d6check.py 5 0 $f
done
echo DONE
