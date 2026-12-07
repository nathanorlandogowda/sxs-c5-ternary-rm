export ELAN_HOME='D:\shorts\_math\lean\elan'
export XDG_CACHE_HOME='D:\shorts\_math\lean\cache'
export MATHLIB_CACHE_DIR='D:\shorts\_math\lean\cache\mathlib'
export PATH="/d/shorts/_math/lean/elan/bin:$PATH"
cd /d/shorts/_math/lean/tdverify
start=$(date +%s)
lake env lean "D:/research/conjecture3/hunt4a_neighbours/sxs/c6w55/lean/$1"
echo "exit=$? time=$(( $(date +%s)-start ))s"
