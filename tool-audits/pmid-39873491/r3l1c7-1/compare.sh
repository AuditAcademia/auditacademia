set -eu
g++ --version | head -1
for d in *; do
 if [ ! -f "$d/SavGolSmoother.cpp" ]; then continue; fi
 echo "$d"
 sed 's/golay_coeffs\[mint_num_coeffs-i\]/golay_coeffs[mint_num_coeffs+2-i]/' "$d/SavGolSmoother.cpp" > /tmp/fixed.cpp
 for src in "$d/SavGolSmoother.cpp" /tmp/fixed.cpp; do
  echo "$src"
  g++ -std=c++14 -O2 -I"$d" -x c++ test.cpp.txt "$src" "$d/savgol.cpp" -o /out/test
  /out/test < input.txt
 done
done
