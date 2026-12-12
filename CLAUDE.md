# STAR-Cross

C++20 derivative of the STAR RNA-seq aligner for Linux, macOS and Windows.

```sh
cmake -S source -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DSTAR_BUILD_TESTS=ON
cmake --build build
ctest --test-dir build --no-tests=error --output-on-failure -j4
python3 -m unittest discover -s scripts -p 'test_*py'
python3 scripts/test_cpu_upstream.py --star-exe build/STAR   # add --ref-exe <baseline STAR> to compare outputs
```
