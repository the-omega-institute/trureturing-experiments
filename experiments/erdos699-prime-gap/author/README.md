# Erdős 699 C++ prime-gap sieve

Run the commands from this directory. The .txt file contains C++17 source. The command gives a short interval. With no arguments the sieve runs through 2³¹ using 2,049 segments. [Published interval result](https://github.com/the-omega-institute/trureturing/issues/9670#issuecomment-5815122495)

| Reproduction command | Original investigation |
| --- | --- |
| `c++ -std=c++17 -O3 -x c++ erdos699-prime-gap-sieve.txt -o sieve && ./sieve 10000 257` | [Source](https://github.com/the-omega-institute/trureturing/pull/9755) |
