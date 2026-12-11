# Erdős 699 prime-gap certificate

Run `trureturing-erdos699-prime-gap [endpoint [segment_odds]]` to write the JSON certificate. The defaults are 2^31 and 524,288 odd integers per segment. The program includes the first prime above the endpoint when computing record gaps. The archived report has 2,049 segments and SHA-256 `504b286ce3217a5ae8f6a6e469d7acf4fcb5bd2f4bcc16386f33fd1bc8cb19a5`.

Native CI compares the default output byte for byte with the original C++17 program, checks short intervals using trial division, and checks rejected inputs. Verus verifies the segment boundary and the strict gap comparison used by the executable. The sieve, parser, allocation and JSON formatting are checked by execution.

[Historical program and volume](https://github.com/the-omega-institute/trureturing/pull/9755) · [Recorded finite result](https://github.com/the-omega-institute/trureturing/issues/9670#issuecomment-5815122495)

[Original programs, reproduction commands and references](author/README.md)
