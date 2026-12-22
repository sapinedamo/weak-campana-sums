# Differences with A larger

[Theorem 167.1](section.tex) uses an exact reciprocal archimedean product and a revised odd direct profile. The finite calculation only concerns the two even rows. Both comparisons are used, without S.

| (m,n) | Analytic strict limits on a and c | Boxes | Pairs | Device returns | Powerful | Final strict limits on a and c |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| (0,0) | 144.315 and 137.872 | — | — | — | — | 144.315 and 137.872 |
| (5,0) | 115.150 and 111.819 | 115 | 89,100,195,991 | 32,227 | 0 | 114 and 110.906 |
| (0,7) | 121.529 and 114.351 | 53 | 96,794,815,839 | 36,499 | 0 | 121 and 113.917 |

The rows of [wide.txt](wide.txt) contain the case index, the lower edge of a in hundredths of a bit, the upper ratio numerator over 65,536 and the two half-open integer ranges x then y. The program verifies the proposed indices using the rational enclosures in [bounds.py](bounds.py). The first two rows of the device transcript labelled box are controls. The remaining rows give case, height, two base counts, number of positions, hits and powerful values, SHA-256 of the two input arrays (x before y, little-endian unsigned 32-bit words), SHA-256 of the sorted hit list and elapsed time.

## Reproduction

Use Python with NumPy and SymPy from this directory, with assertions enabled.

~~~sh
python3 -B bounds.py | diff bounds.log -
python3 -B windows.py 11400 12100 | diff wide.txt -
python3 -B audit.py --domain | diff domain.log -
python3 -B audit.py | diff audit.log -
~~~

The domain audit enumerates just odd bases and crosses off multiples of prime squares. The device program crosses off multiples of every odd square in the uncompressed interval. Each ordered digest must agree. The GPU uses the small-factor criterion in the paper. After removing the small primes, the smaller factor in a square times a cube has fifth power below 2^122. Candidates need not be prime. All 2,521,580 possibilities are kept, including collisions in both character tables.

For a complete replay use Windows x64 with Python 3.14, NumPy, an NVIDIA CUDA driver and the CUDA 12 NVRTC library. The tested GPU was a GeForce RTX 3050 Laptop GPU with 6 GB. In a disposable checkout run the following command in cmd.exe from this directory.

~~~bat
py -3.14 -u even.py > replay.log 2>&1
~~~

Compare box rows except for the final elapsed time. Replace the disposable copy of even.log with the replay for the audit. Original transcript SHA-256 with CRLF line endings is b476d9e008c778aa6a5821fdc6d6a9d8d222e2d51f9c6a1eed4e8e8680d74978. Keep the Python source with LF line endings to match its recorded digest.
