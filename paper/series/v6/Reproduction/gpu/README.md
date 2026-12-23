# The signed fifth-power computation

We used CPython 3.14 and NumPy on Windows x64, NVIDIA RTX 3050 Laptop GPU, CUDA 12 NVRTC, driver 581.86 and compute capability 8.6. Use the CUDA 12 toolkit with CUDA_PATH set and run from this folder.

~~~powershell
py -3.14 -B -u public.py
~~~

The public driver uses the reference prime list on the host and runs the same generated CUDA kernels. The archived run used PrimeLabCUDA v2 to supply that list and compared it element by element to the reference before creating the device tables. Its command was py -3.14 -B -u fifth.py. Both entry points require the GPU for the character and divisibility tests. The program checks the arithmetic flag, hit capacity and trial controls. The recording is in fifth.log. Times in seconds, free memory, input source hash and provider fields can differ. The hash on each complete line uses the ordered list of hit pairs packed as little-endian 64-bit integers with d in the upper word.

The complete lines record B, the number of distinct d, positions, positive and negative sign counts, hits, coprime hits, powerful results, hit digest and elapsed seconds. The small boxes use the full B=24 tables, unlike the original B=7 control. For an independent CPU count of the input intervals and reference trial division see paper/series/v2/Reproduction/V/check_powers.cpp.
