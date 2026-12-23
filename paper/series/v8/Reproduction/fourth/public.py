"""Run the CUDA proof with the elementary prime generator. No external sieve needed."""
from pathlib import Path
script = Path(__file__).with_name("fourth_cuda.py")
head, source = script.read_text().split("# PRIME SOURCE")
body = source.split("# END SOURCE")[1]
exec(compile(head + "\npp=reference(u)\n" + body, str(script), "exec"))
