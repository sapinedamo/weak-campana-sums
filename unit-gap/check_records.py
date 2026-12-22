#!/usr/bin/env python3
"""Validate archived execution-record consistency; does not rerun the search."""
from pathlib import Path
import hashlib
import json
import re

assert __debug__, "Run with assertions enabled."
root = Path(__file__).resolve().parent
def log(name):
    return (root / "records" / name).read_text()

assert hashlib.sha256((root / "frontier.cu").read_bytes()).hexdigest() == "4d26914bf0e43a608271db8dddff68f949160217e406ebffb692eb75537c2ca9"
receipt = json.loads(log("primes.json"))
assert receipt["backend"] == "cuda" and receipt["fallback"] is False
for h, inputs, survivors in ((84, 1238588366, 671849814), (88, 3127300176, 1697286421)):
    record = log(f"check{h}.txt")
    assert f"h={h}  fallback=false" in record
    assert f"inputs={inputs} signed={2*inputs}" in record
    assert sorted((int(x, 16), y) for x, y in re.findall(r"hit X=(0x[0-9a-f]+) sign=([+-]1)", record)) == [(8, "+1"), (12167, "+1")]
    assert f"after32={survivors} root_failures=0 hits=2" in record
    assert record.rstrip().endswith("PASS")
    assert f"h={h} tested={inputs} signed={2*inputs} after32={survivors}" in log("first32.log")
counts = [769444476, 200708436, 1480732302]
for count, record in zip(counts, [log("audit.log"), log("audit.log"), log("upper.log")]):
    assert re.search(rf"noncubes tested={count} signs={2*count} .*hits=0 seconds=", record)
assert sum(counts) == 2450885214
assert 3127300176 - sum(counts) == 676414962
assert "candidate counts by sign {-1: 92269, 1: 92269} hits [(2, 1), (23, 1)]" in log("degree24.log")
assert "General bound 87.351 bits, noncube bound 82.985 bits." in log("degree24.log")
assert "85-bit margin without either bonus [0.126757876792, 0.126757877700]" in log("degree48.log")
print("Recorded CUDA and CPU counts, two hits, and numerical endpoints agree.")
