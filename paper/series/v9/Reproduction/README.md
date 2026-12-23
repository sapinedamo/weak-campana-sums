# Reproducing the checks

From the repository root enter the directory containing this guide. For the profile tests on 64-bit Windows with CUDA 12, the CUDA driver and CPython, run the following command. The program reads CUDA_PATH and loads NVRTC. The device used for the archived transcript is an RTX 3050 Laptop GPU. The code has no CPU fallback.

    python profiles/profile_check.py

For independent checks on a system with Python 3.10 or later and a C++17 compiler, run

    g++ -O2 -std=c++17 profiles/cross_check.cpp -o cross_check
    ./cross_check
    python3 profiles/lists.py
    python3 check_graph.py

Leave assertions enabled. The CPU and GPU programs cover 8^8 offset vectors and 64^4 clipping inputs. Compare their count histograms and zero-error lines. Device timing and memory depend on the system. The list check covers all positive Z through 255 and all widths w with 2w at most Z. It also checks repeated vertices in the binary matching schedule. These tests do not reproduce the filtered volume theorem.

The graph program verifies label locations in the six articles and reconciles the two reference ledgers with the annotated routes. The files [References.tsv](../References.tsv) and [Navigation.tsv](../Navigation.tsv) are supplied audit data. The program checks the two finite graphs and does not infer mathematical validity.

## Earlier calculations

The [previous reproduction guide](../../v8/Reproduction/README.md) describes the other programs and their archived transcripts. The V9 review replayed selected interval and transfer programs, the signed Witt parameters, the 72-bit boundary tests in two modes and the local power checks. It did not rerun every historical search, in particular the full signed fifth-power search, the unit-gap enumeration or every progression window. No new height or exclusion claim is inferred from this edition's device run.
