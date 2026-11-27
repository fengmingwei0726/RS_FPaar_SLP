# FPaar: Experimental Data and Source Code

This repository contains the experimental data and source code for the paper: "FPaar: A Randomized Cancellation-Flip Framework for XOR
Reduction in Binary Matrix Multiplication"

## Contents

```
HDFS decode RS(10,4) Matrices and SLP/
    RS(10,4)_dec_matrices.zip/     1001 RS(10,4) decoding matrices
    FPaar_SLP/    one program per matrix optimized by FPaar
    RS(10,4)_dec_SLP_compare.txt/  the XOR count of programs obtained by Paar, RePair, XorRePair, FPaar
ISA_L encode Matrices and SLP/
    ISA_L encode Matrices/     9 RS(k,m) encoding matrices
    FPaar_SLP/
Cipher Matrices and SLP/
    Cipher Matrices/     linear layers of 11 block ciphers
    FPaar_SLP/
Random Matrices and SLP/
    Random Matrices/     random matrices, sizes 16 to 256
    FPaar_SLP/
    SLP_comp/
FPaar.cpp         the proposed framework
XorRePair.cpp     Paar and XorRePair, the baselines
```

## Formats

* **Matrix**: The first line gives the dimensions, `rows cols`; the following `rows` lines contain `cols` entries, each `0` or `1`. 
* **Program**: one gate per line, `t<k> = <a> + <b>` with operands `x<i>` or
  `t<j>`; `y<i> = ...` marks an output. The XOR count is the total number of lines.
* **`SLP_compare/`**: matrix id followed by one line with all counts, `NoComp` is the `d-XOR` count, e.g.
  `[NoComp] #XOR = 1258, [Paar] #XOR = 524, [FPaar] #XOR = 483, [RePair] #XOR = 525, [XorRePair] #XOR = 496`

## Code

`FPaar.cpp`: one deterministic pass plus `NUM_RESTARTS` randomized passes, keeps
the best program. Input/output files, restarts, threads and seed are macros at
the top. C++11, `g++ -O2`, Windows.

`XorRePair.cpp`: PAAR and XORREPAIR counts, in their published configuration.

## Reproducing the tables

Table II: `ISA_L encode` · Table III: `HDFS code` (1000 decoding matrices
plus the RS(10,4) encoding matrix and the unit matrix dec[10,11,12,13]) · Table IV: `Cipher` ·
random matrices: `Random`. 

Each program can be checked by expanding it and comparing the result with its
matrix file.
