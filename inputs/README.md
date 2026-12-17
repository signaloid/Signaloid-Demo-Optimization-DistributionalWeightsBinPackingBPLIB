# Input Files

The problem instances are in `instances/`. When running on the Signaloid UxHw® acceleration platform, `inputs/` is the working directory, so pass instance paths such as `instances/small_test.bpp`. Locally, the `instances` link in the repository root points here, so the same paths work from the repository root.

## Bin packing (`*.bpp`)
The first line holds the number of items and the bin capacity. Each following line holds the weight of one item. `small_test.bpp` is the default instance.

## Max-Cut (`maxcut/*.mc`)
The first line holds the number of vertices and the number of edges. Each following line holds one edge as `<vertex> <vertex> <weight>`, with vertices numbered from 1.

## Generic QUBO (`portfolio/*.qubo`)
The first line holds the number of variables and the number of non-zero entries. Each following line holds one entry of the upper triangle of the QUBO matrix as `<row> <column> <value>`, numbered from 1. The two portfolio instances are portfolio optimization problems.
