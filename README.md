[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Optimization-DistributionalWeightsBinPackingBPLIB#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Optimization-DistributionalWeightsBinPackingBPLIB#gh-light-mode-only)

# Distributional Ising Optimization: Bin Packing, Max-Cut and QUBO

Combinatorial optimization problems, starting with bin packing, mapped to an Ising Hamiltonian whose spins are distributions, with the minimizing spin configuration read out in a single evaluation.

## Overview

NP-hard problems such as bin packing, Max-Cut and portfolio optimization can be written as a Quadratic Unconstrained Binary Optimization (QUBO) problem, and so as the minimization of an Ising Hamiltonian [1, 6, 11]. Ising machines and annealers search for the minimum iteratively [1, 3].

This application takes a different route. Each spin is a distribution over $\lbrace -1, +1 \rbrace$, so a single evaluation of the Hamiltonian gives the energy of every spin configuration at once. `UxHwDoubleArgmin` then returns the minimum energy and the spin configuration that reaches it [15, 16].

### Features

- Three problem types: bin packing instances in the BPPLIB format [12], Max-Cut graphs, and generic QUBO instances such as portfolio optimization [20].
- One Ising solver for all of them: the application builds the QUBO, converts it to an Ising model, and solves it.
- Simulated annealing (`-A`) as a conventional solver for comparison.
- Decoding of the minimum configuration into the domain solution (`-D`), such as the bin of each item, with a check that the packing is feasible.
- The V-score quality metric (`-V`) [14].

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-Optimization-DistributionalWeightsBinPackingBPLIB.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application. When running on the Signaloid UxHw® acceleration platform, `inputs/` is the working directory, so instance paths such as `instances/small_test.bpp` work unchanged.

### Choosing a core

The default core, a C0Pro Jupiter core at precision 64, finds the exact minimum energy and a minimizing spin configuration on the default instance and on the Max-Cut and QUBO instances below. The exact values come from enumerating the spin configurations. The memory the minimization needs grows quickly with the number of spins, and at 33 spins `medium_6.bpp` does not fit in memory on a Jupiter core.

| Instance | Spins | Exact minimum | Jupiter | Mercury | Europa |
|---|---|---|---|---|---|
| `instances/small_test.bpp` (default) | 18 | 2 | 2 | 2 | 62 (infeasible) |
| `instances/medium_6.bpp` | 33 | 3 | out of memory | 603 (infeasible) | 303 (infeasible) |
| `-P maxcut -f instances/maxcut/petersen.mc` | 10 | -12 | -12 | -12 | -12 |
| `-P maxcut -f instances/maxcut/cycle_20.mc` | 20 | -20 | -20 | -18 | -20 |
| `-P qubo -f instances/portfolio/portfolio_10.qubo` | 10 | -16.0018 | -16.0018 | -16.0018 | -16.0015 |

| Core type | Outputs it supports |
|---|---|
| Jupiter | All. Exact on every instance above with up to 20 spins, at precision 64. Larger models, such as `medium_6.bpp` at 33 spins, run out of memory. |
| Mercury | All, on small instances. Exact on the default instance, but on some instances with 20 or more spins it returns a configuration above the minimum, such as an infeasible packing. |
| Europa | All, on small instances. Exact on the Max-Cut instances, but on both bin packing instances it returns an infeasible packing, and it is slightly off on `portfolio_10.qubo`. |
| Rome, Athens (dependency tracking `None` or `Basic`) | None. These cores do not support `UxHwDoubleArgmin`, so the application stops with an error. |

Use a Jupiter core.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation. It uses the GNU Scientific Library (GSL) to generate the samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On macOS, install the command line developer tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

On Linux (Debian or Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the compatibility layer in `submodules/compat`.

### Execution

Solve the default bin packing instance with simulated annealing and decode the result:
```bash
./demo-native-mc -A -D
```

Run a Monte Carlo evaluation of the minimum energy:
```bash
./demo-native-mc -S 0 -M 10000
```

This runs 10,000 Monte Carlo iterations. The results are stored in `data.out`. The first line contains the execution time in microseconds. The following lines contain the output samples.

Other problem types:
```bash
./demo-native-mc -P maxcut -f instances/maxcut/petersen.mc -A -D
./demo-native-mc -P qubo -f instances/portfolio/portfolio_10.qubo -A -D
```

`make local-run` runs three examples on the default instance.

## Command-line options

The application accepts the common Signaloid demo options (`-S`, `-M`, `-T`, `-j` and `-h`, among others) and the following.

| Option | Description |
|---|---|
| `-P`, `--problem <bpp\|maxcut\|qubo>` | Problem type. Default: `bpp` (bin packing). |
| `-f`, `--instance-file <path>` | Instance file. Default for bin packing: `instances/small_test.bpp`. Required for `maxcut` and `qubo`. |
| `-n`, `--num-bins <int>` | Number of candidate bins (bin packing only). Default: the number of bins that first-fit decreasing uses, which is never fewer than the optimum. |
| `-a`, `--penalty-a <double>` | Weight A of the number of bins used (bin packing only). Default: 1.0. |
| `-p`, `--penalty-b <double>` | Weight B of the assignment constraint (bin packing only). Default: 10 times the largest weight. |
| `-c`, `--penalty-c <double>` | Weight C of the capacity constraint (bin packing only). Default: 10 times the largest weight. |
| `-A`, `--annealing` | Solve with simulated annealing instead of the UxHw solver. |
| `-D`, `--decode` | Decode the minimum configuration into the domain solution. |
| `-V`, `--vscore` | Compute the V-score of the result. |
| `--print-matrices` | Print the QUBO and Ising matrices before solving. |

## Outputs

| `-S` | Output | Description |
|---|---|---|
| 0 | Minimum energy | The minimum Ising Hamiltonian found by the solver (`outputVariables[0]`). |
| 1 (default) | All outputs | The minimum energy, and the minimum configuration: the spin vector (+1 or -1 per spin) that reaches it. |

Monte Carlo mode (`-M`) needs `-S 0`.

## Model

### Ising model

The Ising Hamiltonian is

```
H = offset + sum_i h_i * s_i + sum_{i<j} J_ij * s_i * s_j
```

where the spins $s_i \in \lbrace -1, +1 \rbrace$ are the decision variables, $J_{ij}$ are the couplings and $h_i$ the biases. The goal is the spin configuration that minimizes $H$. Finding it is NP-hard in general [7].

A QUBO problem uses binary variables $x_i \in \lbrace 0, 1 \rbrace$ and minimizes $E(x) = \sum_{i,j} Q_{ij} x_i x_j$. The substitution $s_i = 2 x_i - 1$ turns a QUBO into an Ising model [11].

### Bin packing

Given $n$ items with weights $w_i$ and bins of capacity $W$, the QUBO uses binary variables $x_{ij}$ (item $i$ is in bin $j$), $y_j$ (bin $j$ is used) and slack bits $s_{jk}$, with $M$ candidate bins [6, 10]:

```
H = A * sum_j y_j
  + B * sum_i (sum_j x_ij - 1)^2
  + C * sum_j (sum_i w_i * x_ij + sum_k c_k * s_jk - W * y_j)^2
```

The first term counts the bins used. The second term makes every item go into exactly one bin. The third term keeps the load of each used bin within its capacity, and keeps items out of unused bins. The slack $\sum_k c_k s_{jk}$, with coefficients $c_k = 1, 2, 4, \ldots$ and a final remainder that sum to $W$, takes up the unused capacity of a bin, so a bin with any load up to $W$ costs nothing. Without it, every used bin would have to be exactly full. With the default penalty weights, B and C are larger than A, so the minimum energy is A times the fewest bins that hold all items. The model has $nM + M + MK$ spins, where $K$ is the number of slack bits per bin (4 for capacities from 8 to 15).

### Max-Cut

Given a graph with edge weights $w_{ij}$, Max-Cut splits the vertices into two sets to maximize the total weight of the edges between them. With one binary variable per vertex, the QUBO minimizes $\sum_{(i,j)} w_{ij} (2 x_i x_j - x_i - x_j)$, the negative cut value. The model has one spin per vertex.

### Generic QUBO

A generic QUBO instance gives the matrix $Q$ directly. The two portfolio optimization instances in `instances/portfolio/` come from the D-Wave portfolio optimization example [20].

### Distributional approach

The UxHw solver gives every spin the distribution $\lbrace -1, +1 \rbrace$ with `UxHwDoubleDistFromSamples()` and evaluates the Hamiltonian once. The result is the distribution of the energy over all spin configurations. `UxHwDoubleArgmin()` returns the minimum energy and the spin configuration that reaches it [15, 16].

### V-score

The V-score [14] measures the quality of a variational solution:

```
V-score = N * Var(E) / (E - E_inf)^2
```

where $N$ is the number of spins, $E$ and $\mathrm{Var}(E)$ are the mean and the variance of the energy, and $E_\infty$ is the mean energy of a random configuration. Lower is better, and 0 means an exact eigenstate.

## Implementation details

### One solver, two backends

The QUBO formulation, the Ising conversion and the solvers are written once, against the UxHw API, and both kernels call the same solver:

- **Distributional** (Signaloid platform): the UxHw kernel (`src/kernel-uxhw.c`) solves the Ising model once, and `UxHwDoubleArgmin()` searches over the distribution of the spins.
- **Monte Carlo** (native build, GSL compatibility layer): every spin is one random sample, and `UxHwDoubleArgmin()` returns that configuration without optimizing. Each iteration of the Monte Carlo kernel (`src/kernel-monte-carlo.c`) therefore evaluates one random spin configuration. The samples show the energy distribution of random configurations, and the reported minimum energy is the lowest one found.

Simulated annealing (`-A`) optimizes in both builds. It flips one spin at a time, so on bin packing it can stop in a local minimum, such as a feasible packing with more bins than needed.

## Expected results

The exact minimum energies of the instances above are in the table in [Choosing a core](#choosing-a-core). For bin packing, the minimum energy is A times the fewest bins that hold all items, so with the default A = 1 it is the optimal number of bins. On the default instance, the minimum configuration decodes to two bins with loads 8 and 10.

## Repository structure

```
.
├── README.md                    # This file
├── Makefile                     # Native Monte Carlo build (make local-build)
├── signaloid.yaml               # Signaloid platform configuration
├── instances -> inputs/instances
├── inputs/
│   ├── README.md                # Instance file formats
│   └── instances/               # Bin packing, Max-Cut and QUBO instances
├── src/
│   ├── main.c                   # Entry point, problem setup and output
│   ├── kernel.c                 # Kernel parameters and the solver dispatch
│   ├── kernel-uxhw.c            # UxHw kernel (one solve)
│   ├── kernel-monte-carlo.c     # Monte Carlo kernel (one solve per iteration)
│   ├── uxhw-solver.c            # Distributional Ising solver (UxHwDoubleArgmin)
│   ├── sa-solver.c              # Simulated annealing solver
│   ├── bplib-parser.c           # Bin packing instance parser
│   ├── qubo-formulation.c       # Bin packing QUBO
│   ├── solution-decode.c        # Bin packing decoding
│   ├── maxcut-parser.c          # Max-Cut parser, QUBO and decoding
│   ├── qubo-parser.c            # Generic QUBO parser and decoding
│   ├── ising-convert.c          # QUBO to Ising conversion
│   ├── vscore.c                 # V-score
│   ├── utilities.c              # Command-line parsing
│   └── config.mk                # Source list for the Signaloid build
└── submodules/
    ├── common/                  # Command-line parsing and output routines
    └── compat/                  # UxHw compatibility layer for native builds
```

## References

1. Mohseni et al., "Ising machines as hardware solvers of combinatorial optimization problems." _Nature Reviews Physics_, 2022. [arXiv:2204.00276](https://arxiv.org/pdf/2204.00276)
2. Lo et al., "Ising machine based on electrically coupled CMOS ring oscillators." _Nature Electronics_ 6, 2023. [doi](https://www.nature.com/articles/s41928-023-01021-y)
3. Goto et al., "Combinatorial optimization by simulating adiabatic bifurcations." _Science Advances_, 2019. [arXiv:1805.05217](https://arxiv.org/pdf/1805.05217)
4. Chou et al., "Analog coupled oscillator based weighted Ising machine." _Scientific Reports_ 9, 2019. [doi](https://www.nature.com/articles/s41598-019-49699-5)
5. Belateche, "DIMPLE: Digital Ising Machines from Programmable Logic, Easily." 2024. [GitHub](https://github.com/zbelateche/digial-ising)
6. Lucas, "Ising formulations of many NP problems." _Frontiers in Physics_ 2:5, 2014.
7. Barahona, "On the computational complexity of Ising spin glass models." _J. Phys. A Math. Gen._ 15, 3241–3253, 1982.
8. Ratke, "List of QUBO formulations." [blog.xa0.de](https://blog.xa0.de/post/List-of-QUBO-formulations/)
9. ml-uhh/qubo-benchmark. [GitHub](https://github.com/ml-uhh/qubo-benchmark)
10. Lodewijks, "Mapping NP-hard and NP-complete optimisation problems to QUBO problems." 2020.
11. Glover et al., "Quantum Bridge Analytics I: a tutorial on formulating and using QUBO models." _Annals of Operations Research_, 2018.
12. Delorme, Iori, Martello, "BPPLIB: A library for bin packing and cutting stock problems." _Optimization Letters_ 12(2):235–250, 2018. [GitHub](https://github.com/mdelorme2/BPPLIB)
13. Delorme, Iori, Martello, "Bin Packing and Cutting Stock Problems: Mathematical Models and Exact Algorithms." _European Journal of Operational Research_ 255(1):1–20, 2016.
14. Wu et al., "Variational benchmarks for quantum many-body problems." _Science_ 386, 296–301, 2024. DOI: 10.1126/science.adg9774
15. [Signaloid Developer Documentation](https://docs.signaloid.io)
16. [UxHw API Reference](https://docs.signaloid.io/docs/uxhw-api/)
17. [Signaloid Technology Explainers](https://signaloid.com/technology-explainers)
18. "Distributional Computational Graphs: Error Bounds." _Signaloid Research_, Jan 2026. [signaloid.com](https://signaloid.com/research-articles/distributional-computational-graphs-error-bounds)
19. "A Tensor Train Approach for Deterministic Arithmetic Operations on Discrete Representations of Probability Distributions." _Signaloid Research_, Oct 2025.
20. D-Wave, "Portfolio Optimization." [GitHub](https://github.com/dwave-examples/portfolio-optimization). Apache-2.0 License.

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE).
