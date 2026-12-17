# Source code

## main.c
Entry point. Reads the instance file, builds the QUBO and the Ising model, calls the UxHw or the Monte Carlo kernel, and prints the results.

## kernel.c/h
The kernel parameters, the output indices, and `solveIsing()`, which solves the Ising model once with the UxHw solver or with simulated annealing.

## kernel-uxhw.c/h
The UxHw kernel. Solves the Ising model once.

## kernel-monte-carlo.c/h
The Monte Carlo kernel. Solves the Ising model once per Monte Carlo iteration and keeps the best solution.

## uxhw-solver.c/h
The distributional Ising solver. It gives each spin a distribution over {-1, +1}, evaluates the Ising Hamiltonian, and finds the minimizing spin configuration with `UxHwDoubleArgmin()`.

## sa-solver.c/h
The simulated annealing solver (`-A`).

## bplib-parser.c/h, qubo-formulation.c/h, solution-decode.c/h
Bin packing: the instance parser, the QUBO formulation (with slack bits so that the capacity constraint is an inequality, and the first-fit decreasing default for the number of bins), and the decoding of a spin configuration into bin assignments with a feasibility check.

## maxcut-parser.c/h
Max-Cut: the instance parser, the QUBO formulation, and the decoding of a spin configuration into a cut.

## qubo-parser.c/h
Generic QUBO: the instance parser and the decoding of a spin configuration into binary values.

## ising-convert.c/h
The conversion from a QUBO to an Ising model.

## vscore.c/h
The V-score quality metric (`-V`).

## utilities.c/h
These contain utility methods for parsing, setting, and reporting
the usage of demo-specific command-line arguments of C/C++ demo applications.
These methods call similar methods from `common.c` for handling
command-line arguments common to all of our C/C++ demo applications.

## common.c/h
These contain utility methods for parsing, setting, and reporting
the usage of command-line arguments common to all of our C/C++ demo applications,
as well as other methods that we commonly use across our
C/C++ demo applications, e.g., standard methods for I/O handling. These
source files are symlinks to the original files contained in the repository
[Signaloid-Demo-CommonUtilityRoutines](https://github.com/signaloid/Signaloid-Demo-CommonUtilityRoutines)
which is included as a submodule in `submodules/common`.

## uxhw.c/h
These contain methods that implement the probabilistic versions of the methods
in the UxHw API (e.g., `UxHwDoubleGaussDist`) and uses the GNU Scientific Library (GSL)
random number generators to achieve that. This allows building our C/C++ demo applications
natively (i.e., on conventional architectures) and running native Monte Carlo evaluations
of our C/C++ demo applications without modifying the source code.
These source files are symlinks to the original files and are contained in the repository
[Signaloid-Demo-UxHwCompatibilityForNativeExecution](https://github.com/signaloid/Signaloid-Demo-UxHwCompatibilityForNativeExecution)
which is included as a submodule in `submodules/compat`.

## config.mk
Signaloid cores use this file to identify the source codes they will use when
building the C/C++ demo application.

# To Build Natively on Non-Signaloid Platforms

Run `make local-build` in the repository root. It builds `demo-native-mc` and needs GSL.
