/*
 *	Copyright (c) 2024-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <math.h>
#include <time.h>
#include <uxhw.h>
#include "utilities.h"
#include "bplib-parser.h"
#include "qubo-formulation.h"
#include "ising-convert.h"
#include "uxhw-solver.h"
#include "kernel.h"
#include "kernel-uxhw.h"
#include "kernel-monte-carlo.h"
#include "solution-decode.h"
#include "vscore.h"
#include "maxcut-parser.h"
#include "qubo-parser.h"

#ifdef NO_OS_AVAILABLE

void
returnZeroNoOS(void);
#endif

static const kOutputVariableTypeIndex kOutputVariableTypes[kOutputVariableIndexMax] = {
	kOutputVariableTypeDistribution,
};

static const char * kOutputVariableNames[kOutputVariableIndexMax] = {
	"outputVariables[0]",
};

static const char * kOutputVariableDescriptions[kOutputVariableIndexMax] = {
	"Minimum Ising Hamiltonian",
};

/**
 *	@brief	Print the minimum configuration as a spin vector.
 *
 *	@param	bestSolution	: The best Ising solution from the solver.
 */
static void
printMinimumConfiguration(const IsingSolution * bestSolution)
{
	printf("\n=== Minimum Configuration ===\n");
	printf("Spins (%zu):", bestSolution->numberOfSpins);

	/*
	 *	The minimizing spins are single values (+1 or -1), so print them as
	 *	integers. Printed as `double`, each would carry its distribution.
	 */
	for (size_t ii = 0; ii < bestSolution->numberOfSpins; ii++)
	{
		printf(" %+d", (int) bestSolution->optimalSpins[ii]);
	}

	printf("\n");

	return;
}

/**
 *	@brief	Find the maximum weight in a bin packing instance.
 *
 *	@param	instance	: The bin packing instance.
 *	@return			: The maximum item weight.
 */
static double
findMaxWeight(const BPInstance * instance)
{
	double maxWeight = 0.0;

	for (size_t ii = 0; ii < instance->numberOfItems; ii++)
	{
		if ((double) instance->weights[ii] > maxWeight)
		{
			maxWeight = (double) instance->weights[ii];
		}
	}

	return maxWeight;
}

/**
 *	@brief	Decode the best solver result into a domain-specific solution.
 *
 *	Dispatches to the appropriate decoder based on problemType.
 *
 *	@param	bestSolution	: The best Ising solution from the solver.
 *	@param	arguments	: Command line arguments (for problemType).
 *	@param	bpInstance	: Bin packing instance (used if BPP).
 *	@param	mcInstance	: Max-Cut instance (used if MaxCut).
 *	@param	qubo		: QUBO matrix (used if generic QUBO).
 *	@param	numberOfBins	: Number of bins (used if BPP).
 */
static void
decodeSolverResult(
	const IsingSolution *           bestSolution,
	const CommandLineArguments *    arguments,
	const BPInstance *              bpInstance,
	const MaxCutInstance *          mcInstance,
	const BPQubo *                  qubo,
	size_t                          numberOfBins)
{
	printf("\n=== Decoded Solution ===\n");
	printf("Minimum Hamiltonian: %.6" SignaloidParticleModifier "f\n\n", bestSolution->minimumHamiltonian);

	switch (arguments->problemType)
	{
		case kProblemTypeBinPacking:
		{
			BPSolution decoded = decodeSolution(bestSolution, bpInstance, numberOfBins);

			printBPSolution(&decoded, bpInstance);
			freeBPSolution(&decoded);
			break;
		}

		case kProblemTypeMaxCut:
		{
			MaxCutSolution decoded = decodeMaxCutSolution(bestSolution, mcInstance);

			printMaxCutSolution(&decoded, mcInstance);
			freeMaxCutSolution(&decoded);
			break;
		}

		case kProblemTypeQubo:
		{
			GenericQuboSolution decoded = decodeGenericQubo(bestSolution, qubo);

			printGenericQuboSolution(&decoded);
			freeGenericQuboSolution(&decoded);
			break;
		}

		default:
		{
			fprintf(stderr, "Error: Unknown problem type for decode.\n");
			break;
		}
	}

	return;
}

/**
 *	@brief	Parse and formulate for bin packing problem type.
 */
static int
setupBinPacking(
	const CommandLineArguments *    arguments,
	BPQubo *                        qubo,
	BPInstance *                    bpInstance,
	size_t *                        numberOfBinsOut)
{
	size_t  numberOfBins;
	double  maxWeight;
	double  penaltyA;
	double  penaltyB;
	double  penaltyC;

#ifdef NO_OS_AVAILABLE
	/*
	 *	The no-OS build cannot read files, so it uses the built-in copy of the
	 *	default instance.
	 */
	*bpInstance = defaultBplibInstance();
#else
	*bpInstance = parseBplibInstance(arguments->instanceFilePath);
#endif

	if (bpInstance->weights == NULL)
	{
		return EXIT_FAILURE;
	}

	numberOfBins = (arguments->numberOfBins > 0) ? arguments->numberOfBins : calculateFirstFitDecreasingNumberOfBins(bpInstance);

	maxWeight   = findMaxWeight(bpInstance);
	penaltyA    = arguments->penaltyA;
	penaltyB    = (arguments->penaltyB > 0.0) ? arguments->penaltyB : 10.0 * maxWeight;
	penaltyC    = (arguments->penaltyC > 0.0) ? arguments->penaltyC : 10.0 * maxWeight;

	printf(
		"Instance:           %s (%zu items, capacity %zu)\n",
		arguments->instanceFilePath, bpInstance->numberOfItems, bpInstance->binCapacity
	);
	printf(
		"Candidate bins:     %zu\n",
		numberOfBins
	);
	printf(
		"Penalty weights:    A=%.2" SignaloidParticleModifier "f (bin-count objective), B=%.2" SignaloidParticleModifier "f (assignment), C=%.2" SignaloidParticleModifier "f (capacity)\n",
		penaltyA, penaltyB, penaltyC
	);
	printf("\n");

	*qubo               = formulateQubo(bpInstance, numberOfBins, penaltyA, penaltyB, penaltyC);
	*numberOfBinsOut    = numberOfBins;

	return EXIT_SUCCESS;
}

/**
 *	@brief	Parse and formulate for Max-Cut problem type.
 */
static int
setupMaxCut(
	const CommandLineArguments *    arguments,
	BPQubo *                        qubo,
	MaxCutInstance *                mcInstance)
{
	*mcInstance = parseMaxCutInstance(arguments->instanceFilePath);

	if (mcInstance->edgeFrom == NULL)
	{
		return EXIT_FAILURE;
	}

	printf(
		"Instance:           %s (Max-Cut: %zu vertices, %zu edges)\n\n",
		arguments->instanceFilePath, mcInstance->numberOfVertices, mcInstance->numberOfEdges
	);

	*qubo = formulateMaxCutQubo(mcInstance);

	return EXIT_SUCCESS;
}

/**
 *	@brief	Parse for generic QUBO problem type.
 */
static int
setupGenericQubo(
	const CommandLineArguments *    arguments,
	BPQubo *                        qubo)
{
	*qubo = parseQuboFile(arguments->instanceFilePath);

	if (qubo->quboMatrix == NULL)
	{
		return EXIT_FAILURE;
	}

	printf(
		"Instance:           %s (Generic QUBO: %zu variables)\n\n",
		arguments->instanceFilePath, qubo->numberOfVariables
	);

	return EXIT_SUCCESS;
}

int
main(int argc, char *  argv[])
{
	CommandLineArguments    arguments       = (CommandLineArguments) { 0 };
	BPQubo                  qubo            = { 0 };
	BPInstance              bpInstance      = { 0 };
	MaxCutInstance          mcInstance      = { 0 };
	size_t                  numberOfBins    = 0;
	double                  outputVariables[kOutputVariableIndexMax] = { 0 };
	clock_t                 start                   = 0;
	clock_t                 end                     = 0;
	clock_t                 cpuTimeInClockTicks     = 0;
	double *                monteCarloOutputSamples = NULL;
	IsingSolution           bestSolution            = { .optimalSpins = NULL, .minimumHamiltonian = INFINITY, .numberOfSpins = 0 };

	/*
	 *	Get command line arguments.
	 */
	if (getCommandLineArguments(argc, argv, &arguments) != kCommonConstantReturnTypeSuccess)
	{
		return EXIT_FAILURE;
	}

	/*
	 *	Parse instance and formulate QUBO based on problem type.
	 */
	switch (arguments.problemType)
	{
		case kProblemTypeBinPacking:
		{
			if (setupBinPacking(&arguments, &qubo, &bpInstance, &numberOfBins) != EXIT_SUCCESS)
			{
				return EXIT_FAILURE;
			}
			break;
		}

		case kProblemTypeMaxCut:
		{
			if (setupMaxCut(&arguments, &qubo, &mcInstance) != EXIT_SUCCESS)
			{
				return EXIT_FAILURE;
			}
			break;
		}

		case kProblemTypeQubo:
		{
			if (setupGenericQubo(&arguments, &qubo) != EXIT_SUCCESS)
			{
				return EXIT_FAILURE;
			}
			break;
		}

		default:
		{
			fprintf(stderr, "Error: Unknown problem type %d.\n", arguments.problemType);

			return EXIT_FAILURE;
		}
	}

	/*
	 *	Convert QUBO to Ising (universal for all problem types).
	 */
	arguments.kernelParameters.ising = quboToIsing(&qubo);

	/*
	 *	Optionally print QUBO and Ising matrices.
	 */
	if (arguments.printMatrices)
	{
		printf("=== QUBO Formulation ===\n");
		printf("Variables: %zu\n\n", qubo.numberOfVariables);
		printQuboMatrix(&qubo);

		printf("\n=== Ising Model ===\n");
		printIsingInstance(&arguments.kernelParameters.ising);
		printf("\n");
	}

	/*
	 *	Monte Carlo output samples hold one sample per iteration. In UxHw
	 *	mode only the first element is used.
	 */
	monteCarloOutputSamples = (double *) checkedMalloc(
		arguments.common.numberOfMonteCarloIterations * sizeof(double),
		__FILE__,
		__LINE__
	);

	/*
	 *	Start timing if enabled.
	 */
	if (arguments.common.isTimingEnabled)
	{
		start = clock();
	}

	/*
	 *	Dispatch to the mode-specific kernel.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		calculateOutputMonteCarlo(
			&arguments.kernelParameters,
			arguments.common.numberOfMonteCarloIterations,
			outputVariables,
			monteCarloOutputSamples,
			&bestSolution
		);
	}
	else
	{
		calculateOutputUxHw(
			&arguments.kernelParameters,
			outputVariables,
			monteCarloOutputSamples,
			&bestSolution
		);
	}

	/*
	 *	Stop timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		end                 = clock();
		cpuTimeInClockTicks = end - start;
	}

	if ((arguments.common.outputSelect == kOutputVariableIndexMax) && (bestSolution.optimalSpins != NULL))
	{
		printMinimumConfiguration(&bestSolution);
	}

	if (arguments.enableDecode && (bestSolution.optimalSpins != NULL))
	{
		decodeSolverResult(&bestSolution, &arguments, &bpInstance, &mcInstance, &qubo, numberOfBins);
	}

	if (arguments.enableVscore)
	{
		const MeanAndVariance solverStats = calculateMeanAndVarianceOfDoubleSamples(
			monteCarloOutputSamples,
			arguments.common.numberOfMonteCarloIterations
		);
		const double    eInfinity   = computeEInfinity(&arguments.kernelParameters.ising);
		const double    vScore      = computeVScore(arguments.kernelParameters.ising.numberOfSpins, solverStats.mean, solverStats.variance, eInfinity);

		printf("\n=== V-Score ===\n");
		printf("Spins:         %zu\n", arguments.kernelParameters.ising.numberOfSpins);
		printf("E_infinity:    %.6" SignaloidParticleModifier "f\n", eInfinity);
		printf("V-score:       %.6" SignaloidParticleModifier "f\n", vScore);
	}

	/*
	 *	Print the minimum energy output.
	 */
	if (arguments.common.isOutputJSONMode)
	{
		printJSONFormattedOutput(
			&arguments.common,
			monteCarloOutputSamples,
			outputVariables,
			kOutputVariableDescriptions,
			kOutputVariableIndexMax,
			"QUBO Ising Solver",
			kOutputVariableTypes
		);
	}
	else
	{
		printHumanConsumableOutput(
			&arguments.common,
			kOutputVariableIndexMax,
			outputVariables,
			kOutputVariableNames,
			kOutputVariableDescriptions,
			monteCarloOutputSamples,
			kOutputVariableTypes
		);
	}

	/*
	 *	Print timing result.
	 */
	if (arguments.common.isTimingEnabled)
	{
		printf("\nCPU time used: %" SignaloidParticleModifier "lf seconds\n", ((double) cpuTimeInClockTicks) / CLOCKS_PER_SEC);
	}

	/*
	 *	Save Monte Carlo outputs in an output file.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		saveMonteCarloDoubleDataToDataDotOutFile(
			monteCarloOutputSamples,
			((uint64_t) cpuTimeInClockTicks) * 1000000 / CLOCKS_PER_SEC,
			arguments.common.numberOfMonteCarloIterations
		);
	}

	free(monteCarloOutputSamples);
	freeIsingSolution(&bestSolution);
	freeIsingInstance(&arguments.kernelParameters.ising);
	freeBPQubo(&qubo);
	freeBPInstance(&bpInstance);
	freeMaxCutInstance(&mcInstance);
#ifdef NO_OS_AVAILABLE
	returnZeroNoOS();
#else

	return EXIT_SUCCESS;

#endif
}
