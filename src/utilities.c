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

#include <math.h>
#include <ctype.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <errno.h>
#include <assert.h>
#include "utilities.h"
#include "common.h"

/*
 *	Bin packing instance used when -f is not given. Relative to the demo
 *	root or to inputs/, which both hold an instances directory.
 */
static const char *const kDefaultBinPackingInstanceFile = "instances/small_test.bpp";

void
printUsage(void)
{
	fprintf(stderr, "Signaloid QUBO Ising Solver\n");
	fprintf(stderr, "\n");
	printCommonUsage();
	fprintf(
		stderr,
		"	[-P, --problem <problem type : bpp|maxcut|qubo (Default: bpp)>]\n"
		"	[-f, --instance-file <path to instance file : str (Default: instances/small_test.bpp, bpp only)>]\n"
		"	[-n, --num-bins <number of candidate bins : int (Default: first-fit decreasing bin count, BPP only)>]\n"
		"	[-a, --penalty-a <objective weight A : double (Default: %.1f, BPP only)>]\n"
		"	[-p, --penalty-b <assignment penalty B : double (Default: auto, BPP only)>]\n"
		"	[-c, --penalty-c <capacity penalty C : double (Default: auto, BPP only)>]\n"
		"	[-A, --annealing (Use simulated annealing solver instead of UxHw)]\n"
		"	[-D, --decode (Decode the best solution to domain-specific assignment)]\n"
		"	[-V, --vscore (Compute V-score quality metric after solving)]\n"
		"	[--print-matrices (Print QUBO and Ising matrices before computation)]\n",
		kDefaultPenaltyA
	);
	fprintf(stderr, "\n");
	fprintf(stderr, "Problem types (-P):\n");
	fprintf(stderr, "	bpp    = Bin packing (BPPLIB format)\n");
	fprintf(stderr, "	maxcut = Max-Cut (MQLib edge list format)\n");
	fprintf(stderr, "	qubo   = Generic QUBO (MQLib sparse format)\n");
	fprintf(stderr, "\n");
	fprintf(stderr, "Output selection via -S:\n");
	fprintf(stderr, "	0 = Minimum energy (minimum Ising Hamiltonian)\n");
	fprintf(stderr, "	1 = All outputs, and the minimum configuration (spin vector of the lowest-energy solution) (default)\n");
	fprintf(stderr, "\n");

	return;
}

/**
 *	@brief	Set the default values for the command line arguments.
 *
 *	@param	arguments	: command line arguments pointer.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
setDefaultCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
	*arguments = (CommandLineArguments) {
		.common             = (CommonCommandLineArguments) { 0 },
		.kernelParameters   = (KernelParameters) {
			.useSimulatedAnnealing = false,
		},
		.instanceFilePath   = "",
		.isInstanceFileSet  = false,
		.problemType        = kProblemTypeBinPacking,
		.numberOfBins       = 0,
		.penaltyA           = kDefaultPenaltyA,
		.penaltyB           = 0.0,
		.penaltyC           = 0.0,
		.enableDecode       = false,
		.enableVscore       = false,
		.printMatrices      = false,
	};
#pragma GCC diagnostic pop

	return kCommonConstantReturnTypeSuccess;
}

#ifdef NO_OS_AVAILABLE
CommonConstantReturnType
setNoOSCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fputs("Error: The provided pointer to arguments is NULL.\n", stderr);

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Start from the defaults so that every demo-specific field is
	 *	initialized, then override the ones the no-OS build fixes. The
	 *	`common` sub-struct is zeroed by this call, so it is set explicitly
	 *	below. The no-OS build cannot read files, so `main()` uses the
	 *	built-in copy of the default bin packing instance.
	 */
	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	snprintf(arguments->instanceFilePath, kCommonConstantMaxCharsPerFilepath, "%s", kDefaultBinPackingInstanceFile);
	arguments->isInstanceFileSet = true;

	arguments->common.numberOfMonteCarloIterations  = 1;
	arguments->common.outputSelect                  = kOutputVariableIndexMax;
	arguments->common.isTimingEnabled               = false;
	arguments->common.isMonteCarloMode              = false;
	arguments->common.isOutputJSONMode              = false;
	arguments->common.isWriteToFileEnabled          = false;
	arguments->common.isInputFromFileEnabled        = false;

	return kCommonConstantReturnTypeSuccess;
}
#endif

CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments)
{
#ifdef NO_OS_AVAILABLE
	/*
	 *	The no-OS build has no command line to parse, so ignore `argc` and
	 *	`argv` and use the hard-coded configuration instead.
	 */
	(void) argc;
	(void) argv;

	puts("Using hard coded command line arguments");

	return setNoOSCommandLineArguments(arguments);

#else
	const char *    problemTypeArg  = NULL;
	const char *    instanceFileArg = NULL;
	const char *    numBinsArg      = NULL;
	const char *    penaltyAArg     = NULL;
	const char *    penaltyBArg     = NULL;
	const char *    penaltyCArg     = NULL;
	bool            useAnnealing    = false;
	bool            enableDecode    = false;
	bool            enableVscore    = false;
	bool            printMatrices   = false;

	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	DemoOption options[] = {
		{ .opt = "P",  .optAlternative = "problem",        .hasArg = true,  .foundArg = &problemTypeArg,  .foundOpt = NULL           },
		{ .opt = "f",  .optAlternative = "instance-file",  .hasArg = true,  .foundArg = &instanceFileArg, .foundOpt = NULL           },
		{ .opt = "n",  .optAlternative = "num-bins",       .hasArg = true,  .foundArg = &numBinsArg,      .foundOpt = NULL           },
		{ .opt = "a",  .optAlternative = "penalty-a",      .hasArg = true,  .foundArg = &penaltyAArg,     .foundOpt = NULL           },
		{ .opt = "p",  .optAlternative = "penalty-b",      .hasArg = true,  .foundArg = &penaltyBArg,     .foundOpt = NULL           },
		{ .opt = "c",  .optAlternative = "penalty-c",      .hasArg = true,  .foundArg = &penaltyCArg,     .foundOpt = NULL           },
		{ .opt = "A",  .optAlternative = "annealing",      .hasArg = false, .foundArg = NULL,             .foundOpt = &useAnnealing  },
		{ .opt = "D",  .optAlternative = "decode",         .hasArg = false, .foundArg = NULL,             .foundOpt = &enableDecode  },
		{ .opt = "V",  .optAlternative = "vscore",         .hasArg = false, .foundArg = NULL,             .foundOpt = &enableVscore  },
		{ .opt = NULL, .optAlternative = "print-matrices", .hasArg = false, .foundArg = NULL,             .foundOpt = &printMatrices },
		{ 0 },
	};

	if (parseArgs(argc, argv, &arguments->common, options) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: Parsing command line arguments failed.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isHelpEnabled)
	{
		printUsage();

		exit(EXIT_SUCCESS);
	}

	arguments->kernelParameters.useSimulatedAnnealing = useAnnealing;
	arguments->enableDecode     = enableDecode;
	arguments->enableVscore     = enableVscore;
	arguments->printMatrices    = printMatrices;

	/*
	 *	If no output is selected, set `outputSelect` to `kOutputVariableIndexMax`.
	 *	This prints all outputs and the minimum configuration.
	 */
	if (!arguments->common.isOutputSelected)
	{
		arguments->common.outputSelect = kOutputVariableIndexMax;
	}

	/*
	 *	When `outputSelect` is set to `kOutputVariableIndexMax`, we cannot be in Monte Carlo mode.
	 */
	if (arguments->common.outputSelect == kOutputVariableIndexMax)
	{
		if (arguments->common.isMonteCarloMode)
		{
			fprintf(stderr, "Error: Please select a single output when in Monte Carlo mode.\n");

			return kCommonConstantReturnTypeError;
		}
	}
	/*
	 *	Selected output can never be greater than `kOutputVariableIndexMax`.
	 */
	else if (arguments->common.outputSelect > kOutputVariableIndexMax)
	{
		fprintf(stderr, "Error: Output selection (-S) must be in range [0, %d].\n", kOutputVariableIndexMax);
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Parse problem type (default: bpp).
	 */
	if (problemTypeArg != NULL)
	{
		if (strcmp(problemTypeArg, "bpp") == 0)
		{
			arguments->problemType = kProblemTypeBinPacking;
		}
		else if (strcmp(problemTypeArg, "maxcut") == 0)
		{
			arguments->problemType = kProblemTypeMaxCut;
		}
		else if (strcmp(problemTypeArg, "qubo") == 0)
		{
			arguments->problemType = kProblemTypeQubo;
		}
		else
		{
			fprintf(
				stderr, "Error: Unknown problem type '%s'. Use 'bpp', 'maxcut', or 'qubo'.\n",
				problemTypeArg
			);
			printUsage();

			return kCommonConstantReturnTypeError;
		}
	}

	/*
	 *	Parse instance file path (required).
	 */
	if (instanceFileArg != NULL)
	{
		int ret = snprintf(arguments->instanceFilePath, kCommonConstantMaxCharsPerFilepath, "%s", instanceFileArg);

		if ((ret < 0) || (ret >= kCommonConstantMaxCharsPerFilepath))
		{
			fprintf(stderr, "Error: Instance file path too long.\n");

			return kCommonConstantReturnTypeError;
		}

		arguments->isInstanceFileSet = true;
	}

	/*
	 *	Bin packing falls back to a bundled instance, so the demo runs without
	 *	arguments (the accuracy harness runs it that way). The other problem
	 *	types still need an explicit -f.
	 */
	if (!arguments->isInstanceFileSet && (arguments->problemType == kProblemTypeBinPacking))
	{
		snprintf(arguments->instanceFilePath, kCommonConstantMaxCharsPerFilepath, "%s", kDefaultBinPackingInstanceFile);
		arguments->isInstanceFileSet = true;
	}

	if (!arguments->isInstanceFileSet)
	{
		fprintf(stderr, "Error: Instance file (-f) is required for -P maxcut and -P qubo.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Parse optional number of bins.
	 */
	if (numBinsArg != NULL)
	{
		int numBins;

		if (parseIntChecked(numBinsArg, &numBins) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: Number of bins must be a positive integer.\n");

			return kCommonConstantReturnTypeError;
		}

		if (numBins <= 0)
		{
			fprintf(stderr, "Error: Number of bins must be positive.\n");

			return kCommonConstantReturnTypeError;
		}

		arguments->numberOfBins = (size_t) numBins;
	}

	/*
	 *	Parse optional penalty weights.
	 */
	if (penaltyAArg != NULL)
	{
		if (parseDoubleChecked(penaltyAArg, &arguments->penaltyA) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: Penalty A must be a real number.\n");

			return kCommonConstantReturnTypeError;
		}
	}

	if (penaltyBArg != NULL)
	{
		if (parseDoubleChecked(penaltyBArg, &arguments->penaltyB) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: Penalty B must be a real number.\n");

			return kCommonConstantReturnTypeError;
		}
	}

	if (penaltyCArg != NULL)
	{
		if (parseDoubleChecked(penaltyCArg, &arguments->penaltyC) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: Penalty C must be a real number.\n");

			return kCommonConstantReturnTypeError;
		}
	}

	return kCommonConstantReturnTypeSuccess;

#endif
}
