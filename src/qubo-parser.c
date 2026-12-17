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
#include <string.h>
#include <uxhw.h>
#include "qubo-parser.h"
#include "common.h"

BPQubo
parseQuboFile(const char * filePath)
{
	BPQubo  qubo = { .numberOfVariables = 0,    .numberOfItems  = 0,   .numberOfBins = 0,
		             .numberOfSlackBits = 0,
		             .penaltyA          = 0.0,  .penaltyB       = 0.0, .penaltyC     = 0.0,
		             .quboMatrix        = NULL, .constantOffset = 0.0 };
	FILE *  fp;
	size_t  nVars;
	size_t  nEntries;

	fp = fopen(filePath, "r");

	if (fp == NULL)
	{
		fprintf(stderr, "Error: Cannot open QUBO file '%s'.\n", filePath);

		return qubo;
	}

	/*
	 *	Read header: <n_variables> <n_nonzero_entries>
	 */
	if (fscanf(fp, "%zu %zu", &nVars, &nEntries) != 2)
	{
		fprintf(stderr, "Error: Failed to read header from '%s'.\n", filePath);
		fclose(fp);

		return qubo;
	}

	if (nVars == 0)
	{
		fprintf(stderr, "Error: Number of variables is 0 in '%s'.\n", filePath);
		fclose(fp);

		return qubo;
	}

	qubo.numberOfVariables  = nVars;
	qubo.quboMatrix         = (double *) checkedCalloc(nVars * nVars, sizeof(double), __FILE__, __LINE__);

	/*
	 *	Read entries: <i> <j> <value>  (1-based indexing in file)
	 */
	for (size_t kk = 0; kk < nEntries; kk++)
	{
		size_t  ii;
		size_t  jj;
		double  val;

		if (fscanf(fp, "%zu %zu %lf", &ii, &jj, &val) != 3)
		{
			fprintf(stderr, "Error: Failed to read entry %zu from '%s'.\n", kk + 1, filePath);
			freeBPQubo(&qubo);
			fclose(fp);

			return (BPQubo) { 0 };
		}

		/*
		 *	Convert from 1-based to 0-based indexing.
		 */
		if (ii < 1 || ii > nVars || jj < 1 || jj > nVars)
		{
			fprintf(
				stderr, "Error: Entry %zu has invalid indices (%zu, %zu) for %zu variables.\n",
				kk + 1, ii, jj, nVars
			);
			freeBPQubo(&qubo);
			fclose(fp);

			return (BPQubo) { 0 };
		}

		ii--;
		jj--;

		/*
		 *	Ensure upper-triangular storage: swap if needed.
		 */
		if (ii > jj)
		{
			size_t tmp = ii;

			ii  = jj;
			jj  = tmp;
		}

		qubo.quboMatrix[ii * nVars + jj] += val;
	}

	fclose(fp);

	return qubo;
}

GenericQuboSolution
decodeGenericQubo(
	const IsingSolution *   isingSolution,
	const BPQubo *          qubo)
{
	GenericQuboSolution solution;
	size_t              nn = qubo->numberOfVariables;

	solution.numberOfVariables  = nn;
	solution.binaryValues       = (int *) checkedMalloc(nn * sizeof(int), __FILE__, __LINE__);
	solution.objectiveValue     = qubo->constantOffset;

	/*
	 *	Convert spins to binary: x_i = (s_i + 1) / 2.
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		solution.binaryValues[ii] = (isingSolution->optimalSpins[ii] > 0.0) ? 1 : 0;
	}

	/*
	 *	Compute objective: x^T Q x + constant.
	 *	Since Q is upper-triangular, for i == j: Q[i][i] * x_i * x_i = Q[i][i] * x_i.
	 *	For i < j: Q[i][j] * x_i * x_j.
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		for (size_t jj = ii; jj < nn; jj++)
		{
			double qVal = qubo->quboMatrix[ii * nn + jj];

			if (qVal != 0.0)
			{
				solution.objectiveValue += qVal * solution.binaryValues[ii] * solution.binaryValues[jj];
			}
		}
	}

	return solution;
}

void
printGenericQuboSolution(const GenericQuboSolution * solution)
{
	printf("QUBO Solution:\n");
	printf("  Binary values: [");

	for (size_t ii = 0; ii < solution->numberOfVariables; ii++)
	{
		if (ii > 0)
		{
			printf(", ");
		}

		printf("%d", solution->binaryValues[ii]);
	}

	printf("]\n");
	printf("  Objective value: %.6" SignaloidParticleModifier "f\n", solution->objectiveValue);
}

void
freeGenericQuboSolution(GenericQuboSolution * solution)
{
	if (solution != NULL)
	{
		free(solution->binaryValues);
		solution->binaryValues      = NULL;
		solution->numberOfVariables = 0;
	}
}
