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
#include <stdbool.h>
#include <uxhw.h>
#include "solution-decode.h"
#include "common.h"

BPSolution
decodeSolution(
	const IsingSolution *   isingSolution,
	const BPInstance *      instance,
	size_t                  numberOfBins)
{
	BPSolution  solution;
	size_t      nItems  = instance->numberOfItems;
	size_t      nBins   = numberOfBins;

	solution.numberOfBins   = nBins;
	solution.assignment     = (int *) checkedMalloc(nItems * sizeof(int), __FILE__, __LINE__);
	solution.binLoads       = (double *) checkedCalloc(nBins, sizeof(double), __FILE__, __LINE__);
	solution.binsUsed       = 0;
	solution.isFeasible     = true;

	/*
	 *	Convert spins to binary assignment variables.
	 *	x_{ij} = (s_{ij} + 1) / 2, where spin index for x_{ij} is i * nBins + j.
	 *
	 *	Each item goes into the first bin j with x_{ij} = 1. An item with no
	 *	such bin is unassigned (assignment -1), and an item with more than
	 *	one is put in the first. Either breaks the assignment constraint, so
	 *	the packing is infeasible.
	 */
	for (size_t ii = 0; ii < nItems; ii++)
	{
		int     assignedBin         = -1;
		size_t  numberOfAssignments = 0;

		for (size_t jj = 0; jj < nBins; jj++)
		{
			size_t spinIndex = ii * nBins + jj;

			if (isingSolution->optimalSpins[spinIndex] > 0.0)
			{
				if (numberOfAssignments == 0)
				{
					assignedBin = (int) jj;
				}

				numberOfAssignments++;
			}
		}

		solution.assignment[ii] = assignedBin;

		if (numberOfAssignments != 1)
		{
			solution.isFeasible = false;
		}

		if (assignedBin >= 0)
		{
			solution.binLoads[assignedBin] += (double) instance->weights[ii];
		}
	}

	/*
	 *	Count bins used and check capacity feasibility.
	 */
	for (size_t jj = 0; jj < nBins; jj++)
	{
		if (solution.binLoads[jj] > 0.0)
		{
			solution.binsUsed++;
		}

		if (solution.binLoads[jj] > (double) instance->binCapacity)
		{
			solution.isFeasible = false;
		}
	}

	return solution;
}

void
printBPSolution(
	const BPSolution *  solution,
	const BPInstance *  instance)
{
	printf("Bin Packing Solution:\n");
	printf("  Bins used: %zu\n", solution->binsUsed);
	printf("  Feasible:  %s\n", solution->isFeasible ? "yes" : "NO");
	printf("\n");

	/*
	 *	Print item assignments.
	 */
	printf("  Item assignments:\n");

	for (size_t ii = 0; ii < instance->numberOfItems; ii++)
	{
		if (solution->assignment[ii] < 0)
		{
			printf("    Item %zu (weight %d) -> not assigned\n", ii, instance->weights[ii]);
		}
		else
		{
			printf("    Item %zu (weight %d) -> Bin %d\n", ii, instance->weights[ii], solution->assignment[ii]);
		}
	}

	printf("\n");

	/*
	 *	Print bin loads.
	 */
	printf("  Bin loads (capacity %zu):\n", instance->binCapacity);

	for (size_t jj = 0; jj < solution->numberOfBins; jj++)
	{
		if (solution->binLoads[jj] > 0.0)
		{
			printf(
				"    Bin %zu: %.0" SignaloidParticleModifier "f / %zu%s\n",
				jj,
				solution->binLoads[jj],
				instance->binCapacity,
				solution->binLoads[jj] > (double) instance->binCapacity ? " [OVERLOADED]" : ""
			);
		}
	}
}

void
freeBPSolution(BPSolution * solution)
{
	if (solution != NULL)
	{
		free(solution->assignment);
		free(solution->binLoads);
		solution->assignment    = NULL;
		solution->binLoads      = NULL;
	}
}
