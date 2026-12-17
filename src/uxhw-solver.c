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
#include "uxhw-solver.h"
#include "common.h"

double
evaluateHamiltonian(
	const IsingInstance *   ising,
	const double *          spins)
{
	size_t  nn      = ising->numberOfSpins;
	double  energy  = ising->energyOffset;

	/*
	 *	Bias term: +sum_i h_i * s_i
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		if (ising->biasVector[ii] != 0.0)
		{
			energy += ising->biasVector[ii] * spins[ii];
		}
	}

	/*
	 *	Coupling term: +sum_{i<j} J_{ij} * s_i * s_j
	 *	Only iterate over upper triangle since J is symmetric.
	 *	Factor s_i out of each row: s_i * (sum_{j>i} J_{ij} * s_j), and skip
	 *	zero coefficients. Both are exact identities that shrink the graph.
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		double  rowSum  = 0.0;
		bool    rowUsed = false;

		for (size_t jj = ii + 1; jj < nn; jj++)
		{
			double coupling = ising->couplingMatrix[ii * nn + jj];

			if (coupling != 0.0)
			{
				rowSum  = rowUsed ? (rowSum + coupling * spins[jj]) : (coupling * spins[jj]);
				rowUsed = true;
			}
		}

		if (rowUsed)
		{
			energy += spins[ii] * rowSum;
		}
	}

	return energy;
}

IsingSolution
solveIsingUxhw(const IsingInstance * ising)
{
	IsingSolution   solution;
	size_t          nn = ising->numberOfSpins;
	double *        spins;
	double          hamiltonian;

	solution.numberOfSpins  = nn;
	solution.optimalSpins   = (double *) checkedMalloc(nn * sizeof(double), __FILE__, __LINE__);
	spins = (double *) checkedMalloc(nn * sizeof(double), __FILE__, __LINE__);

	/*
	 *	Initialize each spin as a distributional variable over {-1, +1}.
	 *	We use UxHwDoubleDistFromSamples with a two-element sample array.
	 *	On the Signaloid platform, this creates a proper distribution;
	 *	in MC compat mode, it randomly picks -1 or +1 with equal probability.
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		double spinSamples[2] = { -1.0, 1.0 };

		spins[ii] = UxHwDoubleDistFromSamples(spinSamples, 2);
	}

	/*
	 *	Evaluate the Ising Hamiltonian with distributional spin variables.
	 *	The result is itself a distributional quantity on the Signaloid platform.
	 */
	hamiltonian = evaluateHamiltonian(ising, spins);

	/*
	 *	Use UxHwDoubleArgmin to find the spin configuration that minimizes
	 *	the Hamiltonian. On the Signaloid platform, this extracts the mode
	 *	of the joint spin distribution conditioned on minimal energy.
	 *	In MC compat mode, this simply copies the current spin values.
	 */
	solution.minimumHamiltonian = UxHwDoubleArgmin(
		hamiltonian,
		spins,
		nn,
		solution.optimalSpins
	);

	free(spins);

	return solution;
}

void
freeIsingSolution(IsingSolution * solution)
{
	if (solution != NULL)
	{
		free(solution->optimalSpins);
		solution->optimalSpins  = NULL;
		solution->numberOfSpins = 0;
	}
}
