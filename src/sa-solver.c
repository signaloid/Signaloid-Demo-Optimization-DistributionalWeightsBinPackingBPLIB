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
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "sa-solver.h"
#include "common.h"

/**
 *	@brief	Find the maximum absolute value in the coupling matrix and bias vector.
 *
 *	Used to auto-scale the initial temperature so the SA starts in a
 *	regime where most moves are accepted.
 *
 *	@param	ising	: The Ising instance.
 *	@return		: max(max|h_i|, max|J_ij|).
 */
static double
findMaxCoefficient(const IsingInstance * ising)
{
	size_t  nn      = ising->numberOfSpins;
	double  maxVal  = 0.0;

	for (size_t ii = 0; ii < nn; ii++)
	{
		double absH = fabs(ising->biasVector[ii]);

		if (absH > maxVal)
		{
			maxVal = absH;
		}
	}

	for (size_t ii = 0; ii < nn; ii++)
	{
		for (size_t jj = ii + 1; jj < nn; jj++)
		{
			double absJ = fabs(ising->couplingMatrix[ii * nn + jj]);

			if (absJ > maxVal)
			{
				maxVal = absJ;
			}
		}
	}

	return maxVal;
}

SAParameters
defaultSAParameters(const IsingInstance * ising)
{
	double          maxCoeff = findMaxCoefficient(ising);
	SAParameters    params;

	params.initialTemperature   = 2.0 * ((maxCoeff > 0.0) ? maxCoeff : 1.0);
	params.finalTemperature     = 1e-6;
	params.coolingRate          = 0.995;
	params.sweepsPerTemperature = 1;

	return params;
}

/**
 *	@brief	Compute the energy change from flipping spin k.
 *
 *	deltaE = H(flip k) - H(current) = -2 * s_k * (h_k + sum_j J_{kj} * s_j)
 *
 *	This is O(N) per flip, but avoids recomputing the full Hamiltonian.
 *
 *	@param	ising	: The Ising instance.
 *	@param	spins	: Current spin configuration.
 *	@param	kk	: Index of the spin to flip.
 *	@return		: Energy change if spin kk is flipped.
 */
static double
computeDeltaEnergy(
	const IsingInstance *   ising,
	const double *          spins,
	size_t                  kk)
{
	size_t  nn          = ising->numberOfSpins;
	double  localField  = ising->biasVector[kk];

	for (size_t jj = 0; jj < nn; jj++)
	{
		if (jj != kk)
		{
			localField += ising->couplingMatrix[kk * nn + jj] * spins[jj];
		}
	}

	return -2.0 * spins[kk] * localField;
}

IsingSolution
solveIsingSA(
	const IsingInstance *   ising,
	const SAParameters *    params)
{
	IsingSolution   solution;
	size_t          nn = ising->numberOfSpins;
	double *        spins;
	double *        bestSpins;
	double          energy;
	double          bestEnergy;
	double          temperature;

	solution.numberOfSpins  = nn;
	solution.optimalSpins   = (double *) checkedMalloc(nn * sizeof(double), __FILE__, __LINE__);
	spins       = (double *) checkedMalloc(nn * sizeof(double), __FILE__, __LINE__);
	bestSpins   = (double *) checkedMalloc(nn * sizeof(double), __FILE__, __LINE__);

	/*
	 *	Initialize spins randomly in {-1, +1}.
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		spins[ii] = (rand() % 2 == 0) ? -1.0 : 1.0;
	}

	/*
	 *	Compute initial energy using the full Hamiltonian.
	 */
	energy      = evaluateHamiltonian(ising, spins);
	bestEnergy  = energy;
	memcpy(bestSpins, spins, nn * sizeof(double));

	/*
	 *	Geometric cooling: T = T_init * coolingRate^step.
	 */
	temperature = params->initialTemperature;

	while (temperature > params->finalTemperature)
	{
		for (size_t sweep = 0; sweep < params->sweepsPerTemperature; sweep++)
		{
			for (size_t flip = 0; flip < nn; flip++)
			{
				size_t  kk      = (size_t) rand() % nn;
				double  deltaE  = computeDeltaEnergy(ising, spins, kk);

				if (deltaE < 0.0)
				{
					/*
					 *	Accept improving move.
					 */
					spins[kk]   = -spins[kk];
					energy      += deltaE;
				}
				else
				{
					/*
					 *	Accept worsening move with Boltzmann probability.
					 */
					double randomVal = (double) rand() / (double) RAND_MAX;

					if (randomVal < exp(-deltaE / temperature))
					{
						spins[kk]   = -spins[kk];
						energy      += deltaE;
					}
				}

				/*
				 *	Track best configuration seen.
				 */
				if (energy < bestEnergy)
				{
					bestEnergy = energy;
					memcpy(bestSpins, spins, nn * sizeof(double));
				}
			}
		}

		temperature *= params->coolingRate;
	}

	memcpy(solution.optimalSpins, bestSpins, nn * sizeof(double));
	solution.minimumHamiltonian = bestEnergy;

	free(spins);
	free(bestSpins);

	return solution;
}
