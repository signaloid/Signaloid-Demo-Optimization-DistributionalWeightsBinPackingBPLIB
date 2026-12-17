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
#include "ising-convert.h"
#include "common.h"

IsingInstance
quboToIsing(const BPQubo * qubo)
{
	IsingInstance   ising;
	size_t          nn  = qubo->numberOfVariables;
	double *        qq  = qubo->quboMatrix;

	ising.numberOfSpins     = nn;
	ising.couplingMatrix    = (double *) checkedCalloc(nn * nn, sizeof(double), __FILE__, __LINE__);
	ising.biasVector        = (double *) checkedCalloc(nn, sizeof(double), __FILE__, __LINE__);
	ising.energyOffset      = 0.0;

	/*
	 *	Conversion from QUBO (x_i in {0,1}) to Ising (s_i in {-1,+1}).
	 *
	 *	Using x_i = (s_i + 1) / 2, the QUBO objective E = sum_{i<=j} Q_{ij} * x_i * x_j
	 *	transforms to the Ising Hamiltonian:
	 *
	 *	  H = offset - sum_i h_i * s_i - sum_{i<j} J_{ij} * s_i * s_j
	 *
	 *	The QUBO matrix here is upper-triangular: Q_{ij} is stored for i <= j only.
	 *	Off-diagonal entries with i > j are zero in the stored matrix.
	 */

	/*
	 *	Coupling matrix J_{ij} = Q_{ij} / 4  for i != j.
	 *	We symmetrize: J_{ij} = J_{ji} = Q_{ij} / 4  (since Q is upper-triangular).
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		for (size_t jj = ii + 1; jj < nn; jj++)
		{
			double jVal = qq[ii * nn + jj] / 4.0;

			ising.couplingMatrix[ii * nn + jj]  = jVal;
			ising.couplingMatrix[jj * nn + ii]  = jVal;
		}
	}

	/*
	 *	Bias vector h_i = Q_{ii}/2 + sum_{j!=i} Q_{ij}/4
	 *
	 *	Since Q is upper-triangular, sum_{j!=i} Q_{ij} means:
	 *	  sum_{j>i} Q_{ij}  (entries in the same row, right of diagonal)
	 *	For entries with j < i, Q_{ji} would be the stored value
	 *	but since we stored upper-triangular, Q_{j,i} is stored at [j][i].
	 *
	 *	Actually, the Q matrix we built above stores entries only where row <= col
	 *	in the upper triangle. So for the bias:
	 *	  h_i = Q_{ii}/2 + sum_{j>i} Q_{ij}/4 + sum_{j<i} Q_{ji}/4
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		double hVal = qq[ii * nn + ii] / 2.0;

		for (size_t jj = 0; jj < nn; jj++)
		{
			if (jj != ii)
			{
				/*
				 *	For upper-triangular Q: if jj > ii, entry is Q[ii][jj].
				 *	If jj < ii, entry is Q[jj][ii].
				 */
				if (jj > ii)
				{
					hVal += qq[ii * nn + jj] / 4.0;
				}
				else
				{
					hVal += qq[jj * nn + ii] / 4.0;
				}
			}
		}

		ising.biasVector[ii] = hVal;
	}

	/*
	 *	Energy offset from the QUBO-to-Ising substitution:
	 *	  matrix_offset = Tr(Q)/2 + sum_{i<j} Q_{ij}/4
	 *
	 *	Plus the QUBO constant offset (B * nItems from the assignment
	 *	constraint's constant "+1" term, which is not in the matrix).
	 *	Together: offset = matrix_offset + qubo->constantOffset
	 */
	{
		double  traceQ      = 0.0;
		double  upperTriSum = 0.0;

		for (size_t ii = 0; ii < nn; ii++)
		{
			traceQ += qq[ii * nn + ii];

			for (size_t jj = ii + 1; jj < nn; jj++)
			{
				upperTriSum += qq[ii * nn + jj];
			}
		}

		ising.energyOffset = traceQ / 2.0 + upperTriSum / 4.0 + qubo->constantOffset;
	}

	return ising;
}

void
printIsingInstance(const IsingInstance * ising)
{
	size_t nn = ising->numberOfSpins;

	printf("Ising Instance: %zu spins, offset = %.6" SignaloidParticleModifier "f\n\n", nn, ising->energyOffset);

	printf("Bias vector h:\n");

	for (size_t ii = 0; ii < nn; ii++)
	{
		if (ising->biasVector[ii] != 0.0)
		{
			printf("  h[%zu] = %+.6" SignaloidParticleModifier "f\n", ii, ising->biasVector[ii]);
		}
	}

	printf("\n");

	printf("Coupling matrix J (non-zero upper triangle):\n");

	for (size_t ii = 0; ii < nn; ii++)
	{
		for (size_t jj = ii + 1; jj < nn; jj++)
		{
			if (ising->couplingMatrix[ii * nn + jj] != 0.0)
			{
				printf("  J[%zu,%zu] = %+.6" SignaloidParticleModifier "f\n", ii, jj, ising->couplingMatrix[ii * nn + jj]);
			}
		}
	}
}

void
freeIsingInstance(IsingInstance * ising)
{
	if (ising != NULL)
	{
		free(ising->couplingMatrix);
		free(ising->biasVector);
		ising->couplingMatrix   = NULL;
		ising->biasVector       = NULL;
		ising->numberOfSpins    = 0;
	}
}
