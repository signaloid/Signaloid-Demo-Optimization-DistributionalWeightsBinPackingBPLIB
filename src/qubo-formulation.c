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
#include <math.h>
#include <uxhw.h>
#include "qubo-formulation.h"
#include "common.h"

/**
 *	@brief	Helper to access the QUBO matrix entry Q[row][col] in a flat array.
 *		The matrix is stored as full N x N but we only write to the upper triangle
 *		(row <= col) when building. For row > col, we accumulate into Q[col][row].
 */
static inline size_t
quboIndex(size_t row, size_t col, size_t numberOfVariables)
{
	return row * numberOfVariables + col;
}

/**
 *	@brief	Get the number of slack bits per bin for the capacity inequality.
 *
 *	@param	capacity	: Bin capacity.
 *	@return	size_t		: Number of bits to encode an integer slack in [0, floor(capacity)].
 */
static size_t
calculateNumberOfSlackBitsPerBin(double capacity)
{
	size_t  numberOfBits    = 0;
	double  covered         = 0.0;

	/*
	 *	Bounded binary encoding of an integer slack in [0, floor(capacity)]:
	 *	coefficients 1, 2, 4, ... while their sum stays below the capacity,
	 *	then one final coefficient for the remainder.
	 */
	while (covered < floor(capacity))
	{
		numberOfBits++;
		covered = 2.0 * covered + 1.0;
	}

	return numberOfBits;
}

/**
 *	@brief	Get the coefficient of slack bit `kk` for the bounded binary
 *		encoding of a slack in [0, floor(capacity)].
 *
 *	@param	kk		: Slack bit index.
 *	@param	numberOfBits	: Number of slack bits per bin.
 *	@param	capacity	: Bin capacity.
 *	@return	double		: Coefficient of the slack bit.
 */
static double
slackBitCoefficient(size_t kk, size_t numberOfBits, double capacity)
{
	if (kk + 1 < numberOfBits)
	{
		return ldexp(1.0, (int) kk);
	}

	/*
	 *	Last bit: the remainder, so that the coefficients sum to floor(capacity).
	 */
	return floor(capacity) - (ldexp(1.0, (int) kk) - 1.0);
}

BPQubo
formulateQubo(
	const BPInstance *  instance,
	size_t              numberOfBins,
	double              penaltyA,
	double              penaltyB,
	double              penaltyC)
{
	BPQubo  qubo;
	size_t  nItems  = instance->numberOfItems;
	size_t  nBins   = numberOfBins;
	double  capW    = (double) instance->binCapacity;
	size_t  nSlack  = calculateNumberOfSlackBitsPerBin(capW);
	size_t  nVars   = nItems * nBins + nBins + nBins * nSlack;

	qubo.numberOfVariables  = nVars;
	qubo.numberOfItems      = nItems;
	qubo.numberOfBins       = nBins;
	qubo.numberOfSlackBits  = nSlack;
	qubo.penaltyA           = penaltyA;
	qubo.penaltyB           = penaltyB;
	qubo.penaltyC           = penaltyC;
	qubo.quboMatrix         = (double *) checkedCalloc(nVars * nVars, sizeof(double), __FILE__, __LINE__);

	/*
	 *	The assignment constraint B * sum_i (sum_j x_{ij} - 1)^2 produces
	 *	a constant term +B per item (from the "+1" in the square) that cannot
	 *	be represented in the QUBO matrix. We store it separately.
	 */
	qubo.constantOffset = penaltyB * (double) nItems;

	/*
	 *	Variable indexing:
	 *	  x_{i,j} is at index i * nBins + j  (item i assigned to bin j)
	 *	  y_j     is at index nItems * nBins + j  (bin j is used)
	 *	  s_{j,k} is at index nItems * nBins + nBins + j * nSlack + k
	 *	          (slack bit k of bin j)
	 */

	/*
	 *	Term 1: Objective — A * sum_j y_j
	 *
	 *	This adds A to the diagonal entry Q[y_j, y_j] for each bin j.
	 */
	for (size_t jj = 0; jj < nBins; jj++)
	{
		size_t yj = nItems * nBins + jj;

		qubo.quboMatrix[quboIndex(yj, yj, nVars)] += penaltyA;
	}

	/*
	 *	Term 2: Assignment constraint — B * sum_i (sum_j x_{ij} - 1)^2
	 *
	 *	Expanding (sum_j x_{ij} - 1)^2:
	 *	  = sum_j x_{ij}^2 + 2 * sum_{j<k} x_{ij}*x_{ik} - 2 * sum_j x_{ij} + 1
	 *
	 *	Since x_{ij} is binary, x_{ij}^2 = x_{ij}, so:
	 *	  Diagonal: Q[x_{ij}, x_{ij}] += B * (1 - 2) = -B
	 *	  Off-diagonal: Q[x_{ij}, x_{ik}] += 2B  for j < k
	 *	  Constant: +B  (ignored in QUBO, absorbed into offset)
	 */
	for (size_t ii = 0; ii < nItems; ii++)
	{
		for (size_t jj = 0; jj < nBins; jj++)
		{
			size_t xij = ii * nBins + jj;

			qubo.quboMatrix[quboIndex(xij, xij, nVars)] += penaltyB * (-1.0);

			for (size_t kk = jj + 1; kk < nBins; kk++)
			{
				size_t xik = ii * nBins + kk;

				qubo.quboMatrix[quboIndex(xij, xik, nVars)] += penaltyB * 2.0;
			}
		}
	}

	/*
	 *	Term 3: Capacity constraint, with slack so that it is an inequality:
	 *
	 *	  C * sum_j (sum_i w_i * x_{ij} + sum_k c_k * s_{jk} - W * y_j)^2
	 *
	 *	W is the bin capacity. The slack s_{jk} (bounded binary encoding
	 *	with coefficients c_k summing to floor(W)) absorbs the unused
	 *	capacity of a bin, so any bin with load <= W has zero penalty, a bin
	 *	with load > W is penalised, and items in an unused bin (y_j = 0) are
	 *	penalised. Without the slack, the constraint would force every used
	 *	bin to be exactly full and its ground state would not be a feasible
	 *	packing.
	 *
	 *	For each bin, the linear form is sum_a c_a * v_a over its terms, and
	 *	its square is sum_a c_a^2 * v_a + 2 * sum_{a<b} c_a * c_b * v_a * v_b
	 *	(binary v_a^2 = v_a). Variable indices increase along the terms, so
	 *	Q[v_a, v_b] with a < b is in the upper triangle.
	 */
	{
		size_t      nTerms              = nItems + 1 + nSlack;
		size_t *    termVariables       = (size_t *) checkedMalloc(nTerms * sizeof(size_t), __FILE__, __LINE__);
		double *    termCoefficients    = (double *) checkedMalloc(nTerms * sizeof(double), __FILE__, __LINE__);

		for (size_t jj = 0; jj < nBins; jj++)
		{
			size_t tt = 0;

			for (size_t ii = 0; ii < nItems; ii++)
			{
				termVariables[tt]       = ii * nBins + jj;
				termCoefficients[tt]    = (double) instance->weights[ii];
				tt++;
			}

			termVariables[tt]       = nItems * nBins + jj;
			termCoefficients[tt]    = -capW;
			tt++;

			for (size_t kk = 0; kk < nSlack; kk++)
			{
				termVariables[tt]       = nItems * nBins + nBins + jj * nSlack + kk;
				termCoefficients[tt]    = slackBitCoefficient(kk, nSlack, capW);
				tt++;
			}

			for (size_t aa = 0; aa < nTerms; aa++)
			{
				size_t va = termVariables[aa];

				qubo.quboMatrix[quboIndex(va, va, nVars)] += penaltyC * termCoefficients[aa] * termCoefficients[aa];

				for (size_t bb = aa + 1; bb < nTerms; bb++)
				{
					size_t vb = termVariables[bb];

					qubo.quboMatrix[quboIndex(va, vb, nVars)] += penaltyC * 2.0 * termCoefficients[aa] * termCoefficients[bb];
				}
			}
		}

		free(termVariables);
		free(termCoefficients);
	}

	return qubo;
}

/**
 *	@brief	Compare two weights for sorting in decreasing order with `qsort()`.
 *
 *	@param	a	: Pointer to the first weight.
 *	@param	b	: Pointer to the second weight.
 *	@return	int	: Negative if `a` is heavier, positive if `b` is heavier, else zero.
 */
static int
compareWeightsDecreasing(const void * a, const void * b)
{
	int wa  = *(const int *) a;
	int wb  = *(const int *) b;

	return (wa < wb) - (wa > wb);
}

size_t
calculateFirstFitDecreasingNumberOfBins(const BPInstance * instance)
{
	size_t      numberOfItems   = instance->numberOfItems;
	size_t      numberOfBins    = 0;
	int *       sortedWeights;
	double *    binLoads;

	sortedWeights   = (int *) checkedMalloc(numberOfItems * sizeof(int), __FILE__, __LINE__);
	binLoads        = (double *) checkedCalloc(numberOfItems, sizeof(double), __FILE__, __LINE__);

	memcpy(sortedWeights, instance->weights, numberOfItems * sizeof(int));
	qsort(sortedWeights, numberOfItems, sizeof(int), compareWeightsDecreasing);

	/*
	 *	Put each item, heaviest first, into the first open bin it fits in,
	 *	and open a new bin if it fits in none. An item heavier than the
	 *	capacity gets a bin of its own.
	 */
	for (size_t ii = 0; ii < numberOfItems; ii++)
	{
		size_t bin = 0;

		while ((bin < numberOfBins) && (binLoads[bin] + (double) sortedWeights[ii] > (double) instance->binCapacity))
		{
			bin++;
		}

		if (bin == numberOfBins)
		{
			numberOfBins++;
		}

		binLoads[bin] += (double) sortedWeights[ii];
	}

	free(sortedWeights);
	free(binLoads);

	return numberOfBins;
}

void
printQuboMatrix(const BPQubo * qubo)
{
	size_t nn = qubo->numberOfVariables;

	printf("QUBO Matrix (%zu x %zu), %zu items, %zu bins\n", nn, nn, qubo->numberOfItems, qubo->numberOfBins);
	printf(
		"Penalties: A=%.4" SignaloidParticleModifier "f, B=%.4" SignaloidParticleModifier "f, C=%.4" SignaloidParticleModifier "f\n",
		qubo->penaltyA, qubo->penaltyB, qubo->penaltyC
	);
	printf("\n");

	/*
	 *	Print variable labels header row.
	 */
	printf("%8s", "");

	for (size_t jj = 0; jj < nn; jj++)
	{
		if (jj < qubo->numberOfItems * qubo->numberOfBins)
		{
			printf(" x%zu_%zu", jj / qubo->numberOfBins, jj % qubo->numberOfBins);
		}
		else if ((qubo->numberOfSlackBits == 0) || (jj < qubo->numberOfItems * qubo->numberOfBins + qubo->numberOfBins))
		{
			printf("   y%zu", jj - qubo->numberOfItems * qubo->numberOfBins);
		}
		else
		{
			size_t slackIndex = jj - qubo->numberOfItems * qubo->numberOfBins - qubo->numberOfBins;

			printf(" s%zu_%zu", slackIndex / qubo->numberOfSlackBits, slackIndex % qubo->numberOfSlackBits);
		}
	}

	printf("\n");

	/*
	 *	Print matrix rows.
	 */
	for (size_t ii = 0; ii < nn; ii++)
	{
		if (ii < qubo->numberOfItems * qubo->numberOfBins)
		{
			printf("x%zu_%zu  ", ii / qubo->numberOfBins, ii % qubo->numberOfBins);
		}
		else if ((qubo->numberOfSlackBits == 0) || (ii < qubo->numberOfItems * qubo->numberOfBins + qubo->numberOfBins))
		{
			printf("y%zu    ", ii - qubo->numberOfItems * qubo->numberOfBins);
		}
		else
		{
			size_t slackIndex = ii - qubo->numberOfItems * qubo->numberOfBins - qubo->numberOfBins;

			printf("s%zu_%zu  ", slackIndex / qubo->numberOfSlackBits, slackIndex % qubo->numberOfSlackBits);
		}

		for (size_t jj = 0; jj < nn; jj++)
		{
			double val = qubo->quboMatrix[quboIndex(ii, jj, nn)];

			if (val == 0.0)
			{
				printf("  %4s", ".");
			}
			else
			{
				printf(" %5.1" SignaloidParticleModifier "f", val);
			}
		}

		printf("\n");
	}
}

void
freeBPQubo(BPQubo * qubo)
{
	if (qubo != NULL)
	{
		free(qubo->quboMatrix);
		qubo->quboMatrix        = NULL;
		qubo->numberOfVariables = 0;
	}
}
