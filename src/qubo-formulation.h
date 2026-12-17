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

#pragma once

#include <stdlib.h>
#include "bplib-parser.h"

/**
 *	@brief	QUBO matrix for the bin packing problem.
 *
 *	The QUBO formulation uses binary variables:
 *	  x_{ij}: item i assigned to bin j  (index: i * numberOfBins + j)
 *	  y_j:    bin j is used              (index: numberOfItems * numberOfBins + j)
 *	  s_{jk}: slack bit k of bin j       (index: numberOfItems * numberOfBins + numberOfBins
 *	                                             + j * numberOfSlackBits + k)
 *
 *	Total variables N = numberOfItems * numberOfBins + numberOfBins
 *	                    + numberOfBins * numberOfSlackBits.
 *
 *	The Hamiltonian has three terms:
 *	  H = A * sum_j y_j                                          (objective: minimize bins used)
 *	    + B * sum_i (sum_j x_{ij} - 1)^2                         (assignment constraint)
 *	    + C * sum_j (sum_i w_i*x_{ij} + sum_k c_k*s_{jk} - W*y_j)^2  (capacity constraint)
 *
 *	The slack coefficients c_k = 1, 2, 4, ..., remainder sum to floor(W), so
 *	a used bin with any load <= W has zero capacity penalty.
 */
typedef struct
{
	size_t      numberOfVariables;
	size_t      numberOfItems;
	size_t      numberOfBins;
	size_t      numberOfSlackBits;  /* Slack bits per bin for the capacity inequality */
	double      penaltyA;
	double      penaltyB;
	double      penaltyC;
	double *    quboMatrix;     /* Flat N x N row-major upper-triangular QUBO matrix */
	double      constantOffset; /* Constant energy term not representable in matrix (B * nItems from assignment constraint) */
} BPQubo;

/**
 *	@brief	Formulate the QUBO matrix for a bin packing instance.
 *
 *	@param	instance	: The bin packing instance.
 *	@param	numberOfBins	: Number of candidate bins (by default the first-fit decreasing count).
 *	@param	penaltyA	: Weight for objective term (minimize bins used).
 *	@param	penaltyB	: Weight for assignment constraint penalty.
 *	@param	penaltyC	: Weight for capacity constraint penalty.
 *	@return			: The formulated BPQubo. Caller must call freeBPQubo().
 */
BPQubo
formulateQubo(
	const BPInstance *  instance,
	size_t              numberOfBins,
	double              penaltyA,
	double              penaltyB,
	double              penaltyC);

/**
 *	@brief	Get the number of bins that first-fit decreasing uses for an instance.
 *
 *	First-fit decreasing never uses fewer bins than the optimum, so this
 *	many candidate bins always has room for an optimal packing.
 *
 *	@param	instance	: The bin packing instance.
 *	@return	size_t		: Number of bins in the first-fit decreasing packing.
 */
size_t
calculateFirstFitDecreasingNumberOfBins(const BPInstance * instance);

/**
 *	@brief	Print the QUBO matrix to stdout for debugging.
 *
 *	@param	qubo	: Pointer to the BPQubo to print.
 */
void
printQuboMatrix(const BPQubo * qubo);

/**
 *	@brief	Free memory allocated by formulateQubo().
 *
 *	@param	qubo	: Pointer to the BPQubo to free.
 */
void
freeBPQubo(BPQubo * qubo);
