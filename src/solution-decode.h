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
#include <stdbool.h>
#include "uxhw-solver.h"
#include "bplib-parser.h"

/**
 *	@brief	Decoded bin packing solution from an Ising solution.
 *
 *	Maps Ising spins back to item-to-bin assignments and checks feasibility.
 */
typedef struct
{
	int *       assignment; /* item -> bin mapping, -1 if not assigned, length numberOfItems */
	size_t      binsUsed;
	bool        isFeasible;
	double *    binLoads;   /* load of each bin, length numberOfBins */
	size_t      numberOfBins;
} BPSolution;

/**
 *	@brief	Decode an Ising solution into a bin packing assignment.
 *
 *	Converts spins to binary variables x_{ij} = (s_{ij} + 1) / 2 and
 *	assigns each item to the first bin with x_{ij} = 1. The packing is
 *	feasible when every item is in exactly one bin and no bin is over
 *	its capacity.
 *
 *	@param	isingSolution	: The Ising solver output.
 *	@param	instance	: The original bin packing instance.
 *	@param	numberOfBins	: Number of candidate bins used in QUBO formulation.
 *	@return			: The decoded solution. Caller must call freeBPSolution().
 */
BPSolution
decodeSolution(
	const IsingSolution *   isingSolution,
	const BPInstance *      instance,
	size_t                  numberOfBins);

/**
 *	@brief	Print the decoded bin packing solution in human-readable format.
 *
 *	@param	solution	: Pointer to the BPSolution to print.
 *	@param	instance	: The original bin packing instance (for weight info).
 */
void
printBPSolution(
	const BPSolution *  solution,
	const BPInstance *  instance);

/**
 *	@brief	Free memory allocated by decodeSolution().
 *
 *	@param	solution	: Pointer to the BPSolution to free.
 */
void
freeBPSolution(BPSolution * solution);
