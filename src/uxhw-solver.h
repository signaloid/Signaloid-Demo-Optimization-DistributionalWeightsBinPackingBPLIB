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
#include "ising-convert.h"

/**
 *	@brief	Solution from the Ising solver.
 *
 *	Contains the optimal spin configuration found by UxHwDoubleArgmin,
 *	plus the corresponding Hamiltonian energy.
 */
typedef struct
{
	double *    optimalSpins;       /* Length numberOfSpins, values in {-1, +1} */
	double      minimumHamiltonian;
	size_t      numberOfSpins;
} IsingSolution;

/**
 *	@brief	Evaluate the Ising Hamiltonian for a given spin configuration.
 *
 *	Computes H = offset + sum_i h_i * s_i + sum_{i<j} J_{ij} * s_i * s_j
 *
 *	@param	ising	: The Ising instance.
 *	@param	spins	: Array of spin values (+1 or -1), length numberOfSpins.
 *	@return		: The Hamiltonian energy.
 */
double
evaluateHamiltonian(
	const IsingInstance *   ising,
	const double *          spins);

/**
 *	@brief	Solve the Ising model using UxHw distributional computing.
 *
 *	Initializes spins as distributional variables over {-1, +1},
 *	evaluates the Hamiltonian, and uses UxHwDoubleArgmin to find the
 *	spin configuration minimizing the energy.
 *
 *	@param	ising	: The Ising instance to solve.
 *	@return		: The solution. Caller must call freeIsingSolution().
 */
IsingSolution
solveIsingUxhw(const IsingInstance * ising);

/**
 *	@brief	Free memory allocated by solveIsingUxhw().
 *
 *	@param	solution	: Pointer to the IsingSolution to free.
 */
void
freeIsingSolution(IsingSolution * solution);
