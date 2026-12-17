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
 *	@brief	Compute the V-score quality metric for an Ising solver.
 *
 *	The V-score measures how concentrated the Hamiltonian distribution is
 *	relative to the gap between the mean energy and the ground state:
 *
 *	  V = N * Var(H) / (mean(H) - E_infinity)^2
 *
 *	Lower V-score indicates better solver quality. A V-score of 0 means
 *	every sample hits the ground state.
 *
 *	@param	numberOfSpins	: Number of spins (N) in the Ising model.
 *	@param	meanH		: Mean Hamiltonian energy over samples.
 *	@param	varianceH	: Variance of Hamiltonian energy over samples.
 *	@param	eInfinity	: Reference energy (infinite-temperature expectation).
 *	@return			: The V-score, or INFINITY if mean == eInfinity.
 */
double
computeVScore(
	size_t  numberOfSpins,
	double  meanH,
	double  varianceH,
	double  eInfinity);

/**
 *	@brief	Compute the infinite-temperature energy E_infinity for the Ising model.
 *
 *	For random spins with E[s_i] = 0 and E[s_i * s_j] = 0 (i != j):
 *	  E_infinity = offset  (all bias and coupling terms vanish in expectation)
 *
 *	@param	ising	: The Ising instance.
 *	@return		: The infinite-temperature reference energy.
 */
double
computeEInfinity(const IsingInstance * ising);
