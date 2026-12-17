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
#include "uxhw-solver.h"

/**
 *	@brief	Parameters for simulated annealing.
 */
typedef struct
{
	double  initialTemperature;
	double  finalTemperature;
	double  coolingRate;
	size_t  sweepsPerTemperature;
} SAParameters;

/**
 *	@brief	Return sensible default SA parameters scaled to the problem size.
 *
 *	@param	ising	: The Ising instance (used to auto-scale temperature).
 *	@return		: Default SAParameters.
 */
SAParameters
defaultSAParameters(const IsingInstance * ising);

/**
 *	@brief	Solve the Ising model using simulated annealing (Metropolis-Hastings).
 *
 *	Single-spin-flip SA with geometric cooling schedule. Returns the best
 *	spin configuration found during the anneal.
 *
 *	@param	ising	: The Ising instance to solve.
 *	@param	params	: SA parameters (temperature schedule, sweeps).
 *	@return		: The solution. Caller must call freeIsingSolution().
 */
IsingSolution
solveIsingSA(
	const IsingInstance *   ising,
	const SAParameters *    params);
