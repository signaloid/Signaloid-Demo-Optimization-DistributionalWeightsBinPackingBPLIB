/*
 *	Copyright (c) 2026, Signaloid.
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
#include "ising-convert.h"
#include "uxhw-solver.h"

/**
 *	@brief	Indices of the traced output variables. The minimum energy is the
 *		only traced output. `kOutputVariableIndexMax` (`-S 1`) selects all
 *		outputs, and also prints the minimum configuration.
 */
typedef enum
{
	kOutputVariableIndexMinimumEnergy = 0,
	kOutputVariableIndexMax,
} OutputVariableIndex;

/**
 *	@brief	Solver parameters and the pre-computed Ising instance consumed by the kernels.
 *		The caller populates it from the command-line arguments and builds the Ising
 *		instance from the instance file before the timed region, so the kernels do not
 *		depend on the demo's command-line argument struct and do not read files.
 */
typedef struct
{
	bool            useSimulatedAnnealing;  /**< Use the simulated annealing solver (`-A`). */
	IsingInstance   ising;                  /**< The Ising instance to solve. */
} KernelParameters;

/**
 *	@brief	Solve the Ising instance once, with the UxHw solver or, if `-A` is
 *		set, with simulated annealing. Both kernels call this.
 *
 *	@param	parameters	: Solver parameters and the Ising instance.
 *	@return			: The solution. The caller frees it with `freeIsingSolution()`.
 */
IsingSolution
solveIsing(const KernelParameters * parameters);
