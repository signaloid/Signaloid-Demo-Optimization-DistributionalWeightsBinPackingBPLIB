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

#include <math.h>
#include "vscore.h"

double
computeVScore(
	size_t  numberOfSpins,
	double  meanH,
	double  varianceH,
	double  eInfinity)
{
	double denominator = (meanH - eInfinity) * (meanH - eInfinity);

	if (denominator == 0.0)
	{
		return INFINITY;
	}

	return (double) numberOfSpins * varianceH / denominator;
}

double
computeEInfinity(const IsingInstance * ising)
{
	/*
	 *	At infinite temperature, spins are uniformly random in {-1, +1}.
	 *	E[s_i] = 0 for all i, and E[s_i * s_j] = 0 for i != j.
	 *	Therefore:
	 *	  E[H] = offset - sum_i h_i * E[s_i] - sum_{i<j} J_{ij} * E[s_i * s_j]
	 *	       = offset - 0 - 0
	 *	       = offset
	 */
	return ising->energyOffset;
}
