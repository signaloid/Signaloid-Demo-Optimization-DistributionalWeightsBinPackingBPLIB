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
#include "qubo-formulation.h"

/**
 *	@brief	Ising model instance converted from QUBO.
 *
 *	The Ising Hamiltonian is (optimization convention, no negation):
 *	  H = energyOffset + sum_i h_i * s_i + sum_{i<j} J_{ij} * s_i * s_j
 *
 *	where s_i in {-1, +1}. Minimizing H is equivalent to minimizing E_QUBO.
 *
 *	Conversion from QUBO x_i in {0,1} via x_i = (s_i + 1) / 2:
 *	  J_{ij} = Q_{ij} / 4                         for i != j
 *	  h_i    = Q_{ii} / 2 + sum_{j!=i} Q_{ij} / 4
 *	  offset = Tr(Q) / 2 + sum_{i<j} Q_{ij} / 4
 */
typedef struct
{
	size_t      numberOfSpins;
	double *    couplingMatrix; /* J: flat N x N, symmetric, zero diagonal */
	double *    biasVector;     /* h: length N */
	double      energyOffset;
} IsingInstance;

/**
 *	@brief	Convert a QUBO formulation to an Ising model.
 *
 *	@param	qubo	: The QUBO to convert.
 *	@return		: The Ising instance. Caller must call freeIsingInstance().
 */
IsingInstance
quboToIsing(const BPQubo * qubo);

/**
 *	@brief	Print the Ising instance (J matrix, h vector, offset) to stdout.
 *
 *	@param	ising	: Pointer to the IsingInstance to print.
 */
void
printIsingInstance(const IsingInstance * ising);

/**
 *	@brief	Free memory allocated by quboToIsing().
 *
 *	@param	ising	: Pointer to the IsingInstance to free.
 */
void
freeIsingInstance(IsingInstance * ising);
