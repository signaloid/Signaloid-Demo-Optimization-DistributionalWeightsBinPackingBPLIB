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
#include "uxhw-solver.h"

/**
 *	@brief	Decoded generic QUBO solution from Ising spins.
 */
typedef struct
{
	int *   binaryValues;       /* 0 or 1 for each variable, length numberOfVariables */
	double  objectiveValue;     /* x^T Q x + constant offset */
	size_t  numberOfVariables;
} GenericQuboSolution;

/**
 *	@brief	Parse a generic QUBO instance in MQLib sparse format.
 *
 *	File format (1-based indexing):
 *	  Line 1: <n_variables> <n_nonzero_entries>
 *	  Lines 2..k+1: <i> <j> <value>
 *
 *	Where i == j entries are diagonal (linear) terms and i != j are
 *	quadratic interaction terms. Only upper triangle is stored.
 *
 *	@param	filePath	: Path to the .qubo file.
 *	@return			: BPQubo with numberOfVariables, quboMatrix, constantOffset set.
 *				  BPP-specific fields (numberOfItems, etc.) are zero.
 *				  On error, numberOfVariables is 0 and quboMatrix is NULL.
 *				  Caller must call freeBPQubo().
 */
BPQubo
parseQuboFile(const char * filePath);

/**
 *	@brief	Decode Ising spins into binary {0,1} values and compute the objective.
 *
 *	@param	isingSolution	: The Ising solver output.
 *	@param	qubo		: The QUBO formulation (for objective computation).
 *	@return			: Decoded solution. Caller must call freeGenericQuboSolution().
 */
GenericQuboSolution
decodeGenericQubo(
	const IsingSolution *   isingSolution,
	const BPQubo *          qubo);

/**
 *	@brief	Print the decoded generic QUBO solution in human-readable format.
 *
 *	@param	solution	: Pointer to the GenericQuboSolution to print.
 */
void
printGenericQuboSolution(const GenericQuboSolution * solution);

/**
 *	@brief	Free memory allocated by decodeGenericQubo().
 *
 *	@param	solution	: Pointer to the GenericQuboSolution to free.
 */
void
freeGenericQuboSolution(GenericQuboSolution * solution);
