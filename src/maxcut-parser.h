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
 *	@brief	Parsed Max-Cut graph instance.
 *
 *	The Max-Cut problem: given a weighted graph, find a partition of
 *	vertices into two sets that maximizes the total weight of edges
 *	crossing the partition.
 *
 *	File format (MQLib-compatible, 1-based indexing):
 *	  Line 1: <n_vertices> <n_edges>
 *	  Lines 2..m+1: <v1> <v2> <weight>
 */
typedef struct
{
	size_t      numberOfVertices;
	size_t      numberOfEdges;
	size_t *    edgeFrom;   /* 0-indexed internally */
	size_t *    edgeTo;
	double *    edgeWeights;
} MaxCutInstance;

/**
 *	@brief	Decoded Max-Cut solution from Ising spins.
 */
typedef struct
{
	int *   partition;      /* 0 or 1 for each vertex, length numberOfVertices */
	double  cutValue;       /* Total weight of cut edges */
	size_t  numberOfVertices;
} MaxCutSolution;

/**
 *	@brief	Parse a Max-Cut instance file (MQLib edge list format).
 *
 *	@param	filePath	: Path to the .mc file.
 *	@return			: Parsed MaxCutInstance. Caller must call freeMaxCutInstance().
 *				  On error, numberOfVertices is 0 and edgeFrom is NULL.
 */
MaxCutInstance
parseMaxCutInstance(const char * filePath);

/**
 *	@brief	Formulate the QUBO matrix for a Max-Cut instance.
 *
 *	Converts the Max-Cut problem to QUBO minimization:
 *	  Q[i][j] += 2*w for edges (i,j)
 *	  Q[i][i] -= sum of weights of edges incident to i
 *
 *	Minimizing x^T Q x corresponds to maximizing the cut value.
 *	Variables = vertices, 1:1 mapping.
 *
 *	@param	instance	: The Max-Cut instance.
 *	@return			: BPQubo with numberOfVariables, quboMatrix, constantOffset set.
 *				  BPP-specific fields (numberOfItems, etc.) are zero.
 *				  Caller must call freeBPQubo().
 */
BPQubo
formulateMaxCutQubo(const MaxCutInstance * instance);

/**
 *	@brief	Decode Ising spins into a Max-Cut partition and compute cut value.
 *
 *	@param	isingSolution	: The Ising solver output.
 *	@param	instance	: The Max-Cut instance.
 *	@return			: Decoded solution. Caller must call freeMaxCutSolution().
 */
MaxCutSolution
decodeMaxCutSolution(
	const IsingSolution *   isingSolution,
	const MaxCutInstance *  instance);

/**
 *	@brief	Print the decoded Max-Cut solution in human-readable format.
 *
 *	@param	solution	: Pointer to the MaxCutSolution to print.
 *	@param	instance	: The Max-Cut instance (for edge info).
 */
void
printMaxCutSolution(
	const MaxCutSolution *  solution,
	const MaxCutInstance *  instance);

/**
 *	@brief	Free memory allocated by parseMaxCutInstance().
 *
 *	@param	instance	: Pointer to the MaxCutInstance to free.
 */
void
freeMaxCutInstance(MaxCutInstance * instance);

/**
 *	@brief	Free memory allocated by decodeMaxCutSolution().
 *
 *	@param	solution	: Pointer to the MaxCutSolution to free.
 */
void
freeMaxCutSolution(MaxCutSolution * solution);
