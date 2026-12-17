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

#include <stdio.h>
#include <string.h>
#include <uxhw.h>
#include "maxcut-parser.h"
#include "common.h"

/**
 *	@brief	Helper: access upper-triangular QUBO matrix element.
 */
static inline size_t
quboIdx(size_t row, size_t col, size_t nn)
{
	return row * nn + col;
}

MaxCutInstance
parseMaxCutInstance(const char * filePath)
{
	MaxCutInstance  instance = { .numberOfVertices  = 0,    .numberOfEdges = 0,
		                         .edgeFrom          = NULL, .edgeTo        = NULL,.edgeWeights= NULL };
	FILE *          fp;
	size_t          nVertices;
	size_t          nEdges;

	fp = fopen(filePath, "r");

	if (fp == NULL)
	{
		fprintf(stderr, "Error: Cannot open Max-Cut instance file '%s'.\n", filePath);

		return instance;
	}

	/*
	 *	Read header: <n_vertices> <n_edges>
	 */
	if (fscanf(fp, "%zu %zu", &nVertices, &nEdges) != 2)
	{
		fprintf(stderr, "Error: Failed to read header from '%s'.\n", filePath);
		fclose(fp);

		return instance;
	}

	if (nVertices == 0 || nEdges == 0)
	{
		fprintf(stderr, "Error: Invalid graph dimensions (vertices=%zu, edges=%zu).\n", nVertices, nEdges);
		fclose(fp);

		return instance;
	}

	instance.numberOfVertices   = nVertices;
	instance.numberOfEdges      = nEdges;
	instance.edgeFrom           = (size_t *) checkedMalloc(nEdges * sizeof(size_t), __FILE__, __LINE__);
	instance.edgeTo             = (size_t *) checkedMalloc(nEdges * sizeof(size_t), __FILE__, __LINE__);
	instance.edgeWeights        = (double *) checkedMalloc(nEdges * sizeof(double), __FILE__, __LINE__);

	/*
	 *	Read edges: <v1> <v2> <weight>  (1-based indexing in file)
	 */
	for (size_t ii = 0; ii < nEdges; ii++)
	{
		size_t  v1;
		size_t  v2;
		double  ww;

		if (fscanf(fp, "%zu %zu %lf", &v1, &v2, &ww) != 3)
		{
			fprintf(stderr, "Error: Failed to read edge %zu from '%s'.\n", ii + 1, filePath);
			freeMaxCutInstance(&instance);
			fclose(fp);

			return (MaxCutInstance) { 0 };
		}

		/*
		 *	Convert from 1-based to 0-based indexing.
		 */
		if (v1 < 1 || v1 > nVertices || v2 < 1 || v2 > nVertices)
		{
			fprintf(
				stderr, "Error: Edge %zu has invalid vertices (%zu, %zu) for %zu-vertex graph.\n",
				ii + 1, v1, v2, nVertices
			);
			freeMaxCutInstance(&instance);
			fclose(fp);

			return (MaxCutInstance) { 0 };
		}

		instance.edgeFrom[ii]       = v1 - 1;
		instance.edgeTo[ii]         = v2 - 1;
		instance.edgeWeights[ii]    = ww;
	}

	fclose(fp);

	return instance;
}

BPQubo
formulateMaxCutQubo(const MaxCutInstance * instance)
{
	BPQubo  qubo;
	size_t  nn = instance->numberOfVertices;

	qubo.numberOfVariables  = nn;
	qubo.numberOfItems      = 0;
	qubo.numberOfBins       = 0;
	qubo.numberOfSlackBits  = 0;
	qubo.penaltyA           = 0.0;
	qubo.penaltyB           = 0.0;
	qubo.penaltyC           = 0.0;
	qubo.constantOffset     = 0.0;
	qubo.quboMatrix         = (double *) checkedCalloc(nn * nn, sizeof(double), __FILE__, __LINE__);

	/*
	 *	Max-Cut QUBO formulation.
	 *
	 *	We want to maximize: sum_{(i,j) in E} w_{ij} * (x_i + x_j - 2*x_i*x_j)
	 *
	 *	Equivalently, minimize: sum_{(i,j) in E} w_{ij} * (2*x_i*x_j - x_i - x_j)
	 *
	 *	In QUBO matrix form (upper-triangular):
	 *	  Q[i][j] += 2*w  for each edge (i,j), i < j
	 *	  Q[i][i] -= w    for each edge incident to vertex i
	 *
	 *	The constant offset captures the sum of all edge weights
	 *	(since the original objective is cut = total_weight - uncut_weight).
	 */
	for (size_t ee = 0; ee < instance->numberOfEdges; ee++)
	{
		size_t  ii  = instance->edgeFrom[ee];
		size_t  jj  = instance->edgeTo[ee];
		double  ww  = instance->edgeWeights[ee];

		/*
		 *	Ensure upper-triangular: ii < jj.
		 */
		if (ii > jj)
		{
			size_t tmp = ii;

			ii  = jj;
			jj  = tmp;
		}

		qubo.quboMatrix[quboIdx(ii, jj, nn)]    += 2.0 * ww;
		qubo.quboMatrix[quboIdx(ii, ii, nn)]    -= ww;
		qubo.quboMatrix[quboIdx(jj, jj, nn)]    -= ww;
	}

	return qubo;
}

MaxCutSolution
decodeMaxCutSolution(
	const IsingSolution *   isingSolution,
	const MaxCutInstance *  instance)
{
	MaxCutSolution  solution;
	size_t          nv = instance->numberOfVertices;

	solution.numberOfVertices   = nv;
	solution.partition          = (int *) checkedMalloc(nv * sizeof(int), __FILE__, __LINE__);
	solution.cutValue           = 0.0;

	/*
	 *	Convert spins to partition: spin +1 -> partition 1, spin -1 -> partition 0.
	 *	This maps directly: x_i = (s_i + 1) / 2.
	 */
	for (size_t ii = 0; ii < nv; ii++)
	{
		solution.partition[ii] = (isingSolution->optimalSpins[ii] > 0.0) ? 1 : 0;
	}

	/*
	 *	Compute cut value: sum of weights of edges crossing the partition.
	 */
	for (size_t ee = 0; ee < instance->numberOfEdges; ee++)
	{
		if (solution.partition[instance->edgeFrom[ee]] != solution.partition[instance->edgeTo[ee]])
		{
			solution.cutValue += instance->edgeWeights[ee];
		}
	}

	return solution;
}

void
printMaxCutSolution(
	const MaxCutSolution *  solution,
	const MaxCutInstance *  instance)
{
	printf("Max-Cut Partition:\n");
	printf("  Set 0: {");
	{
		bool first = true;

		for (size_t ii = 0; ii < solution->numberOfVertices; ii++)
		{
			if (solution->partition[ii] == 0)
			{
				if (!first)
				{
					printf(", ");
				}

				printf("%zu", ii + 1);
				first = false;
			}
		}
	}
	printf("}\n");

	printf("  Set 1: {");
	{
		bool first = true;

		for (size_t ii = 0; ii < solution->numberOfVertices; ii++)
		{
			if (solution->partition[ii] == 1)
			{
				if (!first)
				{
					printf(", ");
				}

				printf("%zu", ii + 1);
				first = false;
			}
		}
	}
	printf("}\n\n");

	printf("Cut edges:\n");

	for (size_t ee = 0; ee < instance->numberOfEdges; ee++)
	{
		size_t  from    = instance->edgeFrom[ee];
		size_t  to      = instance->edgeTo[ee];

		if (solution->partition[from] != solution->partition[to])
		{
			printf("  (%zu, %zu) weight=%.2" SignaloidParticleModifier "f\n", from + 1, to + 1, instance->edgeWeights[ee]);
		}
	}

	printf("\nCut value: %.2" SignaloidParticleModifier "f\n", solution->cutValue);
}

void
freeMaxCutInstance(MaxCutInstance * instance)
{
	if (instance != NULL)
	{
		free(instance->edgeFrom);
		free(instance->edgeTo);
		free(instance->edgeWeights);
		instance->edgeFrom          = NULL;
		instance->edgeTo            = NULL;
		instance->edgeWeights       = NULL;
		instance->numberOfVertices  = 0;
		instance->numberOfEdges     = 0;
	}
}

void
freeMaxCutSolution(MaxCutSolution * solution)
{
	if (solution != NULL)
	{
		free(solution->partition);
		solution->partition         = NULL;
		solution->numberOfVertices  = 0;
	}
}
