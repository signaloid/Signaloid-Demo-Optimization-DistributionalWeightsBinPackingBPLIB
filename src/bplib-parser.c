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
#include <stdlib.h>
#include <string.h>
#include "bplib-parser.h"
#include "common.h"

BPInstance
parseBplibInstance(const char * filePath)
{
	BPInstance  instance        = { .numberOfItems = 0, .binCapacity = 0, .weights = NULL };
	FILE *      fp              = NULL;
	int         numberOfItems   = 0;
	int         binCapacity     = 0;
	int         weight;

	if (filePath == NULL)
	{
		fprintf(stderr, "Error: Instance file path is NULL.\n");

		return instance;
	}

	fp = fopen(filePath, "r");

	if (fp == NULL)
	{
		fprintf(stderr, "Error: Cannot open instance file \"%s\".\n", filePath);

		return instance;
	}

	/*
	 *	Read header line: <numberOfItems> <binCapacity>
	 */
	if (fscanf(fp, "%d %d", &numberOfItems, &binCapacity) != 2)
	{
		fprintf(stderr, "Error: Could not parse header of instance file \"%s\".\n", filePath);
		fclose(fp);

		return instance;
	}

	if (numberOfItems <= 0)
	{
		fprintf(stderr, "Error: Number of items must be positive (got %d).\n", numberOfItems);
		fclose(fp);

		return instance;
	}

	if (binCapacity <= 0)
	{
		fprintf(stderr, "Error: Bin capacity must be positive (got %d).\n", binCapacity);
		fclose(fp);

		return instance;
	}

	instance.numberOfItems  = (size_t) numberOfItems;
	instance.binCapacity    = (size_t) binCapacity;
	instance.weights        = (int *) checkedMalloc(instance.numberOfItems * sizeof(int), __FILE__, __LINE__);

	/*
	 *	Read one weight per line.
	 */
	for (size_t ii = 0; ii < instance.numberOfItems; ii++)
	{
		if (fscanf(fp, "%d", &weight) != 1)
		{
			fprintf(stderr, "Error: Could not read weight for item %zu in \"%s\".\n", ii, filePath);
			free(instance.weights);
			instance.weights        = NULL;
			instance.numberOfItems  = 0;
			fclose(fp);

			return instance;
		}

		if (weight <= 0)
		{
			fprintf(stderr, "Error: Weight for item %zu must be positive (got %d).\n", ii, weight);
			free(instance.weights);
			instance.weights        = NULL;
			instance.numberOfItems  = 0;
			fclose(fp);

			return instance;
		}

		if ((size_t) weight > instance.binCapacity)
		{
			fprintf(
				stderr, "Error: Weight for item %zu (%d) exceeds bin capacity (%zu).\n",
				ii, weight, instance.binCapacity
			);
			free(instance.weights);
			instance.weights        = NULL;
			instance.numberOfItems  = 0;
			fclose(fp);

			return instance;
		}

		instance.weights[ii] = weight;
	}

	fclose(fp);

	return instance;
}

#ifdef NO_OS_AVAILABLE
BPInstance
defaultBplibInstance(void)
{
	/*
	 *	Keep in step with `inputs/instances/small_test.bpp`.
	 */
	static const int    kDefaultWeights[]   = { 3, 4, 5, 6 };
	const size_t        numberOfItems       = sizeof(kDefaultWeights) / sizeof(kDefaultWeights[0]);
	BPInstance          instance            = { .numberOfItems = numberOfItems, .binCapacity = 10, .weights = NULL };

	instance.weights = (int *) checkedMalloc(numberOfItems * sizeof(int), __FILE__, __LINE__);
	memcpy(instance.weights, kDefaultWeights, sizeof(kDefaultWeights));

	return instance;
}
#endif

void
freeBPInstance(BPInstance * instance)
{
	if (instance != NULL)
	{
		free(instance->weights);
		instance->weights       = NULL;
		instance->numberOfItems = 0;
	}
}
