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

/**
 *	@brief	Represents a parsed bin packing problem instance from BPPLIB format.
 *
 *	The BPPLIB format specifies a number of items, a bin capacity, and one
 *	weight per line for each item. This struct holds the parsed result.
 */
typedef struct
{
	size_t  numberOfItems;
	size_t  binCapacity;
	int *   weights;
} BPInstance;

/**
 *	@brief	Parse a BPPLIB-format bin packing instance file.
 *
 *	The file format is:
 *	  Line 1: <numberOfItems> <binCapacity>
 *	  Lines 2..n+1: one integer weight per line
 *
 *	@param	filePath	: Path to the BPPLIB instance file.
 *	@return			: Parsed BPInstance. Caller must call freeBPInstance().
 *				  On error, numberOfItems is 0 and weights is NULL.
 */
BPInstance
parseBplibInstance(const char * filePath);

#ifdef NO_OS_AVAILABLE

/**
 *	@brief	Return a copy of the default instance, `instances/small_test.bpp`,
 *		for the no-OS build, which cannot read files.
 *
 *	@return	: The instance. The caller frees it with `freeBPInstance()`.
 */
BPInstance
defaultBplibInstance(void);
#endif

/**
 *	@brief	Free memory allocated by parseBplibInstance().
 *
 *	@param	instance	: Pointer to the BPInstance to free.
 */
void
freeBPInstance(BPInstance * instance);
