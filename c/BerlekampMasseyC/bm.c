#include "bm.h"

/* Initializes the BMResult structure */
//它把 BMResult 初始化为安全状态：指针置空，阶数置零。即使后续内存分配失败，调用者也不会看到一个包含野指针的结果对象。
static void bm_result_init(BMResult *result) {
	if (result) {
		result->coefficients = NULL;
		result->degree = 0;
	}
}

/* Frees the resources used by the BMResult structure */
void bm_result_free(BMResult *result) {
	if (result) {
		free(result->coefficients);
		result->coefficients = NULL;
		result->degree = 0;
	}
}

/* Implements the Berlekamp-Massey algorithm */
int berlekamp_massey(const int *sequence, size_t length, BMResult *result) {
	if (!sequence || !result || length == 0) {
		return -1; // Invalid input
	}

	bm_result_init(result);

	// Allocate and initialize coefficient arrays
	int *C = (int *)calloc(length, sizeof(int));
	int *B = (int *)calloc(length, sizeof(int));
	if (!C || !B) {
		free(C);
		free(B);
		return -1; // Memory allocation error
	}

/*C:当前递推多项式系数数组;
  B:上一次有效更新时的旧 C;
  L:当前找到的最短递推长度;
  m:上一次出现非零 discrepancy 的位置;
  b:上一次非零 discrepancy 的值;
  C[0] = 1、B[0] = 1:递推多项式的常数项初始化为 1。*/
	C[0] = 1;
	B[0] = 1;
	size_t L = 0;
	int m = -1, b = 1;

	for (size_t n = 0; n < length; ++n) {
		int d = sequence[n];
		for (size_t i = 1; i <= L; ++i) {
			if (n >= i) {
				d ^= C[i] * sequence[n - i];
			}
		}

		if (d != 0) {
			// Allocate and initialize temporary array for coefficient updates
			int *T = (int *)calloc(length, sizeof(int));
			if (!T) {
				free(C);
				free(B);
				return -1; // Memory allocation error
			}

			// Update C using temporary array T
			memcpy(T, C, length * sizeof(int));
			for (size_t i = 0; i <= L; ++i) {
				if (n - m + i < length) {
					C[n - m + i] ^= B[i] * d / b;
				}
			}

			// Update length, shift register, and temporary array
			if (L <= n / 2) {
				L = n + 1 - L;
				m = n;
				b = d;
				memcpy(B, T, length * sizeof(int));
			}

			free(T);
		}
	}

	// Allocate and store the result
	result->coefficients = (int *)calloc(L + 1, sizeof(int));
	if (!result->coefficients) {
		free(C);
		free(B);
		return -1; // Memory allocation error
	}
	memcpy(result->coefficients, C, (L + 1) * sizeof(int));
	result->degree = L;

	free(C);
	free(B);

	return 0; // Success
}

