#pragma once
#include <map>
#include "field_matrix.h"
#include "polynomial.h"

/*
* On input of n, return the polynomial that is
*	1. f(1) = 0
*	2. f(2) = f(3) = ... = f(n+1) = 1
* This polynomial is of degree n.
*/
template <typename field_int>
polynomial<field_int> or_polynomial(int n) {
	/*
	* a = B c
	* f(1)         1^0 1^1 1^2 1^3  ...           f_1 = 0
	* f(2)         2^0 2^1 2^2 2^3  ...           f_2
	* f(3)         3^0 3^1 3^2 3^3  ...           f_3
	* f(4)    =    4^0 4^1 4^2 4^3  ...    X      f_4
	*  .            .   .   .   .                  .
	*  .            .   .   .   .                  .
	*  .            .   .   .   .                  .
	* f(n)         n^0 n^1 n^2 n^3  ...           f_n
	* f(n+1)        .............   ...           f_n+1
	*/
	static std::map<int, polynomial<field_int>> mem;
	if (mem.find(n) != mem.end()) {
		return mem[n];
	}
	polynomial<field_int> f(n);
	field_matrix<field_int> a(n + 1, 1), B(n + 1, n + 1);
	for (int i = 1; i <= n; ++i) {
		a[i][0] = 1;
	}
	for (int i = 0; i <= n; ++i) {
		B[i][0] = 1;
		for (int j = 1; j <= n; j++) {
			B[i][j] = B[i][j - 1] * field_int(i + 1);
		}
	}
	a = B.inverse() * a;
	for (int i = 0; i <= n; ++i) {
		f[i] = a[i][0];
	}
	mem[n] = f;
	return f;
}