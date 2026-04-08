#pragma once
#include <iostream>
#include <vector>
#include <algorithm>

template <typename field_int>
class field_matrix {
public:
	friend std::ostream& operator<<(std::ostream& os, const field_matrix& mat) {
		for (int i = 0; i < mat.n; i++) {
			for (int j = 0; j < mat.m; j++) {
				os << mat.data[i][j] << " ";
			}
			os << std::endl;
		}
		return os;
	}

	field_matrix(int _n, int _m)
		: n(_n), m(_m), data(_n, std::vector<field_int>(_m, 0)) {
	}

	field_matrix(const field_matrix& other) : n(other.n), m(other.m) {
		data = other.data;
	}

	field_matrix& operator=(const field_matrix& other) {
		if (this != &other) {
			n = other.n;
			m = other.m;
			data = other.data;
		}
		return *this;
	}

	field_int& operator()(int i, int j) {
		return data[i][j];
	}
	field_int operator()(int i, int j) const {
		return data[i][j];
	}
	std::vector<field_int>& operator()(int i) {
		return data[i];
	}
	std::vector<field_int> operator()(int i) const {
		return data[i];
	}
	std::vector<field_int>& operator[](int i) {
		return data[i];
	}
	const std::vector<field_int>& operator[](int i) const {
		return data[i];
	}

	// matrix multiplication
	field_matrix operator*(const field_matrix& other) const {
		if (m != other.n) {
			throw std::runtime_error("Matrix dimensions do not match");
		}
		field_matrix res(n, other.m);
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < other.m; j++) {
				for (int k = 0; k < m; k++) {
					res(i, j) += data[i][k] * other(k, j);
				}
			}
		}
		return res;
	}

	// matrix division
	field_matrix operator/(const field_matrix& other) const {
		return *this * other.inverse();
	}

	// matrix inversion
	field_matrix inverse() const {
		if (n != m) {
			throw std::runtime_error("Matrix is not square");
		}
		field_matrix res(n, n);
		for (int i = 0; i < n; i++) {
			res(i, i) = 1;
		}
		field_matrix temp(*this);
		for (int i = 0; i < n; i++) {
			if (temp(i, i).is_zero()) {
				for (int j = i + 1; j < n; j++) {
					if (temp(j, i).nonzero()) {
						std::swap(temp.data[i], temp.data[j]);
						std::swap(res.data[i], res.data[j]);
						break;
					}
				}
			}
			if (temp(i, i).is_zero()) {
				std::cerr << "Matrix is not invertible" << std::endl;
				throw std::runtime_error("Matrix is not invertible");
			}
			field_int inv = temp(i, i).inverse();
			for (int j = 0; j < n; j++) {
				temp(i, j) *= inv;
				res(i, j) *= inv;
			}
			for (int j = 0; j < n; j++) {
				if (i != j) {
					field_int coef = temp(j, i);
					for (int k = 0; k < n; k++) {
						temp(j, k) -= temp(i, k) * coef;
						res(j, k) -= res(i, k) * coef;
					}
				}
			}
		}
		return res;
	}

	int get_n() const {
		return n;
	}

	int get_m() const {
		return m;
	}
protected:
	std::vector<std::vector<field_int>> data;
	int n, m; // num of rows/columns
};
