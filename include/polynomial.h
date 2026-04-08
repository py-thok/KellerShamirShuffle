#pragma once
#include <vector>
#include <iostream>

template <typename mpc_int>
class polynomial
{
public:
	friend std::ostream& operator<<(std::ostream& os, const polynomial<mpc_int>& p) {
		for (int i(p.coe.size() - 1); i >= 0; --i) {
			os << p.coe[i] << "x^" << i;
			if (i != 0) os << " + ";
		}
		return os;
	}
	polynomial() = default;
	polynomial(int d);
	void set_degree(int n);
	mpc_int& operator[](int x);
	mpc_int operator()(mpc_int x) const;
	std::vector<mpc_int> coe;
};

template <typename mpc_int>
polynomial<mpc_int>::polynomial(int d)
{
	coe.resize(d + 1);
}

template <typename mpc_int>
void polynomial<mpc_int>::set_degree(int n)
{
	coe.resize(n + 1);
}

template <typename mpc_int>
mpc_int& polynomial<mpc_int>::operator[](int x) {
	return coe[x];
}

template <typename mpc_int>
mpc_int polynomial<mpc_int>::operator()(mpc_int x) const
{
	mpc_int ret(0);
	for (int i(coe.size() - 1); i >= 0; --i) {
		ret = ret * x + coe[i];
	}
	return ret;
}
