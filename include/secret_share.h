#pragma once
#include <cassert>
#include <array>
#include <vector>
#include <random>
#include <iostream>

#include "field_int.h"
#include "polynomial.h"
#include "random_dis.h"

template <typename mpc_int>
class secret_shares {
public:
	secret_shares(int _n);
	void clear_share();
	void new_share(int who, mpc_int v);

	int n;
	std::vector<bool> valid;
	std::vector<mpc_int> val;
};


/*
* Implement SSS.
* To retrieve a secret, the number of users needs to be >= thres+1.
* For efficiency, only "sequential secret shares" can be used to recover the secret.
*        E.g. the share from (1, 2, ..., thres + 1), or from (3, 4, ..., thres + 3).
*        The Lagrange basis will be prepared for them.
*/
template <typename mpc_int>
class shamir_secret_share {
public:
	shamir_secret_share(int _n, int _thres);


	template <typename Engine> polynomial<mpc_int> share(mpc_int val, Engine& eng) const;

	mpc_int reconstruct(int who, const secret_shares<mpc_int>& sh) const;

	mpc_int reconstruct(const std::vector<int>& who, const secret_shares<mpc_int>& sh) const;
	void reconstruct(const std::vector<int>& who, const std::vector<mpc_int*>& sh, mpc_int res[], int sz) const;
protected:
	int n, thres;
	std::vector<std::vector<mpc_int>> lag_basis;
	//std::array<std::array<field_int, thres + 2>, n + 1> lag_basis;

	void init_lag_basis();
};

template <typename mpc_int>
secret_shares<mpc_int>::secret_shares(int _n)
	: n(_n), valid(_n + 1, false), val(_n + 1, 0)
{

}

template <typename mpc_int>
void secret_shares<mpc_int>::clear_share() {
	for (int i(1); i <= n; ++i) valid[i] = false;
}

template <typename mpc_int>
void secret_shares<mpc_int>::new_share(int who, mpc_int v)
{
	//assert(valid[who] == false);
	assert(1 <= who && who <= n);
	valid[who] = true;
	val[who] = v;
}

template <typename mpc_int>
shamir_secret_share<mpc_int>::shamir_secret_share(int _n, int _thres)
	: n(_n), thres(_thres)
{
	init_lag_basis();
}

template <typename mpc_int>
void shamir_secret_share<mpc_int>::init_lag_basis()
{
	lag_basis.resize(n + 1);
	for (int i(1); i <= n; ++i) {
		lag_basis[i].resize(thres + 1);
		for (int j(0); j <= thres; ++j) {
			// init lag_basis[i][j]
			int dest((i + j - 1) % n + 1);
			lag_basis[i][j] = 1;
			for (int k(0); k <= thres; ++k) {
				if (j == k) continue;
				int ori((i + k - 1) % n + 1);
				lag_basis[i][j] *= -mpc_int(ori) / mpc_int(dest - ori);
			}
		}
	}
}

template <typename mpc_int>
template <typename Engine>
polynomial<mpc_int> shamir_secret_share<mpc_int>::share(mpc_int val, Engine& eng) const {
	polynomial<mpc_int> f(thres);
	f[0] = val;
	for (int i(1); i <= thres; ++i) {
		f[i] = rand_uniform(mpc_int(), eng);
	}
	return f;
}

template <typename mpc_int>
mpc_int shamir_secret_share<mpc_int>::reconstruct(int who, const secret_shares<mpc_int>& sh) const {
	for (int i(0); i <= thres; ++i) {
		int pos(who + i);
		if (pos > n) pos -= n;
		assert(sh.valid[pos]);
	}
	mpc_int ret = 0;
	for (int i(0); i <= thres; ++i) {
		int now((who + i - 1) % n + 1);
		ret += lag_basis[who][i] * sh.val[now];
	}
	return ret;
}

template<typename mpc_int>
inline mpc_int shamir_secret_share<mpc_int>::reconstruct(const std::vector<int>& who, const secret_shares<mpc_int>& sh) const {
	if (who.size() <= thres) {
		throw "shamir_secret_share::reconstruct: The number of shares is not enough.";
	}
	mpc_int ret = 0;
	for (int i : who) {
		mpc_int tmp = sh[i];
		for (int j : who) {
			if (i == j) continue;
			tmp *= mpc_int(j) / mpc_int(j - i);
		}
		ret += tmp;
	}
	return ret;
}

template<typename mpc_int>
inline void shamir_secret_share<mpc_int>::reconstruct(const std::vector<int>& who, const std::vector<mpc_int*>& sh,
	mpc_int res[], int sz) const {
	if (who.size() <= thres) {
		throw "shamir_secret_share::reconstruct: The number of shares is not enough.";
	}
	for (int i(0); i != sz; ++i) res[i] = 0;
	int cnt(0);
	for (int i : who) {
		mpc_int para = 1;
		for (int j : who) {
			if (i == j) continue;
			para *= mpc_int(j) / (mpc_int(j) - mpc_int(i));
		}
		for (int j(0); j != sz; ++j)
			res[j] += para * sh[cnt][j];
		++cnt;
	}
}
