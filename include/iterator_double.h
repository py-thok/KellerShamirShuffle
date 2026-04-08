#pragma once

template <typename mpc_int>
class iterator_double {
public:
	iterator_double(mpc_int* _cur);
	iterator_double();

	iterator_double operator+(int delta) const;
	iterator_double operator-(int delta) const;
	iterator_double& operator+=(int delta);
	iterator_double& operator-=(int delta);
	iterator_double& operator++();
	iterator_double operator++(int);
	operator mpc_int* ();
	mpc_int& operator[](int pos);
	mpc_int& one();
	mpc_int& two();

	int size() const; // return the number of mpc_int it occupies

	mpc_int* cur;
};
template <typename mpc_int>
iterator_double<mpc_int>::iterator_double(mpc_int* _cur)
	: cur(_cur)
{
}

template <typename mpc_int>
iterator_double<mpc_int>::iterator_double()
	: cur(0)
{
}

template <typename mpc_int>
iterator_double<mpc_int> iterator_double<mpc_int>::operator+(int delta) const {
	return iterator_double(cur + (delta << 1));
}

template <typename mpc_int>
iterator_double<mpc_int> iterator_double<mpc_int>::operator-(int delta) const {
	return iterator_double(cur - (delta << 1));
}

template <typename mpc_int>
iterator_double<mpc_int>& iterator_double<mpc_int>::operator+=(int delta) {
	cur += (delta << 1);
	return *this;
}

template <typename mpc_int>
iterator_double<mpc_int>& iterator_double<mpc_int>::operator-=(int delta) {
	cur -= (delta << 1);
	return *this;
}

template <typename mpc_int>
iterator_double<mpc_int>& iterator_double<mpc_int>::operator++() {
	cur += 2;
	return *this;
}

template <typename mpc_int>
iterator_double<mpc_int> iterator_double<mpc_int>::operator++(int) {
	iterator_double ret = *this;
	cur += 2;
	return ret;
}

template <typename mpc_int>
iterator_double<mpc_int>::operator mpc_int* () {
	return cur;
}

template <typename mpc_int>
mpc_int& iterator_double<mpc_int>::operator[](int pos) {
	return cur[pos];
}

template <typename mpc_int>
mpc_int& iterator_double<mpc_int>::one() {
	return cur[0];
}

template <typename mpc_int>
mpc_int& iterator_double<mpc_int>::two() {
	return cur[1];
}

template <typename mpc_int>
int iterator_double<mpc_int>::size() const {
	return 2;
}
