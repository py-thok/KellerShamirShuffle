#pragma once
/*
* This iterator class is used to access random selection vector in an aligned way.
* The (pre-prepared) random selection vector should be stored in a std::vector<mpc_int>
* with:
*	1. The length of the selection vector should be clear, i.e. will not be sotred explicitly.
*	2. Each random selection vector consists of 2^len + 1 mpc_int, the last being the index.
*/
template <typename mpc_int>
class iterator_selvec {
public:
	iterator_selvec(mpc_int* _cur, int _len);
	iterator_selvec();

	iterator_selvec<mpc_int> operator+(int delta) const;
	iterator_selvec<mpc_int> operator-(int delta) const;
	iterator_selvec& operator+=(int delta);
	iterator_selvec& operator-=(int delta);
	iterator_selvec& operator++();
	iterator_selvec<mpc_int> operator++(int);
	operator mpc_int* ();
	mpc_int& operator[](int pos);

	mpc_int& index();
	void init(mpc_int* _cur, int _len);


	int size() const {// return the number of mpc_int it occupies
		return 1 + (1 << len);
	}


	mpc_int* cur;
	int len; // the rand selectiono vector is of length 2^len
};

template <typename mpc_int>
iterator_selvec<mpc_int>::iterator_selvec(mpc_int* _cur, int _len)
	: cur(_cur), len(_len)
{
}

template <typename mpc_int>
iterator_selvec<mpc_int>::iterator_selvec()
	: cur(nullptr), len(0)
{
}

template <typename mpc_int>
iterator_selvec<mpc_int> iterator_selvec<mpc_int>::operator+(int delta) const {
	return iterator_selvec(cur + (1 << len | 1) * delta, len);
}

template <typename mpc_int>
iterator_selvec<mpc_int> iterator_selvec<mpc_int>::operator-(int delta) const {
	return iterator_selvec(cur - (1 << len | 1) * delta, len);
}

template <typename mpc_int>
iterator_selvec<mpc_int>& iterator_selvec<mpc_int>::operator+=(int delta) {
	cur += (1 << len | 1) * delta;
	return *this;
}

template <typename mpc_int>
iterator_selvec<mpc_int>& iterator_selvec<mpc_int>::operator-=(int delta) {
	cur -= (1 << len | 1) * delta;
	return *this;
}

template <typename mpc_int>
iterator_selvec<mpc_int>& iterator_selvec<mpc_int>::operator++() {
	cur += (1 << len | 1);
	return *this;
}

template <typename mpc_int>
iterator_selvec<mpc_int> iterator_selvec<mpc_int>::operator++(int) {
	iterator_selvec<mpc_int> old = *this;
	cur += (1 << len | 1);
	return old;
}

template <typename mpc_int>
iterator_selvec<mpc_int>::operator mpc_int* () {
	return cur;
}

template <typename mpc_int>
mpc_int& iterator_selvec<mpc_int>::operator[](int pos) {
	return cur[pos];
}

template <typename mpc_int>
mpc_int& iterator_selvec<mpc_int>::index() {
	return cur[1 << len];
}

template <typename mpc_int>
void iterator_selvec<mpc_int>::init(mpc_int* _cur, int _len) {
	cur = _cur;
	len = _len;
}
