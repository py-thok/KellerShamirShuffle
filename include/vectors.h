#pragma once
#include "mpc_global.h"

template <typename mpc_int>
class vectors;

template <typename mpc_int>
std::ostream& operator<<(std::ostream& os, const vectors<mpc_int>& v);

template <typename mpc_int>
class vectors {
public:
	friend std::ostream& operator<<<>(std::ostream& os, const vectors<mpc_int>& v);
	vectors(size_t num, size_t len);
	vectors(size_t num, size_t len, bool _no_init);
	vectors(const std::vector<mpc_int>& v) : num(v.size()), len(1), vec(v) {}
	vectors() = default;

	operator mpc_int* ();
	operator std::vector<mpc_int>();
	operator std::vector<mpc_int>() const;

	vectors<mpc_int>& operator=(const vectors<mpc_int>& other);
	vectors<mpc_int>& operator+=(const vectors<mpc_int>& other);
	vectors<mpc_int>& operator-=(const vectors<mpc_int>& other);

	void init(size_t num, size_t len, mpc_int val=0);
	mpc_int* operator[](size_t pos); // pick one row vector
	const mpc_int* operator[](size_t pos) const; // pick one row vector
	mpc_int& at(size_t pos);
	const mpc_int& at(size_t pos) const;
	mpc_int& back(size_t line);

	void resize(int newnum, int newlen);
	void push_back(const mpc_int* val);

	void clear();

	bool nonempty() const;
	bool empty() const;


	void rand_fill(std::mt19937& eng);


	bool operator!=(const vectors<mpc_int>& other) const;

	int operator<=>(const vectors<mpc_int>& other) const {
		if (num != other.num) {
			return num < other.num ? -1 : 1;
		}
		if (len != other.len) {
			return len < other.len ? -1 : 1;
		}
		for (size_t i(0); i != num * len; ++i) {
			if (vec[i] != other.vec[i]) {
				return vec[i] <=> other.vec[i];
			}
		}
		return 0;
	}

	mpc_int* data();
	const mpc_int* data() const;

	size_t size() const;

	size_t num, len; // num of rows, len of each row
protected:
	std::vector<mpc_int> vec;
};

template <typename mpc_int>
vectors<mpc_int>::vectors(size_t _num, size_t _len)
	: num(_num), len(_len)
{
	vec.resize(num * len, mpc_int(0));
}

template<typename mpc_int>
inline vectors<mpc_int>::vectors(size_t num, size_t len, bool _no_init)
	: num(num), len(len)
{
}

template <typename mpc_int>
vectors<mpc_int>::operator mpc_int* () {
	return &vec[0];
}

template<typename mpc_int>
inline vectors<mpc_int>::operator std::vector<mpc_int>() {
	return vec;
}

template<typename mpc_int>
inline vectors<mpc_int>::operator std::vector<mpc_int>() const
{
	return vec;
}

template<typename mpc_int>
inline vectors<mpc_int>& vectors<mpc_int>::operator=(const vectors<mpc_int>& other)
{
	num = other.num;
	len = other.len;
	vec = other.vec;
	return *this;
}

template<typename mpc_int>
inline vectors<mpc_int>& vectors<mpc_int>::operator+=(const vectors<mpc_int>& other)
{
	if (num != other.num || len != other.len) {
		std::cerr << "vectors::operator+= : shape inconsistent." << std::endl;
		std::cerr << "One is " << num << "x" << len << ", another is " << other.num << "x" << other.len << "." << std::endl;
		throw std::runtime_error("vectors::operator+= : shape inconsistent.");
	}
	size_t sz = size();
	for (size_t i(0); i != sz; ++i) {
		vec[i] += other.vec[i];
	}
	return *this;
}

template<typename mpc_int>
inline vectors<mpc_int>& vectors<mpc_int>::operator-=(const vectors<mpc_int>& other)
{
	if (num != other.num || len != other.len) {
		std::cerr << "vectors::operator+= : shape inconsistent." << std::endl;
		throw std::runtime_error("vectors::operator+= : shape inconsistent.");
	}
	size_t sz = size();
	for (size_t i(0); i != sz; ++i) {
		vec[i] -= other.vec[i];
	}
	return *this;
}

template <typename mpc_int>
void vectors<mpc_int>::init(size_t _num, size_t _len, mpc_int val) {
	num = _num, len = _len;
	vec = std::vector<mpc_int>(num * len, val);
}

template <typename mpc_int>
mpc_int* vectors<mpc_int>::operator[](size_t pos) {
	if (pos >= num) throw "Subscript of selection_vectors out of range.";
	return &vec[pos * len];
}

template <typename mpc_int>
const mpc_int* vectors<mpc_int>::operator[](size_t pos) const {
	if (pos >= num) throw "Subscript of selection_vectors out of range.";
	return &vec[pos * len];
}

template <typename mpc_int>
mpc_int& vectors<mpc_int>::at(size_t pos) {
	return vec.at(pos);
}

template <typename mpc_int>
const mpc_int& vectors<mpc_int>::at(size_t pos) const {
	return vec.at(pos);
}

template<typename mpc_int>
inline mpc_int& vectors<mpc_int>::back(size_t line)
{
	return vec[(line + 1) * len - 1];
}

template<typename mpc_int>
inline void vectors<mpc_int>::resize(int newnum, int newlen)
{
	num = newnum;
	len = newlen;
	vec.resize(len * num);
}

/*
* Be careful with this method! Be sure that you know what len is!
*/
template<typename mpc_int>
inline void vectors<mpc_int>::push_back(const mpc_int* val) {
	if (len == 0) {
		std::cerr << "vectors::push_back: len == 0." << std::endl;
		throw "vectors::push_back: len == 0.";
	}
	for (int i(0); i != len; ++i) {
		vec.push_back(val[i]);
	}
	++num;
}

template<typename mpc_int>
inline void vectors<mpc_int>::clear()
{
	num = 0;
	vec.clear();
}

template<typename mpc_int>
inline bool vectors<mpc_int>::nonempty() const
{
	return !vec.empty();
}

template<typename mpc_int>
inline bool vectors<mpc_int>::empty() const
{
	return vec.empty();
}

template<typename mpc_int>
inline void vectors<mpc_int>::rand_fill(std::mt19937& eng)
{
	size_t sz = size();
	for (size_t i(0); i != sz; ++i) {
		vec[i] = rand_uniform(mpc_int(), eng);
	}
}

template<typename mpc_int>
inline bool vectors<mpc_int>::operator!=(const vectors<mpc_int>& other) const
{
	if (num != other.num) return true;
	if (len != other.len) return true;
	for (size_t i(0); i != num * len; ++i) {
		if (vec[i] != other.vec[i]) return true;
	}
	return false;
}


template<typename mpc_int>
inline mpc_int* vectors<mpc_int>::data()
{
	return vec.data();
}

template<typename mpc_int>
inline const mpc_int* vectors<mpc_int>::data() const
{
	return vec.data();
}

template<typename mpc_int>
inline size_t vectors<mpc_int>::size() const
{
	return num * len;
}
template <typename mpc_int>
std::ostream& operator<<(std::ostream& os, const vectors<mpc_int>& v) {
	os << "Vectors " << &v << " {" << std::endl;
	for (int i(0); i != v.num; ++i) {
		os << "\t";
		for (int j(0); j != v.len; ++j) {
			os << v[i][j] << " ";
		} os << std::endl;
	}
	os << "}" << std::endl;
	return os;
}
