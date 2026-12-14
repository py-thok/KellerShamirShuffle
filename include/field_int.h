#pragma once
#include <type_traits>
#include <boost/multiprecision/cpp_int.hpp> 
#include <boost/serialization/access.hpp>

using boost::multiprecision::uint128_t;
using boost::multiprecision::uint256_t;

typedef uint128_t fint;

// const uint128_t mod((uint128_t(1) << 127) - 697);
const uint128_t mod((uint128_t(1) << 127) - 1);
//const uint128_t mod((uint128_t(1) << 31) - 1);
const unsigned int mod2(((unsigned int)1<<31)-1);
//const unsigned int mod2(19);
//const unsigned int mod2(100003);

// 61-bit Mersenne prime for the 2^61 experiment variant.
inline const unsigned long long mod61((1ULL << 61) - 1);
// 64-bit Goldilocks prime (p = 2^64 - 2^32 + 1), 8-byte elements.
inline const unsigned long long mod64(0xFFFFFFFF00000001ULL);

inline unsigned long long goldilocks_mul(unsigned long long a, unsigned long long b) {
	constexpr unsigned long long EPS = 0xFFFFFFFFULL; // 2^32 - 1
	unsigned __int128 x = static_cast<unsigned __int128>(a) * b;
	unsigned long long x_lo = static_cast<unsigned long long>(x);
	unsigned long long x_mid = static_cast<unsigned long long>((x >> 64) & EPS);
	unsigned long long x_hi = static_cast<unsigned long long>(x >> 96);
	unsigned long long t1 = x_lo - x_hi;
	if (x_lo < x_hi) t1 -= EPS;
	unsigned long long t2 = x_mid * EPS;
	unsigned long long res = t1 + t2;
	if (res < t1) res += EPS;
	if (res >= mod64) res -= mod64;
	return res;
}
template <class Archive>
void serialize(uint128_t& val, Archive& ar, const unsigned int version) {
	val.serialize(ar, version);
}

template <class Archive>
void serialize(unsigned long long& val, Archive& ar, const unsigned int version) {
	ar & val;
}

template <class Archive>
void serialize(unsigned int& val, Archive& ar, const unsigned int version) {
	ar & val;
}

template <class Archive>
void serialize(unsigned short& val, Archive& ar, const unsigned int version) {
	ar & val;
}

template <typename fint, typename mul_fint, const fint& mod>
class field_int
{
public:
	typedef fint basic_int;
	typedef mul_fint multi_int;
	friend std::ostream& operator<<(std::ostream& os, const field_int<fint, mul_fint, mod>& f) {
		os << f.val;
		return os;
	}
	friend class boost::serialization::access;
	field_int();
	field_int(int v);
	field_int(unsigned int v);
	field_int(unsigned long long v);
	field_int(unsigned long int v);
	field_int(uint128_t v);
	field_int(uint256_t v);

	template<class Archive>
	void serialize(Archive& ar, const unsigned int version)
	{
		::serialize(val, ar, version);
	}

	field_int<fint, mul_fint, mod> operator+(const field_int<fint, mul_fint, mod>& i) const;
	field_int<fint, mul_fint, mod> operator-(const field_int<fint, mul_fint, mod>& i) const;
	field_int<fint, mul_fint, mod> operator*(const field_int<fint, mul_fint, mod>& i) const;
	field_int<fint, mul_fint, mod> operator/(const field_int<fint, mul_fint, mod>& i) const;
	field_int<fint, mul_fint, mod> operator&(const field_int<fint, mul_fint, mod>& i) const;
	field_int<fint, mul_fint, mod> operator&(int i) const;
	field_int<fint, mul_fint, mod>& operator+=(const field_int<fint, mul_fint, mod>& i);
	field_int<fint, mul_fint, mod>& operator-=(const field_int<fint, mul_fint, mod>& i);
	field_int<fint, mul_fint, mod>& operator*=(const field_int<fint, mul_fint, mod>& i);
	field_int<fint, mul_fint, mod>& operator/=(const field_int<fint, mul_fint, mod>& i);
	field_int<fint, mul_fint, mod>& operator%=(int i);
	field_int<fint, mul_fint, mod>& operator<<=(int i);
	field_int<fint, mul_fint, mod>& operator>>=(int i);

	field_int<fint, mul_fint, mod> operator+(const fint i) const;
	field_int<fint, mul_fint, mod> operator-(const fint i) const;
	field_int<fint, mul_fint, mod> operator-() const;
	field_int<fint, mul_fint, mod> operator*(const fint i) const;
	field_int<fint, mul_fint, mod> operator/(const fint i) const;
	field_int<fint, mul_fint, mod> operator<<(int i) const;
	field_int<fint, mul_fint, mod> operator>>(int i) const;

	bool operator!=(const field_int<fint, mul_fint, mod>& i) const {
		return val != i.val;
	}
	bool operator!=(int i) const {
		return val != fint(i);
	}
	bool operator==(const field_int<fint, mul_fint, mod>& i) const {
		return val == i.val;
	}
	bool operator==(int i) const {
		return val == fint(i);
	}
	

	int operator<=>(const field_int<fint, mul_fint, mod>& i) const {
		if (val == i.val) return 0;
		if (val < i.val) return -1;
		return 1;
	}
	int operator<=>(const int& i) const {
		if (val == fint(i)) return 0;
		if (val < fint(i)) return -1;
		return 1;
	}

	operator fint() const;
	operator mul_fint() const;
	operator int() const;

	bool nonzero() const;
	bool is_zero() const;

	field_int<fint, mul_fint, mod> inverse() const;
	field_int<fint, mul_fint, mod> sqrt() const;

	static int bit_length() { 
		fint tem = mod;
		int cnt = 0;
		while (tem) {
			tem >>= 1;
			++cnt;
		}
		return cnt;
	}
	static fint modulo() {
		return mod;
	}

	fint val;
};

template <typename fint, typename mul_fint, const fint& mod>
inline void exgcd(fint a, fint b, fint& x, fint& y) {
	if (a % b == 0) {
		x = 0, y = 1;
		return;
	}
	exgcd<fint, mul_fint, mod>(b, a % b, y, x);

	fint t = static_cast<fint>((static_cast<mul_fint>(a / b) * static_cast<mul_fint>(x)) % mod);
	if (y >= t) y -= t;
	else y += (mod - t);
	//y -= (a / b * x) % mod;
	//y -= static_cast<long long>(a / b) * x % mod;
	//y %= mod;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::field_int()
	: val(0)
{
}

template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::field_int(int v)
{
	if (v >= 0) val = v;
	else {
		val = (mod + v) % mod;
	}
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::field_int(unsigned int v)
{
	if (v < 0) val = (mod + v) % mod;
	else val = v % mod;
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::field_int(unsigned long long v)
	: val(v% mod)
{
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::field_int(unsigned long int v)
	: val(v% mod)
{
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::field_int(uint128_t v)
	: val(v% mod)
{
	if (val < 0) val += mod;
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::field_int(uint256_t v)
	: val(v% mod)
{
	if (val < 0) val += mod;
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator+(const field_int<fint, mul_fint, mod>& i) const {
	fint diff = mod - i.val;
	field_int<fint, mul_fint, mod> res;
	res.val = (val >= diff) ? (val - diff) : (val + i.val);
	return res;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator-(const field_int<fint, mul_fint, mod>& i) const {
	field_int<fint, mul_fint, mod> res;
	res.val = (val >= i.val) ? (val - i.val) : (val + (mod - i.val));
	return res;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator*(const field_int<fint, mul_fint, mod>& i) const {
	field_int<fint, mul_fint, mod> res;
	if constexpr (std::is_same_v<fint, unsigned long long> && std::is_same_v<mul_fint, unsigned __int128>) {
		if (mod == mod64) {
			res.val = goldilocks_mul(val, i.val);
			return res;
		}
	}
	res.val = static_cast<fint>((static_cast<mul_fint>(val) * i.val) % mod);
	return res;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator/(const field_int<fint, mul_fint, mod>& i) const {
	return *this * i.inverse();
}

template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator&(const field_int<fint, mul_fint, mod>& i) const
{
	return field_int<fint, mul_fint, mod>(val & i.val);
}

template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator&(int i) const
{
	return field_int<fint, mul_fint, mod>(val & i);
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>& field_int<fint, mul_fint, mod>::operator+=(const field_int<fint, mul_fint, mod>& i) {
	fint diff = mod - i.val;
	val = (val >= diff) ? (val - diff) : (val + i.val);
	return *this;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>& field_int<fint, mul_fint, mod>::operator-=(const field_int<fint, mul_fint, mod>& i) {
	if (val >= i.val) val -= i.val;
	else val += (mod - i.val);
	return *this;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>& field_int<fint, mul_fint, mod>::operator*=(const field_int<fint, mul_fint, mod>& i) {
	if constexpr (std::is_same_v<fint, unsigned long long> && std::is_same_v<mul_fint, unsigned __int128>) {
		if (mod == mod64) {
			val = goldilocks_mul(val, i.val);
			return *this;
		}
	}
	val = static_cast<fint>((static_cast<mul_fint>(val) * i.val) % mod);
	return *this;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>& field_int<fint, mul_fint, mod>::operator/=(const field_int<fint, mul_fint, mod>& i) {
	return *this *= i.inverse();
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>& field_int<fint, mul_fint, mod>::operator%=(int i) {
	val %= i;
	return *this;
}

template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>& field_int<fint, mul_fint, mod>::operator<<=(int i)
{
	val = fint(mul_fint(val) << i);
	return *this;
}

template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>& field_int<fint, mul_fint, mod>::operator>>=(int i)
{
	val >>= i;
	return *this;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator+(const fint i) const {
	fint r = (i >= mod) ? (i % mod) : i;
	fint diff = mod - r;
	field_int<fint, mul_fint, mod> res;
	res.val = (val >= diff) ? (val - diff) : (val + r);
	return res;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator-(const fint i) const
{
	fint r = (i >= mod) ? (i % mod) : i;
	field_int<fint, mul_fint, mod> res;
	res.val = (val >= r) ? (val - r) : (val + (mod - r));
	return res;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator-() const {
	field_int<fint, mul_fint, mod> res;
	res.val = (val == 0) ? fint(0) : (mod - val);
	return res;
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator*(const fint i) const
{
	fint r = (i >= mod) ? (i % mod) : i;
	field_int<fint, mul_fint, mod> res;
	if constexpr (std::is_same_v<fint, unsigned long long> && std::is_same_v<mul_fint, unsigned __int128>) {
		if (mod == mod64) {
			res.val = goldilocks_mul(val, r);
			return res;
		}
	}
	res.val = static_cast<fint>((static_cast<mul_fint>(val) * r) % mod);
	return res;
}




template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator/(const fint i) const {
	fint r = (i >= mod) ? (i % mod) : i;
	fint x, y;
	exgcd<fint, mul_fint, mod>(r, mod, x, y);
	field_int<fint, mul_fint, mod> res;
	res.val = static_cast<fint>((static_cast<mul_fint>(val) * x) % mod);
	return res;
}

template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator<<(int i) const
{
	return field_int<fint, mul_fint, mod>(static_cast<fint>((mul_fint(val) << i) % mod));
}

template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::operator>>(int i) const
{
	return field_int<fint, mul_fint, mod>(val >> i);
}


template<typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::operator fint() const
{
	return val;
}

template<typename fint, typename mul_fint, const fint & mod>
inline field_int<fint, mul_fint, mod>::operator mul_fint() const
{
	return val;
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod>::operator int() const {
	return static_cast<int>(val);
}

template <typename fint, typename mul_fint, const fint& mod>
inline bool field_int<fint, mul_fint, mod>::nonzero() const {
	return val != 0;
}

template<typename fint, typename mul_fint, const fint& mod>
inline bool field_int<fint, mul_fint, mod>::is_zero() const
{
	return val == fint(0);
}


template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::inverse() const {
	assert(val != 0);
	fint x, y;
	exgcd<fint, mul_fint, mod>(val, mod, x, y);
	return x;
}

template <typename fint, typename mul_fint, const fint& mod>
inline field_int<fint, mul_fint, mod> field_int<fint, mul_fint, mod>::sqrt() const {
	assert(mod % 4 == 3);
	fint cnt((mod + 1) >> 2);
	field_int<fint, mul_fint, mod> base = val;
	field_int<fint, mul_fint, mod> ret = 1;
	while (cnt) {
		if (cnt % 2 == 1) ret *= base;
		base *= base;
		cnt >>= 1;
	}
	return ret;
}

template <typename fint, typename mul_fint, const fint& mod>
inline std::ostream& operator<<(std::ostream& os, const field_int<fint, mul_fint, mod>& f) {
	os << f.val;
	return os;
}

extern template class field_int<unsigned int, unsigned long long, mod2>;
extern template class field_int<unsigned long long, uint128_t, mod61>;
extern template class field_int<unsigned long long, unsigned __int128, mod64>;
extern template class field_int<uint128_t, uint256_t, mod>;


using field_int_32 = field_int<unsigned int, unsigned long long, mod2>;
using field_int_61 = field_int<unsigned long long, uint128_t, mod61>;
using field_int_64 = field_int<unsigned long long, unsigned __int128, mod64>;
using field_int_128 = field_int<uint128_t, uint256_t, mod>;


