#pragma once
#include <array>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <openssl/crypto.h>
#include <openssl/rand.h>
#include "field_int.h"

// A separate, OS-seeded private DRBG on every MPI process. The small buffer
// amortizes calls to OpenSSL when a dealer samples many polynomial coefficients.
class private_random_engine {
public:
    using result_type = std::uint64_t;
    private_random_engine() = default;
    private_random_engine(const private_random_engine&) = delete;
    private_random_engine& operator=(const private_random_engine&) = delete;
    ~private_random_engine() { OPENSSL_cleanse(words.data(), sizeof(words)); }
    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return std::numeric_limits<result_type>::max(); }
    result_type operator()() {
        if (next == words.size()) {
            if (RAND_priv_bytes(reinterpret_cast<unsigned char*>(words.data()), sizeof(words)) != 1)
                throw std::runtime_error("OpenSSL private randomness unavailable");
            next = 0;
        }
        return words[next++];
    }
private:
    std::array<result_type, 4096> words{};
    size_t next = words.size();
};

inline field_int_128 rand_uniform(field_int_128, private_random_engine& eng) {
    // p = 2^127 - 1. Reject p before converting to a field element.
    uint128_t x;
    do {
        x = uint128_t(eng() >> 1) << 64;
        x += eng();
    } while (x >= mod);
    return x;
}

inline field_int_32 rand_uniform(field_int_32, private_random_engine& eng) {
    return std::uniform_int_distribution<std::uint32_t>(0, mod2 - 1)(eng);
}

field_int_128 rand_uniform(field_int_128, std::mt19937& eng) {
    static thread_local std::uniform_int_distribution<uint64_t> dis(0, ~uint64_t(0));
    uint128_t v1(dis(eng)), v2(dis(eng));
    return (v1 << 64) + v2;
}

field_int_128 rand_small(field_int_128, std::mt19937& eng, int lambda) {
    static thread_local std::uniform_int_distribution<uint64_t> dis(0, ~uint64_t(0));
    if (lambda <= 64) {
        return dis(eng) & ((uint64_t(1) << lambda) - 1);
    }
    uint128_t v1(dis(eng)), v2(dis(eng));
    return ((v1 & ((uint64_t(1) << (lambda - 64)) - 1)) << 64) + v2;
}

field_int_32 rand_uniform(field_int_32, std::mt19937& eng) {
	static thread_local std::uniform_int_distribution<uint32_t> dis(0, mod2);
	return dis(eng);
}

field_int_32 rand_small(field_int_32, std::mt19937& eng, int lambda) {
	static thread_local std::uniform_int_distribution<uint32_t> dis(0, ~uint32_t(0));
	return dis(eng) & ((uint32_t(1) << lambda) - 1);
}

// 61-bit Mersenne field (p = 2^61 - 1), 8-byte elements.
inline field_int_61 rand_uniform(field_int_61, private_random_engine& eng) {
	uint64_t x;
	do {
		x = eng() & ((uint64_t(1) << 61) - 1);
	} while (x >= mod61);
	return field_int_61(x);
}

inline field_int_61 rand_small(field_int_61, private_random_engine& eng, int lambda) {
	if (lambda >= 61)
		return rand_uniform(field_int_61(), eng);
	uint64_t x;
	do {
		x = eng() & ((uint64_t(1) << lambda) - 1);
	} while (x >= mod61);
	return field_int_61(x);
}

inline field_int_61 rand_uniform(field_int_61, std::mt19937& eng) {
	static thread_local std::uniform_int_distribution<uint64_t> dis(0, ~uint64_t(0));
	uint64_t x;
	do {
		x = dis(eng) & ((uint64_t(1) << 61) - 1);
	} while (x >= mod61);
	return field_int_61(x);
}

inline field_int_61 rand_small(field_int_61, std::mt19937& eng, int lambda) {
	static thread_local std::uniform_int_distribution<uint64_t> dis(0, ~uint64_t(0));
	if (lambda >= 61)
		return rand_uniform(field_int_61(), eng);
	uint64_t x;
	do {
		x = dis(eng) & ((uint64_t(1) << lambda) - 1);
	} while (x >= mod61);
	return field_int_61(x);
}

// 64-bit Goldilocks field (p = 2^64 - 2^32 + 1), 8-byte elements.
inline field_int_64 rand_uniform(field_int_64, private_random_engine& eng) {
	uint64_t x;
	do {
		x = eng();
	} while (x >= mod64);
	return field_int_64(x);
}

inline field_int_64 rand_small(field_int_64, private_random_engine& eng, int lambda) {
	if (lambda >= 64)
		return rand_uniform(field_int_64(), eng);
	uint64_t mask = (uint64_t(1) << lambda) - 1;
	uint64_t x;
	do {
		x = eng() & mask;
	} while (x >= mod64);
	return field_int_64(x);
}

inline field_int_64 rand_uniform(field_int_64, std::mt19937& eng) {
	static thread_local std::uniform_int_distribution<uint64_t> dis(0, ~uint64_t(0));
	uint64_t x;
	do {
		x = dis(eng);
	} while (x >= mod64);
	return field_int_64(x);
}

inline field_int_64 rand_small(field_int_64, std::mt19937& eng, int lambda) {
	static thread_local std::uniform_int_distribution<uint64_t> dis(0, ~uint64_t(0));
	if (lambda >= 64)
		return rand_uniform(field_int_64(), eng);
	uint64_t mask = (uint64_t(1) << lambda) - 1;
	uint64_t x;
	do {
		x = dis(eng) & mask;
	} while (x >= mod64);
	return field_int_64(x);
}
