#pragma once
#include <random>
#include "field_int.h"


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