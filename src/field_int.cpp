#include "field_int.h"



template class field_int<unsigned int, unsigned long long, mod2>;
template class field_int<unsigned long long, uint128_t, mod61>;
template class field_int<unsigned long long, unsigned __int128, mod64>;
template class field_int<uint128_t, uint256_t, mod>;

