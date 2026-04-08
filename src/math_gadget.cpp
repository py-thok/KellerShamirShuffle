#include "math_gadget.h"

int math_gadget::log2(size_t val)
{
	int ret(0);
	while ((1ull << ret) < val) ++ret;
	return ret;
}

std::string math_gadget::itos(int i) {
	if (i == 0) return "0";
	std::string ret = "", tem = "";
	if (i < 0) {
		ret = "-";
		i = -i;
	}

	while (i) {
		tem += char('0' + (i % 10));
		i /= 10;
	}
	for (auto itr = tem.rbegin(); itr != tem.rend(); ++itr) ret += *itr;
	return ret;
}
