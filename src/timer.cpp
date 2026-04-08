#include "timer.h"

namespace my {
	double timer::creation = -1;
	std::map<std::string, double> timer::elapse;

	timer::timer(std::string _name)
		: name(_name), begin(clock())
	{
		if (creation < 0) creation = clock();
		if (elapse.find(name) == elapse.end()) {
			elapse.insert({ name, 0 });
		}
	}

	timer::~timer()
	{
		elapse[name] += (clock() - begin) / CLOCKS_PER_SEC;
	}

	void PRINT_TIMER(std::ostream& os, int reserve)
	{
#ifdef DEBUG_TIMER
		std::vector<std::pair<double, std::string>> val;
		for (auto& item : timer::elapse) {
			val.push_back({-item.second, item.first});
		}
		std::sort(val.begin(), val.end());
		int maxlen(0);
		for (int i(0); i < reserve && i < val.size(); ++i) {
			if (val[i].second.size() > maxlen) maxlen = val[i].second.size();
		}
		os << "Timer = {" << std::endl;
		for (int i(0); i < reserve && i < val.size(); ++i) {
			auto& item = val[i];
			os << "  " << std::setw(maxlen) << item.second << " : " << -item.first<< std::endl;
		}
		os << "} = " << (clock() - timer::creation) / CLOCKS_PER_SEC << std::endl;
#endif
	}
	void RESTART_TIMER()
	{
#ifdef DEBUG_TIMER
		timer::creation = -1;
		timer::elapse.clear();
#endif
	}
}
