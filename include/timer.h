#pragma once

#include <ctime>
#include "mpc_global.h"


#include <vector>
#include <iomanip>
#include <map>
#include <string>
#include <algorithm>

#ifdef DEBUG_TIMER
#define RECORD my::timer __timer(__FUNCTION__)
#else
#define RECORD
#endif
namespace my {
	class timer;
	void PRINT_TIMER(std::ostream& os, int reserve=10);
	void RESTART_TIMER();

	class timer {
	public:
		friend void PRINT_TIMER(std::ostream& os, int reserve);
		friend void RESTART_TIMER();
		timer(std::string name);
		~timer();

	protected:
		double begin;
		std::string name;

		static double creation;
		static std::map<std::string, double> elapse;
	};
}