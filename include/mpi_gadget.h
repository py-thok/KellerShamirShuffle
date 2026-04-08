#pragma once

#include <boost/mpi.hpp>

/*
* Some gadgets, for debug purpose.
*/
using namespace boost::mpi;

template <typename mpc_int>
mpc_int sum(communicator& world, mpc_int val) {
	mpc_int ret = {}, tem;
	for (int i(0); i != world.size(); ++i) {
		tem = val;
		broadcast(world, tem, i);
		ret = ret + tem;
	}
	return ret;
}

/*
* Check if res is shuffled ori.
* Both array should be in plaintext (of course).
*/
template <typename mpc_int>
bool check_shuffle(std::vector<mpc_int> ori, std::vector<mpc_int> res)
{
	if (ori.size() != res.size()) {
		std::cerr << "check_shuffle: input arrays of different length" << std::endl;
		throw std::runtime_error("check_shuffle: input arrays of different length");
	}
	bool all_equal(true);
	for (int i(0); i != ori.size(); ++i) {
		if (ori.at(i) != res.at(i)) {
			all_equal = false;
			break;
		}
	}
	if (all_equal) {
		if (ori.size() <= 10) {
			return true; // such a probability non-negligible
		}
		std::cerr << std::endl << "No shuffle at all!" << std::endl;
		return false;
	}
	std::sort(ori.begin(), ori.end());
	std::sort(res.begin(), res.end());
	for (int i(0); i != ori.size(); ++i) {
		if (ori[i] != res[i]) return false;
	}
	return true;
}
template <typename mpc_int>
bool check_shuffle(vectors<mpc_int> ori, vectors<mpc_int> res)
{
	if (ori.size() != res.size()) {
		std::cerr << "check_shuffle: input arrays of different length" << std::endl;
		throw std::runtime_error("check_shuffle: input arrays of different length");
	}
	bool all_equal(true);
	for (int i(0); i != ori.size(); ++i) {
		if (ori.at(i) != res.at(i)) {
			all_equal = false;
			break;
		}
	}
	if (all_equal) {
		if (ori.num <= 10) {
			return true; // such a probability non-negligible
		}
		std::cerr << std::endl << "No shuffle at all!" << std::endl;
		return false;
	}
	std::sort(ori.data(), ori.data() + ori.size());
	std::sort(res.data(), res.data() + res.size());
	for (int i(0); i != ori.size(); ++i) {
		if (ori.at(i) != res.at(i)) return false;
	}
	return true;
}