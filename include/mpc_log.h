#pragma once

#include <string>
#include <vector>
#include <iostream>
#include <fstream>
#include <iomanip>

#include "mpc_manifest.h"


class mpc_resource {
public:
	double real_offline_time, real_online_time;
	size_t cnt_rand;
	size_t cnt_rand_double;
	size_t cnt_rand_bit;
	size_t cnt_rand_inv;
	size_t offline_cnt_comm, online_cnt_comm;
	size_t offline_cnt_round, online_cnt_round;

	template <typename mpc_int>
	void load(mpc_manifest<mpc_int> offline_mani, mpc_manifest<mpc_int> online_mani, double real_offline_time, double real_online_time);
	mpc_resource operator+(const mpc_resource& other) const;
	mpc_resource operator/(int num) const;
	
	std::vector<size_t> to_vector() const;
	double simulate_offline(double net_trans_rate, double net_delay) const;
	double simulate_online(double net_trans_rate, double net_delay) const;
};

class mpc_protocol_log {
public:
	mpc_protocol_log(const std::string& name);

	std::string name;
	std::vector<mpc_resource> res_log;

	void add_log(const mpc_resource& log);
	void save_all(std::ofstream& ofs) const;

	mpc_resource average_res() const;
};

/*
* mpc_log will save the summary of results of mpc protocol tests, as a (massive) table as follows (each random resource an average):
* name | offline time | online time | offline time (fixed) | online time (fiexd) | cnt_rand | cnt_rand_double | cnt_rand_bit | cnt_rand_inv | offline_cnt_comm | online_cnt_comm | cnt_round
* ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
*      |              |             |                      |                     |          |                 |              |                 |              |                  |                 |          
* ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
*      |              |             |                      |                     |          |                 |              |                 |              |                  |                 |
* ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
*
* Also, it saves a record of all test results, in .res file, in plaintext.
*/

class mpc_log {
public:
	mpc_log(int num_party, int num_elements, int len_vec, int base, double net_trans_rate, double net_delay, const std::string save_path);


	std::vector<mpc_protocol_log> prot_logs;
	std::vector<std::string> message;

	int num_party; // number of party.
	int num_elements; // number of elements.
	int len_vec; // length of vector.
	int base; // range of element is [0, base).
	double net_trans_rate;
	double net_delay;

	std::string path;

	// The name of log file.
	std::string file_name() const;

	// Finish the test of current protocol.
	void new_test(const std::string& name);

	// Add a test log to the current protocol.
	void add_test_log(const mpc_resource& res);

	// Add a test log to the current protocol.
	template <typename mpc_int>
	void add_test_log(mpc_manifest<mpc_int> offline_mani, mpc_manifest<mpc_int> online_mani, double real_offline_time, double real_online_time);

	// Append message to the end of log.
	void log_msg(const std::string& s);

	// Save all logs.
	void save();

	// Check if log exists.
	bool log_exist() const;
};


template<typename mpc_int>
inline void mpc_resource::load(mpc_manifest<mpc_int> offline_mani, mpc_manifest<mpc_int> online_mani,
	double _real_offline_time, double _real_online_time)
{
	real_offline_time = _real_offline_time;
	real_online_time = _real_online_time;


	cnt_rand = offline_mani.cnt_rand + online_mani.cnt_rand;
	cnt_rand_double = offline_mani.cnt_rand_double + online_mani.cnt_rand_double;
	cnt_rand_bit = offline_mani.cnt_rand_bit + online_mani.cnt_rand_bit;
	cnt_rand_inv = offline_mani.cnt_rand_inv + online_mani.cnt_rand_inv;
	offline_cnt_comm = offline_mani.cnt_comm;
	online_cnt_comm = online_mani.cnt_comm;
	offline_cnt_round = offline_mani.cnt_round;
	online_cnt_round = online_mani.cnt_round;
}

template<typename mpc_int>
inline void mpc_log::add_test_log(mpc_manifest<mpc_int> offline_mani, mpc_manifest<mpc_int> online_mani, double real_offline_time, double real_online_time)
{
	mpc_resource res = {};
	res.load(offline_mani, online_mani, real_offline_time, real_online_time);
	add_test_log(res);
}
