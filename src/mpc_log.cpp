#include "mpc_log.h"

mpc_resource mpc_resource::operator+(const mpc_resource& other) const {
	mpc_resource res = {};
	res.real_offline_time = real_offline_time + other.real_offline_time;
	res.real_online_time = real_online_time + other.real_online_time;
	res.cnt_rand = cnt_rand + other.cnt_rand;
	res.cnt_rand_double = cnt_rand_double + other.cnt_rand_double;
	res.cnt_rand_bit = cnt_rand_bit + other.cnt_rand_bit;
	res.cnt_rand_inv = cnt_rand_inv + other.cnt_rand_inv;

	res.offline_cnt_comm = offline_cnt_comm + other.offline_cnt_comm;
	res.online_cnt_comm = online_cnt_comm + other.online_cnt_comm;
	res.offline_cnt_round = offline_cnt_round + other.offline_cnt_round;
	res.online_cnt_round = online_cnt_round + other.online_cnt_round;
	return res;
}

mpc_resource mpc_resource::operator/(int num) const {
	mpc_resource res = {};
	res.real_offline_time = real_offline_time / num;
	res.real_online_time = real_online_time / num;
	res.cnt_rand = cnt_rand / num;
	res.cnt_rand_double = cnt_rand_double / num;
	res.cnt_rand_bit = cnt_rand_bit / num;
	res.cnt_rand_inv = cnt_rand_inv / num;

	res.offline_cnt_comm = offline_cnt_comm / num;
	res.online_cnt_comm = online_cnt_comm / num;
	res.offline_cnt_round = offline_cnt_round / num;
	res.online_cnt_round = online_cnt_round / num;
	return res;
}

std::vector<size_t> mpc_resource::to_vector() const {
	return std::vector<size_t> {
		cnt_rand, cnt_rand_double, cnt_rand_bit, cnt_rand_inv, offline_cnt_comm, online_cnt_comm, offline_cnt_round, online_cnt_round
	};
}

double mpc_resource::simulate_offline(double net_trans_rate, double net_delay) const {
	return offline_cnt_comm / net_trans_rate + net_delay * offline_cnt_round + real_offline_time;
}

double mpc_resource::simulate_online(double net_trans_rate, double net_delay) const {
	return online_cnt_comm / net_trans_rate + net_delay * online_cnt_round + real_online_time;
}


void mpc_protocol_log::save_all(std::ofstream& os) const {
// #define PRINT_MANI(name)\
// 	do { os << "\t" << std::setw(15) << #name << " : " << std::setw(10) << res_log[0].##name;\
// 	for (int _(1); _ < res_log.size(); ++_) os << " + " << std::setw(10) << res_log[_].##name;\
// 	os << std::endl; } while (0)



	os << "Manifest of " << name << " {" << std::endl;
	{
		// PRINT_MANI(cnt_rand);
		// PRINT_MANI(cnt_rand_double);
		// PRINT_MANI(cnt_rand_bit);
		// PRINT_MANI(cnt_rand_edabit);
		// PRINT_MANI(cnt_rand_inv);
		// PRINT_MANI(offline_cnt_comm);
		// PRINT_MANI(online_cnt_comm);
		// PRINT_MANI(offline_cnt_round);
		// PRINT_MANI(online_cnt_round);
	}
	os << "}" << std::endl;



#undef PRINT_MANI
}



mpc_protocol_log::mpc_protocol_log(const std::string& name)
	: name(name) {
}

void mpc_protocol_log::add_log(const mpc_resource& log) {
	res_log.push_back(log);
}

mpc_resource mpc_protocol_log::average_res() const {
	mpc_resource res = {};
	for (auto& r : res_log) {
		res = res + r;
	}
	return res / res_log.size();
}

mpc_log::mpc_log(int _num_party, int _num_elements, int _len_vec, int _base, double _net_trans_rate, double _net_delay, std::string save_path)
	: num_party(_num_party), num_elements(_num_elements), len_vec(_len_vec), base(_base),
	  net_trans_rate(_net_trans_rate), net_delay(_net_delay), path(save_path) {
	
	
	;


}

/*
* Hopefully this name is not too long...
*/
std::string mpc_log::file_name() const {
	std::string name = 
		path +
		std::string("_party=") + std::to_string(num_party)
		+ "_num=" + std::to_string(num_elements)
		+ "_len=" + std::to_string(len_vec)
		+ "_base=" + std::to_string(base)
		+ "_trans=" + std::to_string(net_trans_rate)
		+ "_delay=" + std::to_string(net_delay);
	return name;
}

void mpc_log::new_test(const std::string& name) {
	prot_logs.push_back(mpc_protocol_log(name));
}

void mpc_log::add_test_log(const mpc_resource& res) {
	prot_logs.back().add_log(res);
}

void mpc_log::log_msg(const std::string& s) {
	message.push_back(s);
}

void mpc_log::save() {
	std::string fname = file_name();
	
	// Save all running logs.
	{
		std::ofstream ofs(fname + ".log");
		if (!ofs.is_open()) {
			std::cerr << "Failed to open file " << fname + ".log" << std::endl;
			return;
		}
		for (auto& prot : prot_logs) {
			prot.save_all(ofs);
		}
		for (const std::string& s : message) {
			ofs << s << "\n";
		}
		message.clear();
		ofs.close();
	}
	// Save all average consumptions.
	{
		std::ofstream ofs(fname + ".csv");
		if (!ofs.is_open()) {
			std::cerr << "Failed to open file " << fname + ".csv" << std::endl;
			return;
		}
		ofs << "name, offline time, online time, offline time (fixed), online time (fixed), "
				"cnt_rand, cnt_rand_double, cnt_rand_bit, cnt_rand_inv, offline_cnt_comm, "
				"online_cnt_comm, offline_cnt_round, online_cnt_round\n";
		for (auto& prot : prot_logs) {
			mpc_resource res = prot.average_res();
			ofs << prot.name << ", " << res.real_offline_time << ", " << res.real_online_time << ", "
				<< res.simulate_offline(net_trans_rate, net_delay) << ", " << res.simulate_online(net_trans_rate, net_delay);
			for (size_t r : res.to_vector()) {
				ofs << ", " << r;
			}
			ofs << "\n";
		}
		ofs.close();
	}
}

bool mpc_log::log_exist() const {
	std::ifstream f(file_name() + ".log");
	return f.good();
}
