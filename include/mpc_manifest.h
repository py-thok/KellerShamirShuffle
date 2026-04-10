#pragma once

#include <map>
#include <vector>

// #include "mpc_communicator.h"
#include "mpc_global.h"
#include "iterator_selvec.h"

/*
 * Descriptor for perm_mat resource (permutation matrix precomputed in offline phase).
 * Used by manifest to record required perm_mat resources for MPC preparation.
 */
struct perm_mat_descriptor {
	int permuter;
	std::vector<int> perm;
	int sz;
	int batch_size;
	int len = 1;  // vector length for cnt_rand_double (permute_row_online reduce)
};

/*
 * Descriptor for Keller shuffle (batch_size=1 fixed).
 */
struct keller_shuffle_descriptor {
	int sz;
	int len = 1;
	std::vector<int> participants;
};

/*
 * Descriptor for the semi-honest linear-online shuffle built on Keller permutations.
 */
struct keller_based_shuffle_descriptor {
	int sz;
	int len = 1;
};

/*
 * Descriptor for RPM shuffle (q=16 iterations, sqrt(m) segment permutations + transpose).
 */
struct rpm_shuffle_descriptor {
	int sz;
	int len = 1;  // vector length for cnt_rand_double (online reduce)
};

/*
* The list of all MPC resources.
* When MPC protocol is run with parameter manifest != nullptr,
*	it computes all resources required without actually executing.
*
* Principle of updating cnt_rand_xxx entries in manifest:
*	1. Only in function prepare_rand_xxx, the entry cnt_rand_xxx should will be updated.
*	2. In functions which explicitly use-and-erase rand resources, you shall call prepare_rand_xxx to update it implicitly.
*		This is due to that, random resource may reply on each other.
*	3. Otherwise, you should not modify cnt_rand_xxx explicitly, but leave it to your callings.
*
* Principle of updating cnt_round entries in manifest:
*	1. prepare_rand_xxx will not update cnt_round, so their round complexity is not counted in.
*		EXCEPT when mani==nullptr, mpc_comm::runtime_mani.cnt_round will be updated.
*	2. When you need to execute sub-routine parallelly, use macro DECLARE_MANIFEST, DO_PARALLEL_MANI,
*		STAGE_PARALLEL_MANI and END_PARALLEL_MANI
*	3. When a function does not need to send message explicitly, you should not modify cnt_round explicitly.
*		Rather, you should leave it to your callings.
*
*/
template <typename mpc_int>
class mpc_comm;
template <typename mpc_int>
class mpc_manifest {
public:
	mpc_manifest() = default;

	mpc_manifest<mpc_int> operator+(const mpc_manifest<mpc_int>& other) const {
		mpc_manifest<mpc_int> ret = other;
		ret.sum_up(*this);
		return ret;
	}
	mpc_manifest<mpc_int>& operator+=(const mpc_manifest<mpc_int>& other) {
		sum_up(other);
		return *this;
	}

	mpc_manifest<mpc_int> operator/(int i) const {
		mpc_manifest<mpc_int> ret = *this;
		//ret.cnt_buffer;
		ret.cnt_round /= i;

		ret.cnt_comm /= i;
		ret.cnt_rand /= i;
		ret.cnt_rand_double /= i;
		ret.cnt_rand_bit /= i;
		ret.cnt_rand_sum /= i;
		ret.cnt_rand_inv /= i;
		for (auto& p : ret.cnt_rand_digit)
			p.second /= i;
		for (int i(1); i <= MAXLEN_SELVEC; ++i)
			ret.cnt_rand_selvec[i] /= i;
		return ret;
	}

	mpc_manifest<mpc_int>& operator/=(int i) {
		return *this = *this / i;
	}


	template <class Archive>
	void serialize(Archive& ar, const unsigned int version) {
		ar& cnt_buffer;
		ar& cnt_comm;
		ar& cnt_rand;
		ar& cnt_rand_bit;
		ar& cnt_rand_double;
		ar& cnt_rand_inv;
		for (int i(0); i != MAXLEN_SELVEC; ++i)
			ar& cnt_rand_selvec[i];
		ar& cnt_rand_sum;
		ar& cnt_round;
	}

	size_t cnt_rand;
	size_t cnt_rand_double;
	size_t cnt_rand_bit;
	size_t cnt_rand_sum;
	size_t cnt_rand_inv;
	std::map<int, size_t> cnt_rand_digit;
	mpc_comm<mpc_int>::manifest_ransel cnt_rand_selvec;

	/* Descriptors for perm_mat resources; instantiated during prepare(). */
	std::vector<perm_mat_descriptor> perm_mat_descriptors;

	/* Descriptors for Keller shuffle resources (batch_size=1). */
	std::vector<keller_shuffle_descriptor> keller_shuffle_descriptors;

	/* Descriptors for Keller-based semi-honest linear shuffle resources. */
	std::vector<keller_based_shuffle_descriptor> keller_based_shuffle_descriptors;

	/* Descriptors for RPM shuffle resources (q=16 iterations). */
	std::vector<rpm_shuffle_descriptor> rpm_shuffle_descriptors;

	/*
	* (Over-)Estimated actually memory consumption used by buffer.
	* (which should be dominating, dispite the one used by rand_xxx)
	* May be strictly higher or lower than actually use.
	*	Possibly higher : std::vector capacity will not be counted in.
	*	Possibly lower  : The rand_xxx may decrease instead of always accumulating.
	* Also, it records ONLY the buffer used by explicitly written operations;
	*	i.e. preprocess like prepare_rand will not be counted in.
	* To count in necessary pre-processing, call compute_buffer
	*/
	size_t cnt_buffer;
	/*
	* Estimated communication overhead, in Bytes.
	* Counts in only data SENT by THIS party.
	*/
	size_t cnt_comm;
	/* Estimated communication round.E.g.share costs one, recon costs two. */
	size_t cnt_round;

	void parallel(const mpc_manifest& mani);
	void sum_up(const mpc_manifest& mani);
	void compute_buffer(int n);
	double simulate(double net_trans_rate, double net_delay) const; // measure: s and B/s
};

// Add up all resouces, take maximum of cnt_round.
template <typename mpc_int>
void mpc_manifest<mpc_int>::parallel(const mpc_manifest& mani) {
	cnt_buffer = std::max(cnt_buffer, mani.cnt_buffer);
	cnt_round = std::max(cnt_round, mani.cnt_round);

	cnt_comm += mani.cnt_comm;
	cnt_rand += mani.cnt_rand;
	cnt_rand_double += mani.cnt_rand_double;
	cnt_rand_bit += mani.cnt_rand_bit;
	cnt_rand_sum += mani.cnt_rand_sum;
	cnt_rand_inv += mani.cnt_rand_inv;
	for (int i(1); i <= MAXLEN_SELVEC; ++i)
		cnt_rand_selvec[i] += mani.cnt_rand_selvec[i];
	for (const auto& d : mani.perm_mat_descriptors)
		perm_mat_descriptors.push_back(d);
	for (const auto& d : mani.keller_shuffle_descriptors)
		keller_shuffle_descriptors.push_back(d);
	for (const auto& d : mani.keller_based_shuffle_descriptors)
		keller_based_shuffle_descriptors.push_back(d);
	for (const auto& d : mani.rpm_shuffle_descriptors)
		rpm_shuffle_descriptors.push_back(d);
}

template <typename mpc_int>
void mpc_manifest<mpc_int>::sum_up(const mpc_manifest& mani) {
	cnt_buffer = std::max(cnt_buffer, mani.cnt_buffer);
	cnt_round += mani.cnt_round;

	cnt_comm += mani.cnt_comm;
	cnt_rand += mani.cnt_rand;
	cnt_rand_double += mani.cnt_rand_double;
	cnt_rand_bit += mani.cnt_rand_bit;
	cnt_rand_sum += mani.cnt_rand_sum;
	cnt_rand_inv += mani.cnt_rand_inv;
	for (int i(1); i <= MAXLEN_SELVEC; ++i)
		cnt_rand_selvec[i] += mani.cnt_rand_selvec[i];
	for (const auto& d : mani.perm_mat_descriptors)
		perm_mat_descriptors.push_back(d);
	for (const auto& d : mani.keller_shuffle_descriptors)
		keller_shuffle_descriptors.push_back(d);
	for (const auto& d : mani.keller_based_shuffle_descriptors)
		keller_based_shuffle_descriptors.push_back(d);
	for (const auto& d : mani.rpm_shuffle_descriptors)
		rpm_shuffle_descriptors.push_back(d);
}

template <typename mpc_int>
void mpc_manifest<mpc_int>::compute_buffer(int n) {
	size_t max_sz(0);
	for (int i(1); i <= MAXLEN_SELVEC; ++i) {
		if (cnt_rand_selvec[i] > max_sz) {
			max_sz = cnt_rand_selvec[i] * iterator_selvec(0, i).size();
		}
	}
	max_sz = std::max({ max_sz, cnt_rand, cnt_rand_bit, cnt_rand_sum, 2 * cnt_rand_double });
	cnt_buffer = n * max_sz * sizeof(mpc_int);
}

template<typename mpc_int>
inline double mpc_manifest<mpc_int>::simulate(double net_trans_rate, double net_delay) const {
	return cnt_comm / net_trans_rate + net_delay * cnt_round;
}

template <typename mpc_int>
std::ostream& operator<<(std::ostream& os, const mpc_manifest<mpc_int>& mani) {
	os << "Manifest " << &mani << " {" << std::endl;
	{
		os << "\tcnt_rand" << "\t" << mani.cnt_rand << std::endl;
		os << "\tcnt_rand_double" << "\t" << mani.cnt_rand_double << std::endl;
		os << "\tcnt_rand_bit" << "\t" << mani.cnt_rand_bit << std::endl;
		os << "\tcnt_rand_inv" << "\t" << mani.cnt_rand_inv << std::endl;
		bool empty = true;
		for (int i(1); i <= MAXLEN_SELVEC; ++i) {
			if (mani.cnt_rand_selvec[i]) {
				os << "\tcnt_rand_selvec[" << i << "]\t: " <<
					mani.cnt_rand_selvec[i] <<
					std::endl;
				empty = false;
			}
		}
		if (empty) {
			os << "\tcnt_rand_selvec = {0}" << std::endl;
		}
		os << "\tcnt_buffer" << "\t" << mani.cnt_buffer << std::endl;
		os << "\tcnt_comm" << "\t" << mani.cnt_comm << std::endl;
		os << "\tcnt_round" << "\t" << mani.cnt_round << std::endl;
	}
	os << "}" << std::endl;
	return os;
}

template <typename mpc_int>
std::ostream& operator<<(std::ostream& os, const std::vector<mpc_manifest<mpc_int>>& mani) {
	os << "Manifest " << &mani << " {" << std::endl;
#define PRINT_MANI(name)
	// do { os << "\t" << std::setw(15) << #name << " : " << std::setw(10) << mani[0].##name;\
	// for (int _(1); _ < mani.size(); ++_) os << " + " << std::setw(10) << mani[_].##name;\
	// os << std::endl; } while (0)
	{
		PRINT_MANI(cnt_rand);
		PRINT_MANI(cnt_rand_double);
		PRINT_MANI(cnt_rand_bit);
		PRINT_MANI(cnt_rand_inv);
		PRINT_MANI(cnt_buffer);
		PRINT_MANI(cnt_comm);
		PRINT_MANI(cnt_round);

		bool all_empty = true;
		for (int i(1); i <= MAXLEN_SELVEC; ++i) {
			bool empty = true;
			for (int j(0); j != mani.size(); ++j) {
				if (mani[j].cnt_rand_selvec[i]) {
					empty = false;
					all_empty = false;
					break;
				}
			}
			if (!empty)
				PRINT_MANI(cnt_rand_selvec[i]);
		}
		if (all_empty) std::cout << "\tcnt_rand_selvec = {}" << std::endl;
	}
	os << "}" << std::endl;
#undef PRINT_MANI
	return os;
}
