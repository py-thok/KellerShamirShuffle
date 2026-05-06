#pragma once
#include <random>
#include <map>
#include <algorithm>
#include <iomanip>
#include <stdexcept>
#include <string>

#include <boost/mpi.hpp>

#include "vectors.h"
#include "Benes_network.h"
#include "security_model.h"

template<typename mpc_int> class mpc_manifest;
template<typename mpc_int> class mpc_comm;

template<typename mpc_int>
std::ostream& operator<<(std::ostream& os, const mpc_comm<mpc_int>& com);

template <typename mpc_int>
class mpc_comm {
public:
	friend class mpc_manifest<mpc_int>;
	friend void test_mpc_comm(int argc, char* argv[]);
	friend std::ostream& operator<<<mpc_int>(std::ostream& os, const mpc_comm& com);
	mpc_comm(mpi::environment& _env, mpi::communicator& _world,
		security_model _security = security_model::semi_honest);

	const int n; // number of party
	const int thres, mul_thres;
	const int me;
	// rank of this process
	mpi::environment& env;
	mpi::communicator& world;
	shamir_secret_share<mpc_int> sss, sss2;
	std::mt19937 eng;


	// This method updates ONLY cnt_comm.
	void send(int who, int tag, mpc_int val, mpc_manifest<mpc_int>* mani = nullptr);
	void recv(int who, int tag, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void send(int who, int tag, mpc_int* val, size_t n, mpc_manifest<mpc_int>* mani = nullptr);
	void recv(int who, int tag, mpc_int* val, size_t n, mpc_manifest<mpc_int>* mani = nullptr);
	void send(int who, int tag, int* val, size_t n, mpc_manifest<mpc_int>* mani = nullptr);
	void recv(int who, int tag, int* val, size_t n, mpc_manifest<mpc_int>* mani = nullptr);
	void send(int who, int tag, unsigned char* val, size_t n, mpc_manifest<mpc_int>* mani = nullptr);
	void recv(int who, int tag, unsigned char* val, size_t n, mpc_manifest<mpc_int>* mani = nullptr);
	void isend(std::vector<mpi::request>& req, int who, int tag, mpc_int val, mpc_manifest<mpc_int>* mani = nullptr);
	void isend(std::vector<mpi::request>& req, int who, int tag, mpc_int* val, size_t n, mpc_manifest<mpc_int>* mani = nullptr);
	void broadcast(mpc_int& val, int root, mpc_manifest<mpc_int>* mani = nullptr);
	void broadcast(mpc_int* val, size_t sz, int root, mpc_manifest<mpc_int>* mani = nullptr);


	/*
	* val should be in plaintext
	* For sharer, val will be replaced by its own share.
	* When std::vector is passed in, it should be considered as an array.
	*/
	void share(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void share(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void share(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void additive_share(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void additive_share(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void additive_share(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	/*
	* val should be in cyphertext.
	*/
	void recon(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon(const std::vector<int>& who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon(vectors<mpc_int>& vec, mpc_manifest<mpc_int>* mani = nullptr);
	void recon2(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon2(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon2(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	void recon_for(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_for(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	void additive_recon(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void additive_recon(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void additive_recon_for(int forwho, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	/*
	* Conversion between Shamir's secret sharing and additive secret sharing.
	*/
	void to_additive(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void to_additive(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void to_shamir(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void to_shamir(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	void to_additive(const std::vector<int>& T, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void to_shamir(const std::vector<int>& T, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	void reduce(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	/*
	* Safe to let res = v1 or res = v2.
	*/
	mpc_int mul(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani = nullptr);
	void mul(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	mpc_int mul_pub(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani = nullptr);
	void mul_pub(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	/*
	* Return the inverse of elements.
	*/
	mpc_int inv(const mpc_int& v, mpc_manifest<mpc_int>* mani = nullptr);
	void inv(const mpc_int v[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	vectors<mpc_int> demux(vectors<mpc_int> bits, mpc_manifest<mpc_int>* mani = nullptr);

	vectors<mpc_int> select(int len, mpc_int ind, mpc_manifest<mpc_int>* mani = nullptr);
	vectors<mpc_int> select(int len, const mpc_int ind[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	std::vector<mpc_int> inner_prod(const std::vector<mpc_int*>& v1, const std::vector<mpc_int*>& v2,
		int len, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	/*
	* prepare_xxx functions are incremental: it append new random values back to old ones.
	* So rand/rand_double/rand_bit/rand_sum should be used from back to head, and poped out in time.
	*/
	void prepare_rand(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand(int who, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_double(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_bit(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_sum(size_t sz, int lambda, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_inv(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_selvec(size_t sz, int len, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_digit(size_t sz, int base, mpc_manifest<mpc_int>* mani = nullptr);

	mpc_int fetch_rand(mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
	std::vector<mpc_int> fetch_rand_double(mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_double(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_sum(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_inv(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_inv(size_t sz, mpc_int* r1, mpc_int* r2, mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_bit(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_selvec(size_t sz, int len, mpc_int* res, mpc_int* ind, mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_digit(size_t sz, int base, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);

	void clear_run_mani();
	void clear_resource();
	security_model security() const { return security_; }
	bool is_malicious() const { return security_ == security_model::malicious; }

	// prepare all rand_xxx according to mani
	void prepare(mpc_manifest<mpc_int> mani, bool output = false, bool incremental = true);

	// For testing: remaining rand resource counts (after prepare/online)
	struct RandResourceCounts {
		size_t rand_size = 0;
		size_t rand_double_pairs = 0;  // each pair = 2 mpc_int for Beaver triple
		size_t rand_bit_size = 0;
		size_t rand_sum_size = 0;
		size_t rand_inv_pairs = 0;
	};
	RandResourceCounts get_rand_resource_counts() const;

	mpc_int peek(const mpc_int& val);
	std::vector<mpc_int> peek(const mpc_int val[], size_t sz);
	vectors<mpc_int> peek(const vectors<mpc_int> v);
	void peek(const std::string& name, mpc_int val);
	void peek(const std::string& name, const mpc_int* beg, const mpc_int* end);
	void peek(const std::string& name, const vectors<mpc_int>& v);
	void peek(const std::string& name, const std::vector<mpc_int>& v);

	

	/* manifest_ransel is a manifest of how many random selection vectors are required
	*  manifest_ransel[i] is the 2^i-length random selection vector needed
	*  manifest_ransel[0] shall not be used.
	*/
	typedef std::array<size_t, MAXLEN_SELVEC + 1> manifest_ransel;

	mpc_manifest<mpc_int> *runtime_mani;
	mpc_manifest<mpc_int> *backup_mani;

protected:
	security_model security_;
	[[noreturn]] void throw_malicious_unimplemented(const char* primitive) const;

	void share_semi_honest(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void share_semi_honest(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void share_semi_honest(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_semi_honest(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_semi_honest(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_semi_honest(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_semi_honest(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_semi_honest(const std::vector<int>& who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_semi_honest(vectors<mpc_int>& vec, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_for_semi_honest(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_for_semi_honest(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	mpc_int mul_semi_honest(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani = nullptr);
	void mul_semi_honest(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void reduce_semi_honest(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void share_malicious(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void share_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void share_malicious(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_malicious(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_malicious(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_malicious(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_malicious(vectors<mpc_int>& vec, mpc_manifest<mpc_int>* mani = nullptr);
	void recon2_malicious(mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon2_malicious(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon2_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon2_malicious(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_for_malicious(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void recon_for_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void reduce_malicious(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	mpc_int mul_malicious(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani = nullptr);
	void mul_malicious(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void verify_rand_double_malicious(const mpc_int pairs[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	bool reconstruct_checked(const std::vector<int>& share_ids,
		const std::vector<mpc_int*>& shares, mpc_int res[], size_t sz) const;
	bool reconstruct_checked(const std::vector<int>& share_ids,
		const std::vector<mpc_int*>& shares, mpc_int res[], size_t sz,
		int degree, const shamir_secret_share<mpc_int>& sharing) const;

	// As the name suggests, it will never shrink the size of buf.
	void expand_buffer(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	// Return a manifest of how many random selection vectors should be generated
	manifest_ransel count_rand_selvec(size_t sz, int len, mpc_manifest<mpc_int>* mani = nullptr);

	std::vector<std::vector<mpc_int>> buf;

	/*
	* Dependency :
	* rand <- rand_bit
	* rand <- rand_bit <- rand_selvec
	*/

	std::vector<mpc_int> rand;
	std::vector<mpc_int> rand_double;
	std::vector<mpc_int> rand_bit;
	std::vector<mpc_int> rand_sum;
	std::vector<mpc_int> rand_inv; // inverse random pair ([a], [a^{-1}])

	std::vector<mpc_int> rand_selvec[MAXLEN_SELVEC + 1]; // See comments for class iterator_selvec

	std::map<int, std::vector<mpc_int>> rand_digit;

	


	int who_com; // the party responsible to carry computation payload.
};

#include "mpc_manifest.h"
#include "shuffle_menu.h"
