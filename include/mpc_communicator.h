#pragma once
#include <array>
#include <random>
#include <map>
#include <algorithm>
#include <iomanip>
#include <stdexcept>
#include <string>

#include <openssl/evp.h>
#include <openssl/sha.h>
#include <boost/mpi.hpp>
#include "authenticated_broadcast.h"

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

	virtual ~mpc_comm() = default;

	const int n; // number of party
	const int thres, mul_thres;
	const int me;
	// rank of this process
	mpi::environment& env;
	mpi::communicator& world;
	shamir_secret_share<mpc_int> sss, sss2;
	std::mt19937 eng;
	private_random_engine private_rng;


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
	std::vector<mpc_int> broadcast_fields(const mpc_int* local, const std::vector<int>& counts,
		mpc_manifest<mpc_int>* mani = nullptr);
	mpc_int public_challenge(mpc_manifest<mpc_int>* mani = nullptr);
	std::vector<mpc_int> public_challenges(size_t count, mpc_manifest<mpc_int>* mani = nullptr);

	// Verify all queued DN07 multiplications (GSZ20/BGIN19 inner-product folding +
	// LN17 single-triple sacrifice) and certify any pending DN07 transcript.
	void flush_malicious_verifications();

	// Batched Lindell-Nof / GSZ20 degree-t VSS consistency check over `batches`
	// independent dealer batches, each with `per_batch_count` shares and 1 mask share.
	void verify_batch_shares_malicious(const std::vector<const mpc_int*>& batch_shares,
		const std::vector<mpc_int>& batch_masks, size_t per_batch_count,
		const char* err_msg = "malicious share: inconsistent dealer shares",
		mpc_manifest<mpc_int>* mani = nullptr);

	// Fast degree-t sharing of a secret `val` into `out[0..n-1]` using precomputed
	// Lagrange extrapolation (nodes 0..t -> t+1..n) with private_rng.
	void share_secret_fast_t(const mpc_int& secret, mpc_int* out_shares);


	/*
	* val should be in plaintext
	* For sharer, val will be replaced by its own share.
	* When std::vector is passed in, it should be considered as an array.
	*/
	void share(int who, mpc_int& val, mpc_manifest<mpc_int>* mani = nullptr);
	void share(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void share(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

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
	// Open one block per recipient, starting at first_receiver, in rank order.
	std::vector<mpc_int> recon_for_each_malicious(int first_receiver,
		std::span<const mpc_int> shares, size_t block_size);

	void reduce(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	/*
	* Safe to let res = v1 or res = v2.
	*/
	mpc_int mul(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani = nullptr);
	void mul(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	mpc_int mul_pub(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani = nullptr);
	void mul_pub(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);

	vectors<mpc_int> demux(vectors<mpc_int> bits, mpc_manifest<mpc_int>* mani = nullptr);

	/*
	* prepare_xxx functions are incremental: it append new random values back to old ones.
	* So rand/rand_double/rand_bit should be used from back to head, and poped out in time.
	*/
	void prepare_rand(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand(int who, size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_double(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_bit(size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
	void prepare_rand_digit(size_t sz, int base, mpc_manifest<mpc_int>* mani = nullptr);

	mpc_int fetch_rand(mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
	std::vector<mpc_int> fetch_rand_double(mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_double(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
	void fetch_rand_bit(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani = nullptr);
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
	};
	RandResourceCounts get_rand_resource_counts() const;

	mpc_int peek(const mpc_int& val);
	std::vector<mpc_int> peek(const mpc_int val[], size_t sz);
	vectors<mpc_int> peek(const vectors<mpc_int> v);
	void peek(const std::string& name, mpc_int val);
	void peek(const std::string& name, const mpc_int* beg, const mpc_int* end);
	void peek(const std::string& name, const vectors<mpc_int>& v);
	void peek(const std::string& name, const std::vector<mpc_int>& v);

	

	mpc_manifest<mpc_int> *runtime_mani;
	mpc_manifest<mpc_int> *backup_mani;

protected:
	security_model security_;
	std::unique_ptr<authenticated_broadcast> authenticated;
	mpc_int degree_two_t_zero(const mpc_int* independent_polynomials) const;
	void agree_or_throw(bool ok, const char* message, mpc_manifest<mpc_int>* mani = nullptr);
	void joint_random_shares(mpc_int* out, size_t count, mpc_manifest<mpc_int>* mani);
	void open_public_checked(mpc_int* val, size_t sz, int degree,
		const shamir_secret_share<mpc_int>& sharing, mpc_manifest<mpc_int>* mani);
	void open_public_checked_raw(mpc_int* val, size_t sz, int degree,
		const shamir_secret_share<mpc_int>& sharing, mpc_manifest<mpc_int>* mani);
	[[noreturn]] void throw_malicious_unimplemented(const char* primitive) const;

	// DN07 Vandermonde + Batched VSS + GSZ20/BGIN19 malicious backend internals.
	int dn_extract_g_ = 0; // g = n - thres
	std::vector<std::vector<mpc_int>> vandermonde_;       // [g][n]
	std::vector<std::vector<mpc_int>> extrap_t_;          // [n - thres][thres + 1]
	std::vector<std::vector<mpc_int>> extrap_2t_;         // [n - mul_thres][mul_thres + 1]
	std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> dn_hash_ctx_{nullptr, EVP_MD_CTX_free};
	bool dn_transcript_dirty_ = false;
	bool verifying_muls_ = false;
	std::vector<mpc_int> pending_mul_x_;
	std::vector<mpc_int> pending_mul_y_;
	std::vector<mpc_int> pending_mul_z_;

	void init_dn07_tables();
	void dn_transcript_reset();
	void dn_transcript_update_bytes(const unsigned char* data, size_t len);
	void dn_transcript_update_fields(const mpc_int* data, size_t count);
	void dn_transcript_certify(bool local_ok = true, mpc_manifest<mpc_int>* mani = nullptr);

	std::vector<mpc_int> public_challenges_raw(size_t count, mpc_manifest<mpc_int>* mani = nullptr);
	void generate_random_shares_dn07(mpc_int* out, size_t count, bool verify_vss,
		mpc_manifest<mpc_int>* mani = nullptr);
	void generate_double_shares_dn07(mpc_int* out_pairs, size_t count, bool verify_vss,
		mpc_manifest<mpc_int>* mani = nullptr);
	void dn_reduce_raw(mpc_int* val, const mpc_int* rand_dou_pairs, size_t sz,
		mpc_manifest<mpc_int>* mani = nullptr);
	void share_secret_fast_2t(const mpc_int& secret, mpc_int* out_shares);
	mpc_int combine_multilinear_chunked(const std::vector<mpc_int>& theta,
		const mpc_int* data, size_t count, size_t stride, const mpc_int& mask) const;
	void verify_batch_shares_raw(const std::vector<const mpc_int*>& batch_shares,
		const std::vector<mpc_int>& batch_masks, size_t per_batch_count,
		size_t stride, const char* err_msg, mpc_manifest<mpc_int>* mani = nullptr);
	void exchange_all_to_all_fields(const mpc_int* local, size_t count,
		std::vector<mpc_int>& all_out, mpc_manifest<mpc_int>* mani = nullptr);

	// Test hooks (no-op in production; overridden only in ExposedMpcComm tests).
	virtual void test_hook_after_dn_reduce(mpc_int* /*res*/, size_t /*sz*/) {}
	virtual void test_hook_corrupt_dn_king_broadcast(int /*peer*/, mpc_int* /*slice*/, size_t /*len*/) {}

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
	void recon_malicious(const std::vector<int>& who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani = nullptr);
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

	std::vector<std::vector<mpc_int>> buf;

	/*
	* Dependency :
	* rand <- rand_bit
	*/

	std::vector<mpc_int> rand;
	std::vector<mpc_int> rand_double;
	std::vector<mpc_int> rand_bit;

	std::map<int, std::vector<mpc_int>> rand_digit;

	


	int who_com; // the party responsible to carry computation payload.
};

#include "mpc_manifest.h"
#include "shuffle_menu.h"
