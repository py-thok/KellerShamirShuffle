#pragma once
#include <limits>
#include "timer.h"
#include "mpc_communicator.h"
#include "iterator_double.h"
#include "vectors.h"
#include "my_permute.h"
#include "keller_shuffle.h"
#include "keller_based_shuffle.h"

#include "math_gadget.h"

namespace mpc_comm_detail {
	inline std::vector<int> cyclic_share_ids(int start, int count, int n) {
		std::vector<int> who;
		who.reserve(count);
		for (int i = 0; i != count; ++i) {
			who.push_back(((start + i) % n) + 1);
		}
		return who;
	}

}

template<typename mpc_int>
[[noreturn]] void mpc_comm<mpc_int>::throw_malicious_unimplemented(
	const char* primitive) const
{
	throw std::logic_error(std::string("malicious primitive is not implemented: ") + primitive);
}

template<typename mpc_int>
bool mpc_comm<mpc_int>::reconstruct_checked(const std::vector<int>& share_ids,
	const std::vector<mpc_int*>& shares, mpc_int res[], size_t sz) const
{
	return reconstruct_checked(share_ids, shares, res, sz, thres, sss);
}

template<typename mpc_int>
bool mpc_comm<mpc_int>::reconstruct_checked(const std::vector<int>& share_ids,
	const std::vector<mpc_int*>& shares, mpc_int res[], size_t sz,
	int degree, const shamir_secret_share<mpc_int>& sharing) const
{
	if (share_ids.size() != shares.size() ||
		share_ids.size() < static_cast<size_t>(degree + 1)) {
		return false;
	}
	std::vector<int> basis_ids(share_ids.begin(), share_ids.begin() + degree + 1);
	std::vector<mpc_int*> basis_shares(shares.begin(), shares.begin() + degree + 1);
	sharing.reconstruct(basis_ids, basis_shares, res, static_cast<int>(sz));

	std::vector<mpc_int> expected(sz);
	for (size_t idx = degree + 1; idx != share_ids.size(); ++idx) {
		std::fill(expected.begin(), expected.end(), mpc_int(0));
		for (int basis = 0; basis <= degree; ++basis) {
			mpc_int coeff = 1;
			for (int other = 0; other <= degree; ++other) {
				if (basis == other) continue;
				coeff *= (mpc_int(share_ids[idx]) - mpc_int(basis_ids[other])) /
					(mpc_int(basis_ids[basis]) - mpc_int(basis_ids[other]));
			}
			for (size_t j = 0; j != sz; ++j) {
				expected[j] += coeff * basis_shares[basis][j];
			}
		}
		for (size_t j = 0; j != sz; ++j) {
			if (expected[j] != shares[idx][j]) {
				return false;
			}
		}
	}
	return true;
}

template<typename mpc_int>
mpc_comm<mpc_int>::mpc_comm(mpi::environment& _env, mpi::communicator& _world,
	security_model _security)
	: env(_env), world(_world), buf(_world.size()), who_com(0), security_(_security),
	sss(_world.size(), MAX_THRES(_world.size())),
	sss2(_world.size(), 2 * MAX_THRES(_world.size())),
	n(_world.size()),
	thres(MAX_THRES(_world.size())),
	mul_thres(2 * MAX_THRES(_world.size())),
	me(_world.rank()),
	backup_mani(new mpc_manifest<mpc_int>(_security)),
	runtime_mani(new mpc_manifest<mpc_int>(_security))
{
	RECORD;
	if (is_malicious()) {
		if (n < 3) throw std::invalid_argument("malicious Shamir MPC requires at least three parties");
		authenticated = std::make_unique<authenticated_broadcast>(world, thres);
		init_dn07_tables();
	}
	else eng.seed(me);
	if (me != 0) {
		if (!DEBUG_MPC_COMM) {
			std::cout.setstate(std::ios_base::failbit);
			std::cerr.setstate(std::ios_base::failbit);
			fclose(stdout);
			fclose(stderr);
		}
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	if (is_malicious()) {
		share_malicious(who, val, mani);
		return;
	}
	share_semi_honest(who, val, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_semi_honest(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (mani) {
		mani->cnt_round += 1;
	} else {
		runtime_mani->cnt_round += 1;
	}
	if (who == me) {
		polynomial P = sss.share(val, eng);
		for (int i(0); i != n; ++i) {
			if (i != me) {
				send(i, 0, P(i + 1), mani);
			}
		}
		if (!mani) val = P(who + 1);
	} else {
		recv(who, 0, val, mani);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		share_malicious(who, val, sz, mani);
		return;
	}
	share_semi_honest(who, val, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_semi_honest(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_round += 1;
	} else {
		runtime_mani->cnt_round += 1;
	}
	if (who == me) {
		expand_buffer(sz, mani);
		for (size_t i(0); i != sz && !mani; ++i) {
			polynomial P = sss.share(val[i], eng);
			for (int j(0); j != n; ++j) {
				if (j == me) {
					val[i] = P(j + 1);
				} else {
					buf[j][i] = P(j + 1);
				}
			}
		}
		for (int i(0); i != n; ++i) {
			if (i == me) continue;
			send(i, 0, &buf[i][0], sz, mani);
		}
	} else {
		recv(who, 0, val, sz, mani);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		share_malicious(who, val, sz, mani);
		return;
	}
	share_semi_honest(who, val, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_semi_honest(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	share_semi_honest(who, &val[0], sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::init_dn07_tables()
{
	dn_extract_g_ = n - thres;
	vandermonde_.assign(dn_extract_g_, std::vector<mpc_int>(n));
	for (int c = 0; c < n; ++c) {
		const mpc_int x(c + 1);
		mpc_int p(1);
		for (int r = 0; r < dn_extract_g_; ++r) {
			vandermonde_[r][c] = p;
			p *= x;
		}
	}

	const int rem_t = n - thres;
	extrap_t_.assign(rem_t, std::vector<mpc_int>(thres + 1));
	for (int idx = 0; idx < rem_t; ++idx) {
		const mpc_int target(thres + 1 + idx);
		for (int u = 0; u <= thres; ++u) {
			mpc_int num(1), den(1);
			for (int v = 0; v <= thres; ++v) {
				if (u == v) continue;
				num *= target - mpc_int(v);
				den *= mpc_int(u) - mpc_int(v);
			}
			extrap_t_[idx][u] = num / den;
		}
	}

	const int rem_2t = n - mul_thres;
	extrap_2t_.assign(rem_2t, std::vector<mpc_int>(mul_thres + 1));
	for (int idx = 0; idx < rem_2t; ++idx) {
		const mpc_int target(mul_thres + 1 + idx);
		for (int u = 0; u <= mul_thres; ++u) {
			mpc_int num(1), den(1);
			for (int v = 0; v <= mul_thres; ++v) {
				if (u == v) continue;
				num *= target - mpc_int(v);
				den *= mpc_int(u) - mpc_int(v);
			}
			extrap_2t_[idx][u] = num / den;
		}
	}

	dn_hash_ctx_.reset(EVP_MD_CTX_new());
	if (!dn_hash_ctx_) throw std::runtime_error("failed to allocate SHA-256 context");
	dn_transcript_reset();
}

template<typename mpc_int>
void mpc_comm<mpc_int>::dn_transcript_reset()
{
	if (!dn_hash_ctx_) return;
	if (EVP_DigestInit_ex(dn_hash_ctx_.get(), EVP_sha256(), nullptr) != 1) {
		throw std::runtime_error("SHA-256 init failed");
	}
	dn_transcript_dirty_ = false;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::dn_transcript_update_bytes(const unsigned char* data, size_t len)
{
	if (!len) return;
	if (EVP_DigestUpdate(dn_hash_ctx_.get(), data, len) != 1) {
		throw std::runtime_error("SHA-256 update failed");
	}
	dn_transcript_dirty_ = true;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::dn_transcript_update_fields(const mpc_int* data, size_t count)
{
	if (!count) return;
	const size_t width = (mpc_int::bit_length() + 7) / 8;
	constexpr size_t CHUNK = 4096;
	std::vector<unsigned char> buf_bytes(std::min(count, CHUNK) * width);
	for (size_t pos = 0; pos < count; pos += CHUNK) {
		const size_t len = std::min(CHUNK, count - pos);
		for (size_t i = 0; i < len; ++i) {
			auto x = data[pos + i].val;
			for (size_t j = width; j > 0; --j) {
				buf_bytes[i * width + j - 1] = static_cast<unsigned char>(x & 255);
				x >>= 8;
			}
		}
		dn_transcript_update_bytes(buf_bytes.data(), len * width);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::dn_transcript_certify(bool local_ok, mpc_manifest<mpc_int>* mani)
{
	if (!is_malicious()) return;
	auto& counters = *(mani ? mani : runtime_mani);
	counters.cnt_round += 1 + thres + 1;
	if (mani) {
		counters.cnt_comm += static_cast<size_t>(n - 1) *
			(authenticated_broadcast::signature_size + thres + 1);
		return;
	}
	std::array<unsigned char, SHA256_DIGEST_LENGTH> digest{};
	unsigned int dlen = 0;
	if (EVP_DigestFinal_ex(dn_hash_ctx_.get(), digest.data(), &dlen) != 1 || dlen != digest.size()) {
		throw std::runtime_error("SHA-256 final failed");
	}
	dn_transcript_reset();
	if (!authenticated->certify(digest, local_ok, counters.cnt_comm)) {
		throw std::runtime_error("malicious DN07 transcript equivocation or verification failure");
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_secret_fast_t(const mpc_int& secret, mpc_int* out_shares)
{
	// Sample f(1)..f(t) uniformly and extrapolate f(t+1)..f(n) from (f(0)=secret, f(1)..f(t)).
	for (int p = 0; p < thres; ++p) {
		out_shares[p] = rand_uniform(mpc_int(), private_rng);
	}
	const int rem = n - thres;
	for (int idx = 0; idx < rem; ++idx) {
		const auto& row = extrap_t_[idx];
		mpc_int acc = row[0] * secret;
		for (int u = 1; u <= thres; ++u) {
			acc += row[u] * out_shares[u - 1];
		}
		out_shares[thres + idx] = acc;
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_secret_fast_2t(const mpc_int& secret, mpc_int* out_shares)
{
	// Sample f(1)..f(2t) uniformly and extrapolate f(2t+1)..f(n) from (f(0)=secret, f(1)..f(2t)).
	for (int p = 0; p < mul_thres; ++p) {
		out_shares[p] = rand_uniform(mpc_int(), private_rng);
	}
	const int rem = n - mul_thres;
	for (int idx = 0; idx < rem; ++idx) {
		const auto& row = extrap_2t_[idx];
		mpc_int acc = row[0] * secret;
		for (int u = 1; u <= mul_thres; ++u) {
			acc += row[u] * out_shares[u - 1];
		}
		out_shares[mul_thres + idx] = acc;
	}
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::combine_multilinear_chunked(const std::vector<mpc_int>& theta,
	const mpc_int* data, size_t count, size_t stride, const mpc_int& mask) const
{
	if (count == 0) return mask;
	const size_t lo_bits = std::min<size_t>(theta.size(), 16);
	const size_t lo_size = size_t(1) << lo_bits;
	std::vector<mpc_int> w_lo(lo_size);
	w_lo[0] = mpc_int(1);
	for (size_t b = 0; b < lo_bits; ++b) {
		const size_t step = size_t(1) << b;
		const mpc_int tb = theta[b];
		for (size_t i = 0; i < step; ++i) {
			w_lo[step + i] = w_lo[i] * tb;
		}
	}
	mpc_int acc = mask;
	size_t hi = 0;
	for (size_t base = 0; base <= count; base += lo_size, ++hi) {
		mpc_int w_hi(1);
		for (size_t tmp = hi, b = 0; tmp > 0; tmp >>= 1, ++b) {
			if (tmp & 1) w_hi *= theta[16 + b];
		}
		const size_t lo_start = (hi == 0) ? 1 : 0;
		const size_t lo_end = std::min(lo_size, count + 1 - base);
		mpc_int chunk_acc(0);
		for (size_t lo = lo_start; lo < lo_end; ++lo) {
			chunk_acc += w_lo[lo] * data[(base + lo - 1) * stride];
		}
		acc += (hi == 0) ? chunk_acc : (w_hi * chunk_acc);
	}
	return acc;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::exchange_all_to_all_fields(const mpc_int* local, size_t count,
	std::vector<mpc_int>& all_out, mpc_manifest<mpc_int>* mani)
{
	auto& counters = *(mani ? mani : runtime_mani);
	counters.cnt_round += 1;
	if (mani) {
		counters.cnt_comm += static_cast<size_t>(n - 1) * count * sizeof(mpc_int);
		return;
	}
	all_out.resize(static_cast<size_t>(n) * count);
	std::copy_n(local, count, all_out.data() + static_cast<size_t>(me) * count);
	std::vector<mpi::request> reqs;
	reqs.reserve(2 * static_cast<size_t>(n - 1));
	for (int peer = 0; peer < n; ++peer) {
		if (peer == me) continue;
		reqs.push_back(world.irecv(peer, 17, all_out.data() + static_cast<size_t>(peer) * count, count));
	}
	for (int peer = 0; peer < n; ++peer) {
		if (peer == me) continue;
		reqs.push_back(world.isend(peer, 17, local, count));
		counters.cnt_comm += count * sizeof(mpc_int);
	}
	mpi::wait_all(reqs.begin(), reqs.end());
}

template<typename mpc_int>
void mpc_comm<mpc_int>::verify_batch_shares_raw(const std::vector<const mpc_int*>& batch_shares,
	const std::vector<mpc_int>& batch_masks, size_t per_batch_count,
	size_t stride, const char* err_msg, mpc_manifest<mpc_int>* mani)
{
	const size_t num_batches = batch_shares.size();
	if (num_batches == 0 || per_batch_count == 0) return;
	size_t d = 1;
	while ((size_t(1) << d) <= per_batch_count) ++d;

	// Generate d challenge shares (1 round), exchange all-to-all (1 round),
	// exchange num_batches check scalars all-to-all (1 round), then certify once.
	std::vector<mpc_int> chal_shares(mani ? 0 : d);
	generate_random_shares_dn07(mani ? nullptr : chal_shares.data(), d, /*verify_vss=*/false, mani);
	std::vector<mpc_int> all_chal;
	exchange_all_to_all_fields(mani ? nullptr : chal_shares.data(), d, all_chal, mani);

	bool local_ok = true;
	std::vector<mpc_int> theta(mani ? 0 : d);
	std::vector<mpc_int> checks(mani ? 0 : num_batches);
	const auto all_ids = mpc_comm_detail::cyclic_share_ids(0, n, n);
	if (!mani) {
		std::vector<mpc_int*> chal_ptrs(n);
		for (int rank = 0; rank < n; ++rank) {
			chal_ptrs[rank] = all_chal.data() + static_cast<size_t>(rank) * d;
		}
		if (!reconstruct_checked(all_ids, chal_ptrs, theta.data(), d, thres, sss)) {
			local_ok = false;
		}
		dn_transcript_update_fields(all_chal.data(), all_chal.size());
		for (size_t b = 0; b < num_batches; ++b) {
			checks[b] = combine_multilinear_chunked(theta, batch_shares[b], per_batch_count, stride, batch_masks[b]);
		}
	}

	std::vector<mpc_int> all_checks;
	exchange_all_to_all_fields(mani ? nullptr : checks.data(), num_batches, all_checks, mani);
	if (!mani) {
		std::vector<mpc_int*> chk_ptrs(n);
		for (int rank = 0; rank < n; ++rank) {
			chk_ptrs[rank] = all_checks.data() + static_cast<size_t>(rank) * num_batches;
		}
		std::vector<mpc_int> opened(num_batches);
		if (!reconstruct_checked(all_ids, chk_ptrs, opened.data(), num_batches, thres, sss)) {
			local_ok = false;
		}
		dn_transcript_update_fields(all_checks.data(), all_checks.size());
	}

	try {
		dn_transcript_certify(local_ok, mani);
	} catch (const std::runtime_error&) {
		throw std::runtime_error(err_msg);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::verify_batch_shares_malicious(const std::vector<const mpc_int*>& batch_shares,
	const std::vector<mpc_int>& batch_masks, size_t per_batch_count,
	const char* err_msg, mpc_manifest<mpc_int>* mani)
{
	if (!is_malicious()) return;
	if (batch_shares.size() != batch_masks.size()) {
		throw std::invalid_argument("verify_batch_shares_malicious: batch/mask count mismatch");
	}
	verify_batch_shares_raw(batch_shares, batch_masks, per_batch_count, 1, err_msg, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_malicious(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	share_malicious(who, &val, 1, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (sz == 0) return;
	// Batched Lindell-Nof / GSZ20 degree-t VSS:
	// Dealer shares `sz` secrets + 1 uniform mask polynomial with plain degree-t
	// Shamir sharing (O(n*sz) communication), then all parties check a single
	// multilinear-weighted combination for degree-t codeword consistency.
	auto& counters = *(mani ? mani : runtime_mani);
	counters.cnt_round += 1;
	if (mani) {
		if (me == who) {
			counters.cnt_comm += static_cast<size_t>(n - 1) * (sz + 1) * sizeof(mpc_int);
		}
		std::vector<const mpc_int*> ptrs{nullptr};
		std::vector<mpc_int> masks{mpc_int(0)};
		verify_batch_shares_raw(ptrs, masks, sz, 1, "malicious share: inconsistent dealer shares", mani);
		return;
	}
	mpc_int mask_share(0);
	if (me == who) {
		std::vector<std::vector<mpc_int>> send_bufs(n);
		for (int p = 0; p < n; ++p) {
			if (p != me) send_bufs[p].resize(sz + 1);
		}
		std::vector<mpc_int> shares(n);
		// Index 0: uniform random mask polynomial.
		const mpc_int mask_secret = rand_uniform(mpc_int(), private_rng);
		share_secret_fast_t(mask_secret, shares.data());
		mask_share = shares[me];
		for (int p = 0; p < n; ++p) {
			if (p != me) send_bufs[p][0] = shares[p];
		}
		// Indices 1..sz: input secrets.
		for (size_t i = 0; i < sz; ++i) {
			share_secret_fast_t(val[i], shares.data());
			val[i] = shares[me];
			for (int p = 0; p < n; ++p) {
				if (p != me) send_bufs[p][i + 1] = shares[p];
			}
		}
		std::vector<mpi::request> reqs;
		reqs.reserve(static_cast<size_t>(n - 1));
		for (int p = 0; p < n; ++p) {
			if (p == me) continue;
			reqs.push_back(world.isend(p, 17, send_bufs[p].data(), sz + 1));
			counters.cnt_comm += (sz + 1) * sizeof(mpc_int);
		}
		mpi::wait_all(reqs.begin(), reqs.end());
	} else {
		std::vector<mpc_int> incoming(sz + 1);
		world.recv(who, 17, incoming.data(), sz + 1);
		mask_share = incoming[0];
		std::copy_n(incoming.data() + 1, sz, val);
	}
	std::vector<const mpc_int*> ptrs{val};
	std::vector<mpc_int> masks{mask_share};
	verify_batch_shares_raw(ptrs, masks, sz, 1, "malicious share: inconsistent dealer shares", nullptr);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_malicious(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani)
{
	share_malicious(who, val.data(), sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon(mpc_int& val, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon_malicious(val, mani);
		return;
	}
	recon_semi_honest(val, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_semi_honest(mpc_int& val, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_round += 2;
		return;
	} else {
		runtime_mani->cnt_round += 2;
	}
	if (who_com == me) {
		if (!mani) {
			secret_shares<mpc_int> sh(n);
			mpc_int tmp;
			sh.new_share(who_com + 1, val);
			for (int i(1); i <= thres; ++i) {
				int fr(who_com + i);
				if (fr >= n) fr -= n;
				recv(fr, 0, tmp);
				sh.new_share(fr + 1, tmp);
			}
			if (!mani) val = sss.reconstruct(who_com + 1, sh);
		}
	} else {
		if (SHOULD_SEND(n, me, who_com, thres)) {
			send(who_com, 0, val, mani);
		}
	}
	broadcast(val, who_com, mani);
	if (++who_com == n) who_com = 0;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon_malicious(val, sz, mani);
		return;
	}
	recon_semi_honest(val, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_semi_honest(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	expand_buffer(sz, mani);
	size_t seglen(sz / n);
	std::vector<mpi::request> req;
	if (mani) {
		mani->cnt_round += 2;
		return;
	} else {
		runtime_mani->cnt_round += 2;
	}
	for (int who(0); who != n; ++who) {
		if (!SHOULD_SEND(n, me, who, thres)) continue;
		size_t begin(who * seglen), end(who == n - 1 ? sz : begin + seglen);
		for (size_t i(begin); i != end && !mani; ++i) {
			buf[who][i] = val[i];
		}
		if (who != me) {
			isend(req, who, 0, buf[who].data() + begin, end - begin, mani);
		}
	}
	{
		size_t begin(me * seglen), end(me == n - 1 ? sz : begin + seglen);
		for (int i(1); i <= thres; ++i) {
			int fr(me + i);
			if (fr >= n) fr -= n;
			recv(fr, 0, buf[fr].data() + begin, end - begin, mani);
		}
		if (!mani) {
			const std::vector<int> share_ids =
				mpc_comm_detail::cyclic_share_ids(me, thres + 1, n);
			std::vector<mpc_int*> shares;
			shares.reserve(thres + 1);
			for (int j = 0; j <= thres; ++j) {
				int fr = me + j;
				if (fr >= n) fr -= n;
				shares.push_back(buf[fr].data() + begin);
			}
			sss.reconstruct(share_ids, shares, val + begin, static_cast<int>(end - begin));
		}
	}
	mpi::wait_all(req.begin(), req.end());
	for (int who(0); who != n; ++who) {
		size_t begin(who * seglen), end(who == n - 1 ? sz : begin + seglen);
		broadcast(&val[begin], end - begin, who, mani);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon_malicious(who, val, sz, mani);
		return;
	}
	recon_semi_honest(who, val, sz, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon_semi_honest(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	expand_buffer(sz, mani);
	if (mani) {
		mani->cnt_round += 2;
		return;
	} else {
		runtime_mani->cnt_round += 2;
	}// mani == nullptr
	if (who == me) {
		for (int i(1); i <= thres; ++i) {
			int fr(me + i);
			if (fr >= n) fr -= n;
			recv(fr, 0, buf[fr].data(), sz, mani);
		}
		for (size_t batch(0); batch != sz && !mani; ++batch) {
			buf[me][batch] = val[batch];
		}
		if (!mani) {
			const std::vector<int> share_ids =
				mpc_comm_detail::cyclic_share_ids(me, thres + 1, n);
			std::vector<mpc_int*> shares;
			shares.reserve(thres + 1);
			for (int i = 0; i <= thres; ++i) {
				int fr = me + i;
				if (fr >= n) fr -= n;
				shares.push_back(buf[fr].data());
			}
			sss.reconstruct(share_ids, shares, val, static_cast<int>(sz));
		}
	} else {
		if (SHOULD_SEND(n, me, who, thres)) {
			send(who, 0, val, sz, mani);
		}
	}
	broadcast(val, sz, who, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon_malicious(val, sz, mani);
		return;
	}
	recon_semi_honest(val, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_semi_honest(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	recon_semi_honest(val.data(), sz, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon(const std::vector<int>& who, mpc_int val[],
	size_t sz, mpc_manifest<mpc_int>* mani)
{
	if (is_malicious()) {
		recon_malicious(who, val, sz, mani);
		return;
	}
	recon_semi_honest(who, val, sz, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon_semi_honest(const std::vector<int>& who, mpc_int val[],
	size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (who.size() <= thres) {
		std::cerr << std::endl << "mpc_comm::recon: The number of shares is not enough." << std::endl;
		throw "mpc_comm::recon: The number of shares is not enough.";
	}
	expand_buffer(sz, mani);
	size_t seglen(sz / who.size());
	std::vector<mpi::request> req;
	if (mani) {
		mani->cnt_round += 2;
		return;
	} else {
		runtime_mani->cnt_round += 2;
	} // mani == nullptr
	std::vector<int> sss_who = who;
	for (int& i : sss_who) ++i;
	bool in = false;
	int me_rank = 0;
	for (int i(0); i != who.size(); ++i) {
		if (who[i] == me) {
			in = true;
			me_rank = i;
		}
	}
	for (int iwho(0); iwho != who.size() && in; ++iwho) {
		int w(who[iwho]);
		size_t begin(iwho * seglen), end(iwho == who.size() - 1 ? sz : begin + seglen);
		for (size_t i(begin); i != end && !mani; ++i) {
			buf[w][i] = val[i];
		}
		if (w != me) {
			isend(req, w, 0, buf[w].data() + begin, end - begin, mani);
		}
	}
	if (in) {
		size_t begin(me_rank * seglen), end(me_rank == who.size() - 1 ? sz : begin + seglen);
		for (int iwho(0); iwho != who.size(); ++iwho) {
			if (who[iwho] != me) recv(who[iwho], 0, buf[who[iwho]].data() + begin, end - begin, mani);
		}
		if (!mani) {
			std::vector<mpc_int*> sh;
			sh.reserve(who.size());
			for (int i(0); i != who.size(); ++i) {
				sh.push_back(&buf[who[i]][begin]);
			}
			sss.reconstruct(sss_who, sh, &val[begin], static_cast<int>(end - begin));
		}
	}
	mpi::wait_all(req.begin(), req.end());
	for (int iwho(0); iwho != who.size(); ++iwho) {
		size_t begin(iwho * seglen), end(iwho == who.size() - 1 ? sz : begin + seglen);
		broadcast(&val[begin], end - begin, who[iwho], mani);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon(vectors<mpc_int>& vec, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon_malicious(vec, mani);
		return;
	}
	recon_semi_honest(vec, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon_semi_honest(vectors<mpc_int>& vec, mpc_manifest<mpc_int>* mani) {
	RECORD;
	recon_semi_honest(vec.data(), vec.size(), mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_malicious(mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	int opener = who_com;
	recon_malicious(opener, &val, 1, mani);
	if (++who_com == n) who_com = 0;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_malicious(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	recon_malicious(0, val, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::open_public_checked_raw(mpc_int* val, size_t sz, int degree,
	const shamir_secret_share<mpc_int>& sharing, mpc_manifest<mpc_int>* mani)
{
	if (!sz) return;
	if (sz > std::numeric_limits<int>::max()) throw std::length_error("public opening too large");
	auto opened = broadcast_fields(val, std::vector<int>(n, static_cast<int>(sz)), mani);
	if (mani) return;
	std::vector<mpc_int*> points(n);
	for (int rank = 0; rank < n; ++rank) points[rank] = opened.data() + rank * sz;
	if (!reconstruct_checked(mpc_comm_detail::cyclic_share_ids(0, n, n), points, val, sz, degree, sharing))
		throw std::runtime_error("malicious public opening: inconsistent shares");
}

template<typename mpc_int>
void mpc_comm<mpc_int>::open_public_checked(mpc_int* val, size_t sz, int degree,
	const shamir_secret_share<mpc_int>& sharing, mpc_manifest<mpc_int>* mani)
{
	if (!sz) return;
	if (!mani) flush_malicious_verifications();
	open_public_checked_raw(val, sz, degree, sharing, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	(void)who;
	open_public_checked(val, sz, thres, sss, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_malicious(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani)
{
	recon_malicious(val.data(), sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_malicious(const std::vector<int>& who, mpc_int val[],
	size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (who.size() <= thres) {
		throw std::runtime_error("malicious recon_with_subset: too few parties");
	}
	size_t seglen(sz / who.size());
	for (size_t iwho(0); iwho != who.size(); ++iwho) {
		size_t begin(iwho * seglen), end(iwho == who.size() - 1 ? sz : begin + seglen);
		recon_malicious(who[iwho], val + begin, end - begin, mani);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_malicious(vectors<mpc_int>& vec, mpc_manifest<mpc_int>* mani)
{
	recon_malicious(vec.data(), vec.size(), mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon2(mpc_int& val, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon2_malicious(val, mani);
		return;
	}
	RECORD;
	if (mani) {
		mani->cnt_round += 2;
		return;
	} else {
		runtime_mani->cnt_round += 2;
	} // mani == nullptr
	if (who_com == me) {
		secret_shares<mpc_int> sh(n);
		mpc_int tmp;
		sh.new_share(who_com + 1, val);
		for (int i(1); i <= mul_thres; ++i) {
			int fr(who_com + i);
			if (fr >= n) fr -= n;
			recv(fr, 0, tmp, mani);
			sh.new_share(fr + 1, tmp);
		}
		if (!mani) val = sss2.reconstruct(who_com + 1, sh);
	} else {
		if (SHOULD_SEND(n, me, who_com, mul_thres)) {
			send(who_com, 0, val, mani);
		}
	}
	broadcast(val, who_com, mani);
	if (++who_com == n) who_com = 0;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon2(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon2_malicious(val, sz, mani);
		return;
	}
	RECORD;
	expand_buffer(sz, mani);
	int seglen(sz / n);
	std::vector<mpi::request> req;
	if (mani) {
		mani->cnt_round += 2;
		return;
		return;
	} else {
		runtime_mani->cnt_round += 2;
	}
	for (int who(0); who != n; ++who) {
		if (!SHOULD_SEND(n, me, who, mul_thres)) continue;
		size_t begin(who * seglen), end(who == n - 1 ? sz : begin + seglen);
		for (int i(begin); i != end && !mani; ++i) {
			buf[who][i] = val[i];
		}
		if (who != me) {
			isend(req, who, 0, buf[who].data() + begin, end - begin, mani);
		}
	}
	{
		size_t begin(me * seglen), end(me == n - 1 ? sz : begin + seglen);
		for (int i(1); i <= mul_thres; ++i) {
			int fr(me + i);
			if (fr >= n) fr -= n;
			recv(fr, 0, &buf[fr][begin], end - begin, mani);
		}
		if (!mani) {
			const std::vector<int> share_ids =
				mpc_comm_detail::cyclic_share_ids(me, mul_thres + 1, n);
			std::vector<mpc_int*> shares;
			shares.reserve(mul_thres + 1);
			for (int j = 0; j <= mul_thres; ++j) {
				int fr = me + j;
				if (fr >= n) fr -= n;
				shares.push_back(buf[fr].data() + begin);
			}
			sss2.reconstruct(share_ids, shares, val + begin, static_cast<int>(end - begin));
		}
	}
	mpi::wait_all(req.begin(), req.end());
	for (int who(0); who != n; ++who) {
		size_t begin(who * seglen), end(who == n - 1 ? sz : begin + seglen);
		broadcast(&val[begin], end - begin, who, mani);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon2(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		recon2_malicious(val, sz, mani);
		return;
	}
	RECORD;
	recon2(&val[0], sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon2_malicious(mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	int opener = who_com;
	std::vector<mpc_int> tmp(1, val);
	recon2_malicious(opener, tmp.data(), tmp.size(), mani);
	val = tmp[0];
	if (++who_com == n) who_com = 0;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon2_malicious(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	recon2_malicious(0, val, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon2_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	(void)who;
	open_public_checked(val, sz, mul_thres, sss2, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon2_malicious(std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani)
{
	recon2_malicious(val.data(), sz, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon_for(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	if (is_malicious()) {
		recon_for_malicious(who, val, mani);
		return;
	}
	recon_for_semi_honest(who, val, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon_for_semi_honest(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	expand_buffer(1, mani);
	if (mani) {
		mani->cnt_round += 1;
		return;
	}
	else runtime_mani->cnt_round += 1;
	if (who != me) {
		if (SHOULD_SEND(n, me, who, thres)) send(who, 0, val, mani);
	} else {
		for (int j(0); j <= thres; ++j) {
			int fr(me + j);
			if (fr >= n) fr -= n;
			if (fr != me) recv(fr, 0, buf[fr][0], mani);
			else buf[me][0] = val;
		}
		if (!mani) {
			secret_shares<mpc_int> sh(n);
			for (int j(0); j <= thres; ++j) {
				int fr(me + j);
				if (fr >= n) fr -= n;
				sh.new_share(fr + 1, buf[fr][0]);
			}
			val = sss.reconstruct(me + 1, sh);
		}
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon_for(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	if (is_malicious()) {
		recon_for_malicious(who, val, sz, mani);
		return;
	}
	recon_for_semi_honest(who, val, sz, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recon_for_semi_honest(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	expand_buffer(sz, mani);
	if (mani) {
		mani->cnt_round += 1;
		return;
	}
	else runtime_mani->cnt_round += 1;
	if (who != me) {
		if (SHOULD_SEND(n, me, who, thres)) send(who, 0, val, sz, mani);
	} else {
		for (int j(0); j <= thres; ++j) {
			int fr(me + j);
			if (fr >= n) fr -= n;
			if (fr != me) recv(fr, 0, buf[fr].data(), sz, mani);
			else memcpy(buf[me].data(), val, sz * sizeof(mpc_int));
		}
		if (!mani) {
			const std::vector<int> share_ids =
				mpc_comm_detail::cyclic_share_ids(me, thres + 1, n);
			std::vector<mpc_int*> shares;
			shares.reserve(thres + 1);
			for (int j = 0; j <= thres; ++j) {
				int fr = me + j;
				if (fr >= n) fr -= n;
				shares.push_back(buf[fr].data());
			}
			sss.reconstruct(share_ids, shares, val, static_cast<int>(sz));
		}
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_for_malicious(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	recon_for_malicious(who, &val, 1, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::recon_for_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (!sz) return;
	if (mani) {
		++mani->cnt_round;
		if (me != who) mani->cnt_comm += sz * sizeof(mpc_int);
		agree_or_throw(true, "malicious private opening: inconsistent shares", mani);
		return;
	}
	auto opened = recon_for_each_malicious(who, std::span<const mpc_int>(val, sz), sz);
	if (me == who) std::copy(opened.begin(), opened.end(), val);
}

template<typename mpc_int>
std::vector<mpc_int> mpc_comm<mpc_int>::recon_for_each_malicious(int first_receiver,
	std::span<const mpc_int> shares, size_t block_size)
{
	if (!is_malicious() || first_receiver < 0 || first_receiver >= n || block_size == 0
		|| block_size > std::numeric_limits<int>::max()
		|| shares.empty() || shares.size() / block_size > static_cast<size_t>(n - first_receiver)
		|| shares.size() % block_size != 0) {
		throw std::invalid_argument("recon_for_each_malicious: invalid recipient blocks");
	}
	flush_malicious_verifications();
	const int end = first_receiver + static_cast<int>(shares.size() / block_size);
	std::vector<mpi::request> requests;
	for (int receiver = first_receiver; receiver < end; ++receiver) {
		if (receiver == me) continue;
		const mpc_int* block = shares.data() + (receiver - first_receiver) * block_size;
		requests.push_back(world.isend(receiver, 0, block, block_size));
		runtime_mani->cnt_comm += block_size * sizeof(mpc_int);
	}

	int ok = 1;
	std::vector<mpc_int> opened;
	if (me >= first_receiver && me < end) {
		expand_buffer(block_size);
		std::vector<mpc_int*> points(n);
		for (int sender = 0; sender < n; ++sender) {
			points[sender] = buf[sender].data();
			if (sender == me) {
				std::copy_n(shares.data() + (me - first_receiver) * block_size, block_size, points[me]);
			} else {
				recv(sender, 0, points[sender], block_size);
			}
		}
		opened.resize(block_size);
		const auto ids = mpc_comm_detail::cyclic_share_ids(0, n, n);
		ok = reconstruct_checked(ids, points, opened.data(), block_size);
	}
	mpi::wait_all(requests.begin(), requests.end());
	++runtime_mani->cnt_round;
	agree_or_throw(ok, "malicious private opening: inconsistent shares");
	return opened;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::reduce(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	if (is_malicious()) {
		reduce_malicious(val, sz, mani);
		return;
	}
	reduce_semi_honest(val, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::reduce_semi_honest(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	std::vector<mpc_int> tmp_dou(sz * 2, 0);
	fetch_rand_double(sz, tmp_dou.data(), mani);
	if (mani) {
		recon2(val, sz, mani);
		return;
	}
	iterator_double pdou = tmp_dou.data();
	for (size_t i(0); i != sz; ++i) {
		val[i] += (pdou + i).two();
	}
	recon2(val, sz, mani);
	for (size_t i(0); i != sz; ++i) {
		val[i] -= (pdou + i).one();
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::reduce_malicious(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	std::vector<mpc_int> tmp_dou(sz * 2, 0);
	fetch_rand_double(sz, tmp_dou.data(), mani);
	verify_rand_double_malicious(tmp_dou.data(), sz, mani);
	if (mani) {
		recon2(val, sz, mani);
		return;
	}
	iterator_double pdou = tmp_dou.data();
	for (size_t i(0); i != sz; ++i) {
		val[i] += (pdou + i).two();
	}
	recon2(val, sz, mani);
	for (size_t i(0); i != sz; ++i) {
		val[i] -= (pdou + i).one();
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::verify_rand_double_malicious(const mpc_int pairs[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (sz == 0) return;

	std::vector<mpc_int> sample(thres + 1);
	joint_random_shares(sample.data(), sample.size(), mani);
	mpc_int alpha = sample[0];
	recon(alpha, mani);
	mpc_int challenge = 1;
	// The checked zero polynomial is independent of the masks used later,
	// even for a multiplication batch consisting of just one pair.
	mpc_int check = degree_two_t_zero(sample.data() + 1);
	for (size_t i(0); i != sz; ++i) {
		check += challenge * (pairs[i << 1 | 1] - pairs[i << 1]);
		challenge *= alpha;
	}
	recon2(check, mani);
	if (!mani && check.nonzero()) {
		throw std::runtime_error("malicious rand_double: inconsistent degree-t/degree-2t pair");
	}
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::mul(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani) {
	if (is_malicious()) {
		return mul_malicious(v1, v2, mani);
	}
	return mul_semi_honest(v1, v2, mani);
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::mul_semi_honest(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_round += 2;
	} else {
		runtime_mani->cnt_round += 2;
	}
	std::vector<mpc_int> rand_dou = fetch_rand_double(mani);
	mpc_int ret;
	if (me == who_com) {
		if (!mani) {
			secret_shares<mpc_int> sh(n);
			mpc_int tmp;
			sh.new_share(me + 1, v1 * v2 + rand_dou[1]);
			for (int i(1); i <= mul_thres; ++i) {
				int fr(me + i);
				if (fr >= n) fr -= n;
				recv(fr, 0, tmp, mani);
				sh.new_share(fr + 1, tmp);
			}
			ret = sss2.reconstruct(me + 1, sh);
		}
	} else if (SHOULD_SEND(n, me, who_com, mul_thres)) {
		send(who_com, 0, v1 * v2 + rand_dou[1], mani);
	}
	broadcast(ret, who_com, mani);
	ret -= rand_dou[0];
	if (++who_com == n) who_com = 0;
	return ret;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::mul(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	if (is_malicious()) {
		mul_malicious(v1, v2, res, sz, mani);
		return;
	}
	mul_semi_honest(v1, v2, res, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::dn_reduce_raw(mpc_int* val, const mpc_int* rand_dou_pairs, size_t sz,
	mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (sz == 0) return;
	auto& counters = *(mani ? mani : runtime_mani);
	counters.cnt_round += 2;
	if (sz < static_cast<size_t>(n)) {
		if (mani) {
			if (me != 0 && me <= mul_thres) counters.cnt_comm += sz * sizeof(mpc_int);
			if (me == 0) counters.cnt_comm += static_cast<size_t>(n - 1) * sz * sizeof(mpc_int);
			return;
		}
		std::vector<mpc_int> opened(sz);
		if (me == 0) {
			std::vector<std::vector<mpc_int>> recv_bufs(mul_thres + 1, std::vector<mpc_int>(sz));
			for (size_t i = 0; i < sz; ++i) {
				recv_bufs[0][i] = val[i] + rand_dou_pairs[i << 1 | 1];
			}
			std::vector<mpi::request> reqs;
			reqs.reserve(static_cast<size_t>(mul_thres));
			for (int fr = 1; fr <= mul_thres; ++fr) {
				reqs.push_back(world.irecv(fr, 17, recv_bufs[fr].data(), sz));
			}
			mpi::wait_all(reqs.begin(), reqs.end());
			const auto share_ids = mpc_comm_detail::cyclic_share_ids(0, mul_thres + 1, n);
			std::vector<mpc_int*> ptrs(mul_thres + 1);
			for (int fr = 0; fr <= mul_thres; ++fr) ptrs[fr] = recv_bufs[fr].data();
			sss2.reconstruct(share_ids, ptrs, opened.data(), static_cast<int>(sz));
			std::vector<std::vector<mpc_int>> per_peer_out(n);
			reqs.clear();
			reqs.reserve(static_cast<size_t>(n - 1));
			for (int peer = 1; peer < n; ++peer) {
				per_peer_out[peer] = opened;
				test_hook_corrupt_dn_king_broadcast(peer, per_peer_out[peer].data(), sz);
				reqs.push_back(world.isend(peer, 17, per_peer_out[peer].data(), sz));
				counters.cnt_comm += sz * sizeof(mpc_int);
			}
			mpi::wait_all(reqs.begin(), reqs.end());
		} else {
			if (me <= mul_thres) {
				std::vector<mpc_int> masked(sz);
				for (size_t i = 0; i < sz; ++i) {
					masked[i] = val[i] + rand_dou_pairs[i << 1 | 1];
				}
				world.send(0, 17, masked.data(), sz);
				counters.cnt_comm += sz * sizeof(mpc_int);
			}
			world.recv(0, 17, opened.data(), sz);
		}
		dn_transcript_update_fields(opened.data(), sz);
		for (size_t i = 0; i < sz; ++i) {
			val[i] = opened[i] - rand_dou_pairs[i << 1];
		}
		test_hook_after_dn_reduce(val, sz);
		return;
	}

	// Load-balanced DN07 King reduction across all n parties.
	const size_t seglen = sz / static_cast<size_t>(n);
	auto slice_begin = [&](int who) -> size_t { return static_cast<size_t>(who) * seglen; };
	auto slice_end = [&](int who) -> size_t {
		return (who == n - 1) ? sz : (static_cast<size_t>(who + 1) * seglen);
	};
	if (mani) {
		for (int who = 0; who < n; ++who) {
			if (who != me && SHOULD_SEND(n, me, who, mul_thres)) {
				counters.cnt_comm += (slice_end(who) - slice_begin(who)) * sizeof(mpc_int);
			}
		}
		counters.cnt_comm += static_cast<size_t>(n - 1) * (slice_end(me) - slice_begin(me)) * sizeof(mpc_int);
		return;
	}

	const size_t my_beg = slice_begin(me);
	const size_t my_len = slice_end(me) - my_beg;
	std::vector<std::vector<mpc_int>> recv_slices(mul_thres + 1, std::vector<mpc_int>(my_len));
	std::vector<std::vector<mpc_int>> send_slices(n);
	std::vector<mpi::request> reqs;
	reqs.reserve(static_cast<size_t>(2 * mul_thres));

	// Round 1: parallel gather to all n kings.
	for (int off = 1; off <= mul_thres; ++off) {
		const int fr = (me + off) % n;
		reqs.push_back(world.irecv(fr, 17, recv_slices[off].data(), my_len));
	}
	for (size_t i = 0; i < my_len; ++i) {
		const size_t gi = my_beg + i;
		recv_slices[0][i] = val[gi] + rand_dou_pairs[gi << 1 | 1];
	}
	for (int who = 0; who < n; ++who) {
		if (who == me || !SHOULD_SEND(n, me, who, mul_thres)) continue;
		const size_t beg = slice_begin(who);
		const size_t len = slice_end(who) - beg;
		send_slices[who].resize(len);
		for (size_t i = 0; i < len; ++i) {
			const size_t gi = beg + i;
			send_slices[who][i] = val[gi] + rand_dou_pairs[gi << 1 | 1];
		}
		reqs.push_back(world.isend(who, 17, send_slices[who].data(), len));
		counters.cnt_comm += len * sizeof(mpc_int);
	}
	mpi::wait_all(reqs.begin(), reqs.end());

	std::vector<mpc_int> opened(sz);
	{
		const auto share_ids = mpc_comm_detail::cyclic_share_ids(me, mul_thres + 1, n);
		std::vector<mpc_int*> ptrs(mul_thres + 1);
		for (int off = 0; off <= mul_thres; ++off) ptrs[off] = recv_slices[off].data();
		sss2.reconstruct(share_ids, ptrs, opened.data() + my_beg, static_cast<int>(my_len));
	}

	// Round 2: parallel broadcast of each king's slice to all peers.
	reqs.clear();
	reqs.reserve(static_cast<size_t>(2 * (n - 1)));
	for (int who = 0; who < n; ++who) {
		if (who == me) continue;
		const size_t beg = slice_begin(who);
		const size_t len = slice_end(who) - beg;
		reqs.push_back(world.irecv(who, 18, opened.data() + beg, len));
	}
	std::vector<std::vector<mpc_int>> per_peer_out(n);
	for (int peer = 0; peer < n; ++peer) {
		if (peer == me) continue;
		per_peer_out[peer].assign(opened.data() + my_beg, opened.data() + my_beg + my_len);
		test_hook_corrupt_dn_king_broadcast(peer, per_peer_out[peer].data(), my_len);
		reqs.push_back(world.isend(peer, 18, per_peer_out[peer].data(), my_len));
		counters.cnt_comm += my_len * sizeof(mpc_int);
	}
	mpi::wait_all(reqs.begin(), reqs.end());

	dn_transcript_update_fields(opened.data(), sz);
	for (size_t i = 0; i < sz; ++i) {
		val[i] = opened[i] - rand_dou_pairs[i << 1];
	}
	test_hook_after_dn_reduce(val, sz);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::flush_malicious_verifications()
{
	if (!is_malicious() || verifying_muls_) return;
	if (pending_mul_x_.empty()) {
		if (dn_transcript_dirty_) dn_transcript_certify(true, nullptr);
		return;
	}

	struct guard {
		bool& flag;
		~guard() { flag = false; }
	} scope_guard{verifying_muls_};
	verifying_muls_ = true;

	std::vector<mpc_int> xs, ys, zs;
	xs.swap(pending_mul_x_);
	ys.swap(pending_mul_y_);
	zs.swap(pending_mul_z_);
	const size_t K = xs.size();

	// Step 0: For K > 1, certify all DN07 King broadcasts BEFORE revealing RLC challenges.
	// (For K == 1, there are no RLC/folding challenges; certification occurs in Step 3 before rho.)
	if (K > 1 && dn_transcript_dirty_) {
		dn_transcript_certify(true, nullptr);
	}

	// Plan B-way GSZ20/BGIN19 inner-product folding schedule.
	constexpr size_t FOLD_B = 8;
	std::vector<size_t> b_steps;
	for (size_t len = K; len > 1;) {
		const size_t b = std::min(FOLD_B, len);
		b_steps.push_back(b);
		len = (len + b - 1) / b;
	}
	const size_t R = b_steps.size();
	size_t num_ds = 1; // +1 for base-case u * b0
	for (size_t b : b_steps) num_ds += (2 * b - 2);
	size_t d_rlc = 0;
	if (K > 1) {
		d_rlc = 1;
		while ((size_t(1) << d_rlc) <= K) ++d_rlc;
	}
	const auto all_ids = mpc_comm_detail::cyclic_share_ids(0, n, n);
	bool local_ok = true;

	// Helper: 1-round all-to-all degree-t opening fed into dn_transcript (certified later).
	auto open_t_deferred = [&](mpc_int* vals, size_t cnt, bool& ok_flag) {
		std::vector<mpc_int> all_sh;
		exchange_all_to_all_fields(vals, cnt, all_sh, nullptr);
		std::vector<mpc_int*> ptrs(n);
		for (int rank = 0; rank < n; ++rank) ptrs[rank] = all_sh.data() + static_cast<size_t>(rank) * cnt;
		if (!reconstruct_checked(all_ids, ptrs, vals, cnt, thres, sss)) ok_flag = false;
		dn_transcript_update_fields(all_sh.data(), all_sh.size());
	};

	// Pre-generate internal randomness & double-sharings (+1 mask each) and run ONE
	// lightweight combined degree-t VSS check (certified in Step 3 before rho/v/T).
	// Layout of internal_rand: [0..d_rlc-1] RLC theta, [d_rlc..d_rlc+R-1] folding beta_r,
	// [d_rlc+R] sacrifice rho, [d_rlc+R+1] secret mask u, [num_rand] VSS mask.
	const size_t num_rand = d_rlc + R + 2;
	std::vector<mpc_int> internal_rand(num_rand + 1);
	std::vector<mpc_int> internal_ds(2 * (num_ds + 1));
	generate_random_shares_dn07(internal_rand.data(), num_rand + 1, /*verify_vss=*/false, nullptr);
	generate_double_shares_dn07(internal_ds.data(), num_ds + 1, /*verify_vss=*/false, nullptr);

	{
		const size_t max_vss = std::max(num_rand, num_ds);
		size_t d_vss = 1;
		while ((size_t(1) << d_vss) <= max_vss) ++d_vss;
		std::vector<mpc_int> vss_theta(d_vss);
		generate_random_shares_dn07(vss_theta.data(), d_vss, /*verify_vss=*/false, nullptr);
		open_t_deferred(vss_theta.data(), d_vss, local_ok);
		mpc_int checks[2];
		checks[0] = combine_multilinear_chunked(vss_theta, internal_rand.data(), num_rand, 1, internal_rand[num_rand]);
		checks[1] = combine_multilinear_chunked(vss_theta, internal_ds.data(), num_ds, 2, internal_ds[2 * num_ds]);
		open_t_deferred(checks, 2, local_ok);
	}

	// Step 1: Compress K triples (xs, ys, zs) into 1 inner product <a, b> = c.
	mpc_int c(0);
	if (K == 1) {
		c = zs[0];
	} else {
		std::vector<mpc_int> theta(internal_rand.begin(), internal_rand.begin() + d_rlc);
		open_t_deferred(theta.data(), d_rlc, local_ok);
		const size_t lo_bits = std::min<size_t>(theta.size(), 16);
		const size_t lo_size = size_t(1) << lo_bits;
		std::vector<mpc_int> w_lo(lo_size);
		w_lo[0] = mpc_int(1);
		for (size_t bit = 0; bit < lo_bits; ++bit) {
			const size_t step = size_t(1) << bit;
			const mpc_int tb = theta[bit];
			for (size_t i = 0; i < step; ++i) w_lo[step + i] = w_lo[i] * tb;
		}
		size_t hi = 0;
		for (size_t base = 0; base <= K; base += lo_size, ++hi) {
			mpc_int w_hi(1);
			for (size_t tmp = hi, bit = 0; tmp > 0; tmp >>= 1, ++bit) {
				if (tmp & 1) w_hi *= theta[16 + bit];
			}
			const size_t lo_start = (hi == 0) ? 1 : 0;
			const size_t lo_end = std::min(lo_size, K + 1 - base);
			mpc_int c_chunk(0);
			for (size_t lo = lo_start; lo < lo_end; ++lo) {
				const size_t j = base + lo - 1;
				const mpc_int w = (hi == 0) ? w_lo[lo] : (w_hi * w_lo[lo]);
				xs[j] *= w;
				c_chunk += w_lo[lo] * zs[j];
			}
			c += (hi == 0) ? c_chunk : (w_hi * c_chunk);
		}
	}
	std::vector<mpc_int>().swap(zs);

	// Helper: Lagrange basis weights for nodes {0, ..., count-1} evaluated at beta.
	auto lagrange_0_to_m = [](size_t count, const mpc_int& beta) -> std::vector<mpc_int> {
		std::vector<mpc_int> w(count, mpc_int(0));
		for (size_t u = 0; u < count; ++u) {
			if (beta == mpc_int(static_cast<int>(u))) {
				w[u] = mpc_int(1);
				return w;
			}
		}
		std::vector<mpc_int> pref(count, mpc_int(1)), suff(count, mpc_int(1));
		for (size_t u = 1; u < count; ++u) {
			pref[u] = pref[u - 1] * (beta - mpc_int(static_cast<int>(u - 1)));
		}
		for (size_t u = count - 1; u > 0; --u) {
			suff[u - 1] = suff[u] * (beta - mpc_int(static_cast<int>(u)));
		}
		std::vector<mpc_int> fact(count, mpc_int(1));
		for (size_t u = 1; u < count; ++u) fact[u] = fact[u - 1] * mpc_int(static_cast<int>(u));
		for (size_t u = 0; u < count; ++u) {
			mpc_int den = fact[u] * fact[count - 1 - u];
			if (((count - 1 - u) & 1) != 0) den = mpc_int(0) - den;
			w[u] = (pref[u] * suff[u]) / den;
		}
		return w;
	};

	// Helper: Newton backward-difference extrapolation from f(0..b-1) to f(b..2b-2) using 0 muls.
	auto extrapolate_newton = [](const mpc_int* vals, size_t b, mpc_int* out) {
		mpc_int col[FOLD_B];
		mpc_int edge[FOLD_B];
		for (size_t i = 0; i < b; ++i) col[i] = vals[i];
		edge[0] = col[b - 1];
		for (size_t k = 1; k < b; ++k) {
			for (size_t i = b - 1; i >= k; --i) col[i] = col[i] - col[i - 1];
			edge[k] = col[b - 1];
		}
		for (size_t q = 0; q < b - 1; ++q) {
			for (size_t k = b - 1; k > 0; --k) edge[k - 1] += edge[k];
			out[q] = edge[0];
		}
	};

	// Step 2: B-way recursive inner-product folding down to length 1.
	const size_t field_width = (mpc_int::bit_length() + 7) / 8;
	size_t ds_cursor = 0;
	size_t cur_len = K;

	for (size_t r = 0; r < R; ++r) {
		const size_t b = b_steps[r];
		const size_t m = (cur_len + b - 1) / b;
		const size_t num_pts = 2 * b - 2;
		std::vector<mpc_int> h_raw(num_pts, mpc_int(0));

		// Dot products h(0..b-2) directly from the first b-1 slices.
		for (size_t u = 0; u < b - 1; ++u) {
			const size_t off = u * m;
			const size_t lim = (off < cur_len) ? std::min(m, cur_len - off) : 0;
			mpc_int acc(0);
			for (size_t i = 0; i < lim; ++i) acc += xs[off + i] * ys[off + i];
			h_raw[u] = acc;
		}
		// Dot products h(b..2b-2) via multiplication-free Newton extrapolation.
		mpc_int a_vals[FOLD_B], b_vals[FOLD_B], a_ext[FOLD_B], b_ext[FOLD_B];
		for (size_t i = 0; i < m; ++i) {
			for (size_t u = 0; u < b; ++u) {
				const size_t idx = u * m + i;
				a_vals[u] = (idx < cur_len) ? xs[idx] : mpc_int(0);
				b_vals[u] = (idx < cur_len) ? ys[idx] : mpc_int(0);
			}
			extrapolate_newton(a_vals, b, a_ext);
			extrapolate_newton(b_vals, b, b_ext);
			for (size_t q = 0; q < b - 1; ++q) {
				h_raw[b - 1 + q] += a_ext[q] * b_ext[q];
			}
		}

		// Mask with internal double-sharings and exchange all-to-all (1 round).
		std::vector<mpc_int> masked(num_pts);
		for (size_t q = 0; q < num_pts; ++q) {
			masked[q] = h_raw[q] + internal_ds[(ds_cursor + q) << 1 | 1];
		}
		std::vector<mpc_int> all_masked;
		exchange_all_to_all_fields(masked.data(), num_pts, all_masked, nullptr);

		std::vector<mpc_int*> pts(n);
		for (int rank = 0; rank < n; ++rank) pts[rank] = all_masked.data() + static_cast<size_t>(rank) * num_pts;
		std::vector<mpc_int> opened_h(num_pts);
		if (!reconstruct_checked(all_ids, pts, opened_h.data(), num_pts, mul_thres, sss2)) {
			local_ok = false;
		}

		// Hash received matrix for anti-equivocation echo in Round 2.
		std::vector<unsigned char> mat_bytes(all_masked.size() * field_width);
		for (size_t i = 0; i < all_masked.size(); ++i) {
			auto v = all_masked[i].val;
			for (size_t j = field_width; j > 0; --j) {
				mat_bytes[i * field_width + j - 1] = static_cast<unsigned char>(v & 255);
				v >>= 8;
			}
		}
		std::array<unsigned char, SHA256_DIGEST_LENGTH> step_hash{};
		if (!SHA256(mat_bytes.data(), mat_bytes.size(), step_hash.data())) {
			throw std::runtime_error("SHA-256 failed in folding step");
		}
		dn_transcript_update_bytes(step_hash.data(), step_hash.size());

		// Reconstruct degree-t shares of h(0..2b-2) enforcing sum_{u=0}^{b-1} h(u) == c.
		std::vector<mpc_int> h_t(2 * b - 1);
		mpc_int sum_first(0);
		for (size_t u = 0; u < b - 1; ++u) {
			h_t[u] = opened_h[u] - internal_ds[(ds_cursor + u) << 1];
			sum_first += h_t[u];
		}
		h_t[b - 1] = c - sum_first;
		for (size_t q = 0; q < b - 1; ++q) {
			h_t[b + q] = opened_h[b - 1 + q] - internal_ds[(ds_cursor + b - 1 + q) << 1];
		}
		ds_cursor += num_pts;

		// Round 2: All-to-all open of chal_r + echo of step_hash (1 round).
		const size_t pkt_len = field_width + SHA256_DIGEST_LENGTH;
		std::vector<unsigned char> my_pkt(pkt_len);
		{
			auto v = internal_rand[d_rlc + r].val;
			for (size_t j = field_width; j > 0; --j) {
				my_pkt[j - 1] = static_cast<unsigned char>(v & 255);
				v >>= 8;
			}
			std::copy(step_hash.begin(), step_hash.end(), my_pkt.data() + field_width);
		}
		std::vector<unsigned char> all_pkts(static_cast<size_t>(n) * pkt_len);
		std::copy(my_pkt.begin(), my_pkt.end(), all_pkts.data() + static_cast<size_t>(me) * pkt_len);
		{
			std::vector<mpi::request> reqs;
			reqs.reserve(2 * static_cast<size_t>(n - 1));
			for (int peer = 0; peer < n; ++peer) {
				if (peer == me) continue;
				reqs.push_back(world.irecv(peer, 19, all_pkts.data() + static_cast<size_t>(peer) * pkt_len, pkt_len));
			}
			for (int peer = 0; peer < n; ++peer) {
				if (peer == me) continue;
				reqs.push_back(world.isend(peer, 19, my_pkt.data(), pkt_len));
				runtime_mani->cnt_comm += pkt_len;
			}
			mpi::wait_all(reqs.begin(), reqs.end());
			runtime_mani->cnt_round += 1;
		}
		std::vector<mpc_int> chal_shares(n);
		std::vector<mpc_int*> chal_ptrs(n);
		for (int rank = 0; rank < n; ++rank) {
			const unsigned char* p = all_pkts.data() + static_cast<size_t>(rank) * pkt_len;
			typename mpc_int::basic_int v = 0;
			for (size_t j = 0; j < field_width; ++j) v = (v << 8) + p[j];
			if (v >= mpc_int::modulo()) {
				local_ok = false;
				chal_shares[rank] = mpc_int(0);
			} else {
				chal_shares[rank] = mpc_int(v);
			}
			chal_ptrs[rank] = &chal_shares[rank];
			if (!std::equal(step_hash.begin(), step_hash.end(), p + field_width)) {
				local_ok = false;
			}
		}
		mpc_int beta(0);
		if (!reconstruct_checked(all_ids, chal_ptrs, &beta, 1, thres, sss)) {
			local_ok = false;
		}

		// Fold vectors xs, ys to length m and update c = h(beta).
		const auto l_fg = lagrange_0_to_m(b, beta);
		const auto l_h = lagrange_0_to_m(2 * b - 1, beta);
		std::vector<mpc_int> xs_next(m, mpc_int(0)), ys_next(m, mpc_int(0));
		for (size_t u = 0; u < b; ++u) {
			const size_t off = u * m;
			if (off >= cur_len) break;
			const size_t lim = std::min(m, cur_len - off);
			const mpc_int lu = l_fg[u];
			for (size_t i = 0; i < lim; ++i) {
				xs_next[i] += lu * xs[off + i];
				ys_next[i] += lu * ys[off + i];
			}
		}
		mpc_int c_next(0);
		for (size_t u = 0; u < 2 * b - 1; ++u) c_next += l_h[u] * h_t[u];
		xs.swap(xs_next);
		ys.swap(ys_next);
		c = c_next;
		cur_len = m;
	}

	// Step 3: Base case (cur_len == 1) — LN17 single-triple sacrifice for a0 * b0 == c.
	const mpc_int a0 = xs[0];
	const mpc_int b0 = ys[0];
	const mpc_int u_share = internal_rand[d_rlc + R + 1];
	mpc_int rho_share = internal_rand[d_rlc + R];
	const mpc_int ds_t = internal_ds[ds_cursor << 1];
	const mpc_int ds_2t = internal_ds[ds_cursor << 1 | 1];

	mpc_int w_masked = u_share * b0 + ds_2t;
	std::vector<mpc_int> all_w;
	exchange_all_to_all_fields(&w_masked, 1, all_w, nullptr);
	std::vector<mpc_int*> w_ptrs(n);
	for (int rank = 0; rank < n; ++rank) w_ptrs[rank] = &all_w[rank];
	mpc_int e_w(0);
	if (!reconstruct_checked(all_ids, w_ptrs, &e_w, 1, mul_thres, sss2)) {
		local_ok = false;
	}
	dn_transcript_update_fields(all_w.data(), all_w.size());
	const mpc_int w_share = e_w - ds_t;

	// Certify all folding transcripts, w_masked, and local_ok BEFORE opening rho/v/T.
	dn_transcript_certify(local_ok, nullptr);

	bool post_ok = true;
	open_t_deferred(&rho_share, 1, post_ok);
	const mpc_int rho = rho_share;

	mpc_int v_share = rho * a0 + u_share;
	open_t_deferred(&v_share, 1, post_ok);
	const mpc_int v = v_share;

	mpc_int T_share = v * b0 - rho * c - w_share;
	open_t_deferred(&T_share, 1, post_ok);
	if (T_share.nonzero()) post_ok = false;

	try {
		dn_transcript_certify(post_ok, nullptr);
	} catch (const std::runtime_error&) {
		throw std::runtime_error("malicious multiplication verification failed");
	}
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::mul_malicious(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani)
{
	mpc_int res = 0;
	mul_malicious(&v1, &v2, &res, 1, mani);
	return res;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::mul_malicious(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (sz == 0) return;
	std::vector<mpc_int> tmp_dou(mani ? 0 : 2 * sz);
	fetch_rand_double(sz, tmp_dou.data(), mani);
	if (mani) {
		dn_reduce_raw(nullptr, nullptr, sz, mani);
		return;
	}
	// Save inputs BEFORE overwriting res (safe when res aliases v1 or v2).
	const size_t prev_sz = pending_mul_x_.size();
	pending_mul_x_.resize(prev_sz + sz);
	pending_mul_y_.resize(prev_sz + sz);
	std::copy_n(v1, sz, pending_mul_x_.data() + prev_sz);
	std::copy_n(v2, sz, pending_mul_y_.data() + prev_sz);
	for (size_t i = 0; i < sz; ++i) {
		res[i] = v1[i] * v2[i];
	}
	dn_reduce_raw(res, tmp_dou.data(), sz, nullptr);
	pending_mul_z_.resize(prev_sz + sz);
	std::copy_n(res, sz, pending_mul_z_.data() + prev_sz);

	// Cap verification queue memory (~768 MiB max) on huge benchmarks.
	constexpr size_t AUTO_FLUSH_LIMIT = (sizeof(mpc_int) <= 8) ? 32000000ULL : 16000000ULL;
	if (pending_mul_x_.size() >= AUTO_FLUSH_LIMIT) {
		flush_malicious_verifications();
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::mul_semi_honest(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (mani) {
		mani->cnt_round += 2;
		fetch_rand_double(sz, {}, mani);
		return;
	} else {
		runtime_mani->cnt_round += 2;
	}
	expand_buffer(sz, mani);
	if (sz < n) {
		std::vector<mpc_int> pdou(2 * sz, 0);
		fetch_rand_double(sz, pdou.data(), mani);

		std::vector<mpi::request> req;
		if (me != 0) {
			if (me <= mul_thres) {
				size_t begin(0), end(sz);
				for (size_t i(begin); i != end && !mani; ++i) {
					buf[me][i] = v1[i] * v2[i] + pdou[i << 1 | 1];
				}
				isend(req, 0, 0, buf[me].data() + begin, end - begin, mani);
			}
		} else {
			size_t begin(0), end(sz);
			for (size_t i(begin); i != end && !mani; ++i) {
				buf[0][i] = v1[i] * v2[i] + pdou[i << 1 | 1];
			}
			for (int i(1); i <= mul_thres; ++i) {
				recv(i, 0, buf[i].data() + begin, end - begin, mani);
			}
			const std::vector<int> share_ids =
				mpc_comm_detail::cyclic_share_ids(0, mul_thres + 1, n);
			std::vector<mpc_int*> shares;
			shares.reserve(mul_thres + 1);
			for (int fr = 0; fr <= mul_thres; ++fr) {
				shares.push_back(buf[fr].data() + begin);
			}
			sss2.reconstruct(share_ids, shares, res + begin, static_cast<int>(end - begin));
		}
		mpi::wait_all(req.begin(), req.end());
		broadcast(&res[0], sz, 0, mani);
		for (size_t i(0); i != sz && !mani; ++i) {
			res[i] -= pdou[i << 1];
		}
		return;
	}
	int seglen(sz / n);


	assert(sz != 0);
	std::vector<mpc_int> pdou(2 * sz, 0);
	fetch_rand_double(sz, pdou.data(), mani);

	std::vector<mpi::request> req;
	for (int who(0); who != n; ++who) {
		if (SHOULD_SEND(n, me, who, mul_thres)) {
			size_t begin(who * seglen), end(who == n - 1 ? sz : begin + seglen);
			for (size_t i(begin); i != end && !mani; ++i) {
				buf[who][i] = v1[i] * v2[i] + pdou[i << 1 | 1];
			}
			if (who != me) {
				isend(req, who, 0, buf[who].data() + begin, end - begin, mani);
			}
		}
	}
	{
		size_t begin(me * seglen), end(me == n - 1 ? sz : begin + seglen);
		for (int i(1); i <= mul_thres; ++i) {
			int fr((me + i) % n);
			recv(fr, 0, buf[fr].data() + begin, end - begin, mani);
		}
		if (!mani) {
			const std::vector<int> share_ids =
				mpc_comm_detail::cyclic_share_ids(me, mul_thres + 1, n);
			std::vector<mpc_int*> shares;
			shares.reserve(mul_thres + 1);
			for (int off = 0; off <= mul_thres; ++off) {
				int fr = (me + off) % n;
				shares.push_back(buf[fr].data() + begin);
			}
			sss2.reconstruct(share_ids, shares, res + begin, static_cast<int>(end - begin));
		}
	}
	mpi::wait_all(req.begin(), req.end());
	for (int who(0); who != n; ++who) {
		size_t begin(who * seglen), end(who == n - 1 ? sz : begin + seglen);
		broadcast(&res[begin], end - begin, who, mani);
	}
	for (int i(0); i != sz && !mani; ++i) {
		res[i] -= pdou[i << 1];
	}
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::mul_pub(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani) {
	RECORD;
	mpc_int res = mul(v1, v2, mani);
	recon(res, mani);
	return res;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::mul_pub(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	mul(v1, v2, res, sz, mani);
	recon(res, sz, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::expand_buffer(size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		if (n * sz * sizeof(mpc_int) > mani->cnt_buffer) {
			mani->cnt_buffer = n * sz * sizeof(mpc_int);
		}
	} else {
		if (n * sz * sizeof(mpc_int) > runtime_mani->cnt_buffer) {
			runtime_mani->cnt_buffer = n * sz * sizeof(mpc_int);
		}
	}
	if (sz > buf[0].size()) {
		for (int i(0); i != n; ++i) {
			buf[i].resize(sz);
		}
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::generate_random_shares_dn07(mpc_int* out, size_t count, bool verify_vss,
	mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (count == 0) return;
	const size_t g = static_cast<size_t>(dn_extract_g_);
	const size_t total_needed = count + (verify_vss ? 1 : 0);
	const size_t num_batches = (total_needed + g - 1) / g;
	auto& counters = *(mani ? mani : runtime_mani);
	counters.cnt_round += 1;
	if (mani) {
		counters.cnt_comm += static_cast<size_t>(n - 1) * num_batches * sizeof(mpc_int);
		if (verify_vss) {
			std::vector<const mpc_int*> ptrs{nullptr};
			std::vector<mpc_int> masks{mpc_int(0)};
			verify_batch_shares_raw(ptrs, masks, count, 1,
				"malicious random sharing: inconsistent dealer shares", mani);
		}
		return;
	}

	constexpr size_t CHUNK_BATCHES = 65536;
	mpc_int mask_share(0);
	std::vector<mpc_int> shares(n);
	for (size_t batch_base = 0; batch_base < num_batches; batch_base += CHUNK_BATCHES) {
		const size_t cb = std::min(CHUNK_BATCHES, num_batches - batch_base);
		std::vector<std::vector<mpc_int>> send_bufs(n);
		std::vector<std::vector<mpc_int>> recv_bufs(n, std::vector<mpc_int>(cb));
		for (int p = 0; p < n; ++p) {
			if (p != me) send_bufs[p].resize(cb);
		}
		std::vector<mpi::request> reqs;
		reqs.reserve(2 * static_cast<size_t>(n - 1));
		for (int peer = 0; peer < n; ++peer) {
			if (peer == me) continue;
			reqs.push_back(world.irecv(peer, 17, recv_bufs[peer].data(), cb));
		}
		for (size_t b = 0; b < cb; ++b) {
			const mpc_int secret = rand_uniform(mpc_int(), private_rng);
			share_secret_fast_t(secret, shares.data());
			recv_bufs[me][b] = shares[me];
			for (int p = 0; p < n; ++p) {
				if (p != me) send_bufs[p][b] = shares[p];
			}
		}
		for (int peer = 0; peer < n; ++peer) {
			if (peer == me) continue;
			reqs.push_back(world.isend(peer, 17, send_bufs[peer].data(), cb));
			counters.cnt_comm += cb * sizeof(mpc_int);
		}
		mpi::wait_all(reqs.begin(), reqs.end());

		for (size_t b = 0; b < cb; ++b) {
			const size_t base_idx = (batch_base + b) * g;
			for (size_t r = 0; r < g; ++r) {
				const size_t idx = base_idx + r;
				if (idx >= total_needed) break;
				const auto& vrow = vandermonde_[r];
				mpc_int acc(0);
				for (int d = 0; d < n; ++d) {
					acc += vrow[d] * recv_bufs[d][b];
				}
				if (idx < count) out[idx] = acc;
				else mask_share = acc;
			}
		}
	}

	if (verify_vss) {
		std::vector<const mpc_int*> ptrs{out};
		std::vector<mpc_int> masks{mask_share};
		verify_batch_shares_raw(ptrs, masks, count, 1,
			"malicious random sharing: inconsistent dealer shares", nullptr);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::generate_double_shares_dn07(mpc_int* out_pairs, size_t count, bool verify_vss,
	mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (count == 0) return;
	const size_t g = static_cast<size_t>(dn_extract_g_);
	const size_t total_needed = count + (verify_vss ? 1 : 0);
	const size_t num_batches = (total_needed + g - 1) / g;
	auto& counters = *(mani ? mani : runtime_mani);
	counters.cnt_round += 1;
	if (mani) {
		counters.cnt_comm += static_cast<size_t>(n - 1) * (2 * num_batches) * sizeof(mpc_int);
		if (verify_vss) {
			std::vector<const mpc_int*> ptrs{nullptr};
			std::vector<mpc_int> masks{mpc_int(0)};
			verify_batch_shares_raw(ptrs, masks, count, 2,
				"malicious double sharing: inconsistent degree-t dealer shares", mani);
		}
		return;
	}

	constexpr size_t CHUNK_BATCHES = 32768;
	mpc_int mask_t(0);
	std::vector<mpc_int> shares_t(n), shares_2t(n);
	for (size_t batch_base = 0; batch_base < num_batches; batch_base += CHUNK_BATCHES) {
		const size_t cb = std::min(CHUNK_BATCHES, num_batches - batch_base);
		const size_t elems = 2 * cb;
		std::vector<std::vector<mpc_int>> send_bufs(n);
		std::vector<std::vector<mpc_int>> recv_bufs(n, std::vector<mpc_int>(elems));
		for (int p = 0; p < n; ++p) {
			if (p != me) send_bufs[p].resize(elems);
		}
		std::vector<mpi::request> reqs;
		reqs.reserve(2 * static_cast<size_t>(n - 1));
		for (int peer = 0; peer < n; ++peer) {
			if (peer == me) continue;
			reqs.push_back(world.irecv(peer, 17, recv_bufs[peer].data(), elems));
		}
		for (size_t b = 0; b < cb; ++b) {
			const mpc_int secret = rand_uniform(mpc_int(), private_rng);
			share_secret_fast_t(secret, shares_t.data());
			share_secret_fast_2t(secret, shares_2t.data());
			recv_bufs[me][2 * b] = shares_t[me];
			recv_bufs[me][2 * b + 1] = shares_2t[me];
			for (int p = 0; p < n; ++p) {
				if (p != me) {
					send_bufs[p][2 * b] = shares_t[p];
					send_bufs[p][2 * b + 1] = shares_2t[p];
				}
			}
		}
		for (int peer = 0; peer < n; ++peer) {
			if (peer == me) continue;
			reqs.push_back(world.isend(peer, 17, send_bufs[peer].data(), elems));
			counters.cnt_comm += elems * sizeof(mpc_int);
		}
		mpi::wait_all(reqs.begin(), reqs.end());

		for (size_t b = 0; b < cb; ++b) {
			const size_t base_idx = (batch_base + b) * g;
			for (size_t r = 0; r < g; ++r) {
				const size_t idx = base_idx + r;
				if (idx >= total_needed) break;
				const auto& vrow = vandermonde_[r];
				mpc_int acc_t(0), acc_2t(0);
				for (int d = 0; d < n; ++d) {
					acc_t += vrow[d] * recv_bufs[d][2 * b];
					acc_2t += vrow[d] * recv_bufs[d][2 * b + 1];
				}
				if (idx < count) {
					out_pairs[2 * idx] = acc_t;
					out_pairs[2 * idx + 1] = acc_2t;
				} else {
					mask_t = acc_t;
				}
			}
		}
	}

	if (verify_vss) {
		// Verify degree-t codeword consistency on all [r]_t shares. Any error in
		// [r]_{2t} or secret mismatch reduces to an additive error caught by
		// flush_malicious_verifications() (GSZ20/BGIN19).
		std::vector<const mpc_int*> ptrs{out_pairs};
		std::vector<mpc_int> masks{mask_t};
		verify_batch_shares_raw(ptrs, masks, count, 2,
			"malicious double sharing: inconsistent degree-t dealer shares", nullptr);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::joint_random_shares(mpc_int* out, size_t count, mpc_manifest<mpc_int>* mani) {
	generate_random_shares_dn07(out, count, /*verify_vss=*/true, mani);
}

template<typename mpc_int>
std::vector<mpc_int> mpc_comm<mpc_int>::public_challenges_raw(size_t count, mpc_manifest<mpc_int>* mani) {
	if (!is_malicious()) throw std::logic_error("public_challenges requires malicious MPC");
	if (count == 0) return {};
	std::vector<mpc_int> values(mani ? 0 : count, mpc_int(0));
	generate_random_shares_dn07(mani ? nullptr : values.data(), count, /*verify_vss=*/false, mani);
	open_public_checked_raw(mani ? nullptr : values.data(), count, thres, sss, mani);
	return values;
}

template<typename mpc_int>
std::vector<mpc_int> mpc_comm<mpc_int>::public_challenges(size_t count, mpc_manifest<mpc_int>* mani) {
	if (!is_malicious()) throw std::logic_error("public_challenges requires malicious MPC");
	if (!mani) flush_malicious_verifications();
	return public_challenges_raw(count, mani);
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::public_challenge(mpc_manifest<mpc_int>* mani) {
	auto values = public_challenges(1, mani);
	return mani ? mpc_int(0) : values[0];
}

template<typename mpc_int>
void mpc_comm<mpc_int>::prepare_rand(size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (sz == 0) return;
	if (is_malicious()) {
		(mani ? mani : runtime_mani)->cnt_rand += sz;
		if (mani) {
			generate_random_shares_dn07(nullptr, sz, /*verify_vss=*/true, mani);
			return;
		}
		const size_t start = rand.size();
		rand.resize(start + sz);
		generate_random_shares_dn07(rand.data() + start, sz, /*verify_vss=*/true, nullptr);
		return;
	}
	size_t seglen(sz / n);
	expand_buffer(sz, mani);
	if (mani) {
		int tmp_rnd = mani->cnt_round;
		mani->cnt_rand += sz;
	} else {
		runtime_mani->cnt_round += 1;
		runtime_mani->cnt_rand += sz;
	}
	rand.resize(rand.size() + sz);
	mpc_int* pout = &rand[rand.size() - sz];
	std::vector<mpi::request> req;
	for (int who(0); who != n; ++who) {
		if (!SHOULD_SEND(n, me, who, thres)) continue;
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		for (size_t i(begin); i != end && !mani; ++i) {
			mpc_int t = rand_uniform(mpc_int(), eng);
			polynomial P = sss.share(t, eng);
			for (int to(0); to != n; ++to) {
				buf[to][i] = P(to + 1);
			}
		}
		for (int to(0); to != n; ++to) {
			if (to != me)
				isend(req, to, 0, buf[to].data() + begin, end - begin, mani);
		}
	}
	for (int who(0); who != n; ++who) {
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		if (who != me) recv(who, 0, &pout[begin], end - begin, mani);
		else for (size_t i(begin); i != end && !mani; ++i) pout[i] = buf[me][i];
		for (int i(1); i <= thres; ++i) {
			int fr(who + i);
			if (fr >= n) fr -= n;
			if (fr != me)
				recv(fr, 0, buf[fr].data() + begin, end - begin, mani);
			for (int j(begin); j != end && !mani; ++j) pout[j] += buf[fr][j];
		}
	}
	mpi::wait_all(req.begin(), req.end());
	if (mani) rand.resize(rand.size() - sz);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::prepare_rand(int who, size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (sz == 0) return;
	if (is_malicious()) {
		(void)who;
		prepare_rand(sz, mani);
		return;
	}
	expand_buffer(sz, mani);
	if (mani) {
		mani->cnt_rand += sz;
	} else {
		runtime_mani->cnt_rand += sz;
		runtime_mani->cnt_round += 1;
	}
	rand.resize(rand.size() + sz);
	mpc_int* pout = &rand[rand.size() - sz];
	std::vector<mpi::request> req;
	if (SHOULD_SEND(n, me, who, thres)) {
		for (size_t i(0); i != sz && !mani; ++i) {
			mpc_int t = rand_uniform(mpc_int(), eng);
			polynomial P = sss.share(t, eng);
			pout[i] = P(me + 1);
			for (int to(0); to != n; ++to) {
				buf[to][i] = P(to + 1);
			}
		}
		for (int to(0); to != n; ++to) {
			if (to != me)
				isend(req, to, 0, buf[to].data(), sz, mani);
		}
	}
	if (who != me) recv(who, 0, &pout[0], sz, mani);
	else for (int i(0); i != sz && !mani; ++i) pout[i] = buf[me][i];
	for (int i(1); i <= thres; ++i) {
		int fr(who + i);
		if (fr >= n) fr -= n;
		if (fr != me) recv(fr, 0, buf[fr].data(), sz, mani);
		for (size_t i(0); i != sz && !mani; ++i) pout[i] += buf[fr][i];
	}
	mpi::wait_all(req.begin(), req.end());
	if (mani) rand.resize(rand.size() - sz);
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::degree_two_t_zero(const mpc_int* independent_polynomials) const {
	// Z(X) = sum_{j=1}^t X^j R_j(X). Even given t recipients' rows, each
	// independent R_j retains a random multiple of their common vanishing
	// polynomial. The t monomials therefore mask every remaining coefficient.
	mpc_int result = 0;
	const mpc_int x = me + 1;
	for (int j = thres; j > 0; --j) result = (result + independent_polynomials[j - 1]) * x;
	return result;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::prepare_rand_double(size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (sz == 0) return;
	if (is_malicious()) {
		(mani ? mani : runtime_mani)->cnt_rand_double += sz;
		if (mani) {
			generate_double_shares_dn07(nullptr, sz, /*verify_vss=*/true, mani);
			return;
		}
		const size_t start = rand_double.size();
		rand_double.resize(start + 2 * sz);
		generate_double_shares_dn07(rand_double.data() + start, sz, /*verify_vss=*/true, nullptr);
		return;
	}
	expand_buffer(2 * sz, mani);
	size_t seglen(sz / n);
	if (mani) {
		mani->cnt_rand_double += sz;
		return;
	} else {
		runtime_mani->cnt_rand_double += sz;
		runtime_mani->cnt_round += 1;
	}
	rand_double.resize(rand_double.size() + 2 * sz);
	mpc_int* pout = &rand_double[rand_double.size() - 2 * sz];
	std::vector<mpi::request> req;
	for (int who(0); who != n; ++who) {
		if (!SHOULD_SEND(n, me, who, thres)) continue;
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		for (size_t i(begin); i != end && !mani; ++i) {
			mpc_int t = rand_uniform(mpc_int(), eng);
			polynomial P = sss.share(t, eng);
			polynomial P2 = sss2.share(t, eng);
			for (int to(0); to != n; ++to) {
				buf[to][i << 1] = P(to + 1);
				buf[to][(i << 1) | 1] = P2(to + 1);
			}
		}
		for (int to(0); to != n; ++to) {
			if (to != me)
				isend(req, to, 0, buf[to].data() + (begin << 1), 2 * (end - begin), mani);
		}
	}
	for (int who(0); who != n; ++who) {
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		if (who != me) recv(who, 0, &pout[begin << 1], 2 * (end - begin), mani);
		else for (int i(begin << 1); i != (end << 1) && !mani; ++i) pout[i] = buf[me][i];
		for (int i(1); i <= thres; ++i) {
			int fr(who + i);
			if (fr >= n) fr -= n;
			if (fr != me)
				recv(fr, 0, buf[fr].data() + (begin << 1), 2 * (end - begin), mani);
			for (size_t j(begin << 1); j != (end << 1) && !mani; ++j) pout[j] += buf[fr][j];
		}
	}
	mpi::wait_all(req.begin(), req.end());
	if (mani) rand_double.resize(rand_double.size() - 2 * sz);
}

template <typename mpc_int>
inline void mpc_comm<mpc_int>::prepare_rand_digit(size_t sz, int base, mpc_manifest<mpc_int> *mani) {
	RECORD;
	const int factor = 4;
	int bitlen = 0;
	while ((1 << bitlen) < base) ++bitlen;
	
	vectors<mpc_int> bits(factor * sz, bitlen);
	
	if (mani) {// std::cout << "fetching random bits..." << std::endl;
		if (mani->cnt_rand_digit.find(base) == mani->cnt_rand_digit.end())
			mani->cnt_rand_digit[base] = 0;
		mani->cnt_rand_digit[base] += sz;
		if (base == (1 << bitlen)) {
			bits.resize(sz, bitlen);
			fetch_rand_bit(sz * bitlen, bits.data(), mani);
			return;
		}
		fetch_rand_bit(factor * sz * bitlen, bits.data(), mani);
		vectors<mpc_int> onehot = demux(bits, mani);
		std::vector<mpc_int> geq(factor * sz);
		recon(geq.data(), factor * sz, mani);
		return;
	}
	// std::cout << "fetching random bits..." << std::endl;
	if (base == (1 << bitlen)) {
		bits.resize(sz, bitlen);
		fetch_rand_bit(sz * bitlen, bits.data());
		for (int i = 0; i != sz; ++i) {
			mpc_int val = mpc_int(0);
			for (int j = bitlen - 1; j >= 0; --j) {
				val = val * mpc_int(2) + bits[i][j];
			}
			rand_digit[base].push_back(val);
		}
		return;
	}
	fetch_rand_bit(factor * sz * bitlen, bits.data());
	vectors<mpc_int> onehot = demux(bits);
	std::vector<mpc_int> geq(factor * sz);
	for (int i = 0; i != factor * sz; ++i) {
		geq[i] = mpc_int(0);
		for (int j = base; j < (1 << bitlen); ++j) {
			geq[i] += onehot[i][j];
		}
	}
	recon(geq.data(), factor * sz);
	int cnt_succ = 0;
	for (int i = 0; i != factor * sz && cnt_succ < sz; ++i) {
		if (geq[i].is_zero()) {
			++cnt_succ;
			mpc_int val = mpc_int(0);
			for (int j = bitlen - 1; j >= 0; --j) {
				val = val * mpc_int(2) + bits[i][j];
			}
			rand_digit[base].push_back(val);
		}
	}
	if (cnt_succ < sz) {
		prepare_rand_digit(sz - cnt_succ, base);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::prepare_rand_bit(size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (sz == 0) return;
	if (is_malicious()) {
		(mani ? mani : runtime_mani)->cnt_rand_bit += sz;
		std::vector<mpc_int> r(mani ? 0 : sz), squares(mani ? 0 : sz);
		fetch_rand(sz, r.data(), mani);
		std::vector<mpc_int> ds_pairs(mani ? 0 : 2 * sz);
		generate_double_shares_dn07(ds_pairs.data(), sz, /*verify_vss=*/true, mani);
		if (mani) {
			dn_reduce_raw(nullptr, nullptr, sz, mani);
			open_public_checked_raw(nullptr, sz, thres, sss, mani);
			return;
		}
		const size_t prev_sz = pending_mul_x_.size();
		pending_mul_x_.resize(prev_sz + sz);
		pending_mul_y_.resize(prev_sz + sz);
		std::copy_n(r.data(), sz, pending_mul_x_.data() + prev_sz);
		std::copy_n(r.data(), sz, pending_mul_y_.data() + prev_sz);
		for (size_t i = 0; i < sz; ++i) squares[i] = r[i] * r[i];
		dn_reduce_raw(squares.data(), ds_pairs.data(), sz, nullptr);
		pending_mul_z_.resize(prev_sz + sz);
		std::copy_n(squares.data(), sz, pending_mul_z_.data() + prev_sz);
		recon_malicious(squares.data(), sz, nullptr);
		const mpc_int inv_two = mpc_int(2).inverse();
		size_t missing = 0;
		for (size_t i = 0; i < sz; ++i) {
			if (squares[i].is_zero()) { ++missing; continue; }
			auto root = squares[i].sqrt();
			if (root * root != squares[i]) throw std::runtime_error("invalid random square");
			rand_bit.push_back((r[i] / root + mpc_int(1)) * inv_two);
		}
		if (missing) prepare_rand_bit(missing);
		return;
	}
	int seglen(sz / n);
	std::vector<mpi::request> req;
	expand_buffer(sz, mani);
	if (mani) {
		int tmp_rnd = mani->cnt_round;
		mani->cnt_rand_bit += sz;
		prepare_rand(sz, mani);
		for (int who(0); who != n; ++who) {
			if (!SHOULD_SEND(n, me, who, mul_thres)) continue;
			size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
			if (who != me)
				isend(req, who, 0, buf[who].data() + begin, end - begin, mani);
		}
		{
			size_t begin(seglen * me), end(me == n - 1 ? sz : begin + seglen);
			for (int i(1); i <= mul_thres; ++i) {
				int fr(me + i);
				if (fr >= n) fr -= n;
				recv(fr, 0, buf[fr].data() + begin, end - begin, mani);
			}
		}
		static const mpc_int inv_two(mpc_int(2).inverse());
		int next(0);
		for (int who(0); who != n; ++who) {
			size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
			broadcast({}, end - begin, who, mani);
		}
		mani->cnt_round = tmp_rnd;
		return;
	} else {
		runtime_mani->cnt_rand_bit += sz;
		runtime_mani->cnt_round += 1;
	}
	if (!ALLOW_AUTO_FIX) {
		if (rand.size() < sz) {
			std::cerr << std::endl << "prepare_rand_bit: Not enough random numbers!" << std::endl;
			throw "prepare_rand_bit: Not enough random numbers!";
		}
		//assert(rand.size() >= sz);
	} else if (rand.size() < sz) {
		prepare_rand(sz);
		if (rand.size() < sz) {
			std::cerr << std::endl << "prepare_rand_bit: Not enough random numbers!" << std::endl;
			std::cerr << std::endl << "prepare_rand_bit: Auto-fix fail! (Manifest wrong?)" << std::endl;
			throw "prepare_rand_bit: Not enough random numbers!";
		}
		//prepare_rand(sz, mani); // AUTO fix
	}
	std::vector<mpc_int> rand_val(sz);
	fetch_rand(sz, rand_val.data(), mani);
	rand_bit.resize(rand_bit.size() + sz);
	mpc_int* pout = &rand_bit[rand_bit.size() - sz];
	for (int who(0); who != n; ++who) {
		if (!SHOULD_SEND(n, me, who, mul_thres)) continue;
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		for (int i(begin); i != end; ++i) {
			buf[who][i] = rand_val[i] * rand_val[i];
		}
		if (who != me)
			isend(req, who, 0, buf[who].data() + begin, end - begin);
	}
	{
		size_t begin(seglen * me), end(me == n - 1 ? sz : begin + seglen);
		for (int i(1); i <= mul_thres; ++i) {
			int fr(me + i);
			if (fr >= n) fr -= n;
			recv(fr, 0, buf[fr].data() + begin, end - begin);
		}
		if (!mani) {
			std::vector<mpc_int> opened(end - begin);
			const std::vector<int> share_ids =
				mpc_comm_detail::cyclic_share_ids(me, mul_thres + 1, n);
			std::vector<mpc_int*> shares;
			shares.reserve(mul_thres + 1);
			for (int j = 0; j <= mul_thres; ++j) {
				int fr = me + j;
				if (fr >= n) fr -= n;
				shares.push_back(buf[fr].data() + begin);
			}
			if (!reconstruct_checked(share_ids, shares, opened.data(), end - begin, mul_thres, sss2)) {
				throw std::runtime_error("malicious rand_bit: inconsistent squared random opening");
			}
			for (size_t off = 0; off != end - begin; ++off) {
				mpc_int t = opened[off];
				if (t.nonzero()) t = t.sqrt().inverse();
				pout[begin + off] = t;
			}
		}
	}
	mpi::wait_all(req.begin(), req.end());
	static const mpc_int inv_two(mpc_int(2).inverse());
	int next(0);
	for (int who(0); who != n; ++who) {
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		broadcast(&pout[begin], end - begin, who);
		for (int i(begin); i != end && !mani; ++i) {
			if (!pout[i].nonzero()) continue;
			pout[next++] = (pout[i] * rand_val[i] + mpc_int(1)) * inv_two;
		}
	}
	if (next != sz) {
		rand_bit.resize(rand_bit.size() - (sz - next));
		prepare_rand_bit(sz - next);
	}
}

template<typename mpc_int>
mpc_int mpc_comm<mpc_int>::fetch_rand(mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		prepare_rand(1, mani);
		return {};
	}
	if (!ALLOW_AUTO_FIX) {
		if (rand.size() < 1) {
			std::cerr << "fetch_rand: Not enough random numbers!" << std::endl;
			throw "fetch_rand: Not enough random numbers!";
		}
		assert(rand.size() >= 1);
	} else if (rand.size() < 1) {
		prepare_rand(1);
	}
	mpc_int ret = rand.back();
	rand.pop_back();
	return ret;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::fetch_rand(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		prepare_rand(sz, mani);
		return;
	}
	if (!ALLOW_AUTO_FIX) {
		if (rand.size() < sz) {
			std::cerr << std::endl << "fetch_rand: Not enough random numbers!" << std::endl;
			throw "fetch_rand: Not enough random numbers!";
		}
		assert(rand.size() >= sz);
	} else if (rand.size() < sz) {
		prepare_rand(sz);
	}
	auto iter = rand.rbegin();
	for (int i(0); i != sz; ++i) {
		res[i] = *iter++;
	}
	rand.erase(rand.end() - sz, rand.end());
}

template<typename mpc_int>
std::vector<mpc_int> mpc_comm<mpc_int>::fetch_rand_double(mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		prepare_rand_double(1, mani);
		return {0, 0};
	}
	if (!ALLOW_AUTO_FIX) {
		if (rand_double.size() < 2) {
			std::cerr << std::endl << "fetch_rand_double: Not enough random double numbers!" << std::endl;
			throw "fetch_rand_double: Not enough random double numbers!";
		}
		assert(rand_double.size() >= 2);
	} else if (rand_double.size() < 2) {
		prepare_rand_double(1);
	}
	std::vector<mpc_int> ret(2, 0);
	ret[1] = rand_double.back();
	rand_double.pop_back();
	ret[0] = rand_double.back();
	rand_double.pop_back();
	return ret;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::fetch_rand_double(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		prepare_rand_double(sz, mani);
		return;
	}
	if (!ALLOW_AUTO_FIX) {
		if (rand_double.size() < 2 * sz) {
			std::cerr << std::endl << "fetch_rand_double: Not enough random double numbers!" << std::endl;
			throw "fetch_rand_double: Not enough random double numbers!";
		}
		assert(rand_double.size() >= 2 * sz);
	} else if (rand_double.size() < 2 * sz) {
		prepare_rand_double(sz);
	}
	auto iter = rand_double.rbegin();
	for (size_t i(0); i != 2 * sz; i += 2) {
		res[i + 1] = *iter++;
		res[i] = *iter++;
	}
	rand_double.erase(rand_double.end() - 2 * sz, rand_double.end());
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::fetch_rand_bit(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		prepare_rand_bit(sz, mani);
		return;
	}
	while (rand_bit.size() < sz) {
		if (ALLOW_AUTO_FIX) {
			prepare_rand_bit(sz);
		} else {
			std::cerr << std::endl << "fetch_rand_bit: Not enough rand bit!" << std::endl;
			throw "fetch_rand_bit: Not enough rand bit!";
		}
	}
	auto iter = rand_bit.rbegin();
	for (size_t i(0); i != sz; ++i) {
		res[i] = *iter++;
	}
	rand_bit.erase(rand_bit.end() - sz, rand_bit.end());
}

template <typename mpc_int>
inline void mpc_comm<mpc_int>::fetch_rand_digit(size_t sz, int base, mpc_int *res, mpc_manifest<mpc_int> *mani)
{
	RECORD;
	if (mani) {
		prepare_rand_digit(sz, base, mani);
		return;
	}
	while (rand_digit[base].size() < sz) {
		if (ALLOW_AUTO_FIX) {
			prepare_rand_digit(sz, base);
		} else {
			std::cerr << "fetch_rand_digit: not enough rand_digit." << std::endl;
			throw std::runtime_error("fetch_rand_digit: not enough rand_digit.");
		}
	}
	auto &v = rand_digit[base];
	std::copy_n(v.end() - sz, sz, res);
	v.erase(v.end() - sz, v.end());
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::clear_run_mani() {
	*runtime_mani = mpc_manifest<mpc_int>(security_);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::clear_resource() {
	rand.clear();
	rand_bit.clear();
	rand_double.clear();
	pending_mul_x_.clear();
	pending_mul_y_.clear();
	pending_mul_z_.clear();
	dn_transcript_reset();
	clear_perm_mat_resources<mpc_int>(this);
	clear_keller_shuffle_resources<mpc_int>(this);
	clear_keller_based_shuffle_resources<mpc_int>(this);
}

template<typename mpc_int>
inline typename mpc_comm<mpc_int>::RandResourceCounts mpc_comm<mpc_int>::get_rand_resource_counts() const {
	RandResourceCounts r;
	r.rand_size = rand.size();
	r.rand_double_pairs = rand_double.size() / 2;
	r.rand_bit_size = rand_bit.size();
	return r;
}

template <typename mpc_int>
inline vectors<mpc_int> mpc_comm<mpc_int>::demux(vectors<mpc_int> bits, mpc_manifest<mpc_int> *mani)
{
	size_t num = bits.num, len = bits.len;
    if (mani) {
		if (len == 1) {
			vectors<mpc_int> res(num, 2);
			return res;
		}
		int left_len = len / 2, right_len = len - left_len;
		vectors<mpc_int> left(num, left_len), right(num, right_len);
		DECLARE_MANIFEST(mpc_int);
		DO_PARALLEL_MANI(*this);
		vectors<mpc_int> left_res = demux(left, mani);
		STAGE_PARALLEL_MANI(*this);
		vectors<mpc_int> right_res = demux(right, mani);
		END_PARALLEL_MANI(*this);

		// tensor product
		vectors<mpc_int> res(num, left_res.len * right_res.len);
		if (is_malicious()) mul(nullptr, nullptr, nullptr, res.num * res.len, mani);
		else reduce(res.data(), res.num * res.len, mani);
		return res;
	}
	if (len == 1) {
		vectors<mpc_int> res(num, 2);
		for (size_t i(0); i != num; ++i) {
			res[i][0] = mpc_int(1) - bits[i][0];
			res[i][1] = bits[i][0];
		}
		return res;
	}
	int left_len = len / 2, right_len = len - left_len;
	vectors<mpc_int> left(num, left_len), right(num, right_len);
	for (size_t i(0); i != num; ++i) {
		for (int j(0); j != left_len; ++j) {
			left[i][j] = bits[i][j];
		}
		for (int j(0); j != right_len; ++j) {
			right[i][j] = bits[i][left_len + j];
		}
	}
	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(*this);
	vectors<mpc_int> left_res = demux(left);
	STAGE_PARALLEL_MANI(*this);
	vectors<mpc_int> right_res = demux(right);
	END_PARALLEL_MANI(*this);

	// tensor product
	vectors<mpc_int> res(num, left_res.len * right_res.len);
	if (is_malicious()) {
		const size_t total = res.num * res.len;
		std::vector<mpc_int> lhs(total), rhs(total);
		for (size_t i(0); i != num; ++i) {
			for (int j(0); j != left_res.len; ++j) {
				for (int k(0); k != right_res.len; ++k) {
					const size_t pos = i * res.len + static_cast<size_t>(k) * left_res.len + j;
					lhs[pos] = left_res[i][j];
					rhs[pos] = right_res[i][k];
				}
			}
		}
		mul(lhs.data(), rhs.data(), res.data(), total);
	} else {
		for (size_t i(0); i != num; ++i) {
			for (int j(0); j != left_res.len; ++j) {
				for (int k(0); k != right_res.len; ++k) {
					res[i][k * left_res.len + j] = left_res[i][j] * right_res[i][k];
				}
			}
		}
		reduce(res.data(), res.num * res.len);
	}
	return res;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::prepare(mpc_manifest<mpc_int> realmani, bool output, bool incremental)
{
	mpc_manifest<mpc_int>* mani = nullptr; // DO NOT USE THIS
	if (realmani.security != security_) {
		throw std::runtime_error("mpc_comm::prepare: manifest security model mismatch");
	}
	*backup_mani = realmani;
	if (output) std::cout << "Preparing rand..." << std::flush;
	if (!incremental) {
		if (realmani.cnt_rand <= rand.size()) realmani.cnt_rand = 0;
		else realmani.cnt_rand -= rand.size();
	}
	DECLARE_MANIFEST(mpc_int);
	clock_t t = clock();
	DO_PARALLEL_MANI(*this);
	if (is_malicious()) {
		// DN07 generators chunk internal MPI buffers automatically, so invoke once
		// to run a single batched VSS check over the entire pool.
		prepare_rand(realmani.cnt_rand);
		STAGE_PARALLEL_MANI(*this);
	} else {
		while (realmani.cnt_rand >= 1000000) {
			prepare_rand(1000000);
			realmani.cnt_rand -= 1000000;
			STAGE_PARALLEL_MANI(*this);
		}
		prepare_rand(realmani.cnt_rand);
		STAGE_PARALLEL_MANI(*this);
	}

	if (output) {
		std::cout << "\t done in " << clock() - t << "." << std::endl;
		std::cout << "Preparing rand_double..." << std::flush;
		t = clock();
	}


	if (!incremental) {
		if (realmani.cnt_rand_double <= rand_double.size() / iterator_double<mpc_int>().size()) realmani.cnt_rand_double = 0;
		else realmani.cnt_rand_double -= rand_double.size() / iterator_double<mpc_int>().size();
	}
	if (is_malicious()) {
		prepare_rand_double(realmani.cnt_rand_double);
	} else {
		while (realmani.cnt_rand_double >= 500000) {
			prepare_rand_double(500000);
			realmani.cnt_rand_double -= 500000;
			STAGE_PARALLEL_MANI(*this);
		}
		prepare_rand_double(realmani.cnt_rand_double);
	}
	if (output) {
		std::cout << "\t done in " << clock() - t << "." << std::endl;
		std::cout << "Preparing rand_bit..." << std::flush;
		t = clock();
	}
	STAGE_PARALLEL_MANI(*this);
	END_PARALLEL_MANI(*this);


	
	DO_PARALLEL_MANI(*this);
	if (!incremental) {
		if (realmani.cnt_rand_bit <= rand_bit.size()) realmani.cnt_rand_bit = 0;
		else realmani.cnt_rand_bit -= rand_bit.size();
	}
	prepare_rand_bit(realmani.cnt_rand_bit);
	if (output) {
		std::cout << "\t done in " << clock() - t << "." << std::endl;
		t = clock();
	}
	STAGE_PARALLEL_MANI(*this);
	END_PARALLEL_MANI(*this);

	DO_PARALLEL_MANI(*this);
	for (const auto& base : realmani.cnt_rand_digit) {
		prepare_rand_digit(base.second, base.first);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	realmani.cnt_rand_digit.clear();

	DO_PARALLEL_MANI(*this);
	clear_perm_mat_resources<mpc_int>(this);
	for (const auto& d : realmani.perm_mat_descriptors) {
		instantiate_perm_mat_resources<mpc_int>(*this, d);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	realmani.perm_mat_descriptors.clear();

	DO_PARALLEL_MANI(*this);
	clear_keller_shuffle_resources<mpc_int>(this);
	for (const auto& d : realmani.keller_shuffle_descriptors) {
		instantiate_keller_shuffle_resources<mpc_int>(*this, d);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	realmani.keller_shuffle_descriptors.clear();

	DO_PARALLEL_MANI(*this);
	clear_keller_based_shuffle_resources<mpc_int>(this);
	for (const auto& d : realmani.keller_based_shuffle_descriptors) {
		instantiate_keller_based_shuffle_resources<mpc_int>(*this, d);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	realmani.keller_based_shuffle_descriptors.clear();
}

template<typename mpc_int>
inline mpc_int mpc_comm<mpc_int>::peek(const mpc_int& val) {
	RECORD;
	auto mani = runtime_mani;
	mpc_int copy = val;
	recon(copy);
	runtime_mani = mani;
	return copy;
}
template<typename mpc_int>
inline std::vector<mpc_int> mpc_comm<mpc_int>::peek(const mpc_int val[], size_t sz) {
	RECORD;
	auto mani = runtime_mani;
	std::vector<mpc_int> copy(val, val + sz);
	recon(copy.data(), sz);
	runtime_mani = mani;
	return copy;
}

template<typename mpc_int>
inline vectors<mpc_int> mpc_comm<mpc_int>::peek(const vectors<mpc_int> v)
{
	RECORD;
	auto mani = runtime_mani;
	vectors<mpc_int> ret = v;
	recon(ret);
	runtime_mani = mani;
	return ret;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::peek(const std::string& name, mpc_int val) {
	RECORD;
	auto mani = runtime_mani;
	std::cout << name << " = " << peek(val) << std::endl;
	runtime_mani = mani;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::peek(const std::string& name, const mpc_int* beg, const mpc_int* end) {
	RECORD;
	auto mani = runtime_mani;
	std::cout << name << " = ";
	for (const mpc_int* ptr(beg); ptr != end; ++ptr) {
		std::cout << peek(*ptr) << " ";
	} std::cout << std::endl;
	runtime_mani = mani;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::peek(const std::string& name, const vectors<mpc_int>& v) {
	RECORD;
	auto mani = runtime_mani;
	std::cout << name << " = " << peek(v) << std::endl;
	runtime_mani = mani;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::peek(const std::string& name, const std::vector<mpc_int>& v)
{
	RECORD;
	peek(name, v.data(), v.data() + v.size());
}






// This method updates ONLY cnt_comm.
template<typename mpc_int>
inline void mpc_comm<mpc_int>::send(int who, int tag, mpc_int val, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_comm += sizeof(mpc_int);
	} else {
		world.send(who, tag, val);
		runtime_mani->cnt_comm += sizeof(mpc_int);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recv(int who, int tag, mpc_int& val, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (!mani) world.recv(who, tag, val);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::send(int who, int tag, mpc_int* val, size_t n, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_comm += n * sizeof(mpc_int);
	} else {
		world.send(who, tag, val, n);
		runtime_mani->cnt_comm += n * sizeof(mpc_int);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recv(int who, int tag, mpc_int* val, size_t n, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (!mani) world.recv(who, tag, val, n);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::send(int who, int tag, int* val, size_t n, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_comm += n * sizeof(int);
	} else {
		world.send(who, tag, val, n);
		runtime_mani->cnt_comm += n * sizeof(int);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recv(int who, int tag, int* val, size_t n, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (!mani) world.recv(who, tag, val, n);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::send(int who, int tag, unsigned char* val, size_t n, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_comm += n * sizeof(unsigned char);
	} else {
		world.send(who, tag, val, n);
		runtime_mani->cnt_comm += n * sizeof(unsigned char);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::recv(int who, int tag, unsigned char* val, size_t n, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (!mani) world.recv(who, tag, val, n);
}



template<typename mpc_int>
inline void mpc_comm<mpc_int>::isend(std::vector<mpi::request>& req, int who, int tag, mpc_int val, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) {
		mani->cnt_comm += sizeof(mpc_int);
	} else {
		req.push_back(world.isend(who, tag, val));
		runtime_mani->cnt_comm += sizeof(mpc_int);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::isend(std::vector<mpi::request>& req, int who, int tag, mpc_int* val, size_t n, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (mani) mani->cnt_comm += n * sizeof(mpc_int);
	else {
		req.push_back(world.isend(who, tag, val, n));
		runtime_mani->cnt_comm += n * sizeof(mpc_int);
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::agree_or_throw(bool ok, const char* message, mpc_manifest<mpc_int>* mani) {
	auto& counters = *(mani ? mani : runtime_mani);
	counters.cnt_round += thres + 1;
	if (mani) counters.cnt_comm += static_cast<size_t>(n - 1) * (thres + 1);
	else if (!authenticated->agree(ok, counters.cnt_comm)) throw std::runtime_error(message);
}

template<typename mpc_int>
std::vector<mpc_int> mpc_comm<mpc_int>::broadcast_fields(const mpc_int* local,
	const std::vector<int>& counts, mpc_manifest<mpc_int>* mani) {
	if (!authenticated || counts.size() != static_cast<size_t>(n))
		throw std::invalid_argument("broadcast_fields requires a malicious communicator and one count per rank");
	const size_t width = (mpc_int::bit_length() + 7) / 8;
	std::vector<size_t> sizes(n);
	for (int i = 0; i < n; ++i) {
		if (counts[i] < 0) throw std::invalid_argument("negative broadcast count");
		sizes[i] = static_cast<size_t>(counts[i]) * width;
	}
	auto& counters = *(mani ? mani : runtime_mani);
	const size_t largest = *std::max_element(sizes.begin(), sizes.end());
	const size_t frames = 1 + (largest ? largest - 1 : 0) / std::numeric_limits<int>::max();
	counters.cnt_round += frames + 1 + thres + 1; // payload, signed transcript, abort agreement
	if (mani) {
		counters.cnt_comm += (sizes[me] + authenticated_broadcast::signature_size + thres + 1) * (n - 1);
		return {};
	}
	std::vector<unsigned char> payload(sizes[me]);
	bool ok = true;
	for (int i = 0; i < counts[me]; ++i) {
		auto x = local[i].val;
		if (x >= mpc_int::modulo()) ok = false;
		for (size_t j = width; j > 0; --j) {
			payload[static_cast<size_t>(i) * width + j - 1] = static_cast<unsigned char>(x & 255);
			x >>= 8;
		}
	}
	const auto data = authenticated->publish(payload, sizes, counters.cnt_comm, ok);
	std::vector<mpc_int> result(data.size() / width);
	for (size_t i = 0; i < result.size(); ++i) {
		typename mpc_int::basic_int x = 0;
		for (size_t j = 0; j < width; ++j) x = (x << 8) + data[i * width + j];
		if (x >= mpc_int::modulo()) throw std::runtime_error("noncanonical field element in certified broadcast");
		result[i] = mpc_int(x);
	}
	return result;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::broadcast(mpc_int& val, int root, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (is_malicious()) { broadcast(&val, 1, root, mani); return; }
	if (mani) {
		if (root == me) mani->cnt_comm += sizeof(mpc_int) * (n - 1);
	} else {
		mpi::broadcast(world, val, root);
		if (root == me) runtime_mani->cnt_comm += sizeof(mpc_int) * (n - 1);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::broadcast(mpc_int* val, size_t sz, int root, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (is_malicious()) {
		if (sz > std::numeric_limits<int>::max()) throw std::length_error("broadcast too large");
		std::vector<int> counts(n, 0);
		counts.at(root) = static_cast<int>(sz);
		const auto result = broadcast_fields(val, counts, mani);
		--(mani ? mani : runtime_mani)->cnt_round; // callers count the payload round
		if (!mani && sz) std::copy(result.begin(), result.end(), val);
		return;
	}
	if (mani) {
		if (root == me) mani->cnt_comm += sz * (n - 1) * sizeof(mpc_int);
	} else {
		mpi::broadcast(world, val, sz, root);
		if (root == me) runtime_mani->cnt_comm += sz * (n - 1) * sizeof(mpc_int);
	}
}


template<typename mpc_int>
std::ostream& operator<<(std::ostream& os, const mpc_comm<mpc_int>& com) {
	size_t buf_sz = 0;
	for (int i(0); i != com.n; ++i)
		buf_sz += com.buf[i].size() * sizeof(mpc_int);
	std::cout << "Current MPC Communicator " << &com << " {" << std::endl;
	{
		os << "\tNumber of Party\t: " << com.n << std::endl;
		os << "\tNumber of Rand\t: " << com.rand.size() << std::endl;
		os << "\tNumber of RandDouble\t: " << com.rand_double.size() / 2 << std::endl;
		os << "\tNumber of RandBit\t: " << com.rand_bit.size() << std::endl;
		os << "\tBuffer size\t: " << buf_sz << std::endl;
	}
	return os;
}
