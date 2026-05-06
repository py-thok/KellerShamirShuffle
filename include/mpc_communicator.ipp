#pragma once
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

	template <typename mpc_int>
	mpc_int joint_public_challenge(mpc_comm<mpc_int>& com,
		mpc_manifest<mpc_int>* mani = nullptr) {
		mpc_int alpha = 0;
		for (int party = 0; party != com.n; ++party) {
			mpc_int contribution = 0;
			if (!mani && party == com.me) {
				contribution = rand_uniform(mpc_int(), com.eng);
			}
			com.broadcast(contribution, party, mani);
			alpha += contribution;
		}
		if (!mani && alpha.is_zero()) {
			alpha = 17;
		}
		return alpha;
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
	eng.seed(me);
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
void mpc_comm<mpc_int>::share_malicious(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	share_malicious(who, &val, 1, mani);
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (sz == 0) return;
	const int deg = thres;
	const size_t pack_width = static_cast<size_t>(deg + 1);
	const size_t group_count = (sz + pack_width - 1) / pack_width;
	if (mani) {
		mani->cnt_round += static_cast<size_t>(n + 2);
		if (who == me) {
			mani->cnt_comm += static_cast<size_t>(n - 1) * group_count * pack_width * sizeof(mpc_int);
		}
		mani->cnt_comm += static_cast<size_t>(n - 1) * group_count * sizeof(mpc_int);
		mani->cnt_comm += static_cast<size_t>(n - 1) * sizeof(mpc_int);
		return;
	}
	runtime_mani->cnt_round += static_cast<size_t>(n + 2);
	const size_t coeff_count = group_count * pack_width;
	std::vector<mpc_int> f_coeff(coeff_count);

	// Packed symmetric bivariate VSS: each batch encodes up to t+1 secrets in
	// F(0, beta_j), while parties verify symmetry via F(i,j) == F(j,i).
	auto coeff_at_const = [pack_width](const std::vector<mpc_int>& coeff, size_t group, int degree) -> const mpc_int& {
		return coeff[group * pack_width + static_cast<size_t>(degree)];
	};
	auto eval_coeff = [&](const std::vector<mpc_int>& coeff, size_t group, int x) {
		mpc_int ret = 0;
		for (int d = deg; d >= 0; --d) {
			ret = ret * mpc_int(x) + coeff_at_const(coeff, group, d);
		}
		return ret;
	};
	auto interpolate_at_consecutive_points = [&](const std::vector<mpc_int>& values) {
		std::vector<mpc_int> coeff(pack_width, mpc_int(0));
		for (int point = 0; point <= deg; ++point) {
			std::vector<mpc_int> basis(1, mpc_int(1));
			mpc_int denom = 1;
			mpc_int x_point = point + 1;
			for (int other = 0; other <= deg; ++other) {
				if (other == point) continue;
				mpc_int x_other = other + 1;
				std::vector<mpc_int> next(basis.size() + 1, mpc_int(0));
				for (size_t d = 0; d != basis.size(); ++d) {
					next[d] -= basis[d] * x_other;
					next[d + 1] += basis[d];
				}
				basis.swap(next);
				denom *= x_point - x_other;
			}
			mpc_int scale = values[point] / denom;
			for (size_t d = 0; d != basis.size(); ++d) {
				coeff[d] += basis[d] * scale;
			}
		}
		return coeff;
	};

	if (who == me) {
		const size_t matrix_stride = pack_width * pack_width;
		std::vector<mpc_int> coeff_matrix(group_count * matrix_stride, mpc_int(0));
		auto matrix_at = [pack_width, matrix_stride](std::vector<mpc_int>& matrix,
			size_t group, int xdeg, int ydeg) -> mpc_int& {
			return matrix[group * matrix_stride + static_cast<size_t>(xdeg) * pack_width +
				static_cast<size_t>(ydeg)];
		};
		for (size_t group = 0; group != group_count; ++group) {
			std::vector<mpc_int> values(pack_width);
			const size_t begin = group * pack_width;
			for (size_t offset = 0; offset != pack_width; ++offset) {
				const size_t item = begin + offset;
				values[offset] = item < sz ? val[item] : rand_uniform(mpc_int(), eng);
			}
			std::vector<mpc_int> p_coeff = interpolate_at_consecutive_points(values);
			for (int d = 0; d <= deg; ++d) {
				matrix_at(coeff_matrix, group, 0, d) = p_coeff[d];
				matrix_at(coeff_matrix, group, d, 0) = p_coeff[d];
			}
			for (int xdeg = 1; xdeg <= deg; ++xdeg) {
				for (int ydeg = xdeg; ydeg <= deg; ++ydeg) {
					mpc_int r = rand_uniform(mpc_int(), eng);
					matrix_at(coeff_matrix, group, xdeg, ydeg) = r;
					matrix_at(coeff_matrix, group, ydeg, xdeg) = r;
				}
			}
		}
		std::vector<mpc_int> package(coeff_count);
		for (int party = 0; party != n; ++party) {
			int x = party + 1;
			for (size_t group = 0; group != group_count; ++group) {
				for (int ydeg = 0; ydeg <= deg; ++ydeg) {
					mpc_int acc = 0;
					for (int xdeg = deg; xdeg >= 0; --xdeg) {
						acc = acc * mpc_int(x) + matrix_at(coeff_matrix, group, xdeg, ydeg);
					}
					package[group * pack_width + static_cast<size_t>(ydeg)] = acc;
				}
			}
			if (party == me) {
				std::copy_n(package.data(), coeff_count, f_coeff.data());
			} else {
				send(party, 0, package.data(), package.size(), mani);
			}
		}
	} else {
		std::vector<mpc_int> package(coeff_count);
		recv(who, 0, package.data(), package.size(), mani);
		std::copy_n(package.data(), coeff_count, f_coeff.data());
	}

	std::vector<mpi::request> req;
	std::vector<std::vector<mpc_int>> send_buf(n), recv_buf(n);
	for (int party = 0; party != n; ++party) {
		if (party == me) continue;
		send_buf[party].resize(group_count);
		for (size_t group = 0; group != group_count; ++group) {
			send_buf[party][group] = eval_coeff(f_coeff, group, party + 1);
		}
		isend(req, party, 0, send_buf[party].data(), send_buf[party].size(), mani);
	}
	bool local_ok = true;
	for (int party = 0; party != n; ++party) {
		if (party == me) continue;
		recv_buf[party].resize(group_count);
		recv(party, 0, recv_buf[party].data(), recv_buf[party].size(), mani);
		for (size_t group = 0; group != group_count; ++group) {
			if (recv_buf[party][group] != eval_coeff(f_coeff, group, party + 1)) {
				local_ok = false;
			}
		}
	}
	mpi::wait_all(req.begin(), req.end());
	for (int party = 0; party != n; ++party) {
		mpc_int ok = (party == me && local_ok) ? mpc_int(1) : mpc_int(0);
		broadcast(ok, party, mani);
		if (ok.is_zero()) {
			local_ok = false;
		}
	}
	if (!local_ok) {
		throw std::runtime_error("malicious share: inconsistent dealer shares");
	}
	for (size_t group = 0; group != group_count; ++group) {
		const size_t begin = group * pack_width;
		for (size_t offset = 0; offset != pack_width && begin + offset < sz; ++offset) {
			val[begin + offset] = eval_coeff(f_coeff, group, static_cast<int>(offset + 1));
		}
	}
}

template<typename mpc_int>
void mpc_comm<mpc_int>::share_malicious(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani)
{
	share_malicious(who, val.data(), sz, mani);
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::additive_share(int who, mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("additive_share");
	}
	if (mani) mani->cnt_round += 1;
	else runtime_mani->cnt_round += 1;
	if (who == me) {
		mpc_int me_share(val);
		for (int i(0); i != n; ++i) {
			if (i == me) continue;
			mpc_int it_share(rand_uniform(mpc_int(), eng));
			me_share -= it_share;
			send(i, 0, it_share, mani);
		}
		if (!mani) val = me_share;
	} else {
		recv(who, 0, val, mani);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::additive_share(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("additive_share");
	}
	if (mani) mani->cnt_round += 1;
	else runtime_mani->cnt_round += 1;
	if (who == me) {
		std::vector<mpc_int> me_share(val, val + sz);
		std::vector<mpc_int> it_share(sz);
		for (int i(0); i != n; ++i) {
			if (i == me) continue;
			for (size_t j(0); j != sz; ++j) {
				it_share[j] = rand_uniform(mpc_int(), eng);
				me_share[j] -= it_share[j];
			}
			send(i, 0, it_share.data(), sz, mani);
		}
		if (!mani) memcpy(val, me_share.data(), sz * sizeof(mpc_int));
	} else {
		recv(who, 0, val, sz, mani);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::additive_share(int who, std::vector<mpc_int>& val, size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("additive_share");
	}
	additive_share(who, val.data(), sz, mani);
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
void mpc_comm<mpc_int>::recon_malicious(int who, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	(void)who;
	expand_buffer(sz, mani);
	if (mani) {
		mani->cnt_round += static_cast<size_t>(n);
		return;
	}
	runtime_mani->cnt_round += static_cast<size_t>(n);

	std::copy_n(val, sz, buf[me].data());
	for (int fr(0); fr != n; ++fr) {
		broadcast(buf[fr].data(), sz, fr, mani);
	}
	std::vector<int> share_ids;
	std::vector<mpc_int*> shares;
	share_ids.reserve(n);
	shares.reserve(n);
	for (int fr(0); fr != n; ++fr) {
		share_ids.push_back(fr + 1);
		shares.push_back(buf[fr].data());
	}
	if (!reconstruct_checked(share_ids, shares, val, sz)) {
		throw std::runtime_error("malicious recon: inconsistent shares");
	}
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
	expand_buffer(sz, mani);
	if (mani) {
		mani->cnt_round += static_cast<size_t>(n);
		return;
	}
	runtime_mani->cnt_round += static_cast<size_t>(n);

	std::copy_n(val, sz, buf[me].data());
	for (int fr(0); fr != n; ++fr) {
		broadcast(buf[fr].data(), sz, fr, mani);
	}
	std::vector<int> share_ids;
	std::vector<mpc_int*> shares;
	share_ids.reserve(n);
	shares.reserve(n);
	for (int fr(0); fr != n; ++fr) {
		share_ids.push_back(fr + 1);
		shares.push_back(buf[fr].data());
	}
	if (!reconstruct_checked(share_ids, shares, val, sz, mul_thres, sss2)) {
		throw std::runtime_error("malicious recon2: inconsistent shares");
	}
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
	expand_buffer(sz, mani);
	if (mani) {
		mani->cnt_round += 2;
		return;
	}
	runtime_mani->cnt_round += 2;

	if (who != me) {
		send(who, 0, val, sz, mani);
	} else {
		std::copy_n(val, sz, buf[me].data());
		for (int fr(0); fr != n; ++fr) {
			if (fr == me) continue;
			recv(fr, 0, buf[fr].data(), sz, mani);
		}
		std::vector<int> share_ids;
		std::vector<mpc_int*> shares;
		share_ids.reserve(n);
		shares.reserve(n);
		for (int fr(0); fr != n; ++fr) {
			share_ids.push_back(fr + 1);
			shares.push_back(buf[fr].data());
		}
		mpc_int ok = reconstruct_checked(share_ids, shares, val, sz) ? mpc_int(1) : mpc_int(0);
		broadcast(ok, who, mani);
		if (ok.is_zero()) {
			throw std::runtime_error("malicious recon_for: inconsistent shares");
		}
		return;
	}

	mpc_int ok;
	broadcast(ok, who, mani);
	if (ok.is_zero()) {
		throw std::runtime_error("malicious recon_for: inconsistent shares");
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::additive_recon(mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("additive_recon");
	}
	mpc_int res = 0;
	for (int i(0); i != n; ++i) {
		mpc_int tem = val;
		broadcast(tem, i, mani);
		res += tem;
	}
	if (!mani) {
		val = res;
		runtime_mani->cnt_round += 1;
	} else {
		mani->cnt_round += 1;
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::additive_recon(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("additive_recon");
	}
	std::vector<mpc_int> res(sz), tem(sz);
	for (int i(0); i != n; ++i) {
		if (i == me) {
			broadcast(val, sz, i, mani);
			for (int j(0); j != sz; ++j) res[j] += val[j];
		}
		else { 
			broadcast(tem.data(), sz, i, mani);
			for (int j(0); j != sz; ++j) res[j] += tem[j];
		}
	}
	if (!mani) {
		memcpy(val, res.data(), sz * sizeof(mpc_int));
		runtime_mani->cnt_round += 1;
	}
	else {
		mani->cnt_round += 1;
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::additive_recon_for(int forwho, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("additive_recon_for");
	}
	if (mani) {
		mani->cnt_round += 1;
		return;
	}
	else runtime_mani->cnt_round += 1;
	if (me == forwho) {
		expand_buffer(sz, mani);
		for (int fr(0); fr != n; ++fr) {
			if (fr == me) continue;
			recv(fr, 0, buf[fr].data(), sz, mani);
			for (int j(0); j != sz && !mani; ++j) val[j] += buf[fr][j];
		}
	} else {
		send(forwho, 0, val, sz, mani);
	}
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::to_additive(mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("to_additive");
	}
	if (mani) {
		mani->cnt_round += 1; // Count only "send".
		fetch_rand(thres + 1, {}, mani);	
		return;
	}
	else runtime_mani->cnt_round += 1;

	std::vector<mpc_int> r(thres + 1);
	fetch_rand(thres + 1, r.data(), mani);
	mpc_int masked = val;
	for (int who(0); who <= thres; ++who) masked += r[who];


	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(*this);
	recon_for(0, masked, mani);
	for (int who(0); who <= thres; ++who) {
		recon_for(who, r[who], mani);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);


	mpc_int me_share;
	if (me == 0) {
		DO_PARALLEL_MANI(*this);
		mpc_int it_share;
		for (int i(1); i != n; ++i) {
			it_share = rand_uniform(mpc_int(), eng);
			masked -= it_share;
			send(i, 0, it_share, mani);
			STAGE_PARALLEL_MANI(*this);
		}
		END_PARALLEL_MANI(*this);
		me_share = masked;
	} else {
		recv(0, 0, me_share, mani);
	}
	if (me <= thres) me_share -= r[me];
	if (!mani) val = me_share;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::to_additive(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("to_additive");
	}
	if (mani) {
		mani->cnt_round += 1; // Count only "send".
		fetch_rand((thres + 1) * sz, {}, mani);
		return;
	}
	else runtime_mani->cnt_round += 1;

	vectors<mpc_int> r(thres + 1, sz);
	fetch_rand((thres + 1) * sz, r.data());
	std::vector<mpc_int> masked(val, val + sz);
	for (size_t bat(0); bat != sz; ++bat) {
		for (int who(0); who <= thres; ++who) masked[bat] += r[who][bat];
	}


	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(*this);
	recon_for(0, masked.data(), sz, mani);
	STAGE_PARALLEL_MANI(*this);
	for (int who(0); who <= thres; ++who) {
		recon_for(who, r[who], sz, mani);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);


	std::vector<mpc_int> me_share(sz);
	if (me == 0) {
		DO_PARALLEL_MANI(*this);
		std::vector<mpc_int> it_share(sz);
		for (int i(1); i != n; ++i) {
			for (size_t bat(0); bat != sz; ++bat) {
				it_share[bat] = rand_uniform(mpc_int(), eng);
				masked[bat] -= it_share[bat];
			}
			send(i, 0, it_share.data(), sz, PARALLEL_MANI);
			STAGE_PARALLEL_MANI(*this);
		}
		END_PARALLEL_MANI(*this);
		me_share = masked;
	} else {
		recv(0, 0, me_share.data(), sz, mani);
	}
	
	if (me <= thres) {
		for (size_t bat(0); bat != sz; ++bat) {
			me_share[bat] -= r[me][bat];
		}
	}
	if (!mani) memcpy(val, me_share.data(), sz * sizeof(mpc_int));
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::to_shamir(mpc_int& val, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("to_shamir");
	}
	mpc_int me_share(0), tem(0);
	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(*this);
	for (int i(0); i != n; ++i) {
		tem = val;
		share(i, tem, PARALLEL_MANI);
		me_share += tem;
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	if (!mani) val = me_share;
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::to_shamir(mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("to_shamir");
	}
	vectors<mpc_int> me_share(sz, 1), tem(sz, 1);
	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(*this);
	for (int i(0); i != n; ++i) {
		if (i == me) {
			share(i, val, sz, mani);
			for (size_t j(0); j != sz; ++j) me_share.at(j) += val[j];
		} else {
			share(i, tem.data(), sz, mani);
			for (size_t j(0); j != sz; ++j) me_share.at(j) += tem.at(j);
		}
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	if (!mani) memcpy(val, me_share.data(), sz * sizeof(mpc_int));
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::to_additive(const std::vector<int>& T, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("to_additive(T)");
	}
	if (T.size() < thres + 1) {
		std::cerr << "mpc_comm::to_additive : too few participants (" << T.size() << " < " << thres + 1 << ")" << std::endl;
		MPI_Barrier(world);
		throw std::runtime_error("mpc_comm::to_additive : too few participants");
	}
	if (mani) {
		int num = T.size();
		fetch_rand(num * sz, {}, mani);
		std::vector<mpc_int> masked;
		DECLARE_MANIFEST(mpc_int);
		DO_PARALLEL_MANI(*this);
		recon_for(0, {}, sz, PARALLEL_MANI);
		STAGE_PARALLEL_MANI(*this);
		for (int who(0); who < num; ++who) {
			recon_for(T[who], {}, sz, PARALLEL_MANI);
			STAGE_PARALLEL_MANI(*this);
		}
		END_PARALLEL_MANI(*this);
		std::vector<mpc_int> me_share(sz);
		if (me == 0) {
			mani->cnt_round += 1;
		}
		return;
	}
	int num = T.size();
	vectors<mpc_int> r(num, sz);
	fetch_rand(num * sz, r.data(), mani);
	std::vector<mpc_int> masked(val, val + sz);
	for (size_t bat(0); bat != sz; ++bat) {
		for (int who(0); who != num; ++who) masked[bat] += r[who][bat];
	}
	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(*this);
	recon_for(0, masked.data(), sz, PARALLEL_MANI);
	STAGE_PARALLEL_MANI(*this);
	for (int who(0); who < num; ++who) {
		recon_for(T[who], r[who], sz, PARALLEL_MANI);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	std::vector<mpc_int> me_share(sz);
	if (me == 0) {
		std::vector<mpc_int> it_share(sz);
		for (int i(0); i != num; ++i) {
			if (T[i] == me) continue;
			for (size_t bat(0); bat != sz; ++bat) {
				it_share[bat] = rand_uniform(mpc_int(), eng);
				masked[bat] -= it_share[bat];
			}
			send(T[i], 0, it_share.data(), sz, mani);
		}
		me_share = masked;
		for (int i(0); i != num; ++i) {
			if (T[i] == me) {
				for (size_t bat(0); bat != sz; ++bat) {
					me_share[bat] -= r[i][bat];
				}
			}
		}
		if (mani) mani->cnt_round += 1;
		else runtime_mani->cnt_round += 1;
	} else {
		for (int i(0); i != num; ++i) {
			if (T[i] == me) {
				recv(0, 0, me_share.data(), sz, mani);
				for (size_t bat(0); bat != sz; ++bat) {
					me_share[bat] -= r[i][bat];
				}
			}
		}
	}
	if (!mani) memcpy(val, me_share.data(), sz * sizeof(mpc_int));
}

template<typename mpc_int>
inline void mpc_comm<mpc_int>::to_shamir(const std::vector<int>& T, mpc_int val[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("to_shamir(T)");
	}
	if (T.size() < thres + 1) {
		std::cerr << "mpc_comm::to_shamir : too few participants (" << T.size() << " < " << thres + 1 << ")" << std::endl;
		MPI_Barrier(world);
		throw std::runtime_error("mpc_comm::to_shamir : too few participants");
	}
	if (mani) {
		return;
	}
	int num = T.size();
	vectors<mpc_int> vec(num, sz);
	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(*this);
	for (int i(0); i != num; ++i) {
		if (T[i] == me) {
			for (size_t j(0); j != sz; ++j) vec[i][j] = val[j];
		}
		share(T[i], vec[i], sz, mani);
		STAGE_PARALLEL_MANI(*this);
	}
	END_PARALLEL_MANI(*this);
	for (size_t i(0); i != sz && !mani; ++i) val[i] = 0;
	for (int i(0); i != num && !mani; ++i) {
		for (size_t j(0); j != sz; ++j) {
			val[j] += vec[i][j];
		}
	}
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

	mpc_int alpha = mpc_comm_detail::joint_public_challenge(*this, mani);

	mpc_int challenge = 1;
	mpc_int check = 0;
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
mpc_int mpc_comm<mpc_int>::mul_malicious(const mpc_int& v1, const mpc_int& v2, mpc_manifest<mpc_int>* mani)
{
	mpc_int ret = v1 * v2;
	reduce_malicious(&ret, 1, mani);
	return ret;
}

template<typename mpc_int>
void mpc_comm<mpc_int>::mul_malicious(const mpc_int v1[], const mpc_int v2[], mpc_int res[], size_t sz, mpc_manifest<mpc_int>* mani)
{
	for (size_t i(0); i != sz && !mani; ++i) {
		res[i] = v1[i] * v2[i];
	}
	reduce_malicious(res, sz, mani);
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
void mpc_comm<mpc_int>::prepare_rand(size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (sz == 0) return;
	if (is_malicious()) {
		if (mani) {
			mani->cnt_rand += sz;
			std::vector<mpc_int> dummy(sz);
			for (int dealer = 0; dealer != n; ++dealer) {
				share_malicious(dealer, dummy.data(), sz, mani);
			}
			return;
		}
		runtime_mani->cnt_rand += sz;
		rand.resize(rand.size() + sz);
		mpc_int* pout = &rand[rand.size() - sz];
		std::fill(pout, pout + sz, mpc_int(0));
		for (int dealer = 0; dealer != n; ++dealer) {
			std::vector<mpc_int> contribution(sz, mpc_int(0));
			if (me == dealer) {
				for (size_t i = 0; i != sz; ++i) {
					contribution[i] = rand_uniform(mpc_int(), eng);
				}
			}
			share_malicious(dealer, contribution.data(), sz);
			for (size_t i = 0; i != sz; ++i) {
				pout[i] += contribution[i];
			}
		}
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
void mpc_comm<mpc_int>::prepare_rand_double(size_t sz, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (sz == 0) return;
	if (is_malicious()) {
		if (mani) {
			mani->cnt_rand_double += sz;
			std::vector<mpc_int> dummy(sz);
			for (int dealer = 0; dealer != n; ++dealer) {
				share_malicious(dealer, dummy.data(), sz, mani);
			}
			return;
		}
		runtime_mani->cnt_rand_double += sz;
		rand_double.resize(rand_double.size() + 2 * sz);
		mpc_int* pout = &rand_double[rand_double.size() - 2 * sz];
		std::vector<mpc_int> r(sz, mpc_int(0));
		for (int dealer = 0; dealer != n; ++dealer) {
			std::vector<mpc_int> contribution(sz, mpc_int(0));
			if (me == dealer) {
				for (size_t i = 0; i != sz; ++i) {
					contribution[i] = rand_uniform(mpc_int(), eng);
				}
			}
			share_malicious(dealer, contribution.data(), sz);
			for (size_t i = 0; i != sz; ++i) {
				r[i] += contribution[i];
			}
		}
		for (size_t i = 0; i != sz; ++i) {
			pout[i << 1] = r[i];
			pout[i << 1 | 1] = r[i];
		}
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
void mpc_comm<mpc_int>::prepare_rand_sum(size_t sz, int lambda, mpc_manifest<mpc_int>* mani) {
	RECORD;
	if (sz == 0) return;
	if (is_malicious()) {
		throw_malicious_unimplemented("prepare_rand_sum");
	}
	int seglen(sz / n);
	expand_buffer(sz, mani);
	if (mani) {
		int tmp_rnd = mani->cnt_round;
		mani->cnt_rand_sum += sz;
		for (int who(0); who != n; ++who) {
			if (!SHOULD_SEND(n, me, who, thres)) continue;
			size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
			mani->cnt_comm += (n - 1) * (end - begin) * sizeof(mpc_int);
		}
		mani->cnt_round = tmp_rnd;
		return;
	} else {
		runtime_mani->cnt_rand_sum += sz;
		runtime_mani->cnt_round += 1;
	}
	rand_sum.resize(rand_sum.size() + sz);
	mpc_int* pout = &rand_sum[rand_sum.size() - sz];
	std::vector<mpi::request> req;
	for (int who(0); who != n; ++who) {
		if (!SHOULD_SEND(n, me, who, thres)) continue;
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		for (int i(begin); i != end && !mani; ++i) {
			mpc_int t = rand_small(mpc_int(), eng, lambda);
			polynomial P = sss.share(t, eng);
			for (int to(0); to != n; ++to) {
				buf[to][i] = P(to + 1);
			}
		}
		for (int to(0); to != n; ++to) {
			if (to != me)
				isend(req, to, 0, buf[to].data() + begin, end - begin);
		}
	}
	for (int who(0); who != n; ++who) {
		size_t begin(seglen * who), end(who == n - 1 ? sz : begin + seglen);
		if (who != me) world.recv(who, 0, &pout[begin], end - begin);
		else for (int i(begin); i != end && !mani; ++i) pout[i] = buf[me][i];
		for (int i(1); i <= thres; ++i) {
			int fr(who + i);
			if (fr >= n) fr -= n;
			if (fr != me)
				recv(fr, 0, buf[fr].data() + begin, end - begin);
			for (int j(begin); j != end && !mani; ++j) pout[j] += buf[fr][j];
		}
	}
	mpi::wait_all(req.begin(), req.end());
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
inline void mpc_comm<mpc_int>::fetch_rand_sum(size_t sz, mpc_int* res, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (mani) {
		prepare_rand_sum(sz, LAMBDA, mani);
		return;
	}
	if (!ALLOW_AUTO_FIX) {
		if (rand_sum.size() < sz) {
			std::cerr << std::endl << "fetch_rand_sum: Not enough random numbers!" << std::endl;
			throw "fetch_rand_sum: Not enough random numbers!";
		}
	} else while (rand_sum.size() < sz) {
		prepare_rand_sum(sz, LAMBDA);
	}
	auto iter = rand_sum.rbegin();
	for (size_t i(0); i != sz; ++i) {
		res[i] = *iter++;
	}
	rand_sum.erase(rand_sum.end() - sz, rand_sum.end());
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
	rand_sum.clear();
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
	r.rand_sum_size = rand_sum.size();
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
		reduce(res.data(), res.num * res.len, mani);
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
	for (size_t i(0); i != num; ++i) {
		for (int j(0); j != left_res.len; ++j) {
			for (int k(0); k != right_res.len; ++k) {
				res[i][k * left_res.len + j] = left_res[i][j] * right_res[i][k];
			}
		}
	}
	reduce(res.data(), res.num * res.len);
	return res;
}

template<typename mpc_int>
std::vector<mpc_int> mpc_comm<mpc_int>::inner_prod(const std::vector<mpc_int*>& v1,
	const std::vector<mpc_int*>& v2,
	int len, size_t sz, mpc_manifest<mpc_int>* mani)
{
	RECORD;
	if (is_malicious()) {
		throw_malicious_unimplemented("inner_prod");
	}
	if (mani) {
		prepare_rand_double(sz, mani);
		recon2({}, sz, mani);
		return {};
	}
	std::vector<mpc_int> ret;
	iterator_double pdou = &rand_double[rand_double.size() - sz * 2];
	ret.resize(sz, 0);
	for (size_t batch(0); batch != sz; ++batch) {
		for (int i(0); i != len; ++i) {
			ret[batch] += v1[batch][i] * v2[batch][i];
		}
		ret[batch] += (pdou + batch).two();
	}
	recon2(&ret[0], sz, mani);
	for (size_t batch(0); batch != sz; ++batch) {
		ret[batch] -= (pdou + batch).one();
	}
	rand_double.erase(rand_double.end() - (sz * 2), rand_double.end());
	return ret;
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
	while (realmani.cnt_rand >= 1000000) {
		prepare_rand(1000000);
		realmani.cnt_rand -= 1000000;
		STAGE_PARALLEL_MANI(*this);
	}
	prepare_rand(realmani.cnt_rand);
	STAGE_PARALLEL_MANI(*this);

	if (output) {
		std::cout << "\t done in " << clock() - t << "." << std::endl;
		std::cout << "Preparing rand_double..." << std::flush;
		t = clock();
	}


	if (!incremental) {
		if (realmani.cnt_rand_double <= rand_double.size() / iterator_double<mpc_int>().size()) realmani.cnt_rand_double = 0;
		else realmani.cnt_rand_double -= rand_double.size() / iterator_double<mpc_int>().size();
	}
	while (realmani.cnt_rand_double >= 500000) {
		prepare_rand_double(500000);
		realmani.cnt_rand_double -= 500000;
		STAGE_PARALLEL_MANI(*this);
	}
	prepare_rand_double(realmani.cnt_rand_double);
	if (output) {
		std::cout << "\t done in " << clock() - t << "." << std::endl;
		std::cout << "Preparing rand_sum..." << std::flush;
		t = clock();
	}
	if (!incremental) {
		if (realmani.cnt_rand_sum <= rand_sum.size()) realmani.cnt_rand_sum = 0;
		else realmani.cnt_rand_sum -= rand_sum.size();
	}
	STAGE_PARALLEL_MANI(*this);


	while (realmani.cnt_rand_sum >= 1000000) {
		prepare_rand_sum(1000000, LAMBDA);
		realmani.cnt_rand_sum -= 1000000;
		STAGE_PARALLEL_MANI(*this);
	} 
	prepare_rand_sum(realmani.cnt_rand_sum, LAMBDA);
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
inline void mpc_comm<mpc_int>::broadcast(mpc_int& val, int root, mpc_manifest<mpc_int>* mani) {
	RECORD;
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
		os << "\tNumber of RandSum\t: " << com.rand_sum.size() << std::endl;
		os << "\tBuffer size\t: " << buf_sz << std::endl;
	}
	return os;
}
