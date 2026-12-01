#include "authenticated_broadcast.h"

#include <openssl/evp.h>
#include <openssl/pem.h>
#include <openssl/sha.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <list>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>

namespace {
using bytes = authenticated_broadcast::bytes;
using key = std::unique_ptr<EVP_PKEY, decltype(&EVP_PKEY_free)>;
using context = std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)>;
using digest = std::array<unsigned char, SHA256_DIGEST_LENGTH>;
constexpr size_t endorsement_size = 4 + authenticated_broadcast::signature_size;
std::atomic<uint64_t> next_channel{0};

void append_integer(bytes& dst, uint64_t value, int width = 8) {
    for (int i = width - 1; i >= 0; --i) dst.push_back(static_cast<unsigned char>(value >> (8 * i)));
}

std::string setting(const char* name) {
    const char* s = std::getenv(name);
    if (!s || !*s) throw std::runtime_error(std::string("missing ") + name);
    return s;
}

digest hash(std::span<const unsigned char> data) {
    digest out;
    if (!SHA256(data.data(), data.size(), out.data())) throw std::runtime_error("SHA-256 failed");
    return out;
}

std::array<unsigned char, 32> public_bytes(EVP_PKEY* k) {
    std::array<unsigned char, 32> out;
    size_t len = out.size();
    if (!k || EVP_PKEY_base_id(k) != EVP_PKEY_ED25519 ||
        EVP_PKEY_get_raw_public_key(k, out.data(), &len) != 1 || len != out.size())
        throw std::runtime_error("expected an Ed25519 key");
    return out;
}

bytes sign(EVP_PKEY* k, const bytes& msg) {
    context ctx(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    bytes sig(authenticated_broadcast::signature_size);
    size_t len = sig.size();
    if (!ctx || EVP_DigestSignInit(ctx.get(), nullptr, nullptr, nullptr, k) != 1 ||
        EVP_DigestSign(ctx.get(), sig.data(), &len, msg.data(), msg.size()) != 1 || len != sig.size())
        throw std::runtime_error("Ed25519 signing failed");
    return sig;
}

bool verifies(EVP_PKEY* k, const bytes& msg, std::span<const unsigned char> sig) {
    context ctx(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    if (!ctx || EVP_DigestVerifyInit(ctx.get(), nullptr, nullptr, nullptr, k) != 1)
        throw std::runtime_error("Ed25519 verifier initialization failed");
    return sig.size() == authenticated_broadcast::signature_size &&
        EVP_DigestVerify(ctx.get(), sig.data(), sig.size(), msg.data(), msg.size()) == 1;
}
}

struct authenticated_broadcast::state {
    MPI_Comm comm = MPI_COMM_NULL;
    int n = 0, me = 0, faults;
    key private_key{nullptr, EVP_PKEY_free};
    std::vector<key> roster;
    bytes prefix;
    uint64_t sequence = 0;
    uint64_t exchange_number = 0;
    int max_tag = 0;
    std::chrono::milliseconds round_bound;
    struct pending_send {
        bytes payload;
        std::vector<MPI_Request> requests;
    };
    std::list<pending_send> outbox;

    state(MPI_Comm world, int bound, std::chrono::milliseconds timeout) : faults(bound), round_bound(timeout) {
        MPI_Comm_rank(world, &me);
        MPI_Comm_size(world, &n);
        const uint64_t instance = next_channel++;
        std::string error;
        try {
            if (faults < 0 || faults >= n || timeout.count() <= 0) throw std::invalid_argument("invalid broadcast bounds");
            auto path = setting("KSS_SIGNING_KEY");
            auto marker = path.find("{rank}");
            if (marker != std::string::npos) path.replace(marker, 6, std::to_string(me));
            using file = std::unique_ptr<FILE, decltype(&std::fclose)>;
            file secret(std::fopen(path.c_str(), "rb"), std::fclose);
            auto no_password = [](char*, int, int, void*) { return 0; };
            if (secret) private_key.reset(PEM_read_PrivateKey(secret.get(), nullptr, no_password, nullptr));
            const auto own = public_bytes(private_key.get());
            file pub(std::fopen(setting("KSS_BROADCAST_ROSTER").c_str(), "rb"), std::fclose);
            if (!pub) throw std::runtime_error("cannot read public broadcast roster");
            auto session = setting("KSS_SESSION_ID");
            if (session.size() != 64 || session.find_first_not_of("0123456789abcdef") != std::string::npos)
                throw std::runtime_error("KSS_SESSION_ID must contain 64 lowercase hex digits");
            const std::string domain = "KellerShamirShuffle/broadcast/v1/";
            bytes membership(domain.begin(), domain.end());
            membership.insert(membership.end(), session.begin(), session.end());
            std::set<std::array<unsigned char, 32>> distinct;
            for (int i = 0; i < n; ++i) {
                key p(PEM_read_PUBKEY(pub.get(), nullptr, nullptr, nullptr), EVP_PKEY_free);
                const auto raw = public_bytes(p.get());
                if (!distinct.insert(raw).second || (i == me && raw != own))
                    throw std::runtime_error("invalid rank-to-key binding in broadcast roster");
                membership.insert(membership.end(), raw.begin(), raw.end());
                roster.push_back(std::move(p));
            }
            key extra(PEM_read_PUBKEY(pub.get(), nullptr, nullptr, nullptr), EVP_PKEY_free);
            if (extra) throw std::runtime_error("broadcast roster has extra keys");
            append_integer(membership, instance);
            auto fingerprint = hash(membership);
            prefix.assign(fingerprint.begin(), fingerprint.end());
        } catch (const std::exception& e) { error = e.what(); }
        MPI_Comm_dup(world, &comm);
        MPI_Comm_set_errhandler(comm, MPI_ERRORS_RETURN);
        int* tag_bound = nullptr;
        int present = 0;
        MPI_Comm_get_attr(comm, MPI_TAG_UB, &tag_bound, &present);
        max_tag = present ? *tag_bound : 32767;
        try {
            // Prove possession against the pinned roster. A misconfigured rank
            // still participates in the rounds so peers can reject collectively.
            auto id = this->instance('K');
            bytes attestation = id;
            attestation.push_back('V');
            bytes signature(signature_size, 0);
            if (error.empty()) signature = sign(private_key.get(), attestation);
            size_t setup_bytes = 0;
            auto signatures = exchange(signature, std::vector<size_t>(n, signature_size), setup_bytes);
            bool ok = error.empty();
            if (ok) for (int i = 0; i < n; ++i)
                if (!verifies(roster[i].get(), attestation, signatures[i])) ok = false;
            if (!agree(ok, id, setup_bytes, error.empty()))
                throw std::runtime_error("broadcast key setup: " + (error.empty() ? "invalid peer credentials or session" : error));
        } catch (...) {
            close();
            throw;
        }
    }

    ~state() { close(); }

    void close() {
        for (auto& send : outbox)
            for (auto& request : send.requests) if (request != MPI_REQUEST_NULL) MPI_Cancel(&request);
        const auto deadline = std::chrono::steady_clock::now() + round_bound;
        while (!outbox.empty()) {
            retire_sends();
            if (std::chrono::steady_clock::now() > deadline) transport_failure();
        }
        if (comm != MPI_COMM_NULL) MPI_Comm_free(&comm);
    }

    [[noreturn]] void transport_failure() {
        MPI_Abort(comm, 91);
        std::abort();
    }

    void retire_sends() {
        for (auto it = outbox.begin(); it != outbox.end();) {
            int done = 0;
            if (MPI_Testall(it->requests.size(), it->requests.data(), &done, MPI_STATUSES_IGNORE) != MPI_SUCCESS)
                transport_failure();
            if (done) it = outbox.erase(it);
            else ++it;
        }
    }

    // Direct, source-specific messages. An intermediate rank never relays another rank's vote.
    std::vector<bytes> exchange(std::span<const unsigned char> outgoing,
                                const std::vector<size_t>& capacities, size_t& sent, int window = 1) {
        retire_sends();
        const int tag = exchange_number++ % (static_cast<uint64_t>(max_tag) + 1);
        std::vector<bytes> incoming(n);
        std::vector<MPI_Request> receives(n, MPI_REQUEST_NULL);
        int remaining = 0;
        for (int peer = 0; peer < n; ++peer) {
            if (capacities[peer] > INT_MAX) throw std::length_error("broadcast packet exceeds the MPI count limit");
            if (peer == me || !capacities[peer]) continue;
            incoming[peer].resize(capacities[peer]);
            if (MPI_Irecv(incoming[peer].data(), capacities[peer], MPI_BYTE, peer, tag, comm, &receives[peer]) != MPI_SUCCESS)
                transport_failure();
            ++remaining;
        }
        if (capacities[me]) {
            auto& sending = outbox.emplace_back();
            sending.payload.assign(outgoing.begin(), outgoing.end());
            sending.requests.resize(n, MPI_REQUEST_NULL);
            for (int peer = 0; peer < n; ++peer) {
                if (peer == me) continue;
                if (MPI_Isend(sending.payload.data(), sending.payload.size(), MPI_BYTE, peer, tag, comm,
                              &sending.requests[peer]) != MPI_SUCCESS) transport_failure();
                sent += sending.payload.size();
            }
        }
        // Missing data/signatures invalidate the local view. A missing alarm is
        // an empty certificate. Both cases continue through all the agreement rounds.
        const auto deadline = std::chrono::steady_clock::now() + window * round_bound;
        while (remaining) {
            bool expired = std::chrono::steady_clock::now() >= deadline;
            for (int peer = 0; peer < n; ++peer) {
                if (receives[peer] == MPI_REQUEST_NULL) continue;
                MPI_Status status;
                int done = 0, cancelled = 0;
                int rc = MPI_Test(&receives[peer], &done, &status);
                if (rc == MPI_SUCCESS && !done) {
                    if (!expired) continue;
                    MPI_Cancel(&receives[peer]);
                    rc = MPI_Wait(&receives[peer], &status);
                    if (rc == MPI_SUCCESS) MPI_Test_cancelled(&status, &cancelled);
                }
                int count = 0;
                if (rc == MPI_SUCCESS && !cancelled) MPI_Get_count(&status, MPI_BYTE, &count);
                else if (rc != MPI_SUCCESS) {
                    int kind = 0;
                    MPI_Error_class(rc, &kind);
                    if (kind != MPI_ERR_TRUNCATE) transport_failure();
                }
                incoming[peer].resize(count);
                --remaining;
            }
            if (remaining) std::this_thread::yield();
        }
        incoming[me].assign(outgoing.begin(), outgoing.end());
        return incoming;
    }

    bytes instance(unsigned char operation) {
        if (sequence == UINT64_MAX) throw std::overflow_error("broadcast instance exhausted");
        bytes result = prefix;
        append_integer(result, ++sequence);
        result.push_back(operation);
        return result;
    }

    bool valid_alarm(const bytes& packet, int round, const bytes& alarm) const {
        if (packet.size() != 1 + static_cast<size_t>(round) * endorsement_size || packet[0] != 1) return false;
        std::vector<bool> seen(n);
        for (size_t pos = 1; pos < packet.size(); pos += endorsement_size) {
            uint32_t id = 0;
            for (int j = 0; j < 4; ++j) id = (id << 8) | packet[pos + j];
            if (id >= static_cast<unsigned>(n) || seen[id] ||
                !verifies(roster[id].get(), alarm, std::span(packet).subspan(pos + 4, signature_size))) return false;
            seen[id] = true;
        }
        return true;
    }

    void endorse(bytes& packet, const bytes& alarm) {
        append_integer(packet, me, 4);
        auto s = sign(private_key.get(), alarm);
        packet.insert(packet.end(), s.begin(), s.end());
    }

    // Authenticated flooding of a single bit (abort). Only a certificate with r
    // distinct signers may arrive in round r. A last-round certificate must
    // contain an honest signer, who has already sent the alarm to every peer.
    bool agree(bool ok, bytes instance, size_t& sent, bool can_sign = true) {
        instance.push_back('A'); // An alarm must be verifiable even when views differ.
        bool alarmed = !ok;
        bytes outgoing{0};
        if (alarmed && can_sign) {
            outgoing[0] = 1;
            endorse(outgoing, instance);
        }
        for (int round = 1; round <= faults + 1; ++round) {
            auto packets = exchange(outgoing, std::vector<size_t>(n, 1 + round * endorsement_size), sent, round + 2);
            outgoing = {0};
            if (alarmed) continue;
            for (auto& p : packets) {
                if (!valid_alarm(p, round, instance)) continue;
                alarmed = true;
                if (round <= faults) {
                    outgoing = std::move(p);
                    endorse(outgoing, instance);
                }
                break;
            }
        }
        return !alarmed;
    }
};

authenticated_broadcast::authenticated_broadcast(MPI_Comm world, int t, std::chrono::milliseconds bound)
    : channel(std::make_unique<state>(world, t, bound)) {}
authenticated_broadcast::~authenticated_broadcast() = default;

bool authenticated_broadcast::agree(bool ok, size_t& sent) {
    return channel->agree(ok, channel->instance('C'), sent);
}

bool authenticated_broadcast::certify(std::span<const unsigned char> transcript, bool ok, size_t& sent) {
    auto id = channel->instance('B');
    bytes attestation = id;
    attestation.push_back('V');
    const auto value = hash(transcript);
    attestation.insert(attestation.end(), value.begin(), value.end());
    auto signatures = channel->exchange(sign(channel->private_key.get(), attestation),
                                        std::vector<size_t>(channel->n, signature_size), sent, 2);
    for (int i = 0; i < channel->n; ++i)
        if (!verifies(channel->roster[i].get(), attestation, signatures[i])) ok = false;
    return channel->agree(ok, id, sent);
}

authenticated_broadcast::bytes authenticated_broadcast::publish(std::span<const unsigned char> local,
        const std::vector<size_t>& sizes, size_t& sent, bool ok) {
    if (sizes.size() != static_cast<size_t>(channel->n)) throw std::invalid_argument("invalid broadcast layout");
    if (local.size() != sizes[channel->me]) {
        ok = false;
        local = local.first(std::min(local.size(), sizes[channel->me]));
    }
    std::vector<bytes> blocks;
    const auto largest = *std::max_element(sizes.begin(), sizes.end());
    if (largest <= INT_MAX) {
        blocks = channel->exchange(local, sizes, sent);
    } else {
        // MPI counts bytes with an int. Certify the complete logical message
        // once, even when a long field vector needs several transport frames.
        blocks.resize(sizes.size());
        for (size_t offset = 0; offset < largest; offset += INT_MAX) {
            auto lengths = sizes;
            for (auto& len : lengths) len = std::min<size_t>(INT_MAX, len - std::min(len, offset));
            auto part = local.subspan(std::min(local.size(), offset));
            auto frame = channel->exchange(part.first(std::min<size_t>(INT_MAX, part.size())), lengths, sent);
            for (size_t i = 0; i < sizes.size(); ++i) {
                if (frame[i].size() != lengths[i]) ok = false;
                blocks[i].insert(blocks[i].end(), frame[i].begin(), frame[i].end());
            }
        }
    }
    bytes transcript;
    for (auto size : sizes) append_integer(transcript, size);
    for (size_t i = 0; i < sizes.size(); ++i) {
        if (blocks[i].size() != sizes[i]) ok = false;
        transcript.insert(transcript.end(), blocks[i].begin(), blocks[i].end());
    }
    if (!certify(transcript, ok, sent)) throw std::runtime_error("authenticated broadcast rejected");
    transcript.erase(transcript.begin(), transcript.begin() + 8 * sizes.size());
    return transcript;
}
