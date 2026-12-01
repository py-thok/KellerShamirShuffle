#pragma once

#include <mpi.h>
#include <chrono>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

// Collective operations over one fixed, externally authenticated MPI membership.
// Each invocation returns only after the signed abort rounds have completed.
class authenticated_broadcast {
public:
    using bytes = std::vector<unsigned char>;
    authenticated_broadcast(MPI_Comm world, int fault_bound,
                            std::chrono::milliseconds round_bound = std::chrono::seconds(120));
    ~authenticated_broadcast();
    authenticated_broadcast(const authenticated_broadcast&) = delete;
    authenticated_broadcast& operator=(const authenticated_broadcast&) = delete;

    bytes publish(std::span<const unsigned char> local, const std::vector<size_t>& sizes,
                  size_t& sent, bool local_valid = true);
    bool agree(bool local_ok, size_t& sent);
    // Certify an already distributed public transcript, including its framing.
    bool certify(std::span<const unsigned char> transcript, bool local_ok, size_t& sent);
    static constexpr size_t signature_size = 64;
private:
    struct state;
    std::unique_ptr<state> channel;
};
