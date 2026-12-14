cmake_minimum_required(VERSION 3.12)
project(ShamirShuffle LANGUAGES CXX)
include(CTest)
enable_testing()


set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)


include_directories(include)
find_package(OpenSSL 1.1.1 REQUIRED COMPONENTS Crypto)
find_package(MPI REQUIRED)
find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_library(kss_broadcast STATIC src/communication/authenticated_broadcast.cpp)
target_link_libraries(kss_broadcast PUBLIC OpenSSL::Crypto MPI::MPI_CXX)
link_libraries(kss_broadcast)
add_executable(ShamirShuffle "src/main.cpp")
file(GLOB SRC_FILES "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
target_sources(ShamirShuffle PRIVATE ${SRC_FILES})

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_FLAGS_RELEASE "-Ofast")

# BOOST
find_package(Boost REQUIRED COMPONENTS mpi serialization)
if(Boost_FOUND)
    target_include_directories(ShamirShuffle PRIVATE ${Boost_INCLUDE_DIRS})
    target_link_libraries(ShamirShuffle ${Boost_LIBRARIES})
endif()

# MPI
if (MPI_FOUND)
    include_directories(SYSTEM ${MPI_INCLUDE_PATH})
else (MPI_FOUND)
    message(SEND_ERROR "This application cannot compile without MPI")
endif (MPI_FOUND)

link_directories(/usr/lib/x86_64-linux-gnu/openmpi/lib/)
target_link_libraries(ShamirShuffle ${MPI_LIBRARIES})

set(CPACK_PROJECT_NAME ${PROJECT_NAME})
set(CPACK_PROJECT_VERSION ${PROJECT_VERSION})

# Number of MPI parties (used by run, example, tests, benchmarks)
set(MPI_NUM_PARTIES "5" CACHE STRING "Number of MPI parties")

#target_compile_features(ShamirShuffle PUBLIC cxx_std_20)

include(CPack)

add_custom_target(run
    COMMAND mpiexec -n ${MPI_NUM_PARTIES} ShamirShuffle
    DEPENDS ShamirShuffle
)

# --- Example target ---
add_executable(ShamirShuffle_example ${SRC_FILES})
target_include_directories(ShamirShuffle_example PRIVATE include)
target_link_libraries(ShamirShuffle_example ${MPI_LIBRARIES})
target_link_libraries(ShamirShuffle_example ${Boost_LIBRARIES})
target_compile_definitions(ShamirShuffle_example PRIVATE RUN_EXAMPLE)
set_target_properties(ShamirShuffle_example PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# --- "make example" will build and run it ---
add_custom_target(example
    COMMAND mpiexec -n ${MPI_NUM_PARTIES} ShamirShuffle_example
    DEPENDS ShamirShuffle_example
    COMMENT "Running ShamirShuffle with RUN_EXAMPLE defined"
)

# --- GTest for mpc_communicator primitives ---
find_package(GTest QUIET)
if(GTest_FOUND)
    add_executable(test_mpc_communicator tests/test_mpc_communicator.cpp)
    target_include_directories(test_mpc_communicator PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_mpc_communicator GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    # Link all source files needed by mpc_communicator (excluding main.cpp)
    target_sources(test_mpc_communicator PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME mpc_communicator_tests COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/run_signed_mpi.py -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_mpc_communicator)
    set_tests_properties(mpc_communicator_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    )

    # --- GTest for my_permute ---
    add_executable(test_my_permute tests/test_my_permute.cpp)
    target_include_directories(test_my_permute PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_my_permute GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_my_permute PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME my_permute_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_my_permute)
    set_tests_properties(my_permute_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    )

    # --- GTest for my_shuffle ---
    add_executable(test_my_shuffle tests/test_my_shuffle.cpp)
    target_include_directories(test_my_shuffle PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_my_shuffle GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_my_shuffle PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME my_shuffle_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_my_shuffle)
    set_tests_properties(my_shuffle_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    )

    # --- GTest for keller_based_shuffle ---
    add_executable(test_keller_based_shuffle tests/test_keller_based_shuffle.cpp)
    target_include_directories(test_keller_based_shuffle PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_keller_based_shuffle GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_keller_based_shuffle PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME keller_based_shuffle_tests COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/run_signed_mpi.py -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_keller_based_shuffle)
    set_tests_properties(keller_based_shuffle_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    )

    # --- GTest for rand resource waste ---
    add_executable(test_rand_waste tests/test_rand_waste.cpp)
    target_include_directories(test_rand_waste PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_rand_waste GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_rand_waste PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME rand_waste_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_rand_waste)
    set_tests_properties(rand_waste_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )

    add_custom_target(check
        COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        COMMENT "Running all tests"
    )
endif()

# --- benchmark_shuffle: benchmark all shuffle protocols ---
# sz and len lists must be set at configure time (no defaults)
add_executable(benchmark_shuffle tools/benchmark_shuffle.cpp)
target_include_directories(benchmark_shuffle PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
target_link_libraries(benchmark_shuffle ${MPI_LIBRARIES} ${Boost_LIBRARIES})
target_sources(benchmark_shuffle PRIVATE
    src/secret_share.cpp
    src/polynomial.cpp
    src/field_int.cpp
    src/random_dis.cpp
    src/timer.cpp
    src/mpc_log.cpp
    src/math_gadget.cpp
    src/Benes_network.cpp
)
set_target_properties(benchmark_shuffle PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# 61-bit Mersenne-field variant (p = 2^61 - 1, 8-byte elements).
add_executable(benchmark_shuffle_m61 tools/benchmark_shuffle.cpp)
target_compile_definitions(benchmark_shuffle_m61 PRIVATE KSS_FIELD_61)
target_include_directories(benchmark_shuffle_m61 PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
target_link_libraries(benchmark_shuffle_m61 ${MPI_LIBRARIES} ${Boost_LIBRARIES})
target_sources(benchmark_shuffle_m61 PRIVATE
    src/secret_share.cpp
    src/polynomial.cpp
    src/field_int.cpp
    src/random_dis.cpp
    src/timer.cpp
    src/mpc_log.cpp
    src/math_gadget.cpp
    src/Benes_network.cpp
)
set_target_properties(benchmark_shuffle_m61 PROPERTIES
    OUTPUT_NAME benchmark_shuffle_m61
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# 64-bit Goldilocks-field variant (p = 2^64 - 2^32 + 1, 8-byte elements).
add_executable(benchmark_shuffle_g64 tools/benchmark_shuffle.cpp)
target_compile_definitions(benchmark_shuffle_g64 PRIVATE KSS_FIELD_64)
target_include_directories(benchmark_shuffle_g64 PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
target_link_libraries(benchmark_shuffle_g64 ${MPI_LIBRARIES} ${Boost_LIBRARIES})
target_sources(benchmark_shuffle_g64 PRIVATE
    src/secret_share.cpp
    src/polynomial.cpp
    src/field_int.cpp
    src/random_dis.cpp
    src/timer.cpp
    src/mpc_log.cpp
    src/math_gadget.cpp
    src/Benes_network.cpp
)
set_target_properties(benchmark_shuffle_g64 PROPERTIES
    OUTPUT_NAME benchmark_shuffle_g64
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
add_test(
    NAME network_sweep_model_tests
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_expand_network_sweeps.py
)

# Benchmark settings for scripts/run_target_benchmarks.sh
set(BENCHMARK_TIME_LIMIT "3600" CACHE STRING "Time limit for benchmarks (seconds)" FORCE)
set(BENCHMARK_SECURITY "semi_honest" CACHE STRING "Security model for benchmarks (semi_honest or malicious)")
set(NETWORK_BENCHMARK_REPETITIONS "3" CACHE STRING "Raw repetitions for benchmark-network-sweeps")

# Benchmark 1: vary number of parties, fix sz=2^16 and len=1
set(BENCHMARK_PARTY_LIST "3,6,9,12,15" CACHE STRING "n values for run_benchmarks_n" FORCE)
add_custom_target(run_benchmarks_n
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_target_benchmarks.sh
        --only-party-sweep
        --party-cases "${BENCHMARK_PARTY_LIST}"
        --fixed-size "65536"
        --len "1"
        --security "${BENCHMARK_SECURITY}"
        --time-limit "${BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running target benchmarks: vary n (3,6,9,12,15), sz=65536, len=1"
)

# Benchmark 2: vary sz, fix n=3 and len=1
set(BENCHMARK_SZ_LIST "16384,65536,262144,1048576,4194304" CACHE STRING "sz values for run_benchmarks_sz" FORCE)
add_custom_target(run_benchmarks_sz
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_target_benchmarks.sh
        --only-size-sweep
        --size-cases "${BENCHMARK_SZ_LIST}"
        --fixed-parties "3"
        --len "1"
        --security "${BENCHMARK_SECURITY}"
        --time-limit "${BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running target benchmarks: vary sz (2^14..2^22), n=3, len=1"
)

# Malicious benchmark presets use smaller defaults because the checked
# primitives and malicious shuffle verification are substantially heavier.
set(MALICIOUS_BENCHMARK_TIME_LIMIT "7200" CACHE STRING "Time limit for malicious benchmarks (seconds)")
set(MALICIOUS_BENCHMARK_PARTY_LIST "3,6,9,12,15" CACHE STRING "n values for run_malicious_benchmarks_n" FORCE)
set(MALICIOUS_BENCHMARK_SZ_LIST "1024,4096,16384,65536,262144" CACHE STRING "sz values for run_malicious_benchmarks_sz" FORCE)

add_custom_target(run_malicious_benchmarks_n
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_malicious_benchmarks.sh
        --only-party-sweep
        --party-cases "${MALICIOUS_BENCHMARK_PARTY_LIST}"
        --fixed-size "4096"
        --len "1"
        --time-limit "${MALICIOUS_BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running malicious benchmarks: vary n (3,6,9,12,15), sz=4096, len=1"
)

add_custom_target(run_malicious_benchmarks_sz
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_malicious_benchmarks.sh
        --only-size-sweep
        --size-cases "${MALICIOUS_BENCHMARK_SZ_LIST}"
        --fixed-parties "3"
        --len "1"
        --time-limit "${MALICIOUS_BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running malicious benchmarks: vary sz (2^10..2^18), n=3, len=1"
)

add_custom_target(run_malicious_benchmarks_smoke
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_malicious_benchmarks.sh
        --smoke
        --time-limit "${MALICIOUS_BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running malicious benchmark smoke cases"
)

add_custom_target(benchmark-semi
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_target_benchmarks.sh
        --party-cases "${BENCHMARK_PARTY_LIST}"
        --size-cases "${BENCHMARK_SZ_LIST}"
        --fixed-size "65536"
        --fixed-parties "3"
        --len "1"
        --security "semi_honest"
        --time-limit "${BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/summarize_benchmarks.py
        --input-dir ${CMAKE_SOURCE_DIR}/results
        --output ${CMAKE_SOURCE_DIR}/results/summary_semi_honest.md
        --title "Semi-honest benchmark summary"
        --size-cases "${BENCHMARK_SZ_LIST}"
        --size-fixed-parties "3"
        --party-cases "${BENCHMARK_PARTY_LIST}"
        --party-fixed-size "65536"
        --len "1"
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running full semi-honest benchmarks"
)

add_custom_target(benchmark-mali
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_malicious_benchmarks.sh
        --party-cases "${MALICIOUS_BENCHMARK_PARTY_LIST}"
        --size-cases "${MALICIOUS_BENCHMARK_SZ_LIST}"
        --fixed-size "4096"
        --fixed-parties "3"
        --len "1"
        --time-limit "${MALICIOUS_BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/summarize_benchmarks.py
        --input-dir ${CMAKE_SOURCE_DIR}/results/malicious
        --output ${CMAKE_SOURCE_DIR}/results/malicious/summary_malicious.md
        --title "Malicious benchmark summary"
        --size-cases "${MALICIOUS_BENCHMARK_SZ_LIST}"
        --size-fixed-parties "3"
        --party-cases "${MALICIOUS_BENCHMARK_PARTY_LIST}"
        --party-fixed-size "4096"
        --len "1"
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running full malicious benchmarks"
)

add_custom_target(benchmark
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_target_benchmarks.sh
        --party-cases "${BENCHMARK_PARTY_LIST}"
        --size-cases "${BENCHMARK_SZ_LIST}"
        --fixed-size "65536"
        --fixed-parties "3"
        --len "1"
        --security "semi_honest"
        --time-limit "${BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_malicious_benchmarks.sh
        --party-cases "${MALICIOUS_BENCHMARK_PARTY_LIST}"
        --size-cases "${MALICIOUS_BENCHMARK_SZ_LIST}"
        --fixed-size "4096"
        --fixed-parties "3"
        --len "1"
        --time-limit "${MALICIOUS_BENCHMARK_TIME_LIMIT}"
        --build-dir ${CMAKE_BINARY_DIR}
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/summarize_benchmarks.py
        --input-dir ${CMAKE_SOURCE_DIR}/results
        --output ${CMAKE_SOURCE_DIR}/results/summary_semi_honest.md
        --title "Semi-honest benchmark summary"
        --size-cases "${BENCHMARK_SZ_LIST}"
        --size-fixed-parties "3"
        --party-cases "${BENCHMARK_PARTY_LIST}"
        --party-fixed-size "65536"
        --len "1"
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/summarize_benchmarks.py
        --input-dir ${CMAKE_SOURCE_DIR}/results/malicious
        --output ${CMAKE_SOURCE_DIR}/results/malicious/summary_malicious.md
        --title "Malicious benchmark summary"
        --size-cases "${MALICIOUS_BENCHMARK_SZ_LIST}"
        --size-fixed-parties "3"
        --party-cases "${MALICIOUS_BENCHMARK_PARTY_LIST}"
        --party-fixed-size "4096"
        --len "1"
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running all semi-honest and malicious benchmarks"
)

add_custom_target(benchmark-network-sweeps
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_all_network_benchmarks.sh
        --build-dir ${CMAKE_BINARY_DIR}
        --repetitions "${NETWORK_BENCHMARK_REPETITIONS}"
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running raw benchmarks and expanding MiB/s-based network sweeps"
)

add_custom_target(clean_benchmarks
    COMMAND ${CMAKE_COMMAND} -E rm -rf ${CMAKE_BINARY_DIR}/results
    COMMENT "Removing benchmark results"
)
