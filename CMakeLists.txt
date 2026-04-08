cmake_minimum_required(VERSION 3.0.0)
project(SLIDE LANGUAGES CXX)
include(CTest)
enable_testing()


set(CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)


include_directories(include)
add_executable(SLIDE "src/main.cpp")
file(GLOB SRC_FILES "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
target_sources(SLIDE PRIVATE ${SRC_FILES})

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_FLAGS_RELEASE "-Ofast")

# BOOST
find_package(Boost REQUIRED COMPONENTS mpi serialization)
if(Boost_FOUND)
    target_include_directories(SLIDE PRIVATE ${Boost_INCLUDE_DIRS})
    target_link_libraries(SLIDE ${Boost_LIBRARIES})
endif()

# MPI
find_package(MPI REQUIRED)
if (MPI_FOUND)
    include_directories(SYSTEM ${MPI_INCLUDE_PATH})
else (MPI_FOUND)
    message(SEND_ERROR "This application cannot compile without MPI")
endif (MPI_FOUND)

link_directories(/usr/lib/x86_64-linux-gnu/openmpi/lib/)
target_link_libraries(SLIDE ${MPI_LIBRARIES})

set(CPACK_PROJECT_NAME ${PROJECT_NAME})
set(CPACK_PROJECT_VERSION ${PROJECT_VERSION})

# Number of MPI parties (used by run, example, tests, opt_batch, benchmarks)
set(MPI_NUM_PARTIES "5" CACHE STRING "Number of MPI parties")

#target_compile_features(SLIDE PUBLIC cxx_std_20)

include(CPack)

add_custom_target(run
    COMMAND mpiexec -n ${MPI_NUM_PARTIES} SLIDE
    DEPENDS SLIDE
)

# --- Example target ---
add_executable(SLIDE_example ${SRC_FILES})
target_include_directories(SLIDE_example PRIVATE include)
target_link_libraries(SLIDE_example ${MPI_LIBRARIES})
target_link_libraries(SLIDE_example ${Boost_LIBRARIES})
target_compile_definitions(SLIDE_example PRIVATE RUN_EXAMPLE)
set_target_properties(SLIDE_example PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# --- "make example" will build and run it ---
add_custom_target(example
    COMMAND mpiexec -n ${MPI_NUM_PARTIES} SLIDE_example
    DEPENDS SLIDE_example
    COMMENT "Running SLIDE with RUN_EXAMPLE defined"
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
    add_test(NAME mpc_communicator_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_mpc_communicator)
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

    # --- GTest for my_shuffle_2 ---
    add_executable(test_my_shuffle_2 tests/test_my_shuffle_2.cpp)
    target_include_directories(test_my_shuffle_2 PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_my_shuffle_2 GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_my_shuffle_2 PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME my_shuffle_2_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_my_shuffle_2)
    set_tests_properties(my_shuffle_2_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    )

    # --- GTest for my_shuffle_auto ---
    add_executable(test_my_shuffle_auto tests/test_my_shuffle_auto.cpp)
    target_include_directories(test_my_shuffle_auto PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_my_shuffle_auto GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_my_shuffle_auto PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME my_shuffle_auto_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_my_shuffle_auto)
    set_tests_properties(my_shuffle_auto_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    )

    # --- GTest for keller_shuffle ---
    add_executable(test_keller_shuffle tests/test_keller_shuffle.cpp)
    target_include_directories(test_keller_shuffle PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_keller_shuffle GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_keller_shuffle PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME keller_shuffle_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_keller_shuffle)
    set_tests_properties(keller_shuffle_tests PROPERTIES
        ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
    )

    # --- GTest for rpm_shuffle ---
    add_executable(test_rpm_shuffle tests/test_rpm_shuffle.cpp)
    target_include_directories(test_rpm_shuffle PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
    target_link_libraries(test_rpm_shuffle GTest::gtest ${MPI_LIBRARIES} ${Boost_LIBRARIES})
    target_sources(test_rpm_shuffle PRIVATE
        src/secret_share.cpp
        src/polynomial.cpp
        src/field_int.cpp
        src/random_dis.cpp
        src/timer.cpp
        src/mpc_log.cpp
        src/math_gadget.cpp
        src/Benes_network.cpp
    )
    add_test(NAME rpm_shuffle_tests COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_CURRENT_BINARY_DIR}/test_rpm_shuffle)
    set_tests_properties(rpm_shuffle_tests PROPERTIES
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

# --- opt_batch: find optimal batch_size for my_shuffle_2 ---
add_executable(opt_batch tools/opt_batch.cpp)
target_include_directories(opt_batch PRIVATE include ${Boost_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
target_link_libraries(opt_batch ${MPI_LIBRARIES} ${Boost_LIBRARIES})
target_sources(opt_batch PRIVATE
    src/secret_share.cpp
    src/polynomial.cpp
    src/field_int.cpp
    src/random_dis.cpp
    src/timer.cpp
    src/mpc_log.cpp
    src/math_gadget.cpp
    src/Benes_network.cpp
)
set_target_properties(opt_batch PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
add_custom_target(run_opt_batch
    COMMAND mpiexec -n ${MPI_NUM_PARTIES} ${CMAKE_BINARY_DIR}/opt_batch --output ${CMAKE_SOURCE_DIR}/opt_batch_table.csv
    DEPENDS opt_batch
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Finding optimal batch_size for all sz*len<2^20"
)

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

# Benchmark settings. Run the script directly for custom parameters: scripts/run_benchmarks.sh --sz "..." --len "..."
set(BENCHMARK_TIME_LIMIT "3600" CACHE STRING "Time limit for benchmarks (seconds)" FORCE)

# Benchmark 1: vary sz (256, 1024, 4096, ..., 262144), len=1
set(BENCHMARK_SZ_LIST "256,1024,4096,16384,65536,262144" CACHE STRING "sz values for run_benchmarks_sz" FORCE)
add_custom_target(run_benchmarks_sz
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_benchmarks.sh
        --sz "${BENCHMARK_SZ_LIST}"
        --len "1"
        --time-limit "${BENCHMARK_TIME_LIMIT}"
        --n-parties ${MPI_NUM_PARTIES}
        --build-dir ${CMAKE_BINARY_DIR}
        --opt-table ${CMAKE_SOURCE_DIR}/opt_batch_table.csv
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running benchmarks: vary sz (256..262144), len=1"
)

# Benchmark 2: vary len (1, 2, 4, 8, ..., 2048), sz=4096
set(BENCHMARK_LEN_LIST "1,2,4,8,16,32,64,128,256,512,1024,2048" CACHE STRING "len values for run_benchmarks_len" FORCE)
add_custom_target(run_benchmarks_len
    COMMAND bash ${CMAKE_SOURCE_DIR}/scripts/run_benchmarks.sh
        --sz "4096"
        --len "${BENCHMARK_LEN_LIST}"
        --time-limit "${BENCHMARK_TIME_LIMIT}"
        --n-parties ${MPI_NUM_PARTIES}
        --build-dir ${CMAKE_BINARY_DIR}
        --opt-table ${CMAKE_SOURCE_DIR}/opt_batch_table.csv
    DEPENDS benchmark_shuffle
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running benchmarks: vary len (1..2048), sz=4096"
)

add_custom_target(clean_benchmarks
    COMMAND ${CMAKE_COMMAND} -E rm -rf ${CMAKE_BINARY_DIR}/results
    COMMENT "Removing benchmark results"
)
