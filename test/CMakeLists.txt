
set(CTEST_OUTPUT_ON_FAILURE 1)


add_executable(test_bam_aux test_bam_aux.cpp)
find_package(Threads REQUIRED)
target_include_directories(test_bam_aux PRIVATE ${HTSlib_INCLUDE_DIRS})
target_link_libraries(test_bam_aux ${HTSlib_LIBRARIES} ${ZLIB_LIBRARIES}
                     Threads::Threads ${CMAKE_DL_LIBS})
if(DEFLATE_LIB)
  target_link_libraries(test_bam_aux ${DEFLATE_LIB})
endif()
if(NOT "${EXTRA_DEPENDENCIES}" STREQUAL "")
  add_dependencies(test_bam_aux ${EXTRA_DEPENDENCIES})
endif()
add_test(NAME test_bam_aux COMMAND test_bam_aux)

find_package(Python3 3.6 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME rabbitbin_checkm2_help
           COMMAND rabbitbin --checkm2 --python=${Python3_EXECUTABLE} --help)
  set_tests_properties(rabbitbin_checkm2_help PROPERTIES PASS_REGULAR_EXPRESSION "diamond-jobs")
  add_test(NAME rabbitbin_checkm2_features
           COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/checkm2_features_test.py"
                   $<TARGET_FILE:rabbitbin>)
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_test(NAME test_cpu_affinity COMMAND ${Python3_EXECUTABLE}
             ${CMAKE_CURRENT_SOURCE_DIR}/test_cpu_affinity.py $<TARGET_FILE:rabbitbin>)
  endif()
  add_test(NAME test_coverage_edges
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/test_coverage_edges.py
                   $<TARGET_FILE:rabbitbin_test_driver>
                   ${CMAKE_BINARY_DIR}/test-coverage-edges)
  add_test(NAME test_absolute_candidate_graph
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/test_absolute_candidate_graph.py
                   $<TARGET_FILE:rabbitbin_test_driver>
                   ${CMAKE_BINARY_DIR}/test-abundance-filter-graph)
  find_program(SAMTOOLS_EXECUTABLE samtools)
  if(SAMTOOLS_EXECUTABLE)
    add_test(NAME test_output_depth
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_output_depth.py
                     $<TARGET_FILE:rabbitbin> ${CMAKE_BINARY_DIR}/test-output-depth
                     ${SAMTOOLS_EXECUTABLE})
  endif()
  if(SAMTOOLS_EXECUTABLE AND DEFLATE_LIB)
    add_test(NAME test_fragment_depth
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/test_fragment_depth.py
                     $<TARGET_FILE:rabbitbin_test_driver>
                     ${CMAKE_BINARY_DIR}/test-fragment-depth
                     ${SAMTOOLS_EXECUTABLE})
    add_test(NAME test_bam_depth_equivalence
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/test_bam_depth_equivalence.py
                     $<TARGET_FILE:rabbitbin_test_driver>
                     ${CMAKE_BINARY_DIR}/test-bam-depth-equivalence
                     ${SAMTOOLS_EXECUTABLE})
  else()
    message(STATUS "samtools/libdeflate unavailable; BAM depth equivalence test not registered")
  endif()
  add_test(NAME test_wrapper_paths
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/test_wrapper_paths.py
                   ${CMAKE_BINARY_DIR}/src/run_rabbitbin.sh
                   ${CMAKE_CURRENT_SOURCE_DIR}
                   ${CMAKE_BINARY_DIR}/test-wrapper-paths)
else()
  message(STATUS "Python 3.6+ unavailable; Python integration tests not registered")
endif()

set(RABBITBIN_CHECKM2_TEST_PYTHON "" CACHE FILEPATH
    "CheckM2 1.1.0 environment Python for optional compatibility tests")
if(RABBITBIN_CHECKM2_TEST_PYTHON)
  foreach(suite cli native)
    add_test(NAME rabbitbin_checkm2_${suite}
             COMMAND "${RABBITBIN_CHECKM2_TEST_PYTHON}"
                     "${CMAKE_CURRENT_SOURCE_DIR}/checkm2_${suite}_test.py"
                     $<TARGET_FILE:rabbitbin>)
  endforeach()
endif()

file(MAKE_DIRECTORY  ${CMAKE_BINARY_DIR}/test-each)
add_test(NAME test_depths
         COMMAND ${CMAKE_BINARY_DIR}/src/rabbit_depth --referenceFasta ${CMAKE_CURRENT_SOURCE_DIR}/contigs.fa --outputDepth contigs_depth.txt ${CMAKE_CURRENT_SOURCE_DIR}/contigs-1000.fastq.bam
         WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/test-each
        )

file(MAKE_DIRECTORY  ${CMAKE_BINARY_DIR}/test-each)
add_test(NAME test_depths_gc_window_longer_than_contig
         COMMAND ${CMAKE_BINARY_DIR}/src/rabbit_depth --referenceFasta ${CMAKE_CURRENT_SOURCE_DIR}/contigs.fa --outputDepth contigs_depth_gc_window.txt --outputGC contigs_gc_window.txt --outputReadStats contigs_read_stats.txt --outputKmers contigs_kmers.txt --gcWindow 6000 ${CMAKE_CURRENT_SOURCE_DIR}/contigs-1000.fastq.bam
         WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/test-each
        )

file(MAKE_DIRECTORY  ${CMAKE_BINARY_DIR}/test-each)
add_test(NAME test_depths_malformed_softclip_only
         COMMAND ${CMAKE_BINARY_DIR}/src/rabbit_depth --referenceFasta ${CMAKE_CURRENT_SOURCE_DIR}/contigs.fa --outputDepth malformed_depth.txt --outputGC malformed_gc.txt --outputReadStats malformed_readstats.txt --outputKmers malformed_kmers.txt ${CMAKE_CURRENT_SOURCE_DIR}/malformed_softclip_only.bam
         WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/test-each
        )

file(MAKE_DIRECTORY  ${CMAKE_BINARY_DIR}/test-each)
add_test(NAME test_rabbitbin
         COMMAND ${CMAKE_BINARY_DIR}/src/rabbitbin --min-bin-size 0 --assembly ${CMAKE_CURRENT_SOURCE_DIR}/contigs.fa --bam ${CMAKE_CURRENT_SOURCE_DIR}/contigs-1000.fastq.bam --threads 2 --output rabbitbin/contigs_bins -v
         WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/test-each
        )

file(COPY ${CMAKE_SOURCE_DIR}/run_rabbitbin.sh DESTINATION ${CMAKE_BINARY_DIR}/src)
file(MAKE_DIRECTORY  ${CMAKE_BINARY_DIR}/test-runRabbitBin)
add_test(NAME run_rabbitbin.sh
         COMMAND  ${CMAKE_BINARY_DIR}/src/run_rabbitbin.sh --min-bin-size 0 ${CMAKE_CURRENT_SOURCE_DIR}/contigs.fa ${CMAKE_CURRENT_SOURCE_DIR}/contigs-1000.fastq.bam
         WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/test-runRabbitBin
        )

add_test(NAME rabbitbin_version
         COMMAND ${CMAKE_COMMAND}
                 "-DRABBITBIN=${CMAKE_BINARY_DIR}/src/rabbitbin"
                 "-DEXPECTED_VERSION=${RabbitBin_VERSION_STRING}"
                 "-DEXPECTED_REVISION=${RabbitBin_GIT_COMMIT}"
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/test_version.cmake)

add_test(NAME test_htslib_prefix
         COMMAND ${CMAKE_COMMAND}
                 "-DMODULE_DIR=${CMAKE_SOURCE_DIR}/cmake/Modules"
                 "-DWORK_DIR=${CMAKE_BINARY_DIR}/test-htslib-prefix"
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/test_htslib_prefix.cmake)

add_test(NAME test_version_metadata
         COMMAND ${CMAKE_COMMAND}
                 "-DMODULE_DIR=${CMAKE_SOURCE_DIR}/cmake/Modules"
                 "-DWORK_DIR=${CMAKE_BINARY_DIR}/test-version-metadata"
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/test_version_metadata.cmake)

find_package(OpenMP REQUIRED COMPONENTS CXX)
add_executable(test_marker_index ../scripts/marker/test_marker_index.cpp)
target_compile_options(test_marker_index PRIVATE -UNDEBUG)
add_test(NAME test_marker_index COMMAND test_marker_index)

set(Boost_NO_BOOST_CMAKE ON)
set(Boost_USE_STATIC_LIBS ${RABBITBIN_STATIC_BOOST})
find_package(Boost 1.66.0 REQUIRED COMPONENTS system)
add_executable(test_fisher_markers test_fisher_markers.cpp)
target_link_libraries(test_fisher_markers PRIVATE RabbitBin_VERSION_LIB OpenMP::OpenMP_CXX
                      ${ZLIB_LIBRARIES} Boost::system)
if(TARGET zlib)
  add_dependencies(test_fisher_markers zlib)
endif()
add_test(NAME test_fisher_markers COMMAND test_fisher_markers)

add_executable(test_marker_model test_marker_model.cpp)
target_link_libraries(test_marker_model PRIVATE rb_marker OpenMP::OpenMP_CXX)
add_test(NAME test_marker_model COMMAND test_marker_model)
foreach(test_name IN ITEMS test_depth_blocks test_split_assignments)
  add_executable(${test_name} ${test_name}.cpp)
  target_compile_options(${test_name} PRIVATE -ffp-contract=off)
  if(RABBITBIN_NATIVE_ARCH AND COMPILER_SUPPORTS_MARCH_NATIVE)
    target_compile_options(${test_name} PRIVATE -march=native)
  endif()
  target_link_libraries(${test_name} PRIVATE rb_marker OpenMP::OpenMP_CXX)
  add_test(NAME ${test_name} COMMAND ${test_name})
endforeach()
if(RB_GRAPH_DISPATCH)
  target_compile_definitions(test_split_assignments PRIVATE RB_GRAPH_DISPATCH)
  target_compile_definitions(test_depth_blocks PRIVATE RB_GRAPH_DISPATCH)
endif()
add_test(NAME test_marker_installation
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/marker_smoke.sh $<TARGET_FILE:rabbitbin>)

add_executable(test_pmh_table test_pmh_table.cpp ../src/probmh.cpp)
add_test(NAME test_pmh_table COMMAND test_pmh_table)

add_executable(test_threads test_threads.cpp)
target_link_libraries(test_threads PRIVATE OpenMP::OpenMP_CXX)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/test-threads/job/step)
add_test(NAME test_threads COMMAND test_threads
         WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/test-threads)
set_tests_properties(test_threads PROPERTIES ENVIRONMENT
                     "OMP_THREAD_LIMIT=3;OMP_NUM_THREADS=1;OMP_DYNAMIC=true")

add_executable(test_winner_bytes test_winner_bytes.cpp)
target_link_libraries(test_winner_bytes PRIVATE OpenMP::OpenMP_CXX)
if(RB_GRAPH_DISPATCH)
  target_compile_definitions(test_winner_bytes PRIVATE RB_GRAPH_DISPATCH)
endif()
add_test(NAME test_winner_bytes COMMAND test_winner_bytes)
set_tests_properties(test_winner_bytes PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=3")

add_executable(test_graph_coverage test_graph_coverage.cpp)
if(RB_GRAPH_DISPATCH)
  target_compile_definitions(test_graph_coverage PRIVATE RB_GRAPH_DISPATCH)
endif()
target_link_libraries(test_graph_coverage PRIVATE OpenMP::OpenMP_CXX)
add_test(NAME test_graph_coverage COMMAND test_graph_coverage)
set_tests_properties(test_graph_coverage PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=3")
