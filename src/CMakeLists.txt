# find and use Boost
set(Boost_NO_BOOST_CMAKE ON) # for backwards comptibility of cmake and boost >= 1.70
option(RABBITBIN_STATIC_BOOST "Link Boost libraries statically" OFF)
set(Boost_USE_STATIC_LIBS ${RABBITBIN_STATIC_BOOST})
find_package(Boost 1.66.0 COMPONENTS program_options filesystem system iostreams REQUIRED)
include_directories( ${Boost_INCLUDE_DIRS} )

# find and use OpenMP
find_package(OpenMP REQUIRED COMPONENTS C CXX)
message(STATUS "Using OpenMP ${OpenMP_CXX_VERSION}")

if(APPLE)
	#full Single Unix Standard v3 (SUSv3) conformance (the Unix API)
	add_definitions(-D_DARWIN_C_SOURCE)
endif()

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "XL")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  -qreport -qhot -qmaxmem=819200 -qoffload -qtgtarch=sm_70 -g")
set(EXTRALIBS ${EXTRALIBS} )
endif()

message("Boost cmake dir: ${Boost_DIR}")
message("Boost include: ${Boost_INCLUDE_DIRS}")
message("Boost libraries:" ${Boost_LIBRARIES})
message("Boost lib ver:" ${Boost_LIB_VERSION})
message("Boost lib dir:" ${Boost_LIBRARY_DIRS})

# ── Vendored RabbitBAM parallel BAM reader ──────────────────────────────────
# The minimal read path of RabbitBAM (BamReader + its block pipeline) under
# src/rabbitbam/ parallelises BGZF block decompression within a single BAM.
# Used by both rabbit_depth (standalone) and rabbitbin (in-process BAM→depth).
# Disable with -DRABBITBIN_USE_VENDORED_BAM=OFF.
option(RABBITBIN_USE_VENDORED_BAM "Use the vendored RabbitBAM parallel reader" ON)
set(DEFLATE_LIB ${LIBDEFLATE_LIBRARY})
if(RABBITBIN_USE_VENDORED_BAM)
  file(GLOB RABBITBAM_SRC ${CMAKE_CURRENT_SOURCE_DIR}/rabbitbam/*.cpp)
endif()

# RabbitBin: sketch-based metagenome binning.
# Binning computes dual depths from BAM. The
# standalone rabbit_depth binary also exposes the depth table writer.
set(RABBITBIN_SRC rabbitbin.cpp probmh.cpp rb_checkm2.cpp)
list(APPEND RABBITBIN_SRC rabbit_depth.cpp)
if(RABBITBIN_USE_VENDORED_BAM)
  list(APPEND RABBITBIN_SRC ${RABBITBAM_SRC})
endif()
set(RABBITBIN_CAN_FUSE TRUE)

# ── Vendored strobealign alignment engine (MIT, Kristoffer Sahlin) ──────────
# src/align/strobe/ holds the strobealign 0.17.0 alignment engine (randstrobe
# seeding + collinear chaining + SSW extension), used as the rabbitbin `map`
# backend (far faster AND higher binning quality than the legacy minimizer
# seed-and-extend). Only the ENGINE is vendored; FASTQ/SAM IO, the CLI and the
# producer-consumer pipeline are rabbitbin's own. Built as a separate static lib
# (no LTO, own -march=native) and linked into rabbitbin. Disable with
# -DRABBITBIN_ENABLE_STROBE=OFF.
option(RABBITBIN_ENABLE_STROBE "Build the vendored strobealign map engine" ON)
include(CheckCXXCompilerFlag)
set(RABBITBIN_STROBE_OK FALSE)
if(RABBITBIN_ENABLE_STROBE AND HTSlib_FOUND)
  # Engine only: exclude the file-IO modules (iowrap/fastq need ISA-L; rabbitbin
  # supplies its own FASTQ reader). refs.cpp (zstr .gz FASTA + to_uppercase) and
  # io.cpp (binary index r/w) are light and kept.
  file(GLOB STROBE_SRC ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe/*.cpp)
  list(FILTER STROBE_SRC EXCLUDE REGEX "/(iowrap|fastq)\\.cpp$")
  add_library(strobe_engine STATIC
    ${STROBE_SRC}
    ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe/ext/ssw/ssw.c
    ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe/ext/ssw/ssw_cpp.cpp)
  target_include_directories(strobe_engine PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe
    ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe/ext
    ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe/ext/zstr/src
    ${HTSlib_INCLUDE_DIRS})
  target_compile_features(strobe_engine PUBLIC cxx_std_17)
  find_package(Threads REQUIRED)
  target_link_libraries(strobe_engine PUBLIC Threads::Threads ${ZLIB_LIBRARIES} ${HTSlib_LIBRARIES})
  if(NOT "${EXTRA_DEPENDENCIES}" STREQUAL "")
    add_dependencies(strobe_engine ${EXTRA_DEPENDENCIES})
  endif()
  check_cxx_compiler_flag("-march=native" STROBE_MARCH_NATIVE)
  if(RABBITBIN_NATIVE_ARCH AND STROBE_MARCH_NATIVE)
    target_compile_options(strobe_engine PRIVATE -march=native)
  endif()
  set(RABBITBIN_STROBE_OK TRUE)
  message(STATUS "rabbitbin: vendored strobealign map engine enabled")
endif()

# ── align / sort / index subcommands (rabbitbin map / bwa / sortbam / bai) ──
# Self-contained CPU aligner (src/align), coordinate sort (src/bamsort), and
# BAI index (src/bamindex), fused by src/rb_map.cpp. Needs htslib (BAM/BGZF
# read+write+index) and zlib (FASTQ.gz). Disable with -DRABBITBIN_ENABLE_MAP=OFF.
option(RABBITBIN_ENABLE_MAP "Build align/sort/index subcommands (map/bwa/sortbam/bai)" ON)
set(RABBITBIN_MAP_OK FALSE)
if(RABBITBIN_ENABLE_MAP AND HTSlib_FOUND)
  list(APPEND RABBITBIN_SRC
    rb_map.cpp
    align/rb_align.cpp align/sa_index.cpp align/sa_map.cpp
    bamsort/rb_sort.cpp
    bamindex/rb_index.cpp)
  if(RABBITBIN_STROBE_OK)
    list(APPEND RABBITBIN_SRC align/rb_strobe.cpp)
  endif()
  set(RABBITBIN_MAP_OK TRUE)
endif()

add_executable(rabbitbin ${RABBITBIN_SRC})
# Use the same executable-relative driver path in the build and install trees.
# Only the checkm2 subcommand launches Python. The optional optimized tools are
# built separately by scripts/build_checkm2_helpers.py.
set(checkm2_driver "${PROJECT_SOURCE_DIR}/scripts/rabbitbin_checkm2.py")
configure_file("${checkm2_driver}" "${CMAKE_BINARY_DIR}/share/rabbitbin/rabbitbin_checkm2.py" COPYONLY)
install(FILES "${checkm2_driver}" DESTINATION share/rabbitbin)
install(DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/checkm2_helpers/"
        DESTINATION libexec/rabbitbin/checkm2 OPTIONAL USE_SOURCE_PERMISSIONS)
# Keep a portable binary. Compile the existing vector kernels separately
# only when the compiler can isolate them and check support at runtime.
include(CheckCXXSourceCompiles)
check_cxx_source_compiles([=[
  #include <immintrin.h>
  __attribute__((target("avx512f,avx512bw,avx512vnni")))
  __m512i dot(__m512i x) { return _mm512_dpbusd_epi32(x, x, x); }
  int main() {
    return __builtin_cpu_supports("avx512vnni") && __builtin_cpu_supports("avx512bw")
        && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("popcnt");
  }
]=] RB_GRAPH_DISPATCH)
if(RB_GRAPH_DISPATCH)
  target_compile_definitions(rabbitbin PRIVATE RB_GRAPH_DISPATCH)
endif()
if(NOT "${EXTRA_DEPENDENCIES}" STREQUAL "")
  add_dependencies(rabbitbin ${EXTRA_DEPENDENCIES})
endif()
target_include_directories(rabbitbin PRIVATE ${LIBDEFLATE_INCLUDE_DIR})
if(RABBITBIN_MAP_OK)
  target_compile_definitions(rabbitbin PRIVATE RABBITBIN_ENABLE_MAP)
  target_include_directories(rabbitbin PRIVATE
    ${HTSlib_INCLUDE_DIRS}
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/align
    ${CMAKE_CURRENT_SOURCE_DIR}/bamsort)
  target_link_libraries(rabbitbin ${HTSlib_LIBRARIES} ${ZLIB_LIBRARIES})
  if(RABBITBIN_STROBE_OK)
    target_compile_definitions(rabbitbin PRIVATE RABBITBIN_ENABLE_STROBE)
    target_include_directories(rabbitbin PRIVATE
      ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe
      ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe/ext
      ${CMAKE_CURRENT_SOURCE_DIR}/align/strobe/ext/zstr/src)
    target_link_libraries(rabbitbin strobe_engine)
  endif()
  message(STATUS "rabbitbin: align/sort/index subcommands enabled (map/bwa/sortbam/bai)")
else()
  message(STATUS "rabbitbin: align/sort/index subcommands disabled (need htslib)")
endif()
target_link_libraries(rabbitbin ${ZLIB_LIBRARIES} ${Boost_LIBRARIES} ${EXTRALIBS}
  RabbitBin_VERSION_LIB OpenMP::OpenMP_CXX)
target_link_libraries(rabbitbin ${LIBDEFLATE_LIBRARY})
if(RABBITBIN_CAN_FUSE)
  # RABBITBIN_FUSE      → rabbitbin.cpp enables the BAM input path
  # RABBIT_DEPTH_NO_MAIN→ rabbit_depth.cpp drops main() (only shared symbol)
  # USE_RABBITBAM       → rabbit_depth.cpp/rabbitbam parallel reader
  # These are TARGET-scoped (not set_source_files_properties, which would leak
  # onto the standalone rabbit_depth target sharing rabbit_depth.cpp). Each .cpp
  # ignores macros it does not reference.
  target_compile_definitions(rabbitbin PRIVATE RABBITBIN_FUSE RABBIT_DEPTH_NO_MAIN)
  target_include_directories(rabbitbin PRIVATE ${HTSlib_INCLUDE_DIRS})
  target_link_libraries(rabbitbin ${HTSlib_LIBRARIES})
  if(RABBITBIN_USE_VENDORED_BAM)
    target_compile_definitions(rabbitbin PRIVATE USE_RABBITBAM)
    target_include_directories(rabbitbin PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/rabbitbam)
  endif()
  message(STATUS "rabbitbin: in-process BAM→depth enabled (BAM input auto-detected)")
endif()

# ── ISA-L (igzip) fast gzip inflate for the streaming large-.gz reader ──────
# Optional: when libisal + igzip_lib.h are found, the streaming FASTA reader's
# producer decompresses .gz with ISA-L's igzip (~2-4x faster than zlib) instead
# of gzread.  Purely a speedup — results are identical (same DEFLATE bytes), and
# the uncompressed mmap path / small-.gz libdeflate path are untouched.  When
# ISA-L is absent the code compiles to the zlib path unchanged.
# Override search roots with -DISAL_ROOT=/path (expects include/ and lib/).
# Default to the vendored build at thirdparty/isa-l/_inst when present, so a
# plain `cmake ..` picks up igzip automatically once ISA-L has been built there.
if(NOT ISAL_ROOT)
  set(ISAL_ROOT "${CMAKE_SOURCE_DIR}/thirdparty/isa-l/_inst")
endif()
find_library(ISAL_LIB NAMES libisal.a isal HINTS ${ISAL_ROOT}/lib ${ISAL_ROOT}/lib64)
find_path(ISAL_INCLUDE_DIR igzip_lib.h HINTS ${ISAL_ROOT}/include PATH_SUFFIXES isa-l)
if(ISAL_LIB AND ISAL_INCLUDE_DIR)
  target_compile_definitions(rabbitbin PRIVATE USE_IGZIP)
  target_include_directories(rabbitbin PRIVATE ${ISAL_INCLUDE_DIR})
  target_link_libraries(rabbitbin ${ISAL_LIB})
  message(STATUS "rabbitbin: ISA-L igzip enabled (${ISAL_LIB}) — fast .gz inflate")
else()
  message(STATUS "rabbitbin: ISA-L not found; .gz uses zlib (set -DISAL_ROOT to enable igzip)")
endif()

# ── libnuma: interleave the large read-only winner array across NUMA nodes ───
# On a multi-socket box the O(N^2) pair-pass streams the (multi-GB) PMH winner
# array from whichever node first-touched it, so all cores hammer one memory
# controller and cross-socket reads cap throughput.  When libnuma is present we
# migrate that array to MPOL_INTERLEAVE before the pass so both controllers
# share the load.  Purely a memory-placement change — results are identical, and
# without libnuma the code compiles to a no-op (HAVE_LIBNUMA undefined).
find_library(NUMA_LIB NAMES numa)
find_path(NUMA_INCLUDE_DIR numa.h)
if(NUMA_LIB AND NUMA_INCLUDE_DIR)
  target_compile_definitions(rabbitbin PRIVATE HAVE_LIBNUMA)
  target_include_directories(rabbitbin PRIVATE ${NUMA_INCLUDE_DIR})
  target_link_libraries(rabbitbin ${NUMA_LIB})
  message(STATUS "rabbitbin: libnuma enabled (${NUMA_LIB}) — winner array NUMA interleave")
else()
  message(STATUS "rabbitbin: libnuma not found; NUMA interleave disabled")
endif()

include(CheckCXXCompilerFlag)
if(RABBITBIN_NATIVE_ARCH)
  check_cxx_compiler_flag("-march=native" COMPILER_SUPPORTS_MARCH_NATIVE)
  if(COMPILER_SUPPORTS_MARCH_NATIVE)
    target_compile_options(rabbitbin PRIVATE -march=native)
    message(STATUS "rabbitbin: native CPU tuning enabled")
  else()
    message(WARNING "RABBITBIN_NATIVE_ARCH requested, but -march=native is unsupported")
  endif()
else()
  message(STATUS "rabbitbin: portable CPU build (set -DRABBITBIN_NATIVE_ARCH=ON for local tuning)")
endif()
# Link-time optimization: rabbitbin is split across rabbitbin.cpp + probmh.cpp,
# so the hot ProbMinHash methods (addHashFromRng, tracker update, jaccard) live
# in a different translation unit from their per-contig sketch caller and cannot
# be inlined without LTO. Enabling IPO lets the compiler inline + specialise the
# sketch hot path across the TU boundary. No -ffast-math is implied, so floating
# point results are unchanged. Only applied if the toolchain supports it.
check_cxx_compiler_flag("-flto" COMPILER_SUPPORTS_LTO)
if(COMPILER_SUPPORTS_LTO)
  # Apply LTO explicitly to both compile and link so the objects are emitted as
  # LTO bytecode and the final codegen sees both TUs. -march=native is re-asserted
  # on the link line because LTO performs code generation at link time.
  target_compile_options(rabbitbin PRIVATE -flto)
  target_link_options(rabbitbin PRIVATE -flto)
  if(RABBITBIN_NATIVE_ARCH AND COMPILER_SUPPORTS_MARCH_NATIVE)
    target_link_options(rabbitbin PRIVATE -march=native)
  endif()
  message("rabbitbin: LTO enabled")
else()
  message("rabbitbin: LTO not supported by compiler")
endif()

# Aggressive loop unrolling for the hand-vectorised hot kernels (k-mer rolling,
# winner-match / popcount / dot-product inner loops).  Matches the build flags
# used by RabbitSketch and RabbitTClust, where -funroll-loops complements the
# manual 8/16-lane unrolling in the SIMD paths.  No effect on FP semantics.
check_cxx_compiler_flag("-funroll-loops" COMPILER_SUPPORTS_FUNROLL)
if(COMPILER_SUPPORTS_FUNROLL)
  target_compile_options(rabbitbin PRIVATE -funroll-loops)
  message("rabbitbin: -funroll-loops enabled")
endif()

install(TARGETS rabbitbin DESTINATION bin/)

set(targets rabbit_depth rabbit_overlap)
foreach(target ${targets})
   add_executable(${target} ${target}.cpp)
   if (NOT "${EXTRA_DEPENDENCIES}" STREQUAL "")
     add_dependencies(${target} ${EXTRA_DEPENDENCIES})
   endif()
   # The htslib headers were previously found only via the default /usr/include
   # search path, which silently pinned an old system htslib. Add the located
   # include dir explicitly so the build matches HTSlib_LIBRARIES (e.g. a newer
   # htslib supplied via -DHTSLIB_ROOT).
   target_include_directories(${target} PRIVATE ${HTSlib_INCLUDE_DIRS})
   # A static HTSlib configured with libdeflate does not carry that transitive
   # dependency in the archive itself.  Keep libdeflate after HTSlib on the
   # link line so the fully bundled build works as well as a shared system
   # HTSlib build.
   target_link_libraries(${target} ${HTSlib_LIBRARIES} ${ZLIB_LIBRARIES}
     ${LIBDEFLATE_LIBRARY} ${Boost_LIBRARIES} RabbitBin_VERSION_LIB
     OpenMP::OpenMP_CXX)
endforeach()

# ── Vendored RabbitBAM parallel reader for the standalone rabbit_depth ──────
# Same vendored reader configured above for rabbitbin; here it is added to the
# standalone rabbit_depth binary. BamReader::getBam1_t() yields records in the
# SAME order as sam_read1, so the emitted depth table is byte-identical.
if(RABBITBIN_USE_VENDORED_BAM)
  message(STATUS "rabbit_depth: vendored RabbitBAM parallel reader enabled")
  target_sources(rabbit_depth PRIVATE ${RABBITBAM_SRC})
  target_compile_definitions(rabbit_depth PRIVATE USE_RABBITBAM)
  target_include_directories(rabbit_depth PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/rabbitbam
    ${LIBDEFLATE_INCLUDE_DIR})
endif()

install(TARGETS ${targets}
        DESTINATION bin/
       )

# Build the native marker model.
if(DEFINED RABBITBIN_ENABLE_MARKER AND NOT RABBITBIN_ENABLE_MARKER)
  message(FATAL_ERROR "RabbitBin bin requires native marker support. Remove -DRABBITBIN_ENABLE_MARKER=OFF.")
endif()
add_subdirectory(marker)

# Only the integration test driver can export intermediate edges and depths.
# Never enable these probes in the installed CLI, even in a test build.
if(NOT NO_TESTING)
  add_executable(rabbitbin_test_driver rabbitbin.cpp rabbit_depth.cpp probmh.cpp
                 rb_checkm2.cpp ${RABBITBAM_SRC})
  target_compile_definitions(rabbitbin_test_driver PRIVATE
    RB_TEST_HOOKS RABBITBIN_FUSE RABBIT_DEPTH_NO_MAIN
    $<$<BOOL:${RABBITBIN_USE_VENDORED_BAM}>:USE_RABBITBAM>
    $<$<BOOL:${RB_GRAPH_DISPATCH}>:RB_GRAPH_DISPATCH>)
  target_include_directories(rabbitbin_test_driver PRIVATE $<TARGET_PROPERTY:rabbitbin,INCLUDE_DIRECTORIES>)
  target_compile_options(rabbitbin_test_driver PRIVATE $<TARGET_PROPERTY:rabbitbin,COMPILE_OPTIONS>)
  target_link_options(rabbitbin_test_driver PRIVATE $<TARGET_PROPERTY:rabbitbin,LINK_OPTIONS>)
  target_link_libraries(rabbitbin_test_driver PRIVATE rb_marker RabbitBin_VERSION_LIB
    OpenMP::OpenMP_CXX ${HTSlib_LIBRARIES} ${ZLIB_LIBRARIES} ${LIBDEFLATE_LIBRARY}
    ${Boost_LIBRARIES} ${EXTRALIBS})
endif()
