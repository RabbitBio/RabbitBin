#pragma once

// Shared CPU check for the graph and recruitment dot products.
#if defined(RB_GRAPH_DISPATCH)
#define RB_RANK8_TARGET __attribute__((target("avx512f,avx512bw,avx512vnni")))
inline bool rb_has_rank8() {
  return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
         __builtin_cpu_supports("avx512vnni");
}
#elif defined(__AVX512VNNI__) && defined(__AVX512BW__)
#define RB_RANK8_TARGET
inline bool rb_has_rank8() { return true; }
#endif
