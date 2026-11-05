// Bounded sparse soft-label propagation for fixed-graph mechanism experiments.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>
#include <omp.h>

extern "C" int propagate(int n, int k, int width, int iterations, int threads,
                         const int64_t *offset, const int32_t *neighbor,
                         const float *weight, const int32_t *initial,
                         const uint8_t *anchor, float restart, float min_p,
                         int32_t *output, float *confidence) {
  if (n <= 0 || k <= 0 || width <= 0 || width > 32 || iterations <= 0) return -1;
  width = std::min(width, k);
  std::vector<int32_t> label(size_t(n)*width, -1), next_label(label.size(), -1);
  std::vector<float> probability(label.size(), 0), next_probability(label.size(), 0);
  for (int i=0; i<n; ++i) {
    if (initial[i] >= k) return -2;
    if (initial[i] >= 0) {
      label[size_t(i)*width] = initial[i]; probability[size_t(i)*width] = 1;
    }
  }
  int completed = 0;
  for (int iteration=0; iteration<iterations; ++iteration) {
    double change = 0;
    std::fill(next_label.begin(), next_label.end(), -1);
    std::fill(next_probability.begin(), next_probability.end(), 0);
    #pragma omp parallel num_threads(threads) reduction(+:change)
    {
      std::vector<float> support(k, 0);
      std::vector<int> touched;
      touched.reserve(k);
      #pragma omp for schedule(dynamic,128)
      for (int i=0; i<n; ++i) {
        size_t row = size_t(i)*width;
        if (anchor[i] && initial[i] >= 0) {
          next_label[row] = initial[i]; next_probability[row] = 1;
          continue;
        }
        touched.clear();
        float total = 0;
        for (int64_t e=offset[i]; e<offset[i+1]; ++e) {
          int j = neighbor[e];
          if (j < 0 || j >= n) continue;
          size_t other = size_t(j)*width;
          for (int w=0; w<width && label[other+w]>=0; ++w) {
            int c = label[other+w];
            float value = weight[e]*probability[other+w];
            if (value <= 0) continue;
            if (support[c] == 0) touched.push_back(c);
            support[c] += value; total += value;
          }
        }
        if (restart > 0 && initial[i] >= 0) {
          float value = std::max(total,1.f)*restart/std::max(1.f-restart,1e-6f);
          if (support[initial[i]] == 0) touched.push_back(initial[i]);
          support[initial[i]] += value; total += value;
        }
        auto order = [&](int a, int b) {
          return support[a] == support[b] ? a < b : support[a] > support[b];
        };
        int retained = std::min(width,int(touched.size()));
        std::partial_sort(touched.begin(), touched.begin()+retained, touched.end(), order);
        float retained_mass = 0;
        for (int w=0; w<retained; ++w) retained_mass += support[touched[w]];
        if (retained_mass > 0) {
          for (int w=0; w<retained; ++w) {
            next_label[row+w] = touched[w];
            // Keep discarded mass as uncertainty; renormalize when propagated
            // through the next neighborhood, rather than inventing confidence.
            next_probability[row+w] = support[touched[w]]/total;
          }
        }
        for (int w=0; w<width; ++w) {
          float before = 0;
          int c = next_label[row+w];
          for (int v=0; v<width; ++v)
            if (label[row+v] == c) before = probability[row+v];
          change += std::abs(next_probability[row+w]-before);
        }
        for (int c:touched) support[c] = 0;
      }
    }
    label.swap(next_label); probability.swap(next_probability);
    completed = iteration+1;
    if (change < 1e-5*n) break;
  }
  for (int i=0; i<n; ++i) {
    confidence[i] = probability[size_t(i)*width];
    output[i] = confidence[i] >= min_p ? label[size_t(i)*width] : -1;
  }
  return completed;
}
