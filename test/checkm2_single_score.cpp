// SPDX-License-Identifier: GPL-3.0-or-later
// Differential test for the single-subject banded score-only fast path.
#include "dp/swipe/rb_single_score.h"
#include <iostream>
#include <random>
#include <utility>

using RabbitSingleScore::Row;
using std::vector;

static std::pair<int, int> scalar(const vector<int8_t>& query, const vector<int8_t>& target,
                                  const int8_t* bias, const Row* scores, int d0, int d1, int go, int ge) {
    vector<int> diagonal(d1 - d0), gaps(d1 - d0 + 1);
    int best = 0, column = 0;
    const int start = std::max(0, 1 - d1);
    for (int j = start; j < int(target.size()); ++j) {
        int vertical = 0, peak = 0;
        const int origin = j + d0, begin = std::max(0, origin), end = std::min(int(query.size()), j + d1);
        if (begin >= end) break;
        for (int i = begin; i < end; ++i) {
            const int k = i - origin, horizontal = gaps[k + 1];
            const int match = scores[target[j]][query[i] & 31] + (bias ? bias[i] : 0);
            const int h = std::max({0, diagonal[k] + match, horizontal, vertical});
            diagonal[k] = h;
            gaps[k] = std::max({0, horizontal - ge, h - go});
            vertical = std::max({0, vertical - ge, h - go});
            peak = std::max(peak, h);
        }
        if (peak > best) { best = peak; column = j - start; }
    }
    return {best, column};
}

int main() {
    std::mt19937 random(729);
    Row scores[32];
    for (auto& row : scores) for (auto& v : row) v = int(random() % 29) - 16;
    int tested = 0;
    for (int trial = 0; trial < 30000; ++trial) {
        const int qlen = 1 + random() % 190, tlen = 1 + random() % 200;
        const int d0 = int(random() % (qlen + tlen)) - tlen, d1 = d0 + 1 + random() % 80;
        if (std::max(0, 1 - d1) >= tlen) continue;
        vector<int8_t> query(qlen), target(tlen), bias(qlen);
        for (auto& v : query) v = random() % 256;
        for (auto& v : target) v = random() % 32;
        for (auto& v : bias) v = int(random() % 28) - 15;
        const int8_t* correction = random() % 2 ? bias.data() : nullptr;
        const int ge = random() % 7, go = ge + random() % 16;
        const auto expected = scalar(query, target, correction, scores, d0, d1, go, ge);
        int best, column;
        if (!RabbitSingleScore::score(query.data(), qlen, target.data(), tlen, correction, scores,
                                      d0, d1, go, ge, best, column) || expected != std::make_pair(best, column)) {
            std::cerr << "Incorrect banded score or tie-breaking column at trial " << trial << '\n';
            return 1;
        }
        ++tested;
    }
    std::cout << tested << " banded scores and first-best columns match\n";
}
