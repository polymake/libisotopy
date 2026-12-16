#pragma once

#include "isotopy_surface.h"
#include <algorithm>
#include <array>
#include <map>
#include <random>
#include <vector>

inline std::vector<Isotopy::Tetrahedron> alcove_triangulation(int delta, int scale) {
  int scaled = delta * scale;
  std::map<Isotopy::Point3, int> index;
  for (int i = 0; i < Isotopy::Surface::num_vertices(scaled); ++i) index[Isotopy::Surface::idx_to_point(scaled, i)] = i;

  std::vector<Isotopy::Tetrahedron> tets;
  for (int i = 0; i < delta; ++i) {
    for (int j = 0; j < delta; ++j) {
      for (int k = 0; k < delta; ++k) {
        std::array<int, 3> perm{0, 1, 2};
        do {
          std::array<int, 3> v{i, j, k};
          std::array<std::array<int, 3>, 4> abc;
          abc[0] = v;
          for (int s = 0; s < 3; ++s) {
            ++v[perm[s]];
            abc[s + 1] = v;
          }
          bool inside = std::all_of(abc.begin(), abc.end(), [&](const auto& q) {
            return q[0] <= q[1] && q[1] <= q[2] && q[2] <= delta;
          });
          if (!inside) continue;
          Isotopy::Tetrahedron t;
          for (int s = 0; s < 4; ++s) {
            const auto& q = abc[s];
            t[s] = index.at({scale * q[0], scale * (q[1] - q[0]), scale * (q[2] - q[1])});
          }
          tets.push_back(t);
        } while (std::next_permutation(perm.begin(), perm.end()));
      }
    }
  }
  return tets;
}

inline std::vector<bool> random_signs(int delta, std::mt19937& rng, int percent_positive) {
  std::vector<bool> signs(static_cast<size_t>(Isotopy::Surface::num_vertices(delta)));
  for (size_t i = 0; i < signs.size(); ++i) signs[i] = static_cast<int>(rng() % 100) < percent_positive;
  return signs;
}
