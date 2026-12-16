#pragma once

#include "isotopy_graph.h"
#include <tuple>
#include <vector>

inline std::tuple<int, std::vector<bool>, std::vector<Isotopy::Triangle>> scale_patchwork(
    int delta, int k, const std::vector<bool>& signs,
    const std::vector<Isotopy::Triangle>& triangles, bool fill) {
  int scaled = k * delta;
  auto scale = [&](int idx) {
    auto [x, y] = Isotopy::idx_to_point(delta, idx);
    return Isotopy::point_to_idx(scaled, k * x, k * y);
  };
  std::vector<bool> scaled_signs(static_cast<size_t>(Isotopy::num_vertices(scaled)), fill);
  for (int i = 0; i < Isotopy::num_vertices(delta); ++i) scaled_signs[static_cast<size_t>(scale(i))] = signs[static_cast<size_t>(i)];
  std::vector<Isotopy::Triangle> scaled_triangles;
  scaled_triangles.reserve(triangles.size());
  for (const auto& [a, b, c] : triangles) scaled_triangles.push_back({scale(a), scale(b), scale(c)});
  return {scaled, scaled_signs, scaled_triangles};
}
