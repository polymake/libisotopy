#include "catch.hpp"
#include "surface_fixtures.h"

#include <algorithm>
#include <cstdlib>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

using Isotopy::Point3;
using Isotopy::Surface;
using Isotopy::Tetrahedron;

namespace {

constexpr int kOctants = 8;

Point3 reflect(Point3 p, int octant) {
  for (int k = 0; k < 3; ++k) {
    if (octant >> k & 1) p[k] = -p[k];
  }
  return p;
}

int norm1(const Point3& p) { return std::abs(p[0]) + std::abs(p[1]) + std::abs(p[2]); }

bool sign_at(int delta, const std::vector<bool>& signs, const Point3& p) {
  int flips = 0;
  for (int c : p) {
    if (c < 0) flips -= c;
  }
  return signs[Surface::point_to_idx(delta, std::abs(p[0]), std::abs(p[1]), std::abs(p[2]))] != (flips % 2 == 1);
}

int reference_b0(int delta, const std::vector<bool>& signs, const std::vector<Tetrahedron>& tets) {
  std::map<std::pair<Point3, Point3>, int> node;
  std::vector<int> parent;
  auto node_of = [&](Point3 a, Point3 b) {
    if (b < a) std::swap(a, b);
    auto [it, inserted] = node.try_emplace({a, b}, static_cast<int>(parent.size()));
    if (inserted) parent.push_back(it->second);
    return it->second;
  };
  for (const auto& t : tets) {
    for (int octant = 0; octant < kOctants; ++octant) {
      std::array<Point3, 4> p;
      for (int k = 0; k < 4; ++k) p[k] = reflect(Surface::idx_to_point(delta, t[k]), octant);
      int first = -1;
      for (int a = 0; a < 4; ++a) {
        for (int b = a + 1; b < 4; ++b) {
          if (sign_at(delta, signs, p[a]) == sign_at(delta, signs, p[b])) continue;
          int n = node_of(p[a], p[b]);
          if (first == -1) first = n;
          Isotopy::UnionFind::unite(parent, first, n);
        }
      }
    }
  }
  std::vector<std::pair<Point3, Point3>> boundary;
  for (const auto& [edge, n] : node) {
    if (norm1(edge.first) == delta && norm1(edge.second) == delta) boundary.push_back(edge);
  }
  for (const auto& [a, b] : boundary) {
    Isotopy::UnionFind::unite(parent, node_of(a, b), node_of(reflect(a, kOctants - 1), reflect(b, kOctants - 1)));
  }
  std::set<int> roots;
  for (int n = 0; n < static_cast<int>(parent.size()); ++n) roots.insert(Isotopy::UnionFind::find(parent, n));
  return static_cast<int>(roots.size());
}

std::vector<bool> corner_signs(bool origin, bool x2, bool y2, bool z2) {
  std::vector<bool> signs(Surface::num_vertices(2), true);
  signs[Surface::point_to_idx(2, 0, 0, 0)] = origin;
  signs[Surface::point_to_idx(2, 2, 0, 0)] = x2;
  signs[Surface::point_to_idx(2, 0, 2, 0)] = y2;
  signs[Surface::point_to_idx(2, 0, 0, 2)] = z2;
  return signs;
}

std::vector<Tetrahedron> corner_tetrahedron(int delta) {
  return {{Surface::point_to_idx(delta, 0, 0, 0), Surface::point_to_idx(delta, delta, 0, 0),
           Surface::point_to_idx(delta, 0, delta, 0), Surface::point_to_idx(delta, 0, 0, delta)}};
}

int region_at(const Surface& s, int x, int y, int z) {
  return s.region[Surface::point_to_idx(s.delta, x, y, z)];
}

int core_size(const Surface& s) {
  return static_cast<int>(std::count(s.core.begin(), s.core.end(), 1));
}

void check_invariants(int delta, const std::vector<bool>& signs, const std::vector<Tetrahedron>& tets) {
  Surface s(delta, signs, tets);

  REQUIRE(s.b0 == reference_b0(delta, signs, tets));

  int edges = 0;
  for (const auto& nbrs : s.region_adjacency) edges += static_cast<int>(nbrs.size());
  REQUIRE(edges == 2 * (s.region_count - 1));

  if (delta % 2 == 0) REQUIRE(s.core == s.noncontractible);
  else REQUIRE(core_size(s) == 1);

  int start = static_cast<int>(std::find(s.core.begin(), s.core.end(), 1) - s.core.begin());
  REQUIRE(start < s.region_count);
  std::vector<int> stack{start};
  std::set<int> reached{start};
  while (!stack.empty()) {
    int r = stack.back();
    stack.pop_back();
    for (int n : s.region_adjacency[r]) {
      if (s.core[n] && reached.insert(n).second) stack.push_back(n);
    }
  }
  REQUIRE(static_cast<int>(reached.size()) == core_size(s));

  for (int r = 0; r < s.region_count; ++r) {
    int cur = r;
    for (int steps = 0; !s.core[cur]; ++steps) {
      REQUIRE(steps < s.region_count);
      int up = s.region_parent[cur];
      REQUIRE(std::binary_search(s.region_adjacency[cur].begin(), s.region_adjacency[cur].end(), up));
      cur = up;
    }
    REQUIRE(s.region_parent[cur] == -1);
  }
}

}

TEST_CASE("Surface indexing", "[surface]") {
  for (int delta = 1; delta <= 5; ++delta) {
    int ntotal = Surface::num_total_vertices(delta);
    std::set<Point3> seen;
    for (int idx = 0; idx < ntotal; ++idx) {
      Point3 p = Surface::idx_to_point(delta, idx);
      REQUIRE(norm1(p) <= delta);
      REQUIRE(Surface::point_to_idx(delta, p[0], p[1], p[2]) == idx);
      seen.insert(p);
    }
    REQUIRE(static_cast<int>(seen.size()) == ntotal);
    REQUIRE(Surface::point_to_idx(delta, delta + 1, 0, 0) == -1);
    REQUIRE_THROWS_AS(Surface::idx_to_point(delta, ntotal), std::out_of_range);
  }
  REQUIRE(Surface::idx_to_point(2, 0) == Point3{0, 0, 0});
  REQUIRE(Surface::idx_to_point(2, 1) == Point3{0, 0, 1});
  REQUIRE(Surface::idx_to_point(2, 3) == Point3{0, 1, 0});
  REQUIRE(Surface::idx_to_point(2, Surface::num_vertices(2) - 1) == Point3{2, 0, 0});
}

TEST_CASE("Surface degree 2 quadrics", "[surface]") {
  auto tets = corner_tetrahedron(2);

  SECTION("empty") {
    Surface s(2, corner_signs(true, true, true, true), tets);
    REQUIRE(s.b0 == 0);
    REQUIRE(s.region_count == 1);
    REQUIRE(s.root_region == 0);
    REQUIRE(s.noncontractible[0] == 1);
  }

  SECTION("ellipsoid is a sphere around the origin") {
    Surface s(2, corner_signs(false, true, true, true), tets);
    int inside = region_at(s, 0, 0, 0);
    int outside = region_at(s, 2, 0, 0);
    REQUIRE(s.b0 == 1);
    REQUIRE(s.region_count == 2);
    REQUIRE(s.root_region == outside);
    REQUIRE(s.noncontractible[inside] == 0);
    REQUIRE(s.region_parent[inside] == outside);
    REQUIRE(s.region_parent[outside] == -1);
    REQUIRE(s.region_sign[inside] == 0);
    REQUIRE(s.region_sign[outside] == 1);
    REQUIRE(s.region_tree().size() == 1);
  }

  SECTION("hyperboloid of one sheet is a torus with two core regions") {
    Surface s(2, corner_signs(false, true, true, false), tets);
    REQUIRE(s.b0 == 1);
    REQUIRE(s.region_count == 2);
    REQUIRE(core_size(s) == 2);
    REQUIRE(s.root_region == -1);
    REQUIRE(s.region_parent == std::vector<int>{-1, -1});
    REQUIRE_THROWS_AS(s.region_tree(), std::logic_error);
  }

  SECTION("hyperboloid of two sheets is a sphere") {
    Surface s(2, corner_signs(false, true, false, false), tets);
    REQUIRE(s.b0 == 1);
    REQUIRE(s.region_count == 2);
    REQUIRE(core_size(s) == 1);
    REQUIRE(s.noncontractible[region_at(s, 2, 0, 0)] == 0);
    REQUIRE(s.root_region == region_at(s, 0, 0, 0));
  }
}

TEST_CASE("Surface degree 1 plane", "[surface]") {
  std::vector<bool> signs{true, false, false, false};
  Surface s(1, signs, corner_tetrahedron(1));
  REQUIRE(s.b0 == 1);
  REQUIRE(s.region_count == 1);
  REQUIRE(s.root_region == 0);
  REQUIRE(s.region_sign.empty());
}

TEST_CASE("Surface degree 4 nested spheres", "[surface]") {
  int delta = 4;
  std::vector<bool> signs(Surface::num_vertices(delta), true);
  for (int i = 0; i < Surface::num_vertices(delta); ++i) signs[i] = norm1(Surface::idx_to_point(delta, i)) != 2;
  Surface s(delta, signs, alcove_triangulation(2, 2));
  int inner = region_at(s, 0, 0, 0);
  int shell = region_at(s, 2, 0, 0);
  int outer = region_at(s, 4, 0, 0);
  REQUIRE(s.b0 == 2);
  REQUIRE(s.region_count == 3);
  REQUIRE(s.root_region == outer);
  REQUIRE(s.region_parent[inner] == shell);
  REQUIRE(s.region_parent[shell] == outer);
  REQUIRE(s.region[Surface::point_to_idx(delta, 1, 0, 0)] == -1);
  REQUIRE(reference_b0(delta, signs, alcove_triangulation(2, 2)) == 2);
}

TEST_CASE("Surface random signs on the alcove triangulation", "[surface]") {
  std::mt19937 rng(20261216);
  for (int delta = 1; delta <= 6; ++delta) {
    auto tets = alcove_triangulation(delta, 1);
    REQUIRE(static_cast<int>(tets.size()) == delta * delta * delta);
    for (int trial = 0; trial < 20; ++trial) {
      auto signs = random_signs(delta, rng, 50);
      INFO("delta=" << delta << " trial=" << trial);
      check_invariants(delta, signs, tets);
    }
  }
}

TEST_CASE("Surface biased signs on even vertices", "[surface]") {
  constexpr int kScale = 2;
  std::mt19937 rng(20261217);
  for (int percent_positive : {50, 70, 85}) {
    for (int half = 1; half <= 4; ++half) {
      int delta = kScale * half;
      auto tets = alcove_triangulation(half, kScale);
      for (int trial = 0; trial < 20; ++trial) {
        auto signs = random_signs(delta, rng, percent_positive);
        INFO("delta=" << delta << " percent_positive=" << percent_positive << " trial=" << trial);
        check_invariants(delta, signs, tets);
      }
    }
  }
}

TEST_CASE("Surface rejects invalid input", "[surface]") {
  auto tets = corner_tetrahedron(2);
  REQUIRE_THROWS_AS(Surface(2, std::vector<bool>(4, true), tets), std::invalid_argument);
  Tetrahedron degenerate{Surface::point_to_idx(2, 0, 0, 0), Surface::point_to_idx(2, 1, 0, 0),
                         Surface::point_to_idx(2, 2, 0, 0), Surface::point_to_idx(2, 0, 1, 0)};
  REQUIRE_THROWS_AS(Surface(2, corner_signs(true, true, true, true), {degenerate}), std::invalid_argument);
  Tetrahedron unimodular{Surface::point_to_idx(2, 0, 0, 0), Surface::point_to_idx(2, 1, 0, 0),
                         Surface::point_to_idx(2, 0, 1, 0), Surface::point_to_idx(2, 0, 0, 1)};
  REQUIRE_THROWS_AS(Surface(2, corner_signs(true, true, true, true), {unimodular}), std::invalid_argument);
  REQUIRE_THROWS_AS(Surface(2, corner_signs(true, true, true, true), {{0, 1, 2, 99}}), std::invalid_argument);
}
