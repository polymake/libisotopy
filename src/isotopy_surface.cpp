/*
	This program is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	This program is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with this program.  If not, see <https://www.gnu.org/licenses/>.

	---
	Copyright (C) 2025-2026, Marcel Wack <wack@math.tu-berlin.de>, Christoph Spiegel <spiegel@zib.de>
*/

#include "isotopy_surface.h"
#include <algorithm>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <string>

namespace Isotopy {

using UnionFind::find;
using UnionFind::unite;

namespace {

constexpr int kOctants = 8;
constexpr int kAntipodalOctant = kOctants - 1;
using OctantIndices = array<int, kOctants>;

constexpr array<pair<int, int>, 6> kTetrahedronEdges = {{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};

struct OctantTable {
  vector<Point3> coords;
  vector<OctantIndices> octant_idxs;
};

Point3 reflect(Point3 p, int octant) {
  for (int k = 0; k < 3; ++k) {
    if (octant >> k & 1) p[k] = -p[k];
  }
  return p;
}

bool reflection_flips_sign(const Point3& p, int octant) {
  int exponent = 0;
  for (int k = 0; k < 3; ++k) {
    if (octant >> k & 1) exponent += p[k];
  }
  return exponent % 2 == 1;
}

OctantTable octant_table(int delta) {
  OctantTable table;
  for (int x = 0; x <= delta; ++x)
    for (int y = 0; y <= delta - x; ++y)
      for (int z = 0; z <= delta - x - y; ++z) table.coords.push_back({x, y, z});

  int nverts = static_cast<int>(table.coords.size());
  std::map<Point3, int> index;
  for (int i = 0; i < nverts; ++i) index[table.coords[i]] = i;

  table.octant_idxs.resize(table.coords.size());
  for (int octant = 0; octant < kOctants; ++octant) {
    for (int i = 0; i < nverts; ++i) {
      Point3 p = reflect(table.coords[i], octant);
      auto [it, inserted] = index.try_emplace(p, static_cast<int>(table.coords.size()));
      if (inserted) table.coords.push_back(p);
      table.octant_idxs[i][octant] = it->second;
    }
  }
  return table;
}

int normalised_volume(const vector<Point3>& coords, const Tetrahedron& t) {
  array<Point3, 3> e;
  for (int k = 0; k < 3; ++k)
    for (int c = 0; c < 3; ++c) e[k][c] = coords[t[k + 1]][c] - coords[t[0]][c];
  int det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1])
          - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0])
          + e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
  return std::abs(det);
}

string tetrahedron_string(const Tetrahedron& t) {
  return "{" + std::to_string(t[0]) + "," + std::to_string(t[1]) + "," +
         std::to_string(t[2]) + "," + std::to_string(t[3]) + "}";
}

void validate(int delta, int nverts, const vector<bool>& sign_vector,
              const vector<Point3>& coords, const vector<Tetrahedron>& tetrahedra) {
  if (delta < 1) throw std::invalid_argument("delta=" + std::to_string(delta) + " must be positive");
  if (sign_vector.size() != static_cast<size_t>(nverts)) {
    throw std::invalid_argument("sign vector has " + std::to_string(sign_vector.size()) +
                                " entries, expected " + std::to_string(nverts) +
                                " for delta=" + std::to_string(delta));
  }
  int volume = 0;
  for (const auto& t : tetrahedra) {
    for (int v : t) {
      if (v < 0 || v >= nverts) throw std::invalid_argument("tetrahedron " + tetrahedron_string(t) + " has an index out of range");
    }
    int vol = normalised_volume(coords, t);
    if (vol == 0) throw std::invalid_argument("degenerate tetrahedron " + tetrahedron_string(t));
    volume += vol;
  }
  if (volume != delta * delta * delta) {
    throw std::invalid_argument("triangulation has normalised volume " + std::to_string(volume) +
                                ", expected " + std::to_string(delta * delta * delta) +
                                " for delta=" + std::to_string(delta));
  }
}

}

Surface::Surface(int degree, const vector<bool>& sign_vector, const vector<Tetrahedron>& tetrahedra)
  : delta(degree) {
  OctantTable table = octant_table(std::max(delta, 0));
  int nverts = num_vertices(std::max(delta, 0));
  validate(delta, nverts, sign_vector, table.coords, tetrahedra);
  coords = std::move(table.coords);
  const auto& octant_idxs = table.octant_idxs;
  int ntotal = static_cast<int>(coords.size());
  bool delta_even = delta % 2 == 0;

  polarisation.assign(coords.size(), 0);
  for (int i = 0; i < nverts; ++i)
    for (int octant = 0; octant < kOctants; ++octant)
      polarisation[octant_idxs[i][octant]] = sign_vector[i] != reflection_flips_sign(coords[i], octant);

  vector<int> parent(coords.size());
  for (int v = 0; v < ntotal; ++v) parent[v] = v;
  vector<uint8_t> used(coords.size(), 0);
  vector<Edge> sign_change_edges;
  for (const auto& t : tetrahedra) {
    for (int octant = 0; octant < kOctants; ++octant) {
      for (int v : t) used[octant_idxs[v][octant]] = 1;
      for (const auto& [a, b] : kTetrahedronEdges) {
        int u = octant_idxs[t[a]][octant];
        int w = octant_idxs[t[b]][octant];
        if (polarisation[u] == polarisation[w]) unite(parent, u, w);
        else sign_change_edges.push_back({u, w});
      }
    }
  }

  vector<int> component(coords.size(), -1);
  int ncomponents = 0;
  for (int v = 0; v < ntotal; ++v) {
    if (!used[v]) continue;
    int r = find(parent, v);
    if (component[r] == -1) component[r] = ncomponents++;
    component[v] = component[r];
  }

  Adjacency antipodal(ncomponents);
  for (int i = 0; i < nverts; ++i) {
    const auto& p = coords[i];
    if (!used[i] || p[0] + p[1] + p[2] != delta) continue;
    for (int octant = 0; octant < kOctants; ++octant) {
      int cu = component[octant_idxs[i][octant]];
      int cw = component[octant_idxs[i][octant ^ kAntipodalOctant]];
      antipodal[cu].push_back(cw);
    }
  }

  vector<int> component_region(ncomponents, -1);
  vector<uint8_t> colour(ncomponents, 0);
  vector<int> queue;
  for (int c = 0; c < ncomponents; ++c) {
    if (component_region[c] != -1) continue;
    component_region[c] = region_count;
    noncontractible.push_back(0);
    queue.assign(1, c);
    for (size_t head = 0; head < queue.size(); ++head) {
      int cur = queue[head];
      for (int next : antipodal[cur]) {
        if (component_region[next] == -1) {
          component_region[next] = region_count;
          colour[next] = !colour[cur];
          queue.push_back(next);
        } else if (colour[next] == colour[cur]) {
          noncontractible[region_count] = 1;
        }
      }
    }
    ++region_count;
  }

  region.assign(coords.size(), -1);
  for (int v = 0; v < ntotal; ++v) {
    if (used[v]) region[v] = component_region[component[v]];
  }

  region_adjacency.assign(region_count, {});
  int one_sided_region = -1;
  for (const auto& [u, w] : sign_change_edges) {
    int ru = region[u];
    int rw = region[w];
    if (ru == rw) {
      one_sided_region = ru;
    } else {
      region_adjacency[ru].push_back(rw);
      region_adjacency[rw].push_back(ru);
    }
  }
  for (auto& nbrs : region_adjacency) {
    std::sort(nbrs.begin(), nbrs.end());
    nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
  }

  if (delta_even && one_sided_region != -1) {
    throw std::runtime_error("one-sided surface component for even delta=" + std::to_string(delta));
  }
  if (!delta_even && one_sided_region == -1) {
    throw std::runtime_error("no one-sided surface component for odd delta=" + std::to_string(delta));
  }

  core = delta_even ? noncontractible : vector<uint8_t>(region_count, 0);
  if (!delta_even) core[one_sided_region] = 1;
  int core_size = static_cast<int>(std::count(core.begin(), core.end(), 1));
  if (core_size == 0) {
    throw std::runtime_error("no noncontractible region for even delta=" + std::to_string(delta));
  }
  if (core_size == 1) root_region = static_cast<int>(std::find(core.begin(), core.end(), 1) - core.begin());

  region_parent.assign(region_count, -1);
  vector<uint8_t> reached(core);
  queue.clear();
  for (int r = 0; r < region_count; ++r) {
    if (core[r]) queue.push_back(r);
  }
  for (size_t head = 0; head < queue.size(); ++head) {
    int cur = queue[head];
    for (int next : region_adjacency[cur]) {
      if (reached[next]) continue;
      reached[next] = 1;
      region_parent[next] = cur;
      queue.push_back(next);
    }
  }

  if (delta_even) {
    region_sign.assign(region_count, 0);
    for (int v = 0; v < ntotal; ++v) {
      if (used[v]) region_sign[region[v]] = polarisation[v];
    }
  }

  b0 = delta_even ? region_count - 1 : region_count;
}

vector<RegionTreeNode> Surface::region_tree() const {
  if (root_region == -1) throw std::logic_error("the core has more than one region, so there is no root");
  return get_region_tree(root_region, region_adjacency);
}

int Surface::num_vertices(int delta) {
  return (delta + 1) * (delta + 2) * (delta + 3) / 6;
}

int Surface::num_total_vertices(int delta) {
  return (2 * delta + 1) * (2 * delta * delta + 2 * delta + 3) / 3;
}

int Surface::point_to_idx(int delta, int x, int y, int z) {
  auto coords = octant_table(delta).coords;
  auto it = std::find(coords.begin(), coords.end(), Point3{x, y, z});
  return it == coords.end() ? -1 : static_cast<int>(it - coords.begin());
}

Point3 Surface::idx_to_point(int delta, int idx) {
  if (idx < 0 || idx >= num_total_vertices(delta)) throw std::out_of_range("idx_to_point: index out of range");
  return octant_table(delta).coords[idx];
}

}
