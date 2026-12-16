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

#pragma once

#include "isotopy_graph.h"

namespace Isotopy {

using Tetrahedron = array<int, 4>;
using Point3 = array<int, 3>;

/**
 * @brief Regions and nesting of a 3-dimensional patchwork, a surface in RP^3.
 *
 * The patchwork is a lattice triangulation of the simplex delta*Delta_3 with a sign on
 * each lattice point. It is reflected into the 8 octants of the octahedron |x|+|y|+|z| <= delta,
 * whose boundary is glued antipodally to give RP^3. Everything is computed in the constructor.
 *
 * Every two-sided surface component separates RP^3. For even delta there is no one-sided
 * component, for odd delta exactly one. Hence region_adjacency is a tree and
 * b0 = region_count - 1 for even delta, b0 = region_count for odd delta.
 *
 * A region is noncontractible if it contains a loop that is nontrivial in RP^3. For odd delta
 * the core is the region on both sides of the one-sided component. For even delta it is the set
 * of noncontractible regions, a nonempty connected subtree. Every component off the core has a
 * contractible side, so region_parent, pointing toward the core, records a canonical nesting.
 * Inside a core of several regions, as for the hyperboloid of one sheet, there is none.
 */
struct Surface {
  int delta = 0;                    ///< The degree of the patchwork.
  vector<Point3> coords;            ///< coords[v] is the lattice point of global vertex v in the octahedron.
  vector<uint8_t> polarisation;     ///< polarisation[v] is the sign of global vertex v after reflection.
  vector<int> region;               ///< region[v] is the region of global vertex v, -1 if no tetrahedron uses it.
  int region_count = 0;             ///< Number of regions of RP^3 minus the surface.
  Adjacency region_adjacency;       ///< Sorted, duplicate-free and self-loop-free; a tree.
  vector<uint8_t> region_sign;      ///< Sign of each region for even delta, empty for odd delta.
  vector<uint8_t> noncontractible;  ///< noncontractible[r] is 1 if region r contains a loop nontrivial in RP^3.
  vector<uint8_t> core;             ///< core[r] is 1 if region r has no canonical outside.
  vector<int> region_parent;        ///< The neighbour of region r toward the core, -1 on core regions.
  int root_region = -1;             ///< The core region if the core is a single region, otherwise -1.
  int b0 = 0;                       ///< Number of connected components of the surface.

  /**
   * @brief Computes regions, core, nesting and b0 of a 3-dimensional patchwork.
   *
   * The triangulation need not be unimodular. Lattice points that are not vertices are ignored
   * together with their signs.
   *
   * @param degree The degree of the patchwork.
   * @param sign_vector One sign per lattice point of delta*Delta_3, indexed as in point_to_idx().
   * @param tetrahedra The triangulation, each tetrahedron given by four lattice point indices.
   * @throws std::invalid_argument on a wrong sign count, an index out of range, a degenerate
   *         tetrahedron, or tetrahedra whose normalised volumes do not sum to delta^3.
   * @throws std::runtime_error if the input is not a patchwork surface in RP^3.
   */
  Surface(int degree, const vector<bool>& sign_vector, const vector<Tetrahedron>& tetrahedra);

  /**
   * @brief Returns the region tree rooted at root_region, see get_region_tree().
   *
   * @throws std::logic_error if the core has more than one region.
   */
  vector<RegionTreeNode> region_tree() const;

  /**
   * @brief Number of lattice points of delta*Delta_3, (delta+1)(delta+2)(delta+3)/6.
   */
  static int num_vertices(int delta);

  /**
   * @brief Number of lattice points of the octahedron |x|+|y|+|z| <= delta.
   */
  static int num_total_vertices(int delta);

  /**
   * @brief Returns the global vertex index of a lattice point of the octahedron.
   *
   * The points of delta*Delta_3 come first, ordered by x, then y, then z. The other octants
   * follow in the order of their sign patterns, each point listed once.
   *
   * @return The vertex index, or -1 if the point lies outside the octahedron.
   */
  static int point_to_idx(int delta, int x, int y, int z);

  /**
   * @brief Returns the lattice point of a global vertex index.
   *
   * @throws std::out_of_range if idx is outside the valid range.
   */
  static Point3 idx_to_point(int delta, int idx);
};

}
