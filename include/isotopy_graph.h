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

#include <array>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>

namespace Isotopy {

// Bring common std types into Isotopy namespace for cleaner declarations
using std::vector;
using std::string;
using std::pair;
using std::array;

// Domain-specific type aliases for clarity
using Triangle = array<int, 3>;
using Edge = pair<int, int>;
using Adjacency = vector<vector<int>>;
using QuadrantIndices = array<int, 4>;

/**
 * @brief One node of the region tree returned by get_region_tree().
 */
struct RegionTreeNode {
  int region;      ///< Index of the region this node stands for.
  int parent;      ///< Index of the parent node within the returned vector; -1 for the root.
  int leaf_count;  ///< Number of leaf regions collapsed into this node.
};

// Maximum supported degree for fixed-size array optimization.
//
// MAX_DELTA sizes the fixed std::array members of Graph, so it is part of the
// ABI: a translation unit that overrides it will disagree with the compiled
// library about sizeof(Graph) and about every member offset past polarisation.
// Override it only by rebuilding the library with the same value
// (`make MAX_DELTA=N`). The default matches the Makefile's.
#ifndef MAX_DELTA
#define MAX_DELTA 20
#endif

static constexpr int MAX_VERTS = (MAX_DELTA + 1) * (MAX_DELTA + 2) / 2;
static constexpr int MAX_TOTAL_VERTS = 2 * MAX_DELTA * MAX_DELTA + 2 * MAX_DELTA + 1;

/**
 * @brief Represents an isotopy type as a graph and provides methods for isotopy type computation.
 *
 * The Graph struct encapsulates the data and algorithms needed to construct a graph from
 * side points and edges or triangles, compute isotopy invariants, and generate Viro notation.
 */
struct Graph {
  int delta = 0;        ///< The degree of the patchwork.
  bool delta_even;      ///< True if delta is even, false if odd.
  int nverts = 0;       ///< Number of vertices in the first quadrant.
  int ntotalverts = 0;  ///< Total number of compressed vertices across quadrants.
  int ntriangles = 0;   ///< Number of triangles in the input triangulation.
  int ncomponents = 0;  ///< Number of connected components (after connected_components()).

  // Quadrant-based representation
  array<uint8_t, MAX_TOTAL_VERTS> polarisation; ///< polarisation[vertex_idx] gives the sign of vertex vertex_idx (initialized in initialize())
  array<QuadrantIndices, MAX_VERTS> quad_idxs;  ///< quad_idxs[i][q] gives the global index of vertex i reflected to quadrant q (initialized in initialize())

  // Edge lists for component analysis
  vector<Edge> component_edges; ///< Edges for connected component analysis (same-sign edges, no longer populated)
  vector<Edge> adjacency_edges; ///< Edges for component adjacency (different-sign edges)

  // Connected component information
  array<int, MAX_TOTAL_VERTS> parent; ///< Union-find parent array for component construction (initialized in initialize())
  array<int, MAX_TOTAL_VERTS> rank;   ///< Union-find rank array for union-by-rank optimization (initialized in initialize())
  int root = -1; ///< Root component index.
  array<int, MAX_TOTAL_VERTS> component; ///< component[i] gives the component index of vertex i. (initialized in connected_components())
  bool components_computed = false; ///< Guard for connected_components() idempotency (replaces component.empty() check)
  Adjacency component_adjacency; ///< component_adjacency[c] gives the set of components adjacent to component c.

  // Region information
  int root_region = -1; ///< Region index of the root component.
  int region_count = 0; ///< Total number of regions.
  array<int, MAX_TOTAL_VERTS> region; ///< region[c] gives the region index of component c. (initialized in isotopy_type())
  Adjacency region_adjacency; ///< region_adjacency[r] gives the set of regions adjacent to region r. Sorted, duplicate-free, and self-loop-free; size() == region_count after isotopy_type().
  array<uint8_t, MAX_TOTAL_VERTS> region_sign; ///< region_sign[r] gives the sign of region r (initialized in isotopy_type(), 0=negative, 1=positive)

  int p_regions = 0; ///< Number of positive regions.
  int n_regions = -1; ///< Number of negative regions.

  // Legacy members (may be deprecated)
  vector<Edge> antipodal_partner;
  vector<Edge> edges_complete;

  // DCEL
  struct HalfEdge {
    int origin;  ///< vertex index
    int twin;    ///< Index of opposite half-edge; -1 = boundary
    int next;    ///< CCW next half-edge within same face
    int prev;    ///< CCW prev half-edge within same face
    int face;    ///< Triangle index into tri_list; -1 = outer face
  };
  vector<HalfEdge> half_edges; ///< 3 * ntriangles entries; triangle i → he[3i..3i+2]
  vector<int>      vertex_he;  ///< vertex_he[v] = one outgoing half-edge index from v
  vector<Triangle> tri_list;   ///< Q1 triangulation passed to prepare()

  // Fast edge lookup
  std::set<Edge>      edge_set;  ///< Normalized edges (first < second) for membership test
  std::map<Edge, int> he_map;    ///< (u,v) → half-edge index; both directions stored


  /**
   * @brief Constructs an empty graph.
   *
   * Initializes an empty graph with no vertices, edges, or triangles.
   */
  Graph() = default;

  /**
   * @brief Constructs a graph with only delta set (for two-phase construction).
   *
   * Use this followed by initialize() and process_triangles()/process_edges()
   * for fine-grained control or benchmarking individual phases.
   *
   * @param degree The degree of the patchwork.
   */
  explicit Graph(int degree) : delta(degree) {}

  /**
   * @brief Initializes the graph structure from a sign vector.
   *
   * Sets up quadrant indices, polarisation array, antipodal partners, and
   * reserves space for edge vectors. Must be called before process_triangles()
   * or process_edges().
   *
   * @param sign_vector The sign vector with a boolean value for each vertex.
   */
  void initialize(const vector<bool>& sign_vector);

  /**
   * @brief Processes triangles to populate component and adjacency edges.
   *
   * Must be called after initialize(). Classifies triangle edges as same-sign
   * (component edges) or different-sign (adjacency edges) across all quadrants.
   * The triangulation need not be unimodular. Lattice points that are not
   * vertices are ignored together with their signs.
   *
   * @param triangles The list of triangles, each represented as three vertex indices.
   * @throws std::invalid_argument if a triangle is degenerate or the doubled areas do not sum to delta^2.
   */
  void process_triangles(const vector<Triangle>& triangles);

  /**
   * @brief Processes edges to populate component and adjacency edges.
   *
   * Must be called after initialize(). Classifies edges as same-sign
   * (component edges) or different-sign (adjacency edges) across all quadrants.
   *
   * @param edges The list of edges, each represented as a pair of vertex indices.
   */
  void process_edges(const vector<Edge>& edges);

  /**
   * @brief Constructs a graph from a sign vector and a list of edges.
   *
   * @param degree The degree of the patchwork.
   * @param sign_vector The sign vector with a boolean value for each vertex.
   * @param edges The list of edges, each represented as a pair of vertex indices.
   */
  Graph(int degree, const vector<bool>& sign_vector, const vector<Edge>& edges);

  /**
   * @brief Constructs a graph from a sign vector and a set of edges (backwards compatibility).
   *
   * @param degree The degree of the patchwork.
   * @param sign_vector The sign vector with a boolean value for each vertex.
   * @param edges The set of edges, each represented as a pair of vertex indices.
   */
  Graph(int degree, const vector<bool>& sign_vector, const std::set<std::pair<int, int>>& edges);

  /**
   * @brief Constructs a graph from a sign vector and a list of triangles.
   *
   * @param degree defines the degree of the patchwork
   * @param sign_vector The sign vector with a boolean value for each vertex.
   * @param triangles The list of triangles, each represented as three vertex indices.
   *        Any lattice triangulation is accepted, see process_triangles().
   */
  Graph(int degree, const vector<bool>& sign_vector, const vector<Triangle>& triangles);

  /**
   * @brief Constructs a graph from a sign vector and a set of triangles (backwards compatibility).
   *
   * @param degree defines the degree of the patchwork
   * @param sign_vector The sign vector with a boolean value for each vertex.
   * @param triangles The set of triangles, each represented as a set of three vertex indices.
   */
  Graph(int degree, const vector<bool>& sign_vector, const std::set<std::set<int>>& triangles);

  /**
   * @brief Computes the connected components of the graph.
   *
   * Populates the component-related member variables, assigning each vertex to a component.
   * Updates the component adjacency information.
   */
  void connected_components();

  /**
   * @brief Computes the full isotopy type of the graph.
   *
   * This is the recommended entry point for users, and the core of the library. It runs the
   * whole pipeline: connected components, isotopy root detection, region calculation, and
   * region sign assignment. After calling this function, all relevant isotopy invariants and
   * structures are available for further queries.
   *
   * The isotopy root is the component containing a side point connected to its antipode,
   * indicating that the isotopy process has merged all relevant regions. It is detected by a
   * bipartiteness check over the antipodal pairs for even degree, by an antipodal conflict for
   * odd degree, and by a same-region adjacency edge as the odd-degree fallback.
   *
   * Regions are then formed by union-find over antipodal connections, grouping components that
   * are connected via antipodes into the same region; this also builds region_adjacency and
   * determines root_region.
   *
   * Calling this function repeatedly is cheap: it returns immediately once the isotopy type has
   * been computed, until invalidated by update_edge() or update_sign().
   *
   * @throws std::runtime_error if no isotopy root is found.
   */
  void isotopy_type();

  /**
   * @brief Returns the Viro notation for the isotopy type of the graph.
   *
   * Generates a string representation (Viro notation) of the isotopy type, using the computed regions and their
   * adjacencies. Optionally outputs Unicode symbols for delimiters and separators.
   *
   * @param unicode If true, use Unicode symbols; otherwise, use ASCII.
   * @return The Viro notation string for the isotopy type.
   */
  string viro_notation(bool unicode = false);

  /**
   * @brief Returns the number of even regions in the isotopy decomposition.
   *
   * @return The count of even regions.
   */
  int even_regions() {
    if (root_region == -1) isotopy_type();
    return p_regions; };

  /**
   * @brief Returns the number of odd regions in the isotopy decomposition.
   *
   * @return The count of odd regions.
   */
  int odd_regions() {
    if (root_region == -1) isotopy_type(); 
    return n_regions; 
  };

  /**
   * @brief Checks if the graph represents an M-curve.
   *
   * An M-curve is characterized by having the maximal possible number of regions for the given degree.
   *
   * @return True if the graph is an M-curve, false otherwise.
   */
  bool is_mcurve() {
    if (root_region == -1) isotopy_type();
    int expected_regions = (delta - 1) * (delta - 2) / 2 + 1;
    return (p_regions + n_regions) == expected_regions;
  };

  /**
   * @brief Sets up the DCEL and edge lookup structures.
   *
   * Must be called before update_edge(edge) or is_flippable().
   *
   * @param triangles The Q1 triangulation (same list used to construct the graph).
   */
  void prepare(const vector<Triangle>& triangles);

  /**
   * @brief Returns true if the given Q1 edge can be flipped.
   *
   * An edge is flippable if it is interior (has a twin) and the resulting quadrilateral is strictly convex.
   *
   * @param edge The Q1 edge to test.
   * @return True if the edge can be flipped, false otherwise.
   */
  bool is_flippable(const Edge& edge);

  /**
   * @brief Returns all Q1 edges in the current triangulation that can be flipped.
   *
   * Requires prepare() to have been called.
   *
   * @return Vector of all flippable Q1 edges.
   */
  vector<Edge> flippable_edges();

  /**
   * @brief Flips the given Q1 edge if it is flippable.
   *
   * Does nothing if the edge is not flippable.
   *
   * @param edge The Q1 edge to flip.
   */
  void update_edge(const Edge& edge);
  /**
   * @brief Updates the sign of a vertex and invalidates cached computation results.
   *
   * @param vector_index The index of the vertex in the polarisation array whose sign is toggled.
   */
  void update_sign(int vector_index);

private:
  void invalidate_cache();
  void apply_flip(const Edge& old_edge, const Edge& new_edge);
  void update_dcel(int hei, int tw, int u, int v, int w, int x);
  // Union-find helpers templated to work with both array and vector
  template<typename T>
  static int find(T& parent_array, int x) {
    while (parent_array[x] != x) {
      parent_array[x] = parent_array[parent_array[x]];
      x = parent_array[x];
    }
    return x;
  }

  template<typename T>
  static void unite(T& parent_array, int x, int y) {
    int px = find(parent_array, x);
    int py = find(parent_array, y);
    if (px != py) parent_array[py] = px;
  }

  template<typename T, typename R>
  static void unite(T& parent_array, R& rank_array, int x, int y) {
    int px = find(parent_array, x);
    int py = find(parent_array, y);
    if (px != py) {
      if (rank_array[px] < rank_array[py]) {
        parent_array[px] = py;
      } else if (rank_array[px] > rank_array[py]) {
        parent_array[py] = px;
      } else {
        parent_array[py] = px;
        rank_array[px]++;
      }
    }
  }
};

/**
 * @brief Generates the Viro notation string for a given root region and region adjacency structure.
   *
   * This function can be used independently to produce Viro notation from explicit region and adjacency data.
   *
   * @param root_region The index of the root region.
   * @param region_adjacency The adjacency list of regions.
   * @param unicode If true, use Unicode symbols; otherwise, use ASCII.
   * @return The Viro notation string.
   */
string viro_notation(int root_region, const Adjacency& region_adjacency, bool unicode = false);

/**
 * @brief Returns the region tree in DFS preorder, mirroring the walk used by viro_notation().
 *
 * Entry 0 is the root, with parent -1; every other entry's parent is the index of an
 * earlier entry. Each node carries the region it stands for, so the result can be mapped
 * back onto region_adjacency.
 *
 * Leaf regions are collapsed: they do not get their own node, and are instead counted in
 * their parent's leaf_count. The tree therefore has one node per non-leaf region. This is
 * what Viro notation records, and is enough to reproduce the notation string.
 *
 * Self-loops in region_adjacency are ignored.
 *
 * @param root_region The region to start the walk from.
 * @param region_adjacency The adjacency list of regions.
 * @return The region tree in DFS preorder.
 */
vector<RegionTreeNode> get_region_tree(int root_region, const Adjacency& region_adjacency);

/**
 * @brief Computes the number of vertices in a triangular grid of degree delta.
 *
 * For a patchwork of degree delta, the triangular grid has (delta+1)(delta+2)/2 vertices.
 * This is the number of lattice points in a triangle with side length delta+1.
 *
 * @param delta The degree of the patchwork.
 * @return The number of vertices in the triangular grid.
 */
int num_vertices(int delta);

/**
 * @brief Computes the total number of compressed vertices across all quadrants.
 *
 * This counts all distinct lattice points obtained by reflecting the triangular grid
 * of degree delta into the four quadrants and identifying coincident points.
 *
 * @param delta The degree of the patchwork.
 * @return The total number of distinct vertices.
 */
int num_total_vertices(int delta);

/**
 * @brief Returns the compressed vertex index for a given lattice point.
 *
 * The index matches the internal indexing used by Graph (via quad_idxs and signs),
 * obtained by reflecting the degree-delta triangular grid into all four quadrants
 * and identifying coincident points.
 *
 * @param delta The degree of the patchwork.
 * @param x The x-coordinate of the lattice point.
 * @param y The y-coordinate of the lattice point.
 * @return The vertex index, or -1 if the point is not part of the grid.
 */
int point_to_idx(int delta, int x, int y);

/**
 * @brief Returns the lattice point corresponding to a compressed vertex index.
 *
 * @param delta The degree of the patchwork.
 * @param idx The vertex index.
 * @return The (x,y) coordinates of the lattice point.
 * @throws std::out_of_range if idx is outside the valid range.
 */
pair<int,int> idx_to_point(int delta, int idx);

/**
 * @brief Computes the number of edges in a triangular grid of degree delta.
 *
 * The total edges equal the boundary edges (3*delta) plus the interior edges
 * (three per interior lattice segment), giving 3*delta + 3*(delta^2 - delta)/2.
 *
 * @param delta The degree of the patchwork.
 * @return The number of edges in the triangular grid.
 */
int num_edges(int delta);

/**
 * @brief Computes the number of triangles in a triangulation of degree delta.
 *
 * For a complete triangulation of a triangular grid with degree delta, there are delta^2 triangles.
 *
 * @param delta The degree of the patchwork.
 * @return The number of triangles in the triangulation.
 */
int num_triangles(int delta);

/**
 * @brief Converts triangles to a unique edge list.
 *
 * @param triangles Triangles represented as Isotopy::Triangle entries.
 * @return A deduplicated vector of edges.
 */
vector<Edge> triangles_to_edges(const vector<Triangle>& triangles);

/**
 * @brief Converts set-based triangles to a unique edge list.
 *
 * @param triangles Triangles represented as sets of vertex indices.
 * @return A deduplicated vector of edges.
 */
vector<Edge> triangles_to_edges(const std::set<std::set<int>>& triangles);

/**
 * @brief Convenience overload; delta is unused. Delegates to triangles_to_edges(const vector<Triangle>&).
 *
 * @param triangles Triangles as Isotopy::Triangle entries.
 * @return A deduplicated vector of edges.
 */
inline vector<Edge> triangles_to_edges(int /*delta*/, const vector<Triangle>& triangles) {
  return triangles_to_edges(triangles);
}

/**
 * @brief Convenience overload; delta is unused. Delegates to triangles_to_edges(const set<set<int>>&).
 *
 * @param triangles Triangles as sets of vertex indices.
 * @return A deduplicated vector of edges.
 */
inline vector<Edge> triangles_to_edges(int /*delta*/, const std::set<std::set<int>>& triangles) {
  return triangles_to_edges(triangles);
}

/**
 * @brief Maps a total-quadrant vertex index back to its first-quadrant (Q1) index.
 *
 * Useful when working with raw indices from component[], region[], or quad_idxs[]
 * that may refer to reflected copies of a Q1 vertex.
 *
 * @param delta The degree of the patchwork.
 * @param idx A vertex index in the total (all-quadrant) indexing.
 * @return The corresponding Q1 vertex index.
 */
int original_idx(int delta, int idx);

/**
 * @brief Reconstruct triangulation faces from a flat edge list.
 *
 * Finds 3-cliques in the adjacency graph and keeps only unit-area triangles
 * (|area2|==1), filtering false positives from non-minimal 3-cliques.
 */
vector<Triangle> edges_to_triangles(const vector<Edge>& edges, int delta);

/**
 * @brief Full unimodular triangulation of the simplex containing the given edges.
 *
 * Deterministic: completes the edge set greedily, shortest edges first.
 *
 * @param delta The degree of the patchwork.
 * @param edges Edges (vertex index pairs) the triangulation must contain.
 * @return The triangulation, or std::nullopt if the edges pairwise conflict.
 * @throws std::invalid_argument on delta < 1, an out-of-range or degenerate
 *         edge, or a non-primitive edge.
 */
std::optional<vector<Triangle>> refine(int delta, const vector<Edge>& edges);

}

namespace Utils {

// Bring Isotopy types into Utils for convenience
using Isotopy::vector;
using Isotopy::string;
using Isotopy::pair;

vector<vector<int>> partitions_of_length_k(int n, int k);
vector<vector<int>> partitions_of_max_length_k(int n, int k);
vector<pair<int, int>> get_random_triangulation(int delta);
vector<pair<int, int>> get_random_triangulation(int delta, const vector<pair<int, int>>& existing_edges);
vector<std::string> trees_of_size(int n);

/**
 * @brief Returns a map from lattice point coordinates to vertex indices for degree delta.
 *
 * @param delta The degree of the patchwork.
 * @return Map from (x, y) lattice point to first-quadrant vertex index.
 */
std::map<std::pair<int,int>, int> get_pt2int(int delta);

/**
 * @brief Parses a pcom string into a sign vector and triangle set (legacy API).
 *
 * @param pcom_string The pcom-format string encoding a patchwork.
 * @return Pair of sign vector and triangulation as a set of sets of vertex indices.
 */
std::pair<vector<bool>, std::set<std::set<int>>> pcom_to_signs_and_triangles(const string& pcom_string);

/**
 * @brief Parses a pcom string into a sign vector and triangle list.
 *
 * @param pcom_string The pcom-format string encoding a patchwork.
 * @return Pair of sign vector and triangulation as a vector of Isotopy::Triangle.
 */
pair<vector<bool>, vector<Isotopy::Triangle>> pcom_to_signs_and_triangles_vec(const string& pcom_string);

/**
 * @brief Parses a pcom string into a sign vector and triangle set (backwards-compatible overload).
 *
 * @param pcom_string The pcom-format string encoding a patchwork.
 * @return Pair of sign vector and triangulation as a set of sets of vertex indices.
 */
std::pair<vector<bool>, std::set<std::set<int>>> pcom_to_signs_and_triangles_set(const string& pcom_string);

/**
 * @brief Serializes a sign vector and triangle list to a pcom string.
 *
 * @param sign_vector The sign distribution on lattice points.
 * @param triangles The triangulation as a vector of Isotopy::Triangle.
 * @return The pcom-format string.
 */
string signs_and_triangles_to_pcom(const vector<bool>& sign_vector, const vector<Isotopy::Triangle>& triangles);

/**
 * @brief Serializes a sign vector and triangle list to a pcom string with an origin tag.
 *
 * @param sign_vector The sign distribution on lattice points.
 * @param triangles The triangulation as a vector of Isotopy::Triangle.
 * @param origin_tag A string tag identifying the source, embedded in the output.
 * @return The pcom-format string.
 */
string signs_and_triangles_to_pcom(const vector<bool>& sign_vector, const vector<Isotopy::Triangle>& triangles, string origin_tag);

/**
 * @brief Serializes a sign vector and triangle set to a pcom string (backwards-compatible overload).
 *
 * @param sign_vector The sign distribution on lattice points.
 * @param triangles The triangulation as a set of sets of vertex indices.
 * @return The pcom-format string.
 */
string signs_and_triangles_to_pcom(const vector<bool>& sign_vector, const std::set<std::set<int>>& triangles);

/**
 * @brief Serializes a sign vector and triangle set to a pcom string with an origin tag (backwards-compatible overload).
 *
 * @param sign_vector The sign distribution on lattice points.
 * @param triangles The triangulation as a set of sets of vertex indices.
 * @param origin_tag A string tag identifying the source, embedded in the output.
 * @return The pcom-format string.
 */
string signs_and_triangles_to_pcom(const vector<bool>& sign_vector, const std::set<std::set<int>>& triangles, string origin_tag);

}
