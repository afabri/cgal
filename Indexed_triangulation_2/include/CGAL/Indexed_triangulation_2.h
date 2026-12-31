// Copyright (c) 2026 GeometryFactory (France)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INDEXED_TRIANGULATION_2_H
#define CGAL_INDEXED_TRIANGULATION_2_H

#include <CGAL/license/Indexed_triangulation_2.h>

#include <CGAL/Indexed_triangulation_data_structure_2.h>
#include <CGAL/Triangulation_structural_filtering_traits.h>
#include <CGAL/spatial_sort.h>
#include <CGAL/Spatial_sorting/internal/fast_hilbert_sort_policy.h>
#include <CGAL/hilbert_sort.h>
#include <CGAL/Spatial_sort_traits_adapter_2.h>
#include <CGAL/property_map.h>
#include <boost/container/small_vector.hpp>
#include <boost/property_map/function_property_map.hpp>
#include <CGAL/Filtered_kernel/internal/Static_filters/tools.h>
#include <CGAL/enum.h>
#include <CGAL/use.h>
#include <CGAL/Iterator_range.h>
#include <boost/iterator/filter_iterator.hpp>

#include <iostream>
#include <algorithm>
#include <iterator>
#include <optional>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace CGAL {

/*!
\ingroup PkgIndexedTriangulation2Location

Classifies the location of a query point, see \link PkgIndexedTriangulation2Insertion `locate()`\endlink.
*/
enum class Locate_type
{
  VERTEX,               ///< the point is the point of the vertex `vertex(face, index)`
  EDGE,                 ///< the point is in the interior of the edge `(face, index)`; `index` is 2 in dimension 1
  FACE,                 ///< the point is in the interior of `face`
  OUTSIDE_CONVEX_HULL,  ///< `face` is the infinite face (infinite edge in dimension 1) to insert the point into
  OUTSIDE_AFFINE_HULL   ///< the point is outside the affine hull of the points; `face` is null
};

/*!
\ingroup PkgIndexedTriangulation2Location

The result of \link PkgIndexedTriangulation2Insertion `locate()`\endlink.

\tparam Face_descriptor the face descriptor of the triangulation
\tparam Offset the offset type of the space (an empty type for the plane)
*/
template <class Face_descriptor, class Offset>
struct Locate_result
{
  Locate_type type;      ///< the kind of location
  Face_descriptor face;  ///< the face (or edge in dimension 1) found
  int index;             ///< the vertex or edge index in `face`, when meaningful, -1 otherwise
  Offset offset;         ///< the frame of `face` in which the query point was found (periodic spaces)
};

/*!
\ingroup PkgIndexedTriangulation2Variants

What the repair after an insertion does with the edge `(f, i)` opposite to
the new vertex, see `TriangulationVariant_2::repair_action()`.
*/
enum class Repair_action
{
  KEEP,      ///< the edge is kept
  FLIP,      ///< the edge is flipped
  HIDE_CCW,  ///< the vertex `vertex(f, ccw(i))`, of degree 3, is hidden (3-1 flip)
  HIDE_CW,   ///< the vertex `vertex(f, cw(i))`, of degree 3, is hidden (3-1 flip)
  POSTPONE   ///< the edge must change but cannot yet: it is examined again after other flips
};

/// \cond SKIP_IN_MANUAL
namespace ITR_internal {

// The point used by orientation tests: the point itself, or the bare point of
// a weighted point.
template <class Tr, class P>
decltype(auto) bare(const Tr& tr, const P& p)
{
  if constexpr(std::is_same_v<P, typename Tr::Geom_traits::Point_2>)
    return (p);
  else
    return tr.geom_traits().construct_point_2_object()(p);
}

template <class Tr, class P>
Orientation orientation(const Tr& tr, const P& p, const P& q, const P& r)
{ return tr.geom_traits().orientation_2_object()(bare(tr, p), bare(tr, q), bare(tr, r)); }

template <class Tr, class P>
Comparison_result compare_xy(const Tr& tr, const P& p, const P& q)
{ return tr.geom_traits().compare_xy_2_object()(bare(tr, p), bare(tr, q)); }

template <class Tr, class P>
bool equal(const Tr& tr, const P& p, const P& q)
{ return compare_xy(tr, p, q) == EQUAL; }

// `perturbed_side_of_oriented_circle()` below, in the degenerate case: kept
// apart, out of the way of the usual case.
template <class Tr, class P>
Oriented_side perturbed_side_of_oriented_circle_degenerate(const Tr& tr, const P& p0, const P& p1, const P& p2, const P& p)
{
  const P* points[4] = { &p0, &p1, &p2, &p };
  std::sort(points, points + 4, [&tr](const P* a, const P* b) { return compare_xy(tr, *a, *b) == SMALLER; });
  // The leading monomials of the perturbed determinant, in this order: two
  // iterations suffice when p0, p1, p2 are positively oriented.
  for(int i = 3; i > 0; --i) {
    if(points[i] == &p)
      return ON_NEGATIVE_SIDE;
    Orientation o;
    if(points[i] == &p2 && (o = orientation(tr, p0, p1, p)) != COLLINEAR) return Oriented_side(o);
    if(points[i] == &p1 && (o = orientation(tr, p0, p, p2)) != COLLINEAR) return Oriented_side(o);
    if(points[i] == &p0 && (o = orientation(tr, p, p1, p2)) != COLLINEAR) return Oriented_side(o);
  }
  return ON_NEGATIVE_SIDE;
}

// The side of `p` with respect to the circle through `p0`, `p1`, `p2`, which
// are positively oriented, with the symbolic perturbation of `Triangulation_2`
// [Devillers and Teillaud]: when the four points are cocircular, the answer
// is never ON_ORIENTED_BOUNDARY, so that the Delaunay triangulation is unique,
// whatever the order of insertion. The points are perturbed in their
// lexicographic order.
//
// `os` is the result of the exact test, computed by the caller: the test
// stays inlined there, and only a tie calls the degenerate case.
template <class Tr, class P>
Oriented_side perturbed_side_of_oriented_circle(Oriented_side os, const Tr& tr,
                                                const P& p0, const P& p1, const P& p2, const P& p)
{
  return os != ON_ORIENTED_BOUNDARY ? os : perturbed_side_of_oriented_circle_degenerate(tr, p0, p1, p2, p);
}

template <class Tr>
typename boost::graph_traits<Tr>::face_descriptor any_finite_face(const Tr& tr)
{
  for(auto f : faces(tr.tds()))
    if(!is_infinite(f, tr)) return f;
  return Tr::null_face();
}

template <class Tr>
struct Is_finite_face
{
  const Tr* tr = nullptr;
  bool operator()(typename boost::graph_traits<Tr>::face_descriptor f) const { return !is_infinite(f, *tr); }
};

// A halfedge or edge of the data structure whose two vertices are finite:
// the halfedges and edges of the graph view of a triangulation.
template <class Tr>
struct Is_finite_edge
{
  const Tr* tr = nullptr;
  template <class HE>
  bool operator()(HE h) const
  { return !is_infinite(source(h, tr->tds()), *tr) && !is_infinite(target(h, tr->tds()), *tr); }
};

template <class Tr>
struct Is_visible_vertex
{
  const Tr* tr = nullptr;
  bool operator()(typename boost::graph_traits<Tr>::vertex_descriptor v) const { return !tr->variant().is_hidden(v, *tr); }
};

// Stores the point of a new vertex as soon as it is created, so that the
// other visitors can use it.
template <class Tr>
struct Point_setter : No_tds_visitor
{
  typename Tr::Point_map pm;
  const typename Tr::Point* p = nullptr;
  template <class V> void after_add_vertex(V v) { if(p != nullptr) put(pm, v, *p); }
};

// The TDS visitor of an operation: the point setter, the space's, then the variant's.
template <class Tr>
auto make_visitor(Tr& tr, typename Tr::Offset off = typename Tr::Offset(),
                  const typename Tr::Point* p = nullptr)
{
  return compose_tds_visitors(Point_setter<Tr>{ {}, tr.point_map(), p },
                              tr.space().make_visitor(tr, off), tr.variant().make_visitor(tr));
}

// The edge (u, w) as (face, index), dimension 2.
template <class Tr>
std::optional<std::pair<typename boost::graph_traits<Tr>::face_descriptor, int>>
find_edge(typename boost::graph_traits<Tr>::vertex_descriptor u, typename boost::graph_traits<Tr>::vertex_descriptor w, const Tr& tr)
{
  const auto& tds = tr.tds();
  for(auto f : faces_around_vertex(u, tds))
    if(has_vertex(f, w, tds))
      return std::make_pair(f, 3 - index(f, u, tds) - index(f, w, tds));
  return std::nullopt;
}

template <class Tr>
using Vertex_pair = std::pair<typename boost::graph_traits<Tr>::vertex_descriptor, typename boost::graph_traits<Tr>::vertex_descriptor>;

// Lawson flips from the given edges until they and the edges around them have
// the empty circle property; constrained and infinite edges are not flipped.
template <class Tr>
void lawson_flips(std::vector<Vertex_pair<Tr>> stack, Tr& tr)
{
  auto& tds = tr.tds();
  auto vis = make_visitor(tr);
  while(!stack.empty()) {
    const auto [u, w] = stack.back();
    stack.pop_back();
    const auto e = find_edge(u, w, tr);
    if(!e) continue;                       // flipped away in the meantime
    const auto [f, k] = *e;
    const auto n = neighbor(f, k, tds);
    if(is_infinite(f, tr) || is_infinite(n, tr) || is_constrained(f, k, tr)) continue;
    {
      const auto& a = point(f, 0, tr); const auto& b = point(f, 1, tr); const auto& c = point(f, 2, tr);
      const auto& d = point_across(f, k, tr);
      const Oriented_side os = tr.geom_traits().side_of_oriented_circle_2_object()(a, b, c, d);
      if(perturbed_side_of_oriented_circle(os, tr, a, b, c, d) != ON_POSITIVE_SIDE)
        continue;
    }
    const auto c1 = vertex(f, k, tds), c2 = mirror_vertex(f, k, tds);
    flip(f, k, tds, vis);
    stack.insert(stack.end(), { { u, c1 }, { c1, w }, { w, c2 }, { c2, u } });
  }
}

// The random choice of the first edge tested by the walks: a linear
// congruential generator, and its high bits mapped to {0, 1, 2} by a
// multiplication. Cheaper than `std::minstd_rand` and `% 3`.
template <class F>
std::uint32_t walk_seed(F f) { return std::uint32_t(f) * 2654435761u + 1; }

inline int walk_first(std::uint32_t& rng)
{
  rng = rng * 1664525u + 1013904223u;
  return int((std::uint64_t(rng) * 3) >> 32);
}

// Remembering stochastic walk in dimension 2, from `f`, with the query point
// in the frame `off` of `f`. Terminates on any triangulation, not only
// Delaunay ones. Stops when entering an infinite face.
template <class Tr>
Locate_result<typename boost::graph_traits<Tr>::face_descriptor, typename Tr::Offset>
walk(const typename Tr::Point& p, const Tr& tr,
     typename boost::graph_traits<Tr>::face_descriptor f, typename Tr::Offset off)
{
  using F = typename boost::graph_traits<Tr>::face_descriptor;
  const auto& tds = tr.tds();
  const auto& space = tr.space();

  std::uint32_t rng = ITR_internal::walk_seed(f);
  F prev;
  for(;;) {
    if(is_infinite(f, tr))
      return { Locate_type::OUTSIDE_CONVEX_HULL, f, -1, off };

    decltype(auto) q = space.translate(p, off, tr);
    const int first = ITR_internal::walk_first(rng);
    Orientation o[3];
    bool moved = false;
    for(int k = 0; k < 3 && !moved; ++k) {
      const int i = (first + k) % 3;
      const F n = neighbor(f, i, tds);
      // the edge we came through: q is strictly on the side of f
      if(n == prev) { o[i] = LEFT_TURN; continue; }
      o[i] = orientation(tr, point(f, ccw(i), tr), point(f, cw(i), tr), q);
      if(o[i] == RIGHT_TURN) {
        off = space.offset_to_neighbor(off, f, i, tr);
        prev = f;
        f = n;
        moved = true;
      }
    }
    if(moved) continue;

    // all three orientations are known: none is a right turn
    int zeros = 0, zero_i = -1, nonzero_i = -1;
    for(int i = 0; i < 3; ++i) {
      if(o[i] == COLLINEAR) { ++zeros; zero_i = i; }
      else nonzero_i = i;
    }
    if(zeros == 0) return { Locate_type::FACE, f, -1, off };
    if(zeros == 1) return { Locate_type::EDGE, f, zero_i, off };
    return { Locate_type::VERTEX, f, nonzero_i, off };
  }
}

// Whether `r` is to the right of the line (p, q), evaluated in `double` on
// the approximations of the points: a guess, which may be wrong for
// nearly collinear points. Used only by `inexact_walk()`.
template <class Tr, class P>
bool inexact_right_turn(const Tr& tr, const P& p, const P& q, const P& r)
{
  const auto& bp = bare(tr, p);
  const auto& bq = bare(tr, q);
  const auto& br = bare(tr, r);
  using B = std::decay_t<decltype(bp)>;
  internal::Static_filters_predicates::Get_approx<B> approx;
  const double px = to_double(approx(bp).x()), py = to_double(approx(bp).y());
  const double qx = to_double(approx(bq).x()), qy = to_double(approx(bq).y());
  const double rx = to_double(approx(br).x()), ry = to_double(approx(br).y());
  return (qx - px) * (ry - py) - (qy - py) * (rx - px) < 0;
}

// The same walk as `walk()`, with inexact orientations: it only brings the
// start of the exact walk close to the query point. Without exact
// predicates it could cycle, so it stops after `max_steps` faces. It stops
// too when entering an infinite face. Returns the face and its frame.
template <class Tr>
std::pair<typename Tr::face_descriptor, typename Tr::Offset>
inexact_walk(const typename Tr::Point& p, const Tr& tr,
             typename Tr::face_descriptor f, typename Tr::Offset off, int max_steps = 2500)
{
  using F = typename Tr::face_descriptor;
  const auto& tds = tr.tds();
  const auto& space = tr.space();

  std::uint32_t rng = walk_seed(f);
  F prev;
  for(int step = 0; step < max_steps && !is_infinite(f, tr); ++step) {
    decltype(auto) q = space.translate(p, off, tr);
    const int first = walk_first(rng);
    bool moved = false;
    for(int k = 0; k < 3 && !moved; ++k) {
      const int i = (first + k) % 3;
      const F n = neighbor(f, i, tds);
      if(n == prev) continue;
      if(inexact_right_turn(tr, point(f, ccw(i), tr), point(f, cw(i), tr), q)) {
        off = space.offset_to_neighbor(off, f, i, tr);
        prev = f;
        f = n;
        moved = true;
      }
    }
    if(!moved) break;
  }
  return { f, off };
}

// Location in dimension 2: with a kernel for which it pays (the one of
// `Triangulation_structural_filtering_traits`, as for `Triangulation_2`),
// an inexact walk first, then the exact walk from where it stopped. The
// exact walk alone decides the result.
template <class Tr>
Locate_result<typename Tr::face_descriptor, typename Tr::Offset>
locate_in_dimension_2(const typename Tr::Point& p, const Tr& tr,
                      typename Tr::face_descriptor f, typename Tr::Offset off)
{
  using Filtering = typename Triangulation_structural_filtering_traits<typename Tr::Geom_traits>::Use_structural_filtering_tag;
  if constexpr(Filtering::value) {
    std::tie(f, off) = inexact_walk(p, tr, f, off);
    // an infinite face is a guess too: start from its finite neighbor
    if(is_infinite(f, tr))
      f = neighbor(f, index(f, typename Tr::vertex_descriptor(0), tr.tds()), tr.tds());
  }
  return walk(p, tr, f, off);
}

} // namespace ITR_internal
/// \endcond

// ---------------------------------------------------------------------------
// Variants
// ---------------------------------------------------------------------------

/*!
\ingroup PkgIndexedTriangulation2Variants

Default implementation of all the members of the concept
`TriangulationVariant_2`. Variants derive from it and redefine what they
need. Taken alone, it is a triangulation without any flip criterion.

\cgalModels{TriangulationVariant_2}
*/
struct Triangulation_variant_base
{
  /// The type of the points stored at the vertices.
  template <class GT> using Point = typename GT::Point_2;

  /// `true` if some vertices can be hidden (regular triangulations).
  static constexpr bool has_hidden_vertices = false;

  /// `true` if inserting a range of points may change their order, sorting
  /// them along a space-filling curve: when the result does not depend on the
  /// order of insertion, as for Delaunay, regular and constrained
  /// triangulations.
  static constexpr bool sort_range_insertion = true;

  /// \cond SKIP_IN_MANUAL
  template <class Tr> void initialize(Tr&) {}
  template <class Tr> void attach(Tr&) {}
  template <class Tr> No_tds_visitor make_visitor(Tr&) const { return {}; }

  template <class Tr>
  std::optional<std::pair<typename boost::graph_traits<Tr>::vertex_descriptor, bool>>
  insert_special(const typename Tr::Point&,
                 const Locate_result<typename boost::graph_traits<Tr>::face_descriptor, typename Tr::Offset>&, Tr&,
                 typename boost::graph_traits<Tr>::vertex_descriptor /*existing*/)
  { return std::nullopt; }

  // --- removal ---
  template <class Tr>
  std::optional<std::pair<typename boost::graph_traits<Tr>::vertex_descriptor, typename boost::graph_traits<Tr>::vertex_descriptor>>
  before_removal(typename boost::graph_traits<Tr>::vertex_descriptor, Tr&) { return std::nullopt; }

  template <class Tr>
  std::vector<typename boost::graph_traits<Tr>::vertex_descriptor> extract_hidden_around(typename boost::graph_traits<Tr>::vertex_descriptor, Tr&)
  { return {}; }

  template <class Tr>
  bool ear_conflict(const typename Tr::Point&, const typename Tr::Point&, const typename Tr::Point&,
                    const typename Tr::Point&, const Tr&) const
  { return false; }

  template <class Tr>
  void after_hole_filled(const std::vector<std::pair<typename boost::graph_traits<Tr>::vertex_descriptor,
                                                     typename boost::graph_traits<Tr>::vertex_descriptor>>&, Tr&) {}

  template <class Tr>
  void after_removal(std::optional<std::pair<typename boost::graph_traits<Tr>::vertex_descriptor, typename boost::graph_traits<Tr>::vertex_descriptor>>,
                     Tr&) {}

  template <class Tr> int extract_for_rebuild(Tr&) { return 0; }
  template <class Tr, class State> void restore_after_rebuild(Tr&, const State&) {}

  template <class Tr> void remove_hidden(typename boost::graph_traits<Tr>::vertex_descriptor, Tr&) {}

  template <class Tr>
  void after_edge_split(typename boost::graph_traits<Tr>::vertex_descriptor, typename boost::graph_traits<Tr>::vertex_descriptor,
                        typename boost::graph_traits<Tr>::vertex_descriptor, Tr&) {}

  template <class Tr> void after_insertion(typename boost::graph_traits<Tr>::vertex_descriptor, Tr&) {}

  template <class Tr>
  Repair_action repair_action(typename boost::graph_traits<Tr>::face_descriptor, int, const Tr&) const
  { return Repair_action::KEEP; }

  template <class Tr, class Visitor>
  typename boost::graph_traits<Tr>::face_descriptor hide_vertex(typename boost::graph_traits<Tr>::vertex_descriptor, Tr&, Visitor&)
  { CGAL_assertion(false); return typename boost::graph_traits<Tr>::face_descriptor(); }

  template <class Tr> bool is_hidden(typename boost::graph_traits<Tr>::vertex_descriptor, const Tr&) const { return false; }
  template <class Tr> bool is_constrained(typename boost::graph_traits<Tr>::face_descriptor, int, const Tr&) const { return false; }
  template <class Tr> bool check_validity(const Tr&, bool) const { return true; }

  template <class Tr>
  void after_reorder(const std::vector<typename boost::graph_traits<Tr>::vertex_descriptor>&,
                     const std::vector<typename boost::graph_traits<Tr>::face_descriptor>&, Tr&) {}
  /// \endcond
};

/*!
\ingroup PkgIndexedTriangulation2Variants

The variant of a triangulation without flip criterion: inserting a point
splits the face or the edge that contains it, and only the flips required by
the space (convexity of the convex hull in the plane) are performed.

\cgalModels{TriangulationVariant_2}
*/
struct Basic_triangulation_variant : Triangulation_variant_base
{
  /// The order of insertion determines the triangulation: it is kept.
  static constexpr bool sort_range_insertion = false;
};

/*!
\ingroup PkgIndexedTriangulation2Variants

The variant of Delaunay triangulations: after an insertion, the edges which
do not have the empty circle property are flipped.

Requires `GT` to be a model of `IndexedDelaunayTriangulationTraits_2`.

\cgalModels{TriangulationVariant_2}
*/
struct Delaunay_triangulation_variant : Triangulation_variant_base
{
  /// \cond SKIP_IN_MANUAL
  // removal: an ear is Delaunay if no other vertex of the hole is in its circle
  template <class Tr>
  bool ear_conflict(const typename Tr::Point& p, const typename Tr::Point& w, const typename Tr::Point& q,
                    const typename Tr::Point& x, const Tr& tr) const
  {
    const Oriented_side os = tr.geom_traits().side_of_oriented_circle_2_object()(p, w, q, x);
    return ITR_internal::perturbed_side_of_oriented_circle(os, tr, p, w, q, x) == ON_POSITIVE_SIDE;
  }

  template <class Tr>
  void after_hole_filled(const std::vector<std::pair<typename boost::graph_traits<Tr>::vertex_descriptor,
                                                     typename boost::graph_traits<Tr>::vertex_descriptor>>& edges, Tr& tr)
  { ITR_internal::lawson_flips(edges, tr); }   // only needed in degenerate cases

  template <class Tr>
  Repair_action repair_action(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr) const
  {
    const auto& a = point(f, 0, tr); const auto& b = point(f, 1, tr); const auto& c = point(f, 2, tr);
    const auto& d = point_across(f, i, tr);
    const Oriented_side os = tr.geom_traits().side_of_oriented_circle_2_object()(a, b, c, d);
    return ITR_internal::perturbed_side_of_oriented_circle(os, tr, a, b, c, d) == ON_POSITIVE_SIDE
           ? Repair_action::FLIP : Repair_action::KEEP;
  }
  /// \endcond
};

// ---------------------------------------------------------------------------
// The Euclidean plane
// ---------------------------------------------------------------------------

/*!
\ingroup PkgIndexedTriangulation2Spaces

The Euclidean plane. The triangulation of a point set is completed by an
infinite vertex, adjacent to the vertices of the convex hull, so that the
data structure is a combinatorial sphere.

The infinite vertex is the vertex of index 0. It is created first, never
removed, and `Indexed_triangulation_data_structure_2::collect_garbage()`
keeps the relative order of the vertices, so it stays at index 0. As a
consequence, the finite vertices are all vertices but the first one, and
\link PkgIndexedTriangulation2Access `is_infinite(v, tr)`\endlink is a comparison with a constant.

The dimension of the triangulation is -1 for an empty triangulation (only the
infinite vertex), 0 for one point, 1 for collinear points, 2 otherwise.

\cgalModels{TriangulationSpace_2}
*/
class Plane_space
{
public:
  /// The plane has a single frame: the offset type is empty.
  struct Offset {
    /// \cond SKIP_IN_MANUAL
    friend bool operator==(Offset, Offset) { return true; }
    /// \endcond
  };

  /// `true`: the plane has an infinite vertex.
  static constexpr bool has_infinite_vertex = true;

  /// \cond SKIP_IN_MANUAL
  int euler_characteristic() const { return 2; }

  template <class Tr>
  void initialize(Tr& tr) const
  {
    const auto v = insert_first(tr.tds());   // the TDS is empty: index 0
    CGAL_assertion(v == typename boost::graph_traits<Tr>::vertex_descriptor(0));
    CGAL_USE(v);
  }

  template <class Tr> void attach(Tr&) const {}

  template <class Tr>
  bool is_infinite_vertex(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr&) const
  { return v == typename boost::graph_traits<Tr>::vertex_descriptor(0); }

  template <class Tr>
  bool is_infinite_face(typename boost::graph_traits<Tr>::face_descriptor f, const Tr& tr) const
  { return has_vertex(f, typename boost::graph_traits<Tr>::vertex_descriptor(0), tr.tds()); }

  template <class Tr>
  Iterator_range<typename Tr::All_vertices_iterator> finite_vertex_range(const Tr& tr) const
  {
    const auto all = vertices(tr.tds());
    CGAL_assertion(*all.begin() == typename boost::graph_traits<Tr>::vertex_descriptor(0));
    return make_range(std::next(all.begin()), all.end());
  }

  template <class Tr>
  std::size_t count_finite_vertices(const Tr& tr) const
  {
    std::size_t isolated = 0;
    if constexpr(Tr::Variant_type::has_hidden_vertices)
      for(auto v : vertices(tr.tds())) isolated += tr.variant().is_hidden(v, tr) ? 1 : 0;
    return std::size_t(tr.tds().number_of_vertices()) - 1 - isolated;
  }

  template <class Tr>
  std::size_t count_finite_faces(const Tr& tr) const
  {
    if(dimension(tr.tds()) == 2)
      return std::size_t(tr.tds().number_of_faces()) - degree(typename boost::graph_traits<Tr>::vertex_descriptor(0), tr.tds());
    return 0;
  }

  template <class Tr>
  decltype(auto) point_in_face(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr) const
  { return point(vertex(f, i, tr.tds()), tr); }

  template <class Tr>
  decltype(auto) point_across(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr) const
  { return point(mirror_vertex(f, i, tr.tds()), tr); }

  template <class Tr>
  const typename Tr::Point& translate(const typename Tr::Point& p, Offset, const Tr&) const { return p; }

  template <class Tr>
  Offset offset_to_neighbor(Offset off, typename boost::graph_traits<Tr>::face_descriptor, int, const Tr&) const { return off; }

  template <class Tr>
  No_tds_visitor make_visitor(Tr&, Offset = Offset()) const { return {}; }

  template <class Tr>
  Locate_result<typename boost::graph_traits<Tr>::face_descriptor, Offset>
  locate_point(const typename Tr::Point& p, const Tr& tr, typename boost::graph_traits<Tr>::face_descriptor hint) const
  {
    using F = typename boost::graph_traits<Tr>::face_descriptor;
    const auto& tds = tr.tds();
    switch(dimension(tds)) {
    case -1:
      return { Locate_type::OUTSIDE_AFFINE_HULL, F(), -1, {} };
    case 0:
      for(F f : faces(tds)) {
        const auto u = vertex(f, 0, tds);
        if(!is_infinite(u, tr) && ITR_internal::equal(tr, point(u, tr), p))
          return { Locate_type::VERTEX, f, 0, {} };
      }
      return { Locate_type::OUTSIDE_AFFINE_HULL, F(), -1, {} };
    case 1:
      return locate_1(p, tr);
    default: {
      F f = (hint != F() && tds.has_valid_index(hint) && !tds.is_removed(hint))
              ? hint : face(typename boost::graph_traits<Tr>::vertex_descriptor(0), tds);
      if(is_infinite(f, tr)) f = neighbor(f, index(f, typename boost::graph_traits<Tr>::vertex_descriptor(0), tds), tds);
      return ITR_internal::locate_in_dimension_2(p, tr, f, Offset());
    }
    }
  }

  template <class Tr, class Visitor>
  typename boost::graph_traits<Tr>::vertex_descriptor
  insert_outside(const typename Tr::Point& p,
                 const Locate_result<typename boost::graph_traits<Tr>::face_descriptor, Offset>& lr, Tr& tr, Visitor& vis,
                 typename boost::graph_traits<Tr>::vertex_descriptor existing = typename boost::graph_traits<Tr>::vertex_descriptor()) const
  {
    auto& tds = tr.tds();
    const typename boost::graph_traits<Tr>::vertex_descriptor inf(0);
    if(lr.type == Locate_type::OUTSIDE_AFFINE_HULL) {
      bool conform = false;
      if(dimension(tds) == 1) {
        const auto f = ITR_internal::any_finite_face(tr);
        conform = ITR_internal::orientation(tr, point(vertex(f, 0, tds), tr),
                                            point(vertex(f, 1, tds), tr), p) == LEFT_TURN;
      }
      return insert_dim_up(tds, inf, conform, vis, existing);
    }
    CGAL_assertion(lr.type == Locate_type::OUTSIDE_CONVEX_HULL);
    // thanks to the infinite vertex, the outside is an ordinary face (edge in 1D)
    return (dimension(tds) == 1) ? insert_in_edge(lr.face, 2, tds, vis, existing)
                                 : insert_in_face(lr.face, tds, vis, existing);
  }

  // A convex-hull edge seen by the new vertex v = vertex(f, i) is flipped,
  // so that the hull stays convex. The faces after the flip would be
  // (v, x, c) and (v, c, y); the finite one must be ccw.
  template <class Tr>
  bool must_flip(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr) const
  {
    const auto& tds = tr.tds();
    const auto v = vertex(f, i, tds), x = vertex(f, ccw(i), tds), y = vertex(f, cw(i), tds);
    if(!is_infinite(x, tr) && !is_infinite(y, tr)) return false;
    const auto c = mirror_vertex(f, i, tds);
    if(is_infinite(y, tr))
      return ITR_internal::orientation(tr, point(v, tr), point(x, tr), point(c, tr)) == LEFT_TURN;
    return ITR_internal::orientation(tr, point(v, tr), point(c, tr), point(y, tr)) == LEFT_TURN;
  }

  template <class Tr>
  bool can_flip(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr) const
  { return !is_infinite(f, tr) && !is_infinite(neighbor(f, i, tr.tds()), tr); }

  template <class Tr>
  bool check_validity(const Tr& tr, bool verbose) const
  {
    const auto& tds = tr.tds();
    const typename boost::graph_traits<Tr>::vertex_descriptor inf(0);
    auto fail = [&](const char* msg, auto e) {
      if(verbose) std::cerr << "Plane_space: " << msg << " (" << e << ")\n";
      return false;
    };

    if(!tds.has_valid_index(inf) || tds.is_removed(inf) || tds.face(inf) == Tr::null_face())
      return fail("no infinite vertex at index 0", inf);

    if(dimension(tds) == 1) {
      const auto fe = ITR_internal::any_finite_face(tr);
      const auto& a = point(vertex(fe, 0, tds), tr);
      const auto& b = point(vertex(fe, 1, tds), tr);
      for(auto v : vertices(tr))
        if(ITR_internal::orientation(tr, a, b, point(v, tr)) != COLLINEAR) return fail("1D points not collinear", v);
      for(auto e : edges(tr))
        if(ITR_internal::equal(tr, point(source(e, tr), tr), point(target(e, tr), tr)))
          return fail("degenerate edge", e.halfedge().face());
    }

    if(dimension(tds) == 2) {
      for(auto f : faces(tds)) {
        if(!is_infinite(f, tr)) continue;
        // hull edge a->b, finite side on the right: the neighboring hull
        // vertices must not be strictly on the left
        const int li = index(f, inf, tds);
        const auto& a = point(vertex(f, ccw(li), tds), tr);
        const auto& b = point(vertex(f, cw(li), tds), tr);
        for(int j : { ccw(li), cw(li) })
          if(ITR_internal::orientation(tr, a, b, point(mirror_vertex(f, j, tds), tr)) == LEFT_TURN)
            return fail("convex hull not convex", f);
      }
    }
    return true;
  }
  /// \endcond

private:
  template <class Tr>
  Locate_result<typename boost::graph_traits<Tr>::face_descriptor, Offset>
  locate_1(const typename Tr::Point& p, const Tr& tr) const
  {
    using F = typename boost::graph_traits<Tr>::face_descriptor;
    using ITR_internal::compare_xy;
    const auto& tds = tr.tds();
    const typename boost::graph_traits<Tr>::vertex_descriptor inf(0);

    const F fe = ITR_internal::any_finite_face(tr);
    if(ITR_internal::orientation(tr, point(vertex(fe, 0, tds), tr), point(vertex(fe, 1, tds), tr), p) != COLLINEAR)
      return { Locate_type::OUTSIDE_AFFINE_HULL, F(), -1, {} };

    for(F f : faces(tds))
      for(int i = 0; i < 2; ++i) {
        const auto u = vertex(f, i, tds);
        if(u != inf && ITR_internal::equal(tr, point(u, tr), p))
          return { Locate_type::VERTEX, f, i, {} };
      }

    for(F f : faces(tds)) {
      if(is_infinite(f, tr)) continue;
      if(compare_xy(tr, point(vertex(f, 0, tds), tr), p) == compare_xy(tr, p, point(vertex(f, 1, tds), tr)))
        return { Locate_type::EDGE, f, 2, {} };        // strictly between
    }

    // beyond an end of the line: the infinite edge (inf, u) such that p is past u
    for(F f : faces(tds)) {
      if(!is_infinite(f, tr)) continue;
      const int k = index(f, inf, tds);
      const auto u = vertex(f, 1 - k, tds);
      const auto w = mirror_vertex(f, k, tds);
      if(compare_xy(tr, point(w, tr), point(u, tr)) == compare_xy(tr, point(u, tr), p))
        return { Locate_type::OUTSIDE_CONVEX_HULL, f, 2, {} };
    }
    CGAL_assertion(false);
    return { Locate_type::OUTSIDE_AFFINE_HULL, F(), -1, {} };
  }
};

// ---------------------------------------------------------------------------
// The triangulation
// ---------------------------------------------------------------------------

/*!
\ingroup PkgIndexedTriangulation2Classes

A two-dimensional triangulation, stored in an index-based triangulation data
structure. The class only holds state: the data structure, the geometric
traits, the space, the variant, and the vertex property map `"v:point"`.
Every algorithm is a free function (see \ref PkgIndexedTriangulation2Functions).

The two policies are orthogonal:
- the **space** (`Plane_space`, `Flat_torus_space`) is everything that
  depends on the domain: infinite elements, frames, point location at the
  boundary, topology;
- the **variant** (`Basic_triangulation_variant`, `Delaunay_triangulation_variant`,
  `Regular_triangulation_variant`, `Constrained_triangulation_variant`,
  `Constrained_Delaunay_triangulation_variant`, `Constraint_hierarchy`) is
  everything that depends on the kind of triangulation: the type of the
  points, which edges are flipped after an insertion, hidden vertices,
  constrained edges.

The class is a model of the graph concepts of the \ref PkgBGL "CGAL BGL package"
(`FaceListGraph`, `HalfedgeListGraph`, `EdgeListGraph`, `VertexListGraph`,
`IncidenceGraph`, `AdjacencyGraph`), with a specialization of
`boost::graph_traits`: the graph is the finite part of the triangulation, see
\ref PkgIndexedTriangulation2Graph.

\tparam GT the geometric traits; the requirements depend on the variant and
        the space, see `IndexedTriangulationTraits_2`.
\tparam TDS the triangulation data structure, by default `Indexed_triangulation_data_structure_2`.
\tparam Variant a model of `TriangulationVariant_2`.
\tparam Space a model of `TriangulationSpace_2`.

\sa `Indexed_Delaunay_triangulation_2`
\sa `Indexed_regular_triangulation_2`
\sa `Indexed_constrained_Delaunay_triangulation_2`
\sa `Indexed_constrained_Delaunay_triangulation_plus_2`
\sa `Indexed_periodic_Delaunay_triangulation_2`
*/
template <class GT,
          class TDS = Indexed_triangulation_data_structure_2,
          class Variant = Basic_triangulation_variant,
          class Space = Plane_space>
class Indexed_triangulation_2
{
  using Self = Indexed_triangulation_2;

public:
  /// \name Types
  /// @{

  /// The geometric traits.
  using Geom_traits = GT;
  /// The triangulation data structure.
  using Triangulation_data_structure = TDS;
  /// The variant.
  using Variant_type = Variant;
  /// The space.
  using Space_type = Space;
  /// The type of the points stored at the vertices: `GT::Point_2`, or `GT::Weighted_point_2` for regular triangulations.
  using Point = typename Variant::template Point<GT>;
  /// The frame offsets of the space.
  using Offset = typename Space::Offset;

  /// Vertex descriptor, an index.
  using vertex_descriptor = typename boost::graph_traits<TDS>::vertex_descriptor;
  /// Face descriptor, an index.
  using face_descriptor   = typename boost::graph_traits<TDS>::face_descriptor;
  /// Halfedge descriptor, see `Indexed_triangulation_data_structure_2::Halfedge_index`.
  using halfedge_descriptor = typename boost::graph_traits<TDS>::halfedge_descriptor;
  /// Edge descriptor, see `Indexed_triangulation_data_structure_2::Edge_index`.
  using edge_descriptor     = typename boost::graph_traits<TDS>::edge_descriptor;
  /// Size type.
  using size_type         = typename boost::graph_traits<TDS>::vertices_size_type;

  /// The vertex property map of the points.
  using Point_map = typename TDS::template Property_map<vertex_descriptor, Point>;

  /// \cond SKIP_IN_MANUAL
  // The iterators of the data structure, and the ones of the graph view
  // (boost::graph_traits<Indexed_triangulation_2>::vertex_iterator, face_iterator).
  using All_vertices_iterator = typename boost::graph_traits<TDS>::vertex_iterator;
  /// Iterator over all faces, the infinite ones included.
  using All_faces_iterator    = typename boost::graph_traits<TDS>::face_iterator;
  /// Iterator over the finite vertices that are not hidden. In the plane,
  /// the finite vertices are all vertices but the first one, so without
  /// hidden vertices this is the same type as `All_vertices_iterator`, with
  /// no test per step.
  using Finite_vertices_iterator =
    std::conditional_t<Variant::has_hidden_vertices,
                       boost::filter_iterator<ITR_internal::Is_visible_vertex<Self>, All_vertices_iterator>,
                       All_vertices_iterator>;
  /// Iterator over the finite faces.
  using Finite_faces_iterator = boost::filter_iterator<ITR_internal::Is_finite_face<Self>, All_faces_iterator>;
  /// \endcond
  /// @}

  /// \name Creation
  /// @{

  /// Creates an empty triangulation.
  explicit Indexed_triangulation_2(const GT& gt = GT(), const Space& space = Space(),
                                   const Variant& variant = Variant())
    : gt_(gt), space_(space), variant_(variant)
  {
    vpm_ = tds_.template add_property_map<vertex_descriptor, Point>("v:point").first;
    tds_.cache_vertex_property(vpm_);
    space_.initialize(*this);
    variant_.initialize(*this);
  }

  /// Copy constructor. User property maps are copied with the data
  /// structure; property maps obtained from `other` refer to `other`.
  Indexed_triangulation_2(const Self& other)
    : tds_(other.tds_), gt_(other.gt_), space_(other.space_), variant_(other.variant_)
  {
    vpm_ = *tds_.template property_map<vertex_descriptor, Point>("v:point");
    tds_.cache_vertex_property(vpm_);
    space_.attach(*this);
    variant_.attach(*this);
  }

  /// Move constructor. Property maps obtained from `other` stay valid and
  /// refer to `*this`; `other` is left as an empty triangulation.
  Indexed_triangulation_2(Self&& other)
    : Indexed_triangulation_2(other.gt_, other.space_)
  { swap(other); }

  /// Assignment.
  Self& operator=(Self other) { swap(other); return *this; }

  /// Swaps two triangulations. Property maps follow their data structure.
  void swap(Self& other)
  {
    using std::swap;
    tds_.swap(other.tds_);
    swap(gt_, other.gt_);
    swap(space_, other.space_);
    swap(variant_, other.variant_);
    swap(vpm_, other.vpm_);
  }

  /// \cond SKIP_IN_MANUAL
  friend void swap(Self& a, Self& b) { a.swap(b); }
  /// \endcond

  /// Removes all points; user property maps are kept.
  void clear()
  {
    tds_.clear();
    space_.initialize(*this);
    variant_.initialize(*this);
  }
  /// @}

  /// \name Access
  /// @{

  /// The data structure. Modifying it directly does not maintain the
  /// geometric invariants of the triangulation.
  TDS& tds() { return tds_; }
  /// The data structure.
  const TDS& tds() const { return tds_; }
  /// The geometric traits.
  const GT& geom_traits() const { return gt_; }
  /// The property map of the points.
  Point_map point_map() const { return vpm_; }
  /// The space.
  const Space& space() const { return space_; }
  /// The variant.
  const Variant& variant() const { return variant_; }
  /// The variant.
  Variant& variant() { return variant_; }

  /// The infinite vertex, the vertex of index 0. Only for spaces with an
  /// infinite vertex. Never remove it through \link CGAL::Indexed_triangulation_2::tds() `tds()`\endlink.
  template <class S = Space, std::enable_if_t<S::has_infinite_vertex, int> = 0>
  static vertex_descriptor infinite_vertex() { return vertex_descriptor(0); }

  /// The null vertex.
  static vertex_descriptor null_vertex() { return boost::graph_traits<TDS>::null_vertex(); }
  /// The null face.
  static face_descriptor null_face() { return boost::graph_traits<TDS>::null_face(); }
  /// @}

private:
  TDS tds_;
  GT gt_;
  Space space_;
  Variant variant_;
  Point_map vpm_;
};

/*!
\ingroup PkgIndexedTriangulation2Classes
The Delaunay triangulation of points in the plane.
*/
template <class GT, class TDS = Indexed_triangulation_data_structure_2>
using Indexed_Delaunay_triangulation_2 =
  Indexed_triangulation_2<GT, TDS, Delaunay_triangulation_variant, Plane_space>;

} // namespace CGAL

/// \cond SKIP_IN_MANUAL
namespace boost {

// The graph view of a triangulation: its finite part. Halfedges in infinite
// faces whose two vertices are finite are border halfedges.
template <class GT, class TDS, class Variant, class Space>
struct graph_traits<CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>>
{
private:
  using G = CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>;
  using TDS_traits = graph_traits<TDS>;
  struct ITR_2_traversal_category : public virtual bidirectional_graph_tag,
                                    public virtual vertex_list_graph_tag,
                                    public virtual edge_list_graph_tag,
                                    public virtual adjacency_graph_tag {};
public:
  using vertex_descriptor      = typename TDS_traits::vertex_descriptor;
  using halfedge_descriptor    = typename TDS_traits::halfedge_descriptor;
  using edge_descriptor        = typename TDS_traits::edge_descriptor;
  using face_descriptor        = typename TDS_traits::face_descriptor;

  using directed_category      = undirected_tag;
  using edge_parallel_category = disallow_parallel_edge_tag;
  using traversal_category     = ITR_2_traversal_category;

  using vertex_iterator        = typename G::Finite_vertices_iterator;
  using halfedge_iterator      = boost::filter_iterator<CGAL::ITR_internal::Is_finite_edge<G>,
                                                        typename TDS_traits::halfedge_iterator>;
  using edge_iterator          = boost::filter_iterator<CGAL::ITR_internal::Is_finite_edge<G>,
                                                        typename TDS_traits::edge_iterator>;
  using face_iterator          = typename G::Finite_faces_iterator;
  using out_edge_iterator      = CGAL::Out_edge_iterator<G>;
  using in_edge_iterator       = CGAL::In_edge_iterator<G>;
  using adjacency_iterator     = CGAL::Vertex_around_target_iterator<G>;

  using vertices_size_type     = typename G::size_type;
  using halfedges_size_type    = typename G::size_type;
  using edges_size_type        = typename G::size_type;
  using faces_size_type        = typename G::size_type;
  using degree_size_type       = typename G::size_type;

  static vertex_descriptor   null_vertex()   { return vertex_descriptor(); }
  static halfedge_descriptor null_halfedge() { return halfedge_descriptor(); }
  static face_descriptor     null_face()     { return face_descriptor(); }
};

template <class GT, class TDS, class Variant, class Space>
struct graph_traits<const CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>>
  : graph_traits<CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>> {};

template <class GT, class TDS, class Variant, class Space>
struct property_map<CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>, CGAL::vertex_point_t>
{
  using type       = typename CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>::Point_map;
  using const_type = type;
};

template <class GT, class TDS, class Variant, class Space>
struct property_map<const CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>, CGAL::vertex_point_t>
  : property_map<CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>, CGAL::vertex_point_t> {};

// the index maps are the ones of the data structure
template <class GT, class TDS, class Variant, class Space, class Tag>
struct property_map<CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>, Tag,
                    std::enable_if_t<CGAL::ITDS_2_internal::Is_index_tag<Tag>::value>>
  : property_map<TDS, Tag> {};

template <class GT, class TDS, class Variant, class Space, class Tag>
struct property_map<const CGAL::Indexed_triangulation_2<GT, TDS, Variant, Space>, Tag,
                    std::enable_if_t<CGAL::ITDS_2_internal::Is_index_tag<Tag>::value>>
  : property_map<TDS, Tag> {};

} // namespace boost

namespace CGAL {

template <class GT, class TDS, class Variant, class Space>
struct graph_has_property<Indexed_triangulation_2<GT, TDS, Variant, Space>, vertex_point_t> : Tag_true {};
template <class GT, class TDS, class Variant, class Space>
struct graph_has_property<Indexed_triangulation_2<GT, TDS, Variant, Space>, boost::vertex_index_t> : Tag_true {};
template <class GT, class TDS, class Variant, class Space>
struct graph_has_property<Indexed_triangulation_2<GT, TDS, Variant, Space>, boost::halfedge_index_t> : Tag_true {};
template <class GT, class TDS, class Variant, class Space>
struct graph_has_property<Indexed_triangulation_2<GT, TDS, Variant, Space>, boost::edge_index_t> : Tag_true {};
template <class GT, class TDS, class Variant, class Space>
struct graph_has_property<Indexed_triangulation_2<GT, TDS, Variant, Space>, boost::face_index_t> : Tag_true {};

/// \endcond

// ---------------------------------------------------------------------------
// Free functions
// ---------------------------------------------------------------------------

/// \cond SKIP_IN_MANUAL
/// \endcond

/// \addtogroup PkgIndexedTriangulation2Combinatorics
/// Read-only access to the faces of the data structure, the infinite ones
/// included, forwarded to the data structure. The mutating functions are
/// deliberately not forwarded: modifying the combinatorics must be written
/// \link PkgIndexedTriangulation2TDSOperations `flip(f, i, tr.tds())`\endlink, which makes visible that the geometric invariants
/// are not maintained. The graph view of the triangulation is in
/// \ref PkgIndexedTriangulation2Graph.
/// @{

/// The dimension of the triangulation.
template <class Tr> int  dimension(const Tr& tr)    { return dimension(tr.tds()); }
/// A face incident to `v`.
template <class Tr> auto face(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)             { return face(v, tr.tds()); }
/// The vertex `i` of `f`.
template <class Tr> auto vertex(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr)    { return vertex(f, i, tr.tds()); }
/// The neighbor of `f` opposite to its vertex `i`.
template <class Tr> auto neighbor(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr)  { return neighbor(f, i, tr.tds()); }
/// The index of `v` in `f`.
template <class Tr> int  index(typename boost::graph_traits<Tr>::face_descriptor f, typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr) { return index(f, v, tr.tds()); }
/// The index of the neighbor `n` of `f`.
template <class Tr> int  index(typename boost::graph_traits<Tr>::face_descriptor f, typename boost::graph_traits<Tr>::face_descriptor n, const Tr& tr) { return index(f, n, tr.tds()); }
/// Whether `v` is a vertex of `f`.
template <class Tr> bool has_vertex(typename boost::graph_traits<Tr>::face_descriptor f, typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr) { return has_vertex(f, v, tr.tds()); }
/// The index of `f` in \link PkgIndexedTriangulation2Combinatorics `neighbor(f, i, tr)`\endlink.
template <class Tr> int  mirror_index(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr)  { return mirror_index(f, i, tr.tds()); }
/// The vertex of \link PkgIndexedTriangulation2Combinatorics `neighbor(f, i, tr)`\endlink opposite to `f`.
template <class Tr> auto mirror_vertex(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr) { return mirror_vertex(f, i, tr.tds()); }
/// @}

/// \addtogroup PkgIndexedTriangulation2Access
/// @{

/// Whether `v` is the infinite vertex. Always `false` in spaces without infinite vertex.
template <class Tr> bool is_infinite(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{ return tr.space().is_infinite_vertex(v, tr); }

/// Whether `f` is incident to the infinite vertex.
template <class Tr> bool is_infinite(typename boost::graph_traits<Tr>::face_descriptor f, const Tr& tr)
{ return tr.space().is_infinite_face(f, tr); }

/// Whether the edge `(f, i)` is incident to the infinite vertex.
template <class Tr> bool is_infinite(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr)
{
  if(dimension(tr) == 1) return is_infinite(f, tr);
  return is_infinite(vertex(f, ccw(i), tr), tr) || is_infinite(vertex(f, cw(i), tr), tr);
}

/// Whether `v` is a hidden vertex (regular triangulations).
template <class Tr> bool is_hidden(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{ return tr.variant().is_hidden(v, tr); }

/// Whether the edge `(f, i)` is constrained (constrained variants).
template <class Tr> bool is_constrained(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr)
{ return tr.variant().is_constrained(f, i, tr); }

/// Whether the edge `e` is constrained (constrained variants).
template <class Tr> bool is_constrained(typename boost::graph_traits<Tr>::edge_descriptor e, const Tr& tr)
{ return tr.variant().is_constrained(e.halfedge().face(), e.halfedge().index(), tr); }

/// The point stored at `v` (in the original domain for periodic spaces).
/// \pre `!is_infinite(v, tr)`
template <class Tr> decltype(auto) point(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{
  CGAL_precondition(!is_infinite(v, tr));
  // the cached base address of the points: get(tr.point_map(), v), without the indirections
  return static_cast<const typename Tr::Point*>(tr.tds().cached_vertex_data())[std::size_t(v)];
}

/// The point of the vertex `i` of `f`, in the frame of `f`. Geometric code
/// uses this function rather than `point(vertex(f, i, tr), tr)`: the two
/// differ in periodic spaces.
template <class Tr> decltype(auto) point(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr)
{ return tr.space().point_in_face(f, i, tr); }

/// The point of \link PkgIndexedTriangulation2Combinatorics `mirror_vertex(f, i, tr)`\endlink, in the frame of `f`.
template <class Tr> decltype(auto) point_across(typename boost::graph_traits<Tr>::face_descriptor f, int i, const Tr& tr)
{ return tr.space().point_across(f, i, tr); }

/// The number of finite vertices that are not hidden.
template <class Tr> std::size_t number_of_finite_vertices(const Tr& tr)
{ return tr.space().count_finite_vertices(tr); }

/// The number of finite faces: 0 unless `dimension(tr) == 2`.
template <class Tr> std::size_t number_of_finite_faces(const Tr& tr)
{ return tr.space().count_finite_faces(tr); }
/// @}

/// \addtogroup PkgIndexedTriangulation2Graph
/// The triangulation as a graph of the \ref PkgBGL "CGAL BGL package", as for
/// `Triangulation_2` and its derived classes: the graph is the finite part of
/// the triangulation. Its vertices are the finite vertices which are not
/// hidden, its faces the finite faces, its edges the edges whose two vertices
/// are finite. In the plane the graph has a border: a halfedge of an infinite
/// face whose two vertices are finite is a border halfedge, whose face is the
/// null face. A periodic triangulation is a closed surface.
///
/// The halfedge and edge descriptors are the ones of the data structure, so
/// that `h.face()` and `h.index()` give the face of the data structure (maybe
/// infinite) and the index in it, for the face-based functions.
///
/// In dimension 1 the graph has vertices and edges, and no face and no
/// halfedge; only \link PkgIndexedTriangulation2Graph `vertices()`\endlink, \link PkgIndexedTriangulation2Graph `edges()`\endlink, \link PkgIndexedTriangulation2Graph `source()`\endlink and \link PkgIndexedTriangulation2Graph `target()`\endlink of an
/// edge are defined. The functions on halfedges require dimension 2.
///
/// The functions below are the ones a model of the graph concepts provides;
/// circulation around a vertex or a face and the other higher-level functions
/// come from the BGL package, written once for all models.
/// @{

/// The vertices of the graph: the finite vertices which are not hidden. In
/// the plane, the infinite vertex is the vertex of index 0, so without hidden
/// vertices this is the vertex range of the data structure without its first
/// element, and no iteration step tests for the infinite vertex.
template <class Tr>
Iterator_range<typename boost::graph_traits<Tr>::vertex_iterator> vertices(const Tr& tr)
{
  const auto r = tr.space().finite_vertex_range(tr);
  if constexpr(Tr::Variant_type::has_hidden_vertices) {
    const ITR_internal::Is_visible_vertex<Tr> pred{ &tr };
    return make_range(boost::make_filter_iterator(pred, r.begin(), r.end()),
                      boost::make_filter_iterator(pred, r.end(), r.end()));
  } else {
    return r;
  }
}

/// The faces of the graph: the finite faces; empty unless `dimension(tr) == 2`.
/// The faces of the data structure, the infinite ones included, are \link PkgIndexedTriangulation2TDSFunctions `faces(tr.tds())`\endlink.
template <class Tr>
Iterator_range<typename boost::graph_traits<Tr>::face_iterator> faces(const Tr& tr)
{
  const auto all = faces(tr.tds());
  const ITR_internal::Is_finite_face<Tr> pred{ &tr };
  const auto end = boost::make_filter_iterator(pred, all.end(), all.end());
  if(dimension(tr) != 2) return make_range(end, end);
  return make_range(boost::make_filter_iterator(pred, all.begin(), all.end()), end);
}

/// The halfedges of the graph, the border ones included; empty unless `dimension(tr) == 2`.
template <class Tr>
Iterator_range<typename boost::graph_traits<Tr>::halfedge_iterator> halfedges(const Tr& tr)
{
  const auto all = halfedges(tr.tds());
  const ITR_internal::Is_finite_edge<Tr> pred{ &tr };
  return make_range(boost::make_filter_iterator(pred, all.begin(), all.end()),
                    boost::make_filter_iterator(pred, all.end(), all.end()));
}

/// The edges of the graph, each one once.
template <class Tr>
Iterator_range<typename boost::graph_traits<Tr>::edge_iterator> edges(const Tr& tr)
{
  const auto all = edges(tr.tds());
  const ITR_internal::Is_finite_edge<Tr> pred{ &tr };
  return make_range(boost::make_filter_iterator(pred, all.begin(), all.end()),
                    boost::make_filter_iterator(pred, all.end(), all.end()));
}

/// An upper bound of the vertex indices, as required by the BGL: the one of
/// the data structure, whose vertices include the infinite vertex, the hidden
/// vertices and the removed ones. The number of vertices of the graph is
/// \link PkgIndexedTriangulation2Access `number_of_finite_vertices(tr)`\endlink.
template <class Tr> typename Tr::size_type num_vertices(const Tr& tr) { return num_vertices(tr.tds()); }

/// An upper bound of the face indices: the one of the data structure. The
/// number of faces of the graph is \link PkgIndexedTriangulation2Access `number_of_finite_faces(tr)`\endlink in dimension 2.
template <class Tr> typename Tr::size_type num_faces(const Tr& tr) { return num_faces(tr.tds()); }

/// An upper bound of the edge indices: the one of the data structure.
template <class Tr> typename Tr::size_type num_edges(const Tr& tr) { return num_edges(tr.tds()); }

/// An upper bound of the halfedge indices: the one of the data structure.
template <class Tr> typename Tr::size_type num_halfedges(const Tr& tr) { return num_halfedges(tr.tds()); }

/// The source of `h`.
template <class Tr> typename boost::graph_traits<Tr>::vertex_descriptor source(typename boost::graph_traits<Tr>::halfedge_descriptor h, const Tr& tr) { return source(h, tr.tds()); }
/// The target of `h`.
template <class Tr> typename boost::graph_traits<Tr>::vertex_descriptor target(typename boost::graph_traits<Tr>::halfedge_descriptor h, const Tr& tr) { return target(h, tr.tds()); }
/// The source of `e`: the source of \link PkgIndexedTriangulation2Graph `halfedge(e, tr)`\endlink.
template <class Tr> typename boost::graph_traits<Tr>::vertex_descriptor source(typename boost::graph_traits<Tr>::edge_descriptor e, const Tr& tr) { return source(e, tr.tds()); }
/// The target of `e`: the target of \link PkgIndexedTriangulation2Graph `halfedge(e, tr)`\endlink.
template <class Tr> typename boost::graph_traits<Tr>::vertex_descriptor target(typename boost::graph_traits<Tr>::edge_descriptor e, const Tr& tr) { return target(e, tr.tds()); }

/// The opposite halfedge.
/// \pre `dimension(tr) == 2`
template <class Tr> typename boost::graph_traits<Tr>::halfedge_descriptor opposite(typename boost::graph_traits<Tr>::halfedge_descriptor h, const Tr& tr) { return opposite(h, tr.tds()); }

/// The next halfedge, along the face of `h`, or along the border for a border halfedge.
/// \pre `dimension(tr) == 2`
template <class Tr> typename boost::graph_traits<Tr>::halfedge_descriptor next(typename boost::graph_traits<Tr>::halfedge_descriptor h, const Tr& tr)
{
  const auto& tds = tr.tds();
  const auto f = h.face();
  if(!is_infinite(f, tr)) return next(h, tds);
  // a border halfedge from a to b: the next one is in the infinite face
  // opposite to a, across the edge from b to the infinite vertex
  CGAL_precondition(is_infinite(vertex(f, h.index(), tds), tr));
  const auto g = neighbor(f, ccw(h.index()), tds);
  return typename boost::graph_traits<Tr>::halfedge_descriptor(g, index(g, vertex(f, h.index(), tds), tds));
}

/// The previous halfedge, along the face of `h`, or along the border for a border halfedge.
/// \pre `dimension(tr) == 2`
template <class Tr> typename boost::graph_traits<Tr>::halfedge_descriptor prev(typename boost::graph_traits<Tr>::halfedge_descriptor h, const Tr& tr)
{
  const auto& tds = tr.tds();
  const auto f = h.face();
  if(!is_infinite(f, tr)) return prev(h, tds);
  CGAL_precondition(is_infinite(vertex(f, h.index(), tds), tr));
  const auto g = neighbor(f, cw(h.index()), tds);
  return typename boost::graph_traits<Tr>::halfedge_descriptor(g, index(g, vertex(f, h.index(), tds), tds));
}

/// The edge of `h`, with `halfedge(edge(h, tr), tr) == h`.
template <class Tr> typename boost::graph_traits<Tr>::edge_descriptor edge(typename boost::graph_traits<Tr>::halfedge_descriptor h, const Tr& tr) { return edge(h, tr.tds()); }
/// The halfedge `e` was made from.
template <class Tr> typename boost::graph_traits<Tr>::halfedge_descriptor halfedge(typename boost::graph_traits<Tr>::edge_descriptor e, const Tr&) { return e.halfedge(); }

/// The face of `h`: `h.face()` if it is finite, the null face for a border halfedge.
template <class Tr> typename boost::graph_traits<Tr>::face_descriptor face(typename boost::graph_traits<Tr>::halfedge_descriptor h, const Tr& tr)
{ return is_infinite(h.face(), tr) ? typename boost::graph_traits<Tr>::face_descriptor() : h.face(); }

/// The halfedge `(f, 0)` of the finite face `f`.
/// \pre `!is_infinite(f, tr)`
template <class Tr> typename boost::graph_traits<Tr>::halfedge_descriptor halfedge(typename boost::graph_traits<Tr>::face_descriptor f, const Tr& tr)
{
  CGAL_precondition(!is_infinite(f, tr));
  CGAL_USE(tr);
  return typename boost::graph_traits<Tr>::halfedge_descriptor(f, 0);
}

/// A halfedge with target `v`, in a finite face.
/// \pre `dimension(tr) == 2`, and `v` is a vertex of the graph
template <class Tr> typename boost::graph_traits<Tr>::halfedge_descriptor halfedge(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{
  CGAL_precondition(dimension(tr) == 2 && !is_infinite(v, tr) && !is_hidden(v, tr));
  const auto& tds = tr.tds();
  auto f = face(v, tds);
  int i = index(f, v, tds);
  while(is_infinite(f, tr)) {
    f = neighbor(f, cw(i), tds);
    i = index(f, v, tds);
  }
  return typename boost::graph_traits<Tr>::halfedge_descriptor(f, ccw(i));
}

/// The number of halfedges of `f`: 3.
template <class Tr> typename Tr::size_type degree(typename boost::graph_traits<Tr>::face_descriptor, const Tr&) { return 3; }

/// The halfedge from `u` to `v`, and whether it exists.
/// \pre `dimension(tr) == 2`
template <class Tr> std::pair<typename boost::graph_traits<Tr>::halfedge_descriptor, bool> halfedge(typename boost::graph_traits<Tr>::vertex_descriptor u, typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{ return ITDS_2_internal::halfedge_between(u, v, tr); }

/// The edge between `u` and `v`, made from the halfedge from `u` to `v`, and whether it exists.
/// \pre `dimension(tr) == 2`
template <class Tr> std::pair<typename boost::graph_traits<Tr>::edge_descriptor, bool> edge(typename boost::graph_traits<Tr>::vertex_descriptor u, typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{
  const auto [h, found] = halfedge(u, v, tr);
  return { found ? edge(h, tr) : typename boost::graph_traits<Tr>::edge_descriptor(), found };
}

/// The number of edges of the graph incident to `v`.
/// \pre `dimension(tr) == 2`
template <class Tr> typename Tr::size_type degree(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{ return ITDS_2_internal::vertex_degree(v, tr); }
/// Same as \link PkgIndexedTriangulation2Graph `degree(v, tr)`\endlink.
template <class Tr> typename Tr::size_type out_degree(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr) { return degree(v, tr); }
/// Same as \link PkgIndexedTriangulation2Graph `degree(v, tr)`\endlink.
template <class Tr> typename Tr::size_type in_degree(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)  { return degree(v, tr); }

/// The edges incident to `v`, with `v` as source.
/// \pre `dimension(tr) == 2`
template <class Tr> Iterator_range<Out_edge_iterator<Tr>> out_edges(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{ return ITDS_2_internal::out_edges_of(v, tr); }

/// The edges incident to `v`, with `v` as target.
/// \pre `dimension(tr) == 2`
template <class Tr> Iterator_range<In_edge_iterator<Tr>> in_edges(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{ return ITDS_2_internal::in_edges_of(v, tr); }

/// The point property map, `tr.point_map()`.
template <class Tr> typename Tr::Point_map get(vertex_point_t, const Tr& tr) { return tr.point_map(); }

/// \cond SKIP_IN_MANUAL
template <class Tr> const typename Tr::Point& get(vertex_point_t, const Tr& tr, typename boost::graph_traits<Tr>::vertex_descriptor v) { return point(v, tr); }
/// \endcond

/// The index property maps, for the tags `boost::vertex_index`,
/// `boost::halfedge_index`, `boost::edge_index` and `boost::face_index`: the
/// ones of the data structure. The indices of the elements of the graph are
/// smaller than \link PkgIndexedTriangulation2Graph `num_vertices()`\endlink, \link PkgIndexedTriangulation2Graph `num_halfedges()`\endlink, \link PkgIndexedTriangulation2Graph `num_edges()`\endlink and
/// \link PkgIndexedTriangulation2Graph `num_faces()`\endlink; the infinite elements, the hidden vertices and the removed
/// elements leave gaps, as removed elements do in a `Surface_mesh`.
template <class Tag, class GT, class TDS, class Variant, class Space,
          std::enable_if_t<ITDS_2_internal::Is_index_tag<Tag>::value, int> = 0>
typename boost::property_map<TDS, Tag>::const_type get(Tag t, const Indexed_triangulation_2<GT, TDS, Variant, Space>& tr) { return get(t, tr.tds()); }

/// \cond SKIP_IN_MANUAL
template <class Tag, class GT, class TDS, class Variant, class Space,
          std::enable_if_t<ITDS_2_internal::Is_index_tag<Tag>::value, int> = 0>
std::uint32_t get(Tag t, const Indexed_triangulation_2<GT, TDS, Variant, Space>& tr, typename ITDS_2_internal::Index_tag_key<Tag, TDS>::type k)
{ return get(t, tr.tds(), k); }
/// \endcond
/// @}


/// \addtogroup PkgIndexedTriangulation2Location
/// @{

/*!
Locates `p`. In dimension 2 the location is a remembering stochastic walk
from `hint`, which terminates on any triangulation, Delaunay or not.
For weighted points, the location only uses the bare point.
*/
template <class Tr> Locate_result<typename boost::graph_traits<Tr>::face_descriptor, typename Tr::Offset>
locate(const typename Tr::Point& p, const Tr& tr, typename boost::graph_traits<Tr>::face_descriptor hint = {})
{ return tr.space().locate_point(p, tr, hint); }
/// @}

/// \addtogroup PkgIndexedTriangulation2Insertion
/// @{

/*!
Flips the edges opposite to `v`, or hides vertices, as the space and the
variant require, until the triangulation is valid for the variant again
(Lawson's algorithm). Called by \link PkgIndexedTriangulation2Insertion `insert()`\endlink; exposed for algorithms that
modify the data structure directly.
*/
template <class Tr> void restore_after_insertion(typename boost::graph_traits<Tr>::vertex_descriptor v, Tr& tr)
{
  using F = typename boost::graph_traits<Tr>::face_descriptor;
  auto& tds = tr.tds();
  auto vis = ITR_internal::make_visitor(tr);
  // inline storage: no allocation for the usual number of faces
  boost::container::small_vector<F, 64> stack, postponed;
  for(F f : faces_around_vertex(v, tds)) stack.push_back(f);
  bool progress = false;

  for(;;) {
    if(stack.empty()) {
      // the postponed edges may have become flippable
      if(postponed.empty() || !progress) break;
      stack.swap(postponed);
      progress = false;
    }
    const F f = stack.back();
    stack.pop_back();
    if(tds.is_removed(f) || !has_vertex(f, v, tds)) continue;
    const int i = index(f, v, tds);

    if(tr.space().must_flip(f, i, tr)) {
      const F n = neighbor(f, i, tds);
      flip(f, i, tds, vis);
      stack.push_back(f);
      stack.push_back(n);
      progress = true;
      continue;
    }
    if(!tr.space().can_flip(f, i, tr)) continue;

    const Repair_action act = tr.variant().repair_action(f, i, tr);
    switch(act) {
    case Repair_action::KEEP:
      break;
    case Repair_action::POSTPONE:
      postponed.push_back(f);
      break;
    case Repair_action::FLIP: {
      const F n = neighbor(f, i, tds);
      flip(f, i, tds, vis);
      stack.push_back(f);
      stack.push_back(n);
      progress = true;
      break;
    }
    case Repair_action::HIDE_CCW:
    case Repair_action::HIDE_CW:
      // hiding may change several faces around v: examine them all again
      tr.variant().hide_vertex(vertex(f, act == Repair_action::HIDE_CCW ? ccw(i) : cw(i), tds), tr, vis);
      for(F g : faces_around_vertex(v, tds)) stack.push_back(g);
      progress = true;
      break;
    }
  }
}

/// \cond SKIP_IN_MANUAL
namespace ITR_internal {

// Insertion of p at lr; `existing`, if not null, is an isolated vertex whose
// point is p, used instead of a new vertex (hidden vertices reinserted after
// a removal keep their index).
template <class GT, class TDS, class Variant, class Space>
typename boost::graph_traits<TDS>::vertex_descriptor
insert_at(const typename Indexed_triangulation_2<GT, TDS, Variant, Space>::Point& p,
          const Locate_result<typename boost::graph_traits<TDS>::face_descriptor, typename Space::Offset>& lr,
          Indexed_triangulation_2<GT, TDS, Variant, Space>& tr,
          typename boost::graph_traits<TDS>::vertex_descriptor existing)
{
  using V = typename boost::graph_traits<TDS>::vertex_descriptor;
  auto& tds = tr.tds();

  if(auto r = tr.variant().insert_special(p, lr, tr, existing)) {
    if(r->second) {
      tr.variant().after_insertion(r->first, tr);
      if(dimension(tds) == 2) restore_after_insertion(r->first, tr);
    }
    return r->first;
  }

  V v;
  switch(lr.type) {
  case Locate_type::VERTEX:
    CGAL_precondition(existing == V());
    return vertex(lr.face, lr.index, tds);
  case Locate_type::FACE: {
    auto vis = make_visitor(tr, lr.offset, &p);
    v = insert_in_face(lr.face, tds, vis, existing);
    break;
  }
  case Locate_type::EDGE: {
    const int i = lr.index;
    const auto a = (dimension(tds) == 1) ? vertex(lr.face, 0, tds) : vertex(lr.face, ccw(i), tds);
    const auto b = (dimension(tds) == 1) ? vertex(lr.face, 1, tds) : vertex(lr.face, cw(i), tds);
    auto vis = make_visitor(tr, lr.offset, &p);
    v = insert_in_edge(lr.face, i, tds, vis, existing);
    tr.variant().after_edge_split(a, b, v, tr);
    break;
  }
  default: {
    auto vis = make_visitor(tr, lr.offset, &p);
    v = tr.space().insert_outside(p, lr, tr, vis, existing);
    break;
  }
  }

  put(tr.point_map(), v, p);
  tr.variant().after_insertion(v, tr);
  if(dimension(tds) == 2)
    restore_after_insertion(v, tr);
  return v;
}

} // namespace ITR_internal
/// \endcond

/*!
Inserts `p` at the location `lr` computed by \link PkgIndexedTriangulation2Insertion `locate()`\endlink, and returns its
vertex: the existing vertex if `p` is already there, or a hidden vertex if
the variant hides `p`.
*/
// The two `insert(p, ...)` overloads deduce `Tr` from different arguments,
// so each one is tried with the other's argument as `Tr` (`Locate_result`,
// a face): their signatures use the nested types of `Tr`, whose absence
// discards the overload, and not `boost::graph_traits<Tr>`, whose
// instantiation would be an error.
template <class Tr> typename Tr::vertex_descriptor
insert(const typename Tr::Point& p,
       const Locate_result<typename Tr::face_descriptor, typename Tr::Offset>& lr, Tr& tr)
{ return ITR_internal::insert_at(p, lr, tr, typename Tr::vertex_descriptor()); }

/*!
Inserts `p` and returns its vertex: the existing vertex if `p` is already
there, or a hidden vertex if the variant hides `p`.
\param hint a face to start the point location from
*/
template <class Tr> typename Tr::vertex_descriptor
insert(const typename Tr::Point& p, Tr& tr, typename Tr::face_descriptor hint = {})
{ return insert(p, locate(p, tr, hint), tr); }

/*!
Inserts the points of the range `[first, last)` and returns the number of new
vertices (hidden ones included).

As for the triangulations of \ref PkgTriangulation2, the points are first
sorted with `CGAL::spatial_sort()`, unless the variant keeps the order of
insertion (`Variant::sort_range_insertion` is `false`, as for
`Basic_triangulation_variant`, whose triangulation depends on that order).
Each point is then located from the vertex of the previous one, so that the
walks are short. The sort uses `CGAL::Hilbert_sort_guarded_middle_policy` if the
traits provide `Compute_x_2` and `Compute_y_2`, and `CGAL::Hilbert_sort_median_policy`
otherwise. Memory for the new vertices and faces is reserved first,
when the number of points is known (forward iterators). The points are sorted on their bare points, the weighted
points of a regular triangulation included.

\tparam InputIterator an input iterator with value type `Tr::Point`
*/
template <class InputIterator, class Tr>
std::size_t insert(InputIterator first, InputIterator last, Tr& tr)
{
  using Point = typename Tr::Point;
  using GT = typename Tr::Geom_traits;
  const std::size_t n = tr.tds().number_of_vertices();

  // room for n more vertices: each one adds at most two faces
  auto reserve = [&tr](std::size_t n) {
    auto& tds = tr.tds();
    using S = typename Tr::size_type;
    tds.reserve(S(tds.number_of_vertices() + n + 1), S(tds.number_of_faces() + 2 * n + 2));
  };
  auto insert_all = [&tr](auto begin, auto end) {
    typename boost::graph_traits<Tr>::face_descriptor hint;
    for(; begin != end; ++begin) {
      const auto v = insert(*begin, tr, hint);
      const auto f = face(v, tr);
      if(f != Tr::null_face()) hint = f;
    }
  };

  if constexpr(Tr::Variant_type::sort_range_insertion) {
    std::vector<Point> points(first, last);
    if constexpr(std::is_same_v<Point, typename GT::Point_2>) {
      spatial_sort(points.begin(), points.end(), tr.geom_traits(), CGAL::internal::Fast_hilbert_sort_policy_2<GT>());
    } else {
      // weighted points: sorted on their bare points
      using Construct_point = typename GT::Construct_point_2;
      using Bare = std::decay_t<decltype(std::declval<const Construct_point&>()(std::declval<const Point&>()))>;
      using Pmap = boost::function_property_map<Construct_point, Point, Bare>;
      using Sort_traits = Spatial_sort_traits_adapter_2<GT, Pmap>;
      spatial_sort(points.begin(), points.end(),
                   Sort_traits(Pmap(tr.geom_traits().construct_point_2_object()), tr.geom_traits()),
                   CGAL::internal::Fast_hilbert_sort_policy_2<GT>());
    }
    reserve(points.size());
    insert_all(points.cbegin(), points.cend());
  } else {
    using Category = typename std::iterator_traits<InputIterator>::iterator_category;
    if constexpr(std::is_base_of_v<std::forward_iterator_tag, Category>)
      reserve(std::size_t(std::distance(first, last)));
    insert_all(first, last);
  }
  return std::size_t(tr.tds().number_of_vertices()) - n;
}
/// @}

/// \cond SKIP_IN_MANUAL
namespace ITR_internal {

// vertices[i] and faces[i] get index i; then the variant updates its indices
template <class Tr>
void renumber(const std::vector<typename boost::graph_traits<Tr>::vertex_descriptor>& vertices,
              const std::vector<typename boost::graph_traits<Tr>::face_descriptor>& faces, Tr& tr)
{
  using V = typename boost::graph_traits<Tr>::vertex_descriptor;
  using F = typename boost::graph_traits<Tr>::face_descriptor;
  auto& tds = tr.tds();
  std::vector<V> new_vertex(tds.template capacity<V>());
  std::vector<F> new_face(tds.template capacity<F>());
  for(std::size_t i = 0; i < vertices.size(); ++i) new_vertex[vertices[i]] = V(typename Tr::size_type(i));
  for(std::size_t i = 0; i < faces.size(); ++i) new_face[faces[i]] = F(typename Tr::size_type(i));
  tds.reorder(vertices, faces);
  tr.variant().after_reorder(new_vertex, new_face, tr);
}

} // namespace ITR_internal
/// \endcond

/// \addtogroup PkgIndexedTriangulation2Storage
/// @{

/*!
Renumbers the vertices and the faces so that elements close in the plane are
close in memory: the vertices are sorted with `CGAL::hilbert_sort()` on their
bare points, and the faces by the smallest new index of their finite
vertices. The removed elements are discarded, as by
\link CGAL::Indexed_triangulation_data_structure_2::collect_garbage() `collect_garbage()`\endlink.
The triangulation is the same, with the same points, the same faces (the
vertices of each face in the same order), and the same data of the variant
(hidden vertices, constrained edges, constraints); in the plane, the
infinite vertex keeps index 0.

The vertex and face descriptors obtained before the call are invalidated.
Property maps stay valid and their values move with their elements, but
values which are vertex or face descriptors are not updated.

It pays off on large triangulations which are traversed many times, after
insertions in an order which is not spatially sorted, or after many removals.
*/
template <class Tr>
void reorder(Tr& tr)
{
  using V = typename boost::graph_traits<Tr>::vertex_descriptor;
  using F = typename boost::graph_traits<Tr>::face_descriptor;
  using Point = typename Tr::Point;
  using GT = typename Tr::Geom_traits;
  using Point_2 = typename GT::Point_2;

  auto& tds = tr.tds();
  const std::size_t nv = tds.template capacity<V>();

  // 1. the vertices: the infinite vertex first, the others in Hilbert order
  std::vector<V> vertices;
  vertices.reserve(tds.number_of_vertices());
  std::vector<V> sorted;
  std::vector<Point_2> points;
  sorted.reserve(tds.number_of_vertices());
  points.reserve(tds.number_of_vertices());
  for(V v : tds.vertices()) {
    if constexpr(Tr::Space_type::has_infinite_vertex) {
      if(v == tr.infinite_vertex()) { vertices.push_back(v); continue; }
    }
    sorted.push_back(v);
    const Point p = get(tr.point_map(), v);
    if constexpr(std::is_same_v<Point, Point_2>) points.push_back(p);
    else points.push_back(tr.geom_traits().construct_point_2_object()(p));
  }
  std::vector<std::size_t> order(sorted.size());
  for(std::size_t i = 0; i < order.size(); ++i) order[i] = i;
  using Pmap = typename Pointer_property_map<Point_2>::type;
  hilbert_sort(order.begin(), order.end(),
               Spatial_sort_traits_adapter_2<GT, Pmap>(make_property_map(points), tr.geom_traits()));
  for(std::size_t i : order) vertices.push_back(sorted[i]);

  std::vector<V> new_vertex(nv);
  for(std::size_t i = 0; i < vertices.size(); ++i) new_vertex[vertices[i]] = V(typename Tr::size_type(i));

  // 2. the faces, by the smallest new index of their finite vertices
  constexpr std::size_t none = (std::numeric_limits<std::size_t>::max)();
  std::vector<std::pair<std::size_t, F>> keyed;
  keyed.reserve(tds.number_of_faces());
  for(F f : tds.faces()) {
    std::size_t key = none;
    for(int i = 0; i < 3; ++i) {
      const V v = tds.vertex(f, i);
      if(v == V() || is_infinite(v, tr)) continue;
      key = (std::min)(key, std::size_t(new_vertex[v]));
    }
    keyed.emplace_back(key, f);
  }
  std::sort(keyed.begin(), keyed.end());   // ties broken by the old index
  std::vector<F> faces;
  faces.reserve(keyed.size());
  for(const auto& kf : keyed) faces.push_back(kf.second);

  ITR_internal::renumber(vertices, faces, tr);
}

/*!
Compacts the arrays of the data structure, as
\link CGAL::Indexed_triangulation_data_structure_2::collect_garbage() `tr.tds().collect_garbage()`\endlink, keeping the relative
order of the elements, and updates the indices held by the variant (the
lists of hidden vertices, the vertices of the constraints), which the data
structure alone cannot do. In the plane, the infinite vertex keeps index 0.

The vertex and face descriptors obtained before the call are invalidated.
Property maps stay valid and their values move with their elements, but
values which are vertex or face descriptors are not updated.
*/
template <class Tr>
void collect_garbage(Tr& tr)
{
  using V = typename boost::graph_traits<Tr>::vertex_descriptor;
  using F = typename boost::graph_traits<Tr>::face_descriptor;
  const auto& tds = tr.tds();
  if(!tds.has_garbage()) return;
  ITR_internal::renumber(std::vector<V>(tds.vertices().begin(), tds.vertices().end()),
                         std::vector<F>(tds.faces().begin(), tds.faces().end()), tr);
}
/// @}

/// \cond SKIP_IN_MANUAL
namespace ITR_internal {

// Whether removing the finite vertex v of a 2-dimensional triangulation of
// the plane leaves collinear points (every finite face is incident to v, and
// the finite vertices of its link are collinear).
template <class Tr>
bool removal_lowers_dimension(typename boost::graph_traits<Tr>::vertex_descriptor v, const Tr& tr)
{
  const auto& tds = tr.tds();
  std::size_t around = 0;
  bool hull = false;
  std::vector<typename boost::graph_traits<Tr>::vertex_descriptor> link;
  for(auto f : faces_around_vertex(v, tds)) {
    if(is_infinite(f, tr)) hull = true; else ++around;
  }
  if(!hull || around != tr.space().count_finite_faces(tr)) return false;
  for(auto w : vertices_around_vertex(v, tds)) if(!is_infinite(w, tr)) link.push_back(w);
  for(std::size_t i = 2; i < link.size(); ++i)
    if(orientation(tr, point(link[0], tr), point(link[1], tr), point(link[i], tr)) != COLLINEAR) return false;
  return true;
}

// Rebuilds the data structure in dimension < 2 on the finite vertices which
// are not isolated, v excepted; v is removed. Vertex indices are kept.
template <class Tr>
void rebuild_low_dimension(typename boost::graph_traits<Tr>::vertex_descriptor v, Tr& tr)
{
  using V = typename boost::graph_traits<Tr>::vertex_descriptor;
  using F = typename boost::graph_traits<Tr>::face_descriptor;
  auto& tds = tr.tds();
  const V inf = Tr::infinite_vertex();
  auto state = tr.variant().extract_for_rebuild(tr);

  std::vector<V> rest;
  for(V u : vertices(tds))
    if(u != v && u != inf && face(u, tds) != F()) rest.push_back(u);
  const std::vector<F> old(faces(tds).begin(), faces(tds).end());
  for(F f : old) tds.remove_face(f);
  for(V u : rest) tds.set_face(u, F());
  tds.set_face(v, F());
  tds.remove_vertex(v);

  if(rest.empty()) {
    const F f = tds.add_face(inf);
    tds.set_face(inf, f);
    tds.set_dimension(-1);
  } else if(rest.size() == 1) {
    const F f0 = tds.add_face(inf), f1 = tds.add_face(rest[0]);
    set_adjacency(f0, 0, f1, 0, tds);
    tds.set_face(inf, f0);
    tds.set_face(rest[0], f1);
    tds.set_dimension(0);
  } else {
    // the cycle inf, x0, ..., xn-1, inf, with consistent orientation:
    // edge (p, q) has neighbor 0 (opposite p) the next edge, neighbor 1 the previous one
    std::sort(rest.begin(), rest.end(), [&](V a, V b) {
      return compare_xy(tr, point(a, tr), point(b, tr)) == SMALLER; });
    std::vector<V> cycle{ inf };
    cycle.insert(cycle.end(), rest.begin(), rest.end());
    const std::size_t n = cycle.size();
    std::vector<F> e(n);
    for(std::size_t k = 0; k < n; ++k) e[k] = tds.add_face(cycle[k], cycle[(k + 1) % n]);
    for(std::size_t k = 0; k < n; ++k) {
      tds.set_neighbor(e[k], 0, e[(k + 1) % n]);
      tds.set_neighbor(e[k], 1, e[(k + n - 1) % n]);
      tds.set_face(cycle[k], e[k]);
    }
    tds.set_dimension(1);
  }
  tr.variant().restore_after_rebuild(tr, state);
}

// Whether flipping (v, w), where p, w, q are consecutive counterclockwise
// around v, creates a valid face (p, w, q) once v is removed: a finite ear
// must be strictly counterclockwise and contain no other link vertex; an
// infinite one must have all the other link vertices strictly on its finite side.
template <class Tr>
bool is_valid_ear(const std::vector<typename boost::graph_traits<Tr>::vertex_descriptor>& link, std::size_t j, const Tr& tr)
{
  const std::size_t k = link.size();
  const auto p = link[(j + k - 1) % k], w = link[j], q = link[(j + 1) % k];
  auto others = [&](auto&& pred) {
    for(std::size_t m = 0; m < k; ++m) {
      const auto x = link[m];
      if(x == p || x == w || x == q || is_infinite(x, tr)) continue;
      if(!pred(point(x, tr))) return false;
    }
    return true;
  };
  // (a, b) becomes a convex hull edge: the other vertices are on its finite
  // side, or on its line but not between a and b
  auto right_of = [&](auto a, auto b) {
    const auto& pa = point(a, tr);
    const auto& pb = point(b, tr);
    return others([&](const auto& x) {
      const Orientation o = orientation(tr, pa, pb, x);
      return o == RIGHT_TURN ||
             (o == COLLINEAR && compare_xy(tr, pa, x) != compare_xy(tr, x, pb)); });
  };
  if(is_infinite(w, tr)) return right_of(q, p);
  if(is_infinite(p, tr)) return right_of(w, q);
  if(is_infinite(q, tr)) return right_of(p, w);
  const auto& pp = point(p, tr); const auto& pw = point(w, tr); const auto& pq = point(q, tr);
  if(orientation(tr, pp, pw, pq) != LEFT_TURN) return false;
  return others([&](const auto& x) {
    return orientation(tr, pp, pw, x) == RIGHT_TURN || orientation(tr, pw, pq, x) == RIGHT_TURN ||
           orientation(tr, pq, pp, x) == RIGHT_TURN; });
}

// Removes v, of a 2-dimensional triangulation of the plane, by clipping the
// ears of its link: each ear is a flip of an edge of v, until v has degree 3,
// then the three faces are merged. The variant chooses among the valid ears
// (e.g. Delaunay ears); without a valid choice, any valid ear is taken.
// Appends the edges of the link and the new edges.
template <class Tr>
void remove_2(typename boost::graph_traits<Tr>::vertex_descriptor v, Tr& tr,
              std::vector<Vertex_pair<Tr>>& new_edges)
{
  using V = typename boost::graph_traits<Tr>::vertex_descriptor;
  auto& tds = tr.tds();
  auto vis = make_visitor(tr);

  // the edges of the link: their faces inside the hole change
  {
    const std::vector<V> link(vertices_around_vertex(v, tds).begin(), vertices_around_vertex(v, tds).end());
    for(std::size_t j = 0; j < link.size(); ++j) new_edges.push_back({ link[j], link[(j + 1) % link.size()] });
  }

  while(degree(v, tds) > 3) {
    const std::vector<V> link(vertices_around_vertex(v, tds).begin(), vertices_around_vertex(v, tds).end());
    const std::size_t k = link.size();
    std::size_t chosen = k;
    for(int pass = 0; pass < 2 && chosen == k; ++pass)
      for(std::size_t j = 0; j < k && chosen == k; ++j) {
        if(!is_valid_ear(link, j, tr)) continue;
        const auto p = link[(j + k - 1) % k], w = link[j], q = link[(j + 1) % k];
        bool empty = true;
        if(pass == 0 && !is_infinite(p, tr) && !is_infinite(w, tr) && !is_infinite(q, tr))
          for(V x : link)
            if(x != p && x != w && x != q && !is_infinite(x, tr) &&
               tr.variant().ear_conflict(point(p, tr), point(w, tr), point(q, tr), point(x, tr), tr)) {
              empty = false;
              break;
            }
        if(empty) chosen = j;
      }
    CGAL_assertion(chosen < k);
    const auto e = find_edge(v, link[chosen], tr);
    flip(e->first, e->second, tds, vis);
    new_edges.push_back({ link[(chosen + k - 1) % k], link[(chosen + 1) % k] });
  }
  detach_degree_3(v, tds, vis);
  tds.remove_vertex(v);
}

} // namespace ITR_internal
/// \endcond

/// \addtogroup PkgIndexedTriangulation2Removal
/// @{

/*!
Removes the vertex `v`, and returns nothing. The indices of the other vertices
do not change, so their property values stay valid; faces may be removed and
their slots reused.

- A hidden vertex is simply removed.
- In dimension 2 the hole is filled by clipping the ears of the link of `v`,
  chosen by the variant (Delaunay ears, regular ears), then the variant
  repairs the hole if needed (Lawson flips for constrained Delaunay
  triangulations). The hidden vertices of the faces of `v` are inserted again,
  with their own index: some of them may become visible.
- When the remaining points are collinear, or when fewer than two remain,
  the dimension decreases.
- In a constrained triangulation, `v` may be incident to two constrained
  edges which are collinear, `v` lying between their other endpoints: after
  the removal the constraint goes straight over the hole. A constraint
  hierarchy removes `v` from the constraints going through it.

\pre `v` is a finite vertex. In a constrained triangulation, `v` is incident
to no constrained edge, or to exactly two collinear constrained edges with
`v` between their other endpoints; with a hierarchy, `v` is not an endpoint
of a constraint. Only `Plane_space` is supported.
*/
template <class Tr> void remove(typename boost::graph_traits<Tr>::vertex_descriptor v, Tr& tr)
{
  static_assert(Tr::Space_type::has_infinite_vertex, "remove() is implemented for Plane_space");
  using V = typename boost::graph_traits<Tr>::vertex_descriptor;
  auto& tds = tr.tds();
  auto& var = tr.variant();
  CGAL_precondition(!is_infinite(v, tr) && tds.has_valid_index(v) && !tds.is_removed(v));

  if(is_hidden(v, tr)) {
    var.remove_hidden(v, tr);
    tds.remove_vertex(v);
    return;
  }

  const auto merge = var.before_removal(v, tr);
  const std::vector<V> hidden = var.extract_hidden_around(v, tr);
  std::vector<ITR_internal::Vertex_pair<Tr>> new_edges;

  const int dim = dimension(tds);
  if(dim == 2 && !ITR_internal::removal_lowers_dimension(v, tr)) {
    ITR_internal::remove_2(v, tr, new_edges);
    var.after_hole_filled(new_edges, tr);
  } else if(dim == 1 && tds.number_of_faces() > 3) {
    auto vis = ITR_internal::make_visitor(tr);
    detach_vertex_1(v, tds, vis);
    tds.remove_vertex(v);
  } else {
    ITR_internal::rebuild_low_dimension(v, tr);
  }

  // the hidden vertices around v, with their index: hidden again or visible
  typename boost::graph_traits<Tr>::face_descriptor hint;
  for(V h : hidden) {
    const typename Tr::Point p = point(h, tr);
    ITR_internal::insert_at(p, locate(p, tr, hint), tr, h);
    if(face(h, tr) != Tr::null_face()) hint = face(h, tr);
  }
  var.after_removal(merge, tr);
}

/// Removes the vertices of the range `[first, last)`.
template <class VertexIterator, class Tr>
void remove(VertexIterator first, VertexIterator last, Tr& tr)
{
  for(; first != last; ++first) remove(*first, tr);
}
/// @}

/// \addtogroup PkgIndexedTriangulation2Validity
/// @{

/*!
Checks the combinatorial validity (with the topology of the space), that the
finite faces are counterclockwise in their frames, and the invariants of the
space (convex hull in the plane, offsets on the torus) and of the variant
(hidden and constrained elements).
*/
// Not `template <class Tr>`: `CGAL::is_valid(const T&)` of <CGAL/utils.h>
// would make `is_valid(tr)` ambiguous.
template <class GT, class TDS, class Variant, class Space>
bool is_valid(const Indexed_triangulation_2<GT, TDS, Variant, Space>& tr, bool verbose = false)
{
  using Tr = Indexed_triangulation_2<GT, TDS, Variant, Space>;
  CGAL_USE_TYPE(Tr);
  const auto& tds = tr.tds();
  if(!is_valid(tds, verbose, tr.space().euler_characteristic())) return false;

  if(dimension(tds) == 2)
    for(auto f : faces(tr))
      if(ITR_internal::orientation(tr, point(f, 0, tr), point(f, 1, tr), point(f, 2, tr)) != LEFT_TURN) {
        if(verbose) std::cerr << "is_valid(): finite face not ccw (" << f << ")\n";
        return false;
      }

  return tr.space().check_validity(tr, verbose) && tr.variant().check_validity(tr, verbose);
}

/*!
Checks the empty circle property locally on every edge between two finite
faces which is not constrained. Local Delaunay implies global Delaunay;
for constrained variants, this is the constrained Delaunay property.
*/
template <class Tr> bool is_delaunay(const Tr& tr, bool verbose = false)
{
  if(dimension(tr) < 2) return true;
  for(auto f : faces(tr))
    for(int i = 0; i < 3; ++i) {
      if(is_infinite(neighbor(f, i, tr), tr) || is_constrained(f, i, tr)) continue;
      if(tr.geom_traits().side_of_oriented_circle_2_object()(
           point(f, 0, tr), point(f, 1, tr), point(f, 2, tr), point_across(f, i, tr)) == ON_POSITIVE_SIDE) {
        if(verbose) std::cerr << "is_delaunay(): edge (" << f << ", " << i << ") is not locally Delaunay\n";
        return false;
      }
    }
  return true;
}
/// @}

/// \cond SKIP_IN_MANUAL
/// \endcond

} // namespace CGAL

#endif // CGAL_INDEXED_TRIANGULATION_2_H
