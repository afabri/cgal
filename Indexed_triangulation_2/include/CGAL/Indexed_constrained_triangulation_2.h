// Copyright (c) 2026 GeometryFactory (France)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INDEXED_CONSTRAINED_TRIANGULATION_2_H
#define CGAL_INDEXED_CONSTRAINED_TRIANGULATION_2_H

#include <CGAL/license/Indexed_triangulation_2.h>

#include <CGAL/Indexed_triangulation_2.h>
#include <CGAL/tags.h>   // intersection tags

#include <array>
#include <deque>
#include <exception>
#include <optional>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace CGAL {

/*!
\ingroup PkgIndexedTriangulation2Tags
Thrown when a constraint intersects an already inserted constraint in a way
that the intersection tag does not allow.
*/
class Constraint_intersection_exception : public std::exception
{
public:
  /// The explanation.
  const char* what() const noexcept override { return "intersection of constraints not allowed by the intersection tag"; }
};

/// \cond SKIP_IN_MANUAL
namespace ICT_internal {
template <class Tr>
void insert_segment(typename Tr::vertex_descriptor a, typename Tr::vertex_descriptor b, Tr& tr,
                    std::vector<typename Tr::vertex_descriptor>& chain);

// The constrained edges incident to v, as (face, index, other endpoint), each once.
template <class Tr>
std::vector<std::tuple<typename Tr::face_descriptor, int, typename Tr::vertex_descriptor>>
incident_constrained(typename Tr::vertex_descriptor v, const Tr& tr)
{
  using V = typename Tr::vertex_descriptor;
  const auto& tds = tr.tds();
  std::vector<std::tuple<typename Tr::face_descriptor, int, V>> res;
  if(dimension(tds) == 1) {
    const auto f = face(v, tds);
    for(auto g : { f, neighbor(f, 1 - index(f, v, tds), tds) })
      if(is_constrained(g, 2, tr)) res.push_back({ g, 2, vertex(g, 1 - index(g, v, tds), tds) });
    return res;
  }
  if(dimension(tds) != 2) return res;
  for(auto g : faces_around_vertex(v, tds)) {
    const int j = index(g, v, tds);
    // the edge (v, vertex(g, ccw(j))) is (g, cw(j)); each edge is seen once this way
    if(is_constrained(g, cw(j), tr)) res.push_back({ g, cw(j), vertex(g, ccw(j), tds) });
  }
  return res;
}

template <class Tr>
struct Is_constrained_edge
{
  const Tr* tr = nullptr;
  bool operator()(typename Tr::edge_descriptor e) const { return is_constrained(e, *tr); }
};
} // namespace ICT_internal
/// \endcond

/*!
\ingroup PkgIndexedTriangulation2Variants

The variant of constrained triangulations: some edges are constrained, they
are never flipped, and inserting a point in a constrained edge splits it into
two constrained edges.

The constrained edges are stored in the face property `"f:constrained"`, of
type `std::array<bool, 3>` (the flag of the edge opposite to each vertex, on
both sides of the edge; in dimension 1 at index 2). Its data structure
visitor carries the flags through every combinatorial operation.

\tparam Itag the intersection tag: `No_constraint_intersection_tag`,
        `No_constraint_intersection_requiring_constructions_tag` (default),
        `Exact_predicates_tag` or `Exact_intersections_tag`.
\tparam TDS the triangulation data structure
\tparam Delaunay whether the constrained Delaunay property is maintained

Requires `GT` to be a model of `IndexedConstrainedTriangulationTraits_2`.

\cgalModels{TriangulationVariant_2}

\sa `Constrained_Delaunay_triangulation_variant`
\sa `Constraint_hierarchy`
*/
template <class Itag = No_constraint_intersection_requiring_constructions_tag,
          class TDS = Indexed_triangulation_data_structure_2,
          bool Delaunay = false>
class Constrained_triangulation_variant : public Triangulation_variant_base
{
protected:
  /// \cond SKIP_IN_MANUAL
  using V = typename boost::graph_traits<TDS>::vertex_descriptor;
  using F = typename boost::graph_traits<TDS>::face_descriptor;
  using Flags = std::array<bool, 3>;
  using Flag_map = typename TDS::template Property_map<F, Flags>;
  /// \endcond

public:
  /// The intersection tag.
  using Intersection_tag = Itag;
  /// Whether the constrained Delaunay property is maintained.
  static constexpr bool is_Delaunay = Delaunay;
  /// \cond SKIP_IN_MANUAL
  static constexpr bool is_constrained_variant = true;
  static constexpr bool has_hierarchy = false;

  template <class Tr> void initialize(Tr& tr) { attach(tr); }

  template <class Tr>
  void attach(Tr& tr)
  { cm_ = tr.tds().template add_property_map<F, Flags>("f:constrained", Flags{ false, false, false }).first; }

  Flag_map constrained_map() const { return cm_; }

  template <class Tr> bool is_constrained(F f, int i, const Tr&) const { return cm_[f][i]; }

  // Sets the flag of the edge (f, i) on both sides.
  template <class Tr>
  void set_constrained(F f, int i, bool b, Tr& tr)
  {
    const auto& tds = tr.tds();
    cm_[f][i] = b;
    if(dimension(tds) == 1) {
      CGAL_assertion(i == 2);
      return;
    }
    const F n = neighbor(f, i, tds);
    cm_[n][mirror_index(f, i, tds)] = b;
  }

  // --- the data structure visitor (positions documented with No_tds_visitor) ---

  struct Visitor : No_tds_visitor
  {
    Flag_map cm;

    void after_insert_in_face(F f, F f1, F f2)
    {
      const Flags c = cm[f];
      cm[f]  = { c[0], false, false };
      cm[f1] = { false, c[1], false };
      cm[f2] = { false, false, c[2] };
    }
    void after_insert_in_edge(F f, int i, F n, int ni, F g, F h)
    {
      const Flags cf = cm[f], cn = cm[n];
      cm[f][ccw(i)] = false;              // f[i] and f[cw(i)] unchanged
      cm[g] = { cf[i], cf[ccw(i)], false };
      cm[n][ccw(ni)] = false;             // n[ni] and n[cw(ni)] unchanged
      cm[h] = { cn[ni], cn[ccw(ni)], false };
    }
    void after_flip(F f, int i, F n, int ni)
    {
      const Flags cf = cm[f], cn = cm[n];
      CGAL_assertion(!cf[i]);             // constrained edges are never flipped
      cm[f][i] = cn[ccw(ni)];
      cm[f][ccw(i)] = false;
      cm[n][ni] = cf[ccw(i)];
      cm[n][ccw(ni)] = false;
    }
    void after_detach_degree_3(F f, int i, F f1, int j1, F f2, int j2)
    {
      cm[f][ccw(i)] = cm[f1][j1];
      cm[f][cw(i)] = cm[f2][j2];
    }
    void after_detach_vertex_1(F f, F g) { cm[f][2] = cm[f][2] && cm[g][2]; }
    void after_reorient(F f) { std::swap(cm[f][0], cm[f][1]); }
    void after_copy_face(F g, F f) { cm[g] = cm[f]; }
    void after_insert_in_edge_1(F f, F g) { cm[g][2] = cm[f][2]; }
  };

  template <class Tr> Visitor make_visitor(Tr&) const { return Visitor{ {}, cm_ }; }

  // Constrained edges are never flipped; the others follow the variant.
  template <class Tr>
  Repair_action repair_action(F f, int i, const Tr& tr) const
  {
    if(!Delaunay || cm_[f][i]) return Repair_action::KEEP;
    return tr.geom_traits().side_of_oriented_circle_2_object()(
             point(f, 0, tr), point(f, 1, tr), point(f, 2, tr), point_across(f, i, tr)) == ON_POSITIVE_SIDE
           ? Repair_action::FLIP : Repair_action::KEEP;
  }

  // Both sides of an edge carry the same flag.
  template <class Tr>
  bool check_validity(const Tr& tr, bool verbose) const
  {
    const auto& tds = tr.tds();
    if(dimension(tds) < 1) return true;
    for(F f : faces(tds)) {
      if(dimension(tds) == 1) {
        if(cm_[f][0] || cm_[f][1] || (cm_[f][2] && is_infinite(f, tr))) {
          if(verbose) std::cerr << "Constrained variant: bad flag in dimension 1 (" << f << ")\n";
          return false;
        }
        continue;
      }
      for(int i = 0; i < 3; ++i)
        if(cm_[f][i] != cm_[neighbor(f, i, tds)][mirror_index(f, i, tds)] ||
           (cm_[f][i] && is_infinite(f, i, tr))) {
          if(verbose) std::cerr << "Constrained variant: inconsistent flags (" << f << ", " << i << ")\n";
          return false;
        }
    }
    return true;
  }

  // Event for the constraint hierarchy: a new constraint goes along the
  // existing constrained edge (a, b). Nothing to do here.
  template <class Tr> void before_overlap(V, V, Tr&) {}

  // --- removal --------------------------------------------------------------------

  // A vertex with two collinear constrained edges, between their other
  // endpoints a and b: the edges are no longer constrained, and (a, b) is
  // returned to be constrained after the removal.
  template <class Tr>
  std::optional<std::pair<V, V>> before_removal(V v, Tr& tr)
  {
    const auto inc = ICT_internal::incident_constrained(v, tr);
    if(inc.empty()) return std::nullopt;
    CGAL_precondition_msg(inc.size() == 2, "the vertex is incident to constraints which are not a straight line");
    const V a = std::get<2>(inc[0]), b = std::get<2>(inc[1]);
    CGAL_precondition_msg(ITR_internal::orientation(tr, point(a, tr), point(v, tr), point(b, tr)) == COLLINEAR &&
                          ITR_internal::compare_xy(tr, point(a, tr), point(v, tr)) ==
                          ITR_internal::compare_xy(tr, point(v, tr), point(b, tr)),
                          "the vertex is not between two collinear constrained edges");
    for(const auto& [f, i, w] : inc) set_constrained(f, i, false, tr);
    return std::make_pair(a, b);
  }

  // after a removal in dimension 2, the constrained Delaunay property is
  // restored from the edges of the hole
  template <class Tr>
  void after_hole_filled(const std::vector<std::pair<V, V>>& edges, Tr& tr)
  { if(Delaunay) ITR_internal::lawson_flips(edges, tr); }

  template <class Tr>
  void after_removal(std::optional<std::pair<V, V>> merge, Tr& tr)
  {
    if(!merge || dimension(tr) < 1) return;
    std::vector<V> chain;
    ICT_internal::insert_segment<Tr>(merge->first, merge->second, tr, chain);
  }

  // dimension decrease: the constrained edges are kept by their endpoints
  template <class Tr>
  std::vector<std::pair<V, V>> extract_for_rebuild(Tr& tr)
  {
    std::vector<std::pair<V, V>> res;
    const auto& tds = tr.tds();
    for(F f : faces(tds)) {
      if(dimension(tds) == 1) {
        if(cm_[f][2]) res.push_back({ vertex(f, 0, tds), vertex(f, 1, tds) });
        continue;
      }
      for(int i = 0; i < 3; ++i)
        if(cm_[f][i] && f < neighbor(f, i, tds)) res.push_back({ vertex(f, ccw(i), tds), vertex(f, cw(i), tds) });
    }
    return res;
  }

  template <class Tr>
  void restore_after_rebuild(Tr& tr, const std::vector<std::pair<V, V>>& edges)
  {
    const auto& tds = tr.tds();
    if(dimension(tds) != 1) return;
    for(const auto& [a, b] : edges)
      for(F f : faces(tds))
        if(has_vertex(f, a, tds) && has_vertex(f, b, tds)) cm_[f][2] = true;
  }
  /// \endcond

protected:
  /// \cond SKIP_IN_MANUAL
  Flag_map cm_;
  /// \endcond
};

/*!
\ingroup PkgIndexedTriangulation2Variants

The variant of constrained Delaunay triangulations: a constrained
triangulation in which every edge which is not constrained has the empty
circle property among the points visible from its faces.

\tparam Itag the intersection tag
\tparam TDS the triangulation data structure

Requires `GT` to be a model of `IndexedConstrainedTriangulationTraits_2`.

\cgalModels{TriangulationVariant_2}
*/
template <class Itag = No_constraint_intersection_requiring_constructions_tag,
          class TDS = Indexed_triangulation_data_structure_2>
class Constrained_Delaunay_triangulation_variant
  : public Constrained_triangulation_variant<Itag, TDS, true>
{};

/*!
\ingroup PkgIndexedTriangulation2Classes
A constrained triangulation of points in the plane.
*/
template <class GT, class Itag = No_constraint_intersection_requiring_constructions_tag,
          class TDS = Indexed_triangulation_data_structure_2>
using Indexed_constrained_triangulation_2 =
  Indexed_triangulation_2<GT, TDS, Constrained_triangulation_variant<Itag, TDS>, Plane_space>;

/*!
\ingroup PkgIndexedTriangulation2Classes
A constrained Delaunay triangulation of points in the plane.
*/
template <class GT, class Itag = No_constraint_intersection_requiring_constructions_tag,
          class TDS = Indexed_triangulation_data_structure_2>
using Indexed_constrained_Delaunay_triangulation_2 =
  Indexed_triangulation_2<GT, TDS, Constrained_Delaunay_triangulation_variant<Itag, TDS>, Plane_space>;

/// \cond SKIP_IN_MANUAL
namespace ICT_internal {

template <class Tr>
using Edge_vertices = std::pair<typename Tr::vertex_descriptor, typename Tr::vertex_descriptor>;

template <class Tr>
bool same_direction(const Tr& tr, typename Tr::vertex_descriptor a,
                    typename Tr::vertex_descriptor w, typename Tr::vertex_descriptor b)
{
  return ITR_internal::compare_xy(tr, point(a, tr), point(w, tr)) ==
         ITR_internal::compare_xy(tr, point(a, tr), point(b, tr));
}

template <class Tr>
bool has_constrained_edge(typename Tr::vertex_descriptor w, const Tr& tr)
{
  const auto& tds = tr.tds();
  if(dimension(tds) == 1) {
    const auto f = face(w, tds);
    const auto g = neighbor(f, 1 - index(f, w, tds), tds);
    return is_constrained(f, 2, tr) || is_constrained(g, 2, tr);
  }
  for(auto g : faces_around_vertex(w, tds)) {
    const int j = index(g, w, tds);
    if(is_constrained(g, ccw(j), tr) || is_constrained(g, cw(j), tr)) return true;
  }
  return false;
}

template <class Tr>
void restore_delaunay(const std::vector<Edge_vertices<Tr>>& edges, Tr& tr)
{ ITR_internal::lawson_flips(edges, tr); }

// Sloan's algorithm: flips the edges crossing the segment (a, t) until the
// edge (a, t) exists. Returns the new edges.
template <class Tr>
std::vector<Edge_vertices<Tr>>
make_edge_by_flips(typename Tr::vertex_descriptor a, typename Tr::vertex_descriptor t,
                   const std::vector<Edge_vertices<Tr>>& crossed, Tr& tr)
{
  using ITR_internal::orientation;
  auto& tds = tr.tds();
  auto vis = ITR_internal::make_visitor(tr);
  std::deque<Edge_vertices<Tr>> queue(crossed.begin(), crossed.end());
  std::vector<Edge_vertices<Tr>> created;
  const typename Tr::Point pa = point(a, tr);
  const typename Tr::Point pt = point(t, tr);

  while(!queue.empty()) {
    const auto [u, w] = queue.front();
    queue.pop_front();
    const auto e = ITR_internal::find_edge(u, w, tr);
    CGAL_assertion(e.has_value());
    const auto [f, k] = *e;
    const auto c1 = vertex(f, k, tds), c2 = mirror_vertex(f, k, tds);
    const Orientation o1 = orientation(tr, point(c1, tr), point(c2, tr), point(u, tr));
    const Orientation o2 = orientation(tr, point(c1, tr), point(c2, tr), point(w, tr));
    if(o1 == COLLINEAR || o2 == COLLINEAR || o1 == o2) {   // not strictly convex: later
      queue.push_back({ u, w });
      continue;
    }
    flip(f, k, tds, vis);
    const Orientation s1 = orientation(tr, pa, pt, point(c1, tr));
    const Orientation s2 = orientation(tr, pa, pt, point(c2, tr));
    if(s1 != COLLINEAR && s2 != COLLINEAR && s1 != s2) queue.push_back({ c1, c2 });
    else created.push_back({ c1, c2 });
  }
  return created;
}

template <class Itag>
constexpr bool constructs_intersections =
  std::is_same_v<Itag, Exact_predicates_tag> || std::is_same_v<Itag, Exact_intersections_tag>;

// Inserts the segment between the vertices a and b. Appends to `chain` the
// vertices along the segment after a (existing vertices on the segment and
// constructed intersection points), up to b.
template <class Tr>
void insert_segment(typename Tr::vertex_descriptor a, typename Tr::vertex_descriptor b, Tr& tr,
                    std::vector<typename Tr::vertex_descriptor>& chain)
{
  using V = typename Tr::vertex_descriptor;
  using F = typename Tr::face_descriptor;
  using Itag = typename Tr::Variant_tag::Intersection_tag;
  using ITR_internal::orientation;
  auto& tds = tr.tds();
  auto& var = tr.variant();
  constexpr bool strict = std::is_same_v<Itag, No_constraint_intersection_tag>;

  // the edge (f, k) from a to w is part of the constraint
  auto take_edge = [&](F f, int k, V w) {
    if(is_constrained(f, k, tr)) {
      if(strict) throw Constraint_intersection_exception();
      var.before_overlap(a, w, tr);
    } else {
      var.set_constrained(f, k, true, tr);
    }
    chain.push_back(w);
    a = w;
  };
  auto check_passing_vertex = [&](V w) {
    if(strict && w != b && has_constrained_edge(w, tr)) throw Constraint_intersection_exception();
  };

  if(dimension(tds) < 1) return;

  if(dimension(tds) == 1) {
    while(a != b) {
      const F f = face(a, tds);
      const F g = neighbor(f, 1 - index(f, a, tds), tds);
      bool found = false;
      for(F e : { f, g }) {
        const V w = vertex(e, 1 - index(e, a, tds), tds);
        if(!is_infinite(w, tr) && same_direction(tr, a, w, b)) {
          check_passing_vertex(w);
          take_edge(e, 2, w);
          found = true;
          break;
        }
      }
      CGAL_assertion(found);
      CGAL_USE(found);
    }
    return;
  }

  // copies: inserting an intersection point may reallocate the point array
  const typename Tr::Point pb = point(b, tr);
  while(a != b) {
    const typename Tr::Point pa = point(a, tr);

    // the face around a that the segment enters, or the edge along it
    F f0; int i0 = -1; V hit; F fe; int ke = -1;
    for(F f : faces_around_vertex(a, tds)) {
      if(is_infinite(f, tr)) continue;
      const int i = index(f, a, tds);
      const V x = vertex(f, ccw(i), tds), y = vertex(f, cw(i), tds);
      const Orientation ox = orientation(tr, pa, pb, point(x, tr));
      const Orientation oy = orientation(tr, pa, pb, point(y, tr));
      if(ox == COLLINEAR && same_direction(tr, a, x, b)) { hit = x; fe = f; ke = cw(i); break; }
      if(oy == COLLINEAR && same_direction(tr, a, y, b)) { hit = y; fe = f; ke = ccw(i); break; }
      if(ox == RIGHT_TURN && oy == LEFT_TURN) { f0 = f; i0 = i; break; }
    }

    if(hit != V()) {                        // along an existing edge
      check_passing_vertex(hit);
      take_edge(fe, ke, hit);
      continue;
    }
    CGAL_assertion(i0 >= 0);

    // walk along the segment, collecting the crossed edges
    std::vector<Edge_vertices<Tr>> crossed;
    F f = f0;
    int idx = i0;
    V r = vertex(f, ccw(idx), tds), l = vertex(f, cw(idx), tds);
    V target;
    bool split = false;
    for(;;) {
      if(is_constrained(f, idx, tr)) {
        if constexpr(!constructs_intersections<Itag>) {
          throw Constraint_intersection_exception();
        } else {
          // construct the intersection point and insert it in the crossed edge
          const auto& gt = tr.geom_traits();
          const auto s1 = gt.construct_segment_2_object()(ITR_internal::bare(tr, pa), ITR_internal::bare(tr, pb));
          const auto s2 = gt.construct_segment_2_object()(ITR_internal::bare(tr, point(r, tr)),
                                                          ITR_internal::bare(tr, point(l, tr)));
          const auto res = gt.intersect_2_object()(s1, s2);
          CGAL_assertion(res.has_value());
          const auto* ip = std::get_if<typename Tr::Geom_traits::Point_2>(&*res);
          CGAL_assertion(ip != nullptr);
          const V vq = insert(typename Tr::Point(*ip),
                              Locate_result<F, typename Tr::Offset>{ Locate_type::EDGE, f, idx, {} }, tr);
          insert_segment(a, vq, tr, chain);
          a = vq;
          split = true;
          break;
        }
      }
      crossed.push_back({ r, l });
      const F n = neighbor(f, idx, tds);
      const V c = mirror_vertex(f, idx, tds);
      if(c == b) { target = b; break; }
      const Orientation oc = orientation(tr, pa, pb, point(c, tr));
      if(oc == COLLINEAR) { target = c; break; }
      if(oc == LEFT_TURN) { idx = index(n, l, tds); l = c; }
      else                { idx = index(n, r, tds); r = c; }
      f = n;
    }
    if(split) continue;

    check_passing_vertex(target);
    const auto created = make_edge_by_flips(a, target, crossed, tr);
    const auto e = ITR_internal::find_edge(a, target, tr);
    CGAL_assertion(e.has_value());
    var.set_constrained(e->first, e->second, true, tr);
    chain.push_back(target);
    if constexpr(Tr::Variant_tag::is_Delaunay) restore_delaunay(created, tr);
    a = target;
  }
}

} // namespace ICT_internal
/// \endcond

/// \addtogroup PkgIndexedTriangulation2Constraints
/// @{

/*!
Inserts the constraint between the vertices `va` and `vb`. The constraint is
split at the vertices lying on it; crossings with existing constraints are
handled as the intersection tag of the variant says.

Returns the vertices along the constraint, from `va` to `vb`.

\pre the variant of `tr` is a constrained variant
\throws Constraint_intersection_exception if the intersection tag does not
allow an intersection. The part of the constraint before the intersection
may already be inserted; the triangulation stays valid.
*/
template <class GT, class TDS, class Variant, class Space>
std::vector<typename boost::graph_traits<TDS>::vertex_descriptor>
insert_constraint(typename boost::graph_traits<TDS>::vertex_descriptor va,
                  typename boost::graph_traits<TDS>::vertex_descriptor vb,
                  Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{
  static_assert(Variant::is_constrained_variant, "insert_constraint() needs a constrained variant");
  std::vector<typename boost::graph_traits<TDS>::vertex_descriptor> chain{ va };
  ICT_internal::insert_segment(va, vb, tr, chain);
  return chain;
}

/*!
Inserts the points `p` and `q`, and the constraint between them.
Returns the vertices along the constraint, from `p` to `q`.
*/
template <class GT, class TDS, class Variant, class Space>
std::vector<typename boost::graph_traits<TDS>::vertex_descriptor>
insert_constraint(const typename Indexed_triangulation_2<GT, TDS, Variant, Space>::Point& p,
                  const typename Indexed_triangulation_2<GT, TDS, Variant, Space>::Point& q,
                  Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{
  const auto va = insert(p, tr);
  const auto vb = insert(q, tr, face(va, tr));
  return insert_constraint(va, vb, tr);
}

/*!
Removes the constraint flag of the edge `e`. In a constrained Delaunay
triangulation the edges around are flipped to restore the constrained
Delaunay property.
*/
template <class GT, class TDS, class Variant, class Space>
void remove_constrained_edge(typename boost::graph_traits<TDS>::edge_descriptor e,
                             Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{
  static_assert(!Variant::has_hierarchy, "with a constraint hierarchy, remove constraints by id");
  using Tr = Indexed_triangulation_2<GT, TDS, Variant, Space>;
  const auto f = e.halfedge().face();
  const int i = e.halfedge().index();
  const auto u = vertex(f, (dimension(tr) == 1) ? 0 : ccw(i), tr);
  const auto w = vertex(f, (dimension(tr) == 1) ? 1 : cw(i), tr);
  tr.variant().set_constrained(f, i, false, tr);
  if constexpr(Variant::is_Delaunay)
    if(dimension(tr) == 2)
      ICT_internal::restore_delaunay(std::vector<ICT_internal::Edge_vertices<Tr>>{ { u, w } }, tr);
}

/*!
Removes the constraint between the vertices `va` and `vb`: the constrained
edges along the segment from `va` to `vb` are no longer constrained. In a
constrained Delaunay triangulation, the constrained Delaunay property is
restored around them. The vertices stay.

\pre the segment from `va` to `vb` is a chain of constrained edges.
Not for a `Constraint_hierarchy`, whose constraints are removed by id.
*/
template <class GT, class TDS, class Variant, class Space>
void remove_constraint(typename boost::graph_traits<TDS>::vertex_descriptor va,
                       typename boost::graph_traits<TDS>::vertex_descriptor vb,
                       Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{
  static_assert(Variant::is_constrained_variant && !Variant::has_hierarchy,
                "with a constraint hierarchy, remove constraints by id");
  using Tr = Indexed_triangulation_2<GT, TDS, Variant, Space>;
  std::vector<ICT_internal::Edge_vertices<Tr>> freed;
  for(auto cur = va; cur != vb; ) {
    bool found = false;
    for(const auto& [f, i, w] : ICT_internal::incident_constrained(cur, tr))
      if(ITR_internal::orientation(tr, point(va, tr), point(vb, tr), point(w, tr)) == COLLINEAR &&
         ICT_internal::same_direction(tr, cur, w, vb)) {
        tr.variant().set_constrained(f, i, false, tr);
        freed.push_back({ cur, w });
        cur = w;
        found = true;
        break;
      }
    CGAL_precondition_msg(found, "no constrained edge from va towards vb");
    if(!found) return;
  }
  if constexpr(Variant::is_Delaunay)
    if(dimension(tr) == 2) ITR_internal::lawson_flips(freed, tr);
}

/// \name Convenience Functions
/// These functions are written with the graph view of the triangulation and
/// `is_constrained(e, tr)`; they work in dimension 1 too.
/// @{

/// The constrained edges incident to `v`. The other vertex of such an edge
/// `e` is `source(e, tr) == v ? target(e, tr) : source(e, tr)`.
template <class GT, class TDS, class Variant, class Space>
std::vector<typename boost::graph_traits<TDS>::edge_descriptor>
incident_constrained_edges(typename boost::graph_traits<TDS>::vertex_descriptor v,
                           const Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{
  using H = typename boost::graph_traits<TDS>::halfedge_descriptor;
  std::vector<typename boost::graph_traits<TDS>::edge_descriptor> res;
  for(const auto& [f, i, w] : ICT_internal::incident_constrained(v, tr)) res.push_back(edge(H(f, i), tr));
  return res;
}

/// Whether `v` is incident to a constrained edge.
template <class GT, class TDS, class Variant, class Space>
bool are_there_incident_constraints(typename boost::graph_traits<TDS>::vertex_descriptor v,
                                    const Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{ return !ICT_internal::incident_constrained(v, tr).empty(); }

/// Removes the constraint flag of the edges incident to `v`, and restores the
/// constrained Delaunay property around them. Not for a `Constraint_hierarchy`.
template <class GT, class TDS, class Variant, class Space>
void remove_incident_constraints(typename boost::graph_traits<TDS>::vertex_descriptor v,
                                 Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{
  static_assert(Variant::is_constrained_variant && !Variant::has_hierarchy,
                "with a constraint hierarchy, remove constraints by id");
  using Tr = Indexed_triangulation_2<GT, TDS, Variant, Space>;
  std::vector<ICT_internal::Edge_vertices<Tr>> freed;
  for(const auto& [f, i, w] : ICT_internal::incident_constrained(v, tr)) {
    tr.variant().set_constrained(f, i, false, tr);
    freed.push_back({ v, w });
  }
  if constexpr(Variant::is_Delaunay)
    if(dimension(tr) == 2) ITR_internal::lawson_flips(freed, tr);
}

/// The constrained edges, each one once: the edges of `edges(tr)` for which
/// `is_constrained(e, tr)`.
template <class GT, class TDS, class Variant, class Space>
Iterator_range<boost::filter_iterator<
  ICT_internal::Is_constrained_edge<Indexed_triangulation_2<GT, TDS, Variant, Space>>,
  typename boost::graph_traits<Indexed_triangulation_2<GT, TDS, Variant, Space>>::edge_iterator>>
constrained_edges(const Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{
  const auto all = edges(tr);
  const ICT_internal::Is_constrained_edge<Indexed_triangulation_2<GT, TDS, Variant, Space>> pred{ &tr };
  return make_range(boost::make_filter_iterator(pred, all.begin(), all.end()),
                    boost::make_filter_iterator(pred, all.end(), all.end()));
}
/// @}

/*!
\ingroup PkgIndexedTriangulation2Constraints

A readable property map telling whether an edge is constrained, for the BGL
and Polygon Mesh Processing functions taking an `edge_is_constrained_map`
named parameter. Its key type is the edge descriptor and its value type
`bool`. Obtained with `constrained_edge_map(tr)`.

\cgalModels{ReadablePropertyMap}
*/
template <class Tr>
struct Constrained_edge_map
{
  /// \cond SKIP_IN_MANUAL
  using key_type   = typename Tr::edge_descriptor;
  using value_type = bool;
  using reference  = bool;
  using category   = boost::readable_property_map_tag;

  const Tr* tr = nullptr;

  friend bool get(const Constrained_edge_map& m, key_type e) { return is_constrained(e, *m.tr); }
  /// \endcond
};

/// \ingroup PkgIndexedTriangulation2Constraints
/// The property map telling whether an edge of `tr` is constrained.
template <class GT, class TDS, class Variant, class Space>
Constrained_edge_map<Indexed_triangulation_2<GT, TDS, Variant, Space>>
constrained_edge_map(const Indexed_triangulation_2<GT, TDS, Variant, Space>& tr)
{ return { &tr }; }


} // namespace CGAL

#endif // CGAL_INDEXED_CONSTRAINED_TRIANGULATION_2_H
